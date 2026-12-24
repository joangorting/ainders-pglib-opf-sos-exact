"""Float moment-SOS solve (Clarabel) + rounding to an exact-Q certificate.  Untrusted producer."""
import argparse, gzip, hashlib, json, math, os, sys, time
import numpy as np, scipy.sparse as sp, clarabel
import opf_sos_core as K
from opf_sos_core import ONE, W, padd, pmul, conj, basis0, basis1, basis2

R2 = math.sqrt(2.0)
SH = 44   # Gram denominators 2^SH

class Builder:
    def __init__(self, net):
        self.net = net; self.idx = {}; self.nv = 0
        self.zero = []; self.nn = []; self.psd = []   # (desc, data)
    def mom(self, key):
        """returns (re_index, im_index or None, sign) for a canonical monomial"""
        a, b = key; sg = 1
        if a > b: a, b, sg = b, a, -1
        t = self.idx.get((a, b))
        if t is None:
            if a == b: t = (self.nv, None); self.nv += 1
            else: t = (self.nv, self.nv+1); self.nv += 2
            self.idx[(a, b)] = t
        return t[0], t[1], sg
    def lin(self, p):
        """poly -> (dict re-part, dict im-part, const) of L(p); p arbitrary complex poly"""
        re, im = {}, {}; c0 = 0j
        for k, v in p.items():
            if k == ONE: c0 += v; continue
            if v == 0: continue
            r, i, s = self.mom(k)
            re[r] = re.get(r, 0)+v.real; im[r] = im.get(r, 0)+v.imag
            if i is not None:
                re[i] = re.get(i, 0)-s*v.imag; im[i] = im.get(i, 0)+s*v.real
        return re, im, c0
    def scalar(self, desc, p, eq=False):
        re, _, c = self.lin(p); (self.zero if eq else self.nn).append((desc, re, c.real))
    def block(self, desc, m, g=None, real=False, drop=()):
        full = len(m); keep = [a for a in range(full) if a not in drop]; m = [m[a] for a in keep]
        if not m: return
        desc = dict(desc, _full=full, _keep=keep)
        k = len(m); ent = {}; g = g or {ONE: 1+0j}
        mc = [conj(q) for q in m]
        for a in range(k):
            for b in range(a+1):
                ent[a, b] = self.lin(pmul(pmul(m[a], mc[b]), g))
        self.psd.append((desc, k, real, ent))
    def matrix2(self, desc, s, S):
        ent = {(0, 0): ({}, {}, s+0j), (1, 1): ({}, {}, s+0j), (1, 0): self.lin(S)}
        self.psd.append((desc, 2, False, ent))


def pivots(vecs):
    """facial reduction: every vector n (coefficients over a block basis) is a null vector of the moment block on the
    feasible set, so one basis element per independent n can be deleted (principal submatrix) without loss"""
    if not vecs: return ()
    import scipy.linalg as sl
    A = np.array(vecs); A = A/np.linalg.norm(A, axis=1)[:, None]
    _, R, p = sl.qr(A, mode='economic', pivoting=True)
    return set(int(v) for v in p[:int((abs(np.diag(R)) > 1e-7).sum())])

def faces(net, C):
    S = set(C); n = len(C); pos = {k: a for a, k in enumerate(C)}; full = [k for k in C if S >= {k} | set(net.G[k])]
    zero = [k for k in full if net.zeroinj(k)]
    p2 = {(i, j): r for r, (i, j) in enumerate((i, j) for x, i in enumerate(C) for j in C[x:])}
    B0 = basis0(C); key0 = {}
    v0, v1, v2 = [], [], []
    def vec(p):                                 # real charge-0 quadratic -> coefficients over basis0
        v = np.zeros(n*n+1); r = n+1
        v[0] = p.get(ONE, 0j).real
        for a, i in enumerate(C): v[1+a] = p.get(W(i, i), 0j).real
        for a, i in enumerate(C):
            for j in C[a+1:]:
                c = p.get(W(i, j), 0j); v[r] = c.real; v[r+1] = -c.imag; r += 2
        return v
    for k in full:
        if k in zero:
            cI = net.curr(k)                    # conj(I_k) = sum_j c_j conj(V_j)
            a = np.zeros(n, complex)
            for (_, J), c in cI.items(): a[pos[J[0]]] = np.conj(c)
            v1.append(a)
            for j in C:
                b = np.zeros(len(p2), complex)
                for l in C: b[p2[min(j, l), max(j, l)]] += a[pos[l]]
                v2.append(b); q = pmul(cI, {((j,), ()): 1+0j}); qc = conj(q)
                v0.append(vec(padd(padd({}, q, .5), qc, .5))); w = vec(padd(padd({}, q, -.5j), qc, .5j))
                if np.linalg.norm(w) > 1e-12: v0.append(w)
        else:
            for x in 'PQ':
                if net.fixed(k, x): v0.append(vec(net.con(('bal'+x, k))))
    return zero, pivots(v0), pivots(v1), pivots(v2)

def build(net, level, grow=0, extra=(), opt=(), nb=()):
    B = Builder(net); M = net.M
    cl = net.cliques(grow if level == 2 else 0, extra, nb)
    nbr = len(M['branches'])
    # parallel identical flow limits dedup
    for l, br in enumerate(M['branches']):
        s = float(br['s'])
        if br['s'] > 0:
            for e in (0, 1):
                B.matrix2(dict(t='th2', br=l, end='ft'[e]), s, net.flow[l][e])
    ang = []; seen = set()
    for l, br in enumerate(M['branches']):
        kk = (br['f'], br['t'], br['amin'], br['amax'])
        if kk in seen: continue
        seen.add(kk); ang.append(l)
    con = {}
    def g(n):
        if n not in con: con[n] = net.con(n)
        return con[n]
    done = set()
    def sc(names):
        names = sorted(names)
        kk = tuple(names)
        if kk in done: return
        done.add(kk)
        p = g(names[0])
        for n in names[1:]: p = pmul(p, g(n))
        B.scalar(dict(t='sc', g=[list(n) for n in names]), p)
    for C in cl:
        S = set(C)
        La = [l for l in ang if M['branches'][l]['f'] in S and M['branches'][l]['t'] in S]
        Lb = [l for l, br in enumerate(M['branches']) if br['f'] in S and br['t'] in S]
        zero, d0, d1, d2 = faces(net, C) if level == 2 else ((), (), (), ())
        B.block(dict(t='mom1', C=C), basis1(C), drop=d1)
        for i in C: sc([('vmax', i)]); sc([('vmin', i)])
        for l in La: sc([('angu', l)]); sc([('angl', l)])
        if level == 1: continue
        for l in La: sc([('cosl', l)])
        B.block(dict(t='mom0', C=C), basis0(C), real=True, drop=d0)
        if 'no2' not in opt: B.block(dict(t='mom2', C=C), basis2(C), drop=d2)
        vs = [(t, i) for i in C for t in ('vmax', 'vmin')]
        an = [(t, l) for l in La for t in ('angu', 'angl', 'cosl')]
        for n in vs + [a for a in an if a[0] != 'cosl']:
            B.block(dict(t='loc', C=C, g=[list(n)]), basis1(C), g(n), drop=d1)
        prods = vs + an
        for x in range(len(prods)):
            for y in range(x):
                sc([prods[x], prods[y]])
        for l in Lb:
            if M['branches'][l]['s'] > 0: sc([('thf', l)]); sc([('tht', l)])
        for k in C:
            if k in zero:                       # zero injection: conj(I_k) * m = 0 for m = V_j, V_j V_l conj(V_m)
                cI = net.curr(k)
                for w, m in enumerate(K.basis3(C)):
                    kk = ('cur', k, tuple(m)[0])
                    if kk in done: continue
                    done.add(kk); p = pmul(cI, m); pc = conj(p)
                    B.scalar(dict(t='cur', k=k, C=C, w=w, part='re'), padd(padd({}, p, .5), pc, .5), eq=True)
                    B.scalar(dict(t='cur', k=k, C=C, w=w, part='im'), padd(padd({}, p, -.5j), pc, .5j), eq=True)
                continue
            if S >= {k} | set(net.G[k]):
                for x in 'PQ':
                    if net.fixed(k, x):
                        n = ('bal'+x, k)
                        for w, q in enumerate(basis0(C)):
                            kk = (n, tuple(sorted(q.items(), key=str)))      # drop exact duplicates; w=0 is the balance row itself
                            if w == 0 or kk in done: continue
                            done.add(kk)
                            B.scalar(dict(t='eq', g=list(n), C=C, w=w), pmul(g(n), q), eq=True)
                    else:
                        for n in (('min'+x, k), ('max'+x, k)):
                            B.block(dict(t='loc', C=C, g=[list(n)]), basis1(C), g(n), drop=d1)
                            for v in prods: sc([n, v])
                        sc([('min'+x, k), ('max'+x, k)])
    return B, cl


def independent_eqs(B, fixed):
    """drop linearly dependent equality rows (e.g. h_a*h_b reached from both sides); keeps the KKT system regular"""
    B.zero = [z for z in B.zero if sum(v*v for v in z[1].values()) > 1e-20]
    if not B.zero: return
    import scipy.linalg as sl
    cols = sorted({j for _, re, _ in B.zero+fixed for j in re}); cid = {j: i for i, j in enumerate(cols)}
    nf = len(fixed); A = np.zeros((len(cols)+1, nf+len(B.zero)))
    for r, (_, re, c) in enumerate(fixed+B.zero):
        for j, v in re.items(): A[cid[j], r] = v
        A[-1, r] = c; A[:, r] /= np.linalg.norm(A[:, r])
    if nf:                                   # balance rows at buses with fixed generation always stay in the model
        Q, _ = np.linalg.qr(A[:, :nf]); A = A[:, nf:]; A = A-Q@(Q.T@A); A = A-Q@(Q.T@A)
    _, R, piv = sl.qr(A, mode='economic', pivoting=True)
    k = int((abs(np.diag(R)) > 1e-7).sum()); keep = sorted(piv[:k])
    print('equalities %d, independent %d, min pivot %.1e' % (len(B.zero), k, abs(R[k-1, k-1])))
    B.zero = [B.zero[i] for i in keep]


def solve(net, B, tol=1e-8, verbose=False, scale=None, tlim=1500, threads=2, reg=1e-8, lin='auto', msf=0.99):
    M = net.M; gens = M['gens']; ng = len(gens); N = M['buses']
    fx = [('P', k, 0) for k in N if net.fixed(k, 'P')]+[('Q', k, 1) for k in N if net.fixed(k, 'Q')]
    independent_eqs(B, [(None, B.lin(net.inj[k])[part], float(M['bus'][k]['pd' if x == 'P' else 'qd']-sum(g['pl' if x == 'P' else 'ql'] for g in net.gen_at[k]))) for x, k, part in fx])
    kid = {k: i for i, k in enumerate(N)}
    # force injection moments to exist
    injl = {k: B.lin(net.inj[k]) for k in N}
    ny = B.nv; nx = ny+2*ng
    if scale is None:
        scale = max(max(float(g['c1']), 2*float(g['c2'])*float(g['pu'])) for g in gens)
    P = sp.csc_matrix(([2*float(g['c2'])/scale for g in gens], (range(ny, ny+ng), range(ny, ny+ng))), shape=(nx, nx))
    q = np.zeros(nx); q[ny:ny+ng] = [float(g['c1'])/scale for g in gens]
    I, J, V, b = [], [], [], []; row = 0
    def add(re, c, s=1.0):     # s_row = s*(re.y + c)
        nonlocal row
        for j, v in re.items():
            if v != 0: I.append(row); J.append(j); V.append(-s*v)
        b.append(s*c); row += 1
    # balance rows: sum p_g - d - Re inj = 0  (row value = -(...)), dual sign handled by lam = z
    for part in (0, 1):
        for k in N:
            re = {j: v for j, v in injl[k][part].items()}
            for gi, gg in enumerate(gens):
                if gg['bus'] == k: re[ny+gi+part*ng] = -1.0
            add(re, float(M['bus'][k]['pd' if part == 0 else 'qd']))
    zs = []
    for d, re, c in B.zero:
        n = math.sqrt(sum(v*v for v in re.values())) or 1; zs.append(1/n); add(re, c, 1/n)
    ngz = 0
    for gi, gg in enumerate(gens):      # generators with a degenerate box are equalities (the NN rows below are then slack)
        for o, a, c in ((0, 'pl', 'pu'), (ng, 'ql', 'qu')):
            if gg[a] == gg[c]: add({ny+o+gi: 1.0}, -float(gg[a])); ngz += 1
    nz = row; ns = []
    for gi, gg in enumerate(gens):
        sl = [1.0 if gg[a] == gg[c] else 0.0 for a, c in (('pl', 'pu'), ('ql', 'qu'))]
        add({ny+gi: 1.0}, sl[0]-float(gg['pl'])); add({ny+gi: -1.0}, sl[0]+float(gg['pu']))
        add({ny+ng+gi: 1.0}, sl[1]-float(gg['ql'])); add({ny+ng+gi: -1.0}, sl[1]+float(gg['qu']))
    for d, re, c in B.nn:
        n = math.sqrt(sum(v*v for v in re.values())) or 1; ns.append(1/n); add(re, c, 1/n)
    cones = [clarabel.ZeroConeT(nz), clarabel.NonnegativeConeT(row-nz)]
    st = []
    for d, k, real, ent in B.psd:
        kk = k if real else 2*k
        # block scaling
        dg = max(math.sqrt(sum(v*v for v in ent[a, a][0].values())+abs(ent[a, a][2])**2) for a in range(k)); s = 1/(dg or 1)
        st.append((row, s))
        for c in range(kk):           # upper triangle, column by column
            for r in range(c+1):
                f = 1.0 if r == c else R2
                if real: re, _, c0 = ent[c, r]; add(re, c0.real, f*s); continue
                if c < k: re, _, c0 = ent[c, r]; add(re, c0.real, f*s)
                elif r >= k: re, _, c0 = ent[c-k, r-k]; add(re, c0.real, f*s)
                else:                  # entry (r, c) = -Im M[r, c-k]
                    x, y = r, c-k
                    if x >= y: _, im, c0 = ent[x, y]; add(im, c0.imag, -f*s)
                    else: _, im, c0 = ent[y, x]; add(im, c0.imag, f*s)
        cones.append(clarabel.PSDTriangleConeT(kk))
    A = sp.csc_matrix((V, (I, J)), shape=(row, nx)); b = np.array(b)
    S = clarabel.DefaultSettings(); S.verbose = verbose; S.max_threads = threads
    S.chordal_decomposition_enable = False; S.presolve_enable = False
    S.tol_gap_abs = S.tol_gap_rel = S.tol_feas = tol; S.time_limit = tlim; S.max_iter = 120; S.static_regularization_constant = reg; S.direct_solve_method = lin; S.max_step_fraction = msf; S.iterative_refinement_max_iter = 30
    t = time.time()
    sol = clarabel.DefaultSolver(P, q, A, b, cones, S).solve()
    z = np.array(sol.z); x = np.array(sol.x); c0 = sum(float(g['c0']) for g in gens)
    info = dict(status=str(sol.status), obj=sol.obj_val*scale+c0, dobj=sol.obj_val_dual*scale+c0, iters=sol.iterations,
                time=time.time()-t, nvar=nx, nrow=row, psd=len(B.psd), maxpsd=max(k if r else 2*k for _, k, r, _ in B.psd),
                r_prim=sol.r_prim, r_dual=sol.r_dual)
    nb = len(N)
    lam = -z[:nb]*scale; mu = -z[nb:2*nb]*scale   # Lagrangian carries -z*(d + inj - sum p)
    eqm = z[2*nb:nz-ngz]*np.array(zs)*scale if zs else np.zeros(0)
    nnm = z[nz+4*ng:cones_len(nz, 4*ng, len(B.nn))]*np.array(ns)*scale
    grams = []
    for (d, k, real, ent), (r0, s) in zip(B.psd, st):
        kk = k if real else 2*k; Z = np.zeros((kk, kk)); r = r0
        for c in range(kk):
            for a in range(c+1):
                Z[a, c] = Z[c, a] = z[r]/(1 if a == c else R2); r += 1
        Z *= s*scale
        if not real: Z = (Z[:k, :k]+Z[k:, k:]) + 1j*(Z[k:, :k]-Z[:k, k:])
        grams.append(Z)
    return info, dict(lam=lam, mu=mu, eq=eqm, nn=nnm, grams=grams), x

def cones_len(a, b, c): return a+b+c


def certificate(rel, sha, net, B, D, cl, info):
    q = lambda v: int(round(float(v)*2**SH))
    cert = dict(format='opf-sos-cert-1', case=rel, sha256=sha, shift=SH, n_cliques=len(cl), max_clique=max(map(len, cl)),
                lam=[q(v) for v in D['lam']], mu=[q(v) for v in D['mu']], terms=[])
    T = cert['terms']
    gr = {}
    for (d, _, _), v in zip(B.zero, D['eq']):
        if d['t'] == 'cur':
            m = len(K.basis3(d['C'])); e = gr.setdefault(('cur', d['k'], tuple(d['C'])), dict(t='cur', k=d['k'], C=d['C'], re=[0]*m, im=[0]*m))
            e[d['part']][d['w']] = q(v); continue
        kk = (tuple(d['g']), tuple(d['C']))
        gr.setdefault(kk, dict(t='eq', g=d['g'], C=d['C'], v=[0]*(len(d['C'])**2+1)))['v'][d['w']] = q(v)
    T += gr.values()
    for (d, _, _), v in zip(B.nn, D['nn']):
        v = max(0, q(v))
        if v: T.append(dict(d, v=v))
    for (d, k, real, ent), Z in zip(B.psd, D['grams']):
        w = np.linalg.eigvalsh(Z); nrm = max(w[-1], 0)
        if nrm < 1e-9: continue
        eps = max(0.0, -w[0]) + 1e-13*nrm + 4*k*2.0**-SH
        Z = Z+eps*np.eye(k)
        if '_keep' in d:                        # dropped basis elements get exact zero rows
            Y = np.zeros((d['_full'],)*2, Z.dtype); Y[np.ix_(d['_keep'], d['_keep'])] = Z; Z = Y; k = d['_full']
        e = dict({a: b for a, b in d.items() if a[0] != '_'}, k=k, re=[q(Z[a, b].real) for a in range(k) for b in range(a+1)])
        if not real: e['im'] = [q(Z[a, b].imag) for a in range(k) for b in range(a)]
        T.append(e)
    return cert


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('case'); ap.add_argument('--level', type=int, default=2); ap.add_argument('--grow', type=int, default=0)
    ap.add_argument('--extra', default=''); ap.add_argument('--nb', default=''); ap.add_argument('--reg', type=float, default=1e-8); ap.add_argument('--lin', default='auto'); ap.add_argument('--scale', type=float); ap.add_argument('--msf', type=float, default=0.99); ap.add_argument('--tol', type=float, default=1e-8)
    ap.add_argument('--opt', default=''); ap.add_argument('--out'); ap.add_argument('--raw'); ap.add_argument('--threads', type=int, default=2); ap.add_argument('-v', action='store_true')
    a = ap.parse_args()
    path = K.UP+a.case; sha = hashlib.sha256(open(path, 'rb').read()).hexdigest()
    net = K.Net(K.parse(path))
    extra = [tuple(map(int, e.split('-'))) for e in a.extra.split(',') if e]
    t = time.time(); B, cl = build(net, a.level, a.grow, extra, a.opt.split(','), [int(v) for v in a.nb.split(',') if v]); tb = time.time()-t
    from collections import Counter
    print(a.case, 'level', a.level, 'grow', a.grow, 'cliques', sorted(Counter(map(len, cl)).items()), 'build %.1fs' % tb, flush=True)
    info, D, x = solve(net, B, a.tol, a.v, threads=a.threads, reg=a.reg, lin=a.lin, scale=a.scale, msf=a.msf)
    print({k: (round(v, 4) if isinstance(v, float) and abs(v) > 1e-3 else v) for k, v in info.items()}, flush=True)
    if a.raw:
        c = certificate(a.case, sha, net, B, D, cl, info); c['level'] = a.level; c['float_info'] = {k: str(v) for k, v in info.items()}
        with gzip.open(a.raw, 'wt') as fh: json.dump(c, fh)
    if a.out:
        c = certificate(a.case, sha, net, B, D, cl, info); c['level'] = a.level
        import verify_opf_sos as VV
        r = VV.derive(open(path, 'rb').read(), c, check_psd=False)
        c['float_info'] = dict(status=info['status'], primal_obj='%.6f' % info['obj'], dual_obj='%.6f' % info['dobj'], solve_seconds='%.2f' % info['time'], argv=' '.join(sys.argv[1:]))
        g = r['gamma']; c['gamma'] = [str(g.numerator), str(g.denominator)]
        with open(a.out, 'wb') as fh:
            with gzip.GzipFile(filename='', mode='wb', fileobj=fh, mtime=0) as gz: gz.write(json.dumps(c, separators=(',', ':')).encode())
        print('gamma_exact %.6f' % float(g), 'loss vs dual obj %.3e' % (info['dobj']-float(g)), 'size', os.path.getsize(a.out))
    rk = []                                  # tightness diagnostic: lam2/lam1 of the first-order block of each clique
    for C in cl:
        H = np.zeros((len(C), len(C)), complex)
        for p, i in enumerate(C):
            for r, j in enumerate(C):
                u, v, sg = B.mom(W(i, j)); H[p, r] = x[u]+(1j*sg*x[v] if v is not None else 0)
        e = np.linalg.eigvalsh(H); rk.append((e[-2]/e[-1], C))
    rk.sort(reverse=True); print('RANK', [('%.1e' % r, C) for r, C in rk[:14]])
