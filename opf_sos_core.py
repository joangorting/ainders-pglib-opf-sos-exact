"""Solver-side PGLib-OPF model (NOT trusted; the trusted verifier is verify_opf_sos.py).

Exact-Q parser for the PGLib-OPF .m subset, network graph, chordal cliques, and
the float moment-SOS builder.  Polynomials live in the U(1)-invariant ring of
V_k = e_k + i f_k and its conjugate:  key (I, J) <-> prod_{i in I} V_i prod_{j in J} conj(V_j).
"""
import math, re
from fractions import Fraction as F
import networkx as nx

ROOT = __file__.rsplit('/', 1)[0]
UP = ROOT + '/_upstream_pglib_opf/'


def parse(path):
    txt = open(path, encoding='utf-8').read()
    txt = '\n'.join(l.split('%')[0] for l in txt.splitlines())
    def mat(name):
        m = re.search(r'mpc\.' + name + r'\s*=\s*\[(.*?)\]', txt, re.S)
        return [[F(t) for t in r.split()] for r in re.split(r'[;\n]', m.group(1)) if r.split()]
    base = F(re.search(r'mpc\.baseMVA\s*=\s*([0-9.eE+-]+)', txt).group(1))
    M = dict(base=base, buses=[], bus={}, gens=[], branches=[])
    for r in mat('bus'):
        k = int(r[0])
        assert int(r[1]) in (1, 2, 3)
        M['buses'].append(k)
        M['bus'][k] = dict(pd=r[2]/base, qd=r[3]/base, gs=r[4]/base, bs=r[5]/base, vu=r[11], vl=r[12])
    for r, c in zip(mat('gen'), mat('gencost')):
        if int(r[7]) != 1:
            continue
        assert int(c[0]) == 2 and int(c[3]) == 3 and c[4] >= 0
        M['gens'].append(dict(bus=int(r[0]), qu=r[3]/base, ql=r[4]/base, pu=r[8]/base, pl=r[9]/base,
                              c2=c[4]*base*base, c1=c[5]*base, c0=c[6]))
    for r in mat('branch'):
        if int(r[10]) != 1:
            continue
        assert r[9] == 0
        d = r[2]**2 + r[3]**2
        tap = r[8] if r[8] != 0 else F(1)
        g, b = r[2]/d, -r[3]/d
        M['branches'].append(dict(f=int(r[0]), t=int(r[1]), g=g, b=b, bc=r[4], tap=tap, s=r[5]/base,
                                  amin=r[11], amax=r[12]))
    return M

# ---------- float polynomials ----------
def padd(p, q, c=1.0):
    for k, v in q.items():
        p[k] = p.get(k, 0) + c*v
    return p

def pmul(p, q):
    r = {}
    for (a, b), u in p.items():
        for (c, d), v in q.items():
            k = (tuple(sorted(a+c)), tuple(sorted(b+d)))
            r[k] = r.get(k, 0) + u*v
    return r

def conj(p):
    return {(b, a): v.conjugate() for (a, b), v in p.items()}

def W(i, j):
    return ((i,), (j,))

ONE = ((), ())

class Net:
    def __init__(self, M):
        self.M = M
        self.flow = []      # (S_from, S_to) complex polys, S = P + iQ
        self.inj = {k: {W(k, k): complex(float(M['bus'][k]['gs']), -float(M['bus'][k]['bs']))} for k in M['buses']}
        for br in M['branches']:
            i, j = br['f'], br['t']
            yc = complex(float(br['g']), -float(br['b']))
            t = float(br['tap']); y2 = yc - 0.5j*float(br['bc'])
            sf = {W(i, i): y2/t**2, W(i, j): -yc/t}
            st = {W(j, j): y2, W(j, i): -yc/t}
            self.flow.append((sf, st))
            padd(self.inj[i], sf); padd(self.inj[j], st)
        self.gen_at = {k: [g for g in M['gens'] if g['bus'] == k] for k in M['buses']}
        self.G = nx.Graph(); self.G.add_nodes_from(M['buses'])
        self.G.add_edges_from((b['f'], b['t']) for b in M['branches'])

    def con(self, name):
        """float polynomial g >= 0 (or == 0 for bal*) for a named constraint"""
        t, a = name[0], name[1]
        M = self.M
        if t == 'vmax': return {ONE: float(M['bus'][a]['vu']**2)+0j, W(a, a): -1+0j}
        if t == 'vmin': return {ONE: -float(M['bus'][a]['vl']**2)+0j, W(a, a): 1+0j}
        if t in ('angu', 'angl', 'cosl'):
            br = M['branches'][a]; i, j = br['f'], br['t']
            if t == 'angu':   # tan(amax) Re W - Im W >= 0
                T = math.tan(math.radians(float(br['amax']))); c = complex(T/2, 0.5)
            elif t == 'angl':
                T = -math.tan(math.radians(float(br['amin']))); c = complex(T/2, -0.5)
            else:
                c = 0.5+0j
            p = {W(i, j): c, W(j, i): c.conjugate()}
            if t == 'cosl':
                cc = min(math.cos(math.radians(float(br['amax']))), math.cos(math.radians(float(br['amin']))))
                p[ONE] = -cc*float(M['bus'][i]['vl']*M['bus'][j]['vl'])+0j
            return p
        if t in ('thf', 'tht'):
            S = self.flow[a][t == 'tht']
            p = pmul(S, conj(S)); p = {k: -v for k, v in p.items()}
            p[ONE] = float(M['branches'][a]['s']**2)+0j
            return p
        S = self.inj[a]; P = {}
        if t[-1] == 'P': padd(P, S, 0.5); padd(P, conj(S), 0.5); dem = M['bus'][a]['pd']; lo, hi = 'pl', 'pu'
        else: padd(P, S, -0.5j); padd(P, conj(S), 0.5j); dem = M['bus'][a]['qd']; lo, hi = 'ql', 'qu'
        gl = sum((g[lo] for g in self.gen_at[a]), F(0)); gu = sum((g[hi] for g in self.gen_at[a]), F(0))
        if t[:3] == 'bal':
            assert gl == gu
            padd(P, {ONE: float(dem-gl)+0j}); return P
        if t[:3] == 'max':
            P = {k: -v for k, v in P.items()}; padd(P, {ONE: float(gu-dem)+0j}); return P
        padd(P, {ONE: float(dem-gl)+0j}); return P

    def fixed(self, k, x):
        lo, hi = ('pl', 'pu') if x == 'P' else ('ql', 'qu')
        return all(g[lo] == g[hi] for g in self.gen_at[k])

    def zeroinj(self, k):
        d = self.M['bus'][k]
        return d['vl'] > 0 and all(self.fixed(k, x) for x in 'PQ') and \
            sum((g['pl'] for g in self.gen_at[k]), F(0)) == d['pd'] and sum((g['ql'] for g in self.gen_at[k]), F(0)) == d['qd']

    def curr(self, k):
        """conj(I_k) with S_k(V) = V_k conj(I_k)"""
        return {((), J): v for (I, J), v in self.inj[k].items()}

    def cliques(self, grow=0, extra=(), nb=()):
        G = self.G.copy()
        full = []
        for k in self.G:
            N = [k] + list(self.G[k])
            if len(N) <= grow or k in nb:
                full.append(N)
        for N in list(full) + [list(e) for e in extra]:
            for a in N:
                for b in N:
                    if a != b: G.add_edge(a, b)
        # min-fill elimination
        H = G.copy(); cl = []
        while H:
            best = None
            for v in H:
                nb = list(H[v]); fill = sum(1 for x in range(len(nb)) for y in range(x) if not H.has_edge(nb[x], nb[y]))
                key = (fill, len(nb), v)
                if best is None or key < best[0]: best = (key, v, nb)
            _, v, nb = best
            c = frozenset(nb+[v])
            if not any(c <= d for d in cl): cl.append(c)
            for x in nb:
                for y in nb:
                    if x != y: H.add_edge(x, y)
            H.remove_node(v)
        return [sorted(c) for c in cl]


def basis0(C):
    """real U(1)-invariant basis: 1, |V_i|^2, 2Re V_i conj V_j, 2Im V_i conj V_j (i<j)"""
    B = [{ONE: 1+0j}] + [{W(i, i): 1+0j} for i in C]
    for x, i in enumerate(C):
        for j in C[x+1:]:
            B.append({W(i, j): 1+0j, W(j, i): 1+0j})
            B.append({W(i, j): -1j, W(j, i): 1j})
    return B

def basis2(C):
    return [{((i, j), ()): 1+0j} for x, i in enumerate(C) for j in C[x:]]

def basis1(C):
    return [{((i,), ()): 1+0j} for i in C]

def basis3(C):
    """monomials of charge +1 and degree <= 3: V_j, V_j V_l conj(V_m)"""
    return [{((j,), ()): 1+0j} for j in C] + [{((j, l), (m,)): 1+0j} for x, j in enumerate(C) for l in C[x:] for m in C]
