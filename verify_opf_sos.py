#!/usr/bin/env python3
"""Independent exact-Q verifier for PGLib-OPF v23.07 Moment-SOS certificates (Python stdlib only, integer/Fraction arithmetic only).

Claim checked for a certificate file:  every AC-OPF feasible point of the pinned
PGLib-OPF v23.07 case has generation cost >= gamma, with gamma an exact rational.

Notation.  V_k = e_k + i f_k.  A polynomial in (e, f) is stored through the algebraically
independent symbols V_k, conj(V_k):  {(I, J): (re, im)} means sum (re + i im) prod V_I prod conj(V_J).
Real polynomials are exactly the Hermitian-symmetric ones.

Identity checked, coefficient by coefficient, over Q(i)[V, conj V][p, q]:

  sum_g c_g(p_g) - gamma =
        sum_k lam_k hP_k + mu_k hQ_k                        (power balance, = 0 when feasible)
      + sum_g c2_g (p_g - p*_g)^2 + a_g (p_g - p*_g)
             + b_g (q_g - q*_g)                             (>= 0 on the generator box)
      + sum_t <S_t, M_t(V)>                                 (S_t PSD, M_t PSD when feasible)
      + sum_t v_t prod g(V)       (v_t >= 0)  +  sum_t v_t m(V) h(V)   (h = 0 when feasible)
      + sum_t Re( c_t m(V) conj(I_k(V)) )     (I_k = 0 when feasible: at a bus with zero net injection the
             balance equations say V_k conj(I_k) = 0, and |V_k| >= Vmin_k > 0)
      + sum_a [ |re_a| B_a + re_a Re m_a ] + [ |im_a| B_a - im_a Im m_a ]   (box absorption, >= 0)

with B_a = prod Vmax over the monomial m_a.  The last line is DEFINED as the exact remainder of
all the others, so after it the residual is identically zero; its cost is charged to gamma.

Rigorous relaxations used (both only enlarge the feasible set or are implied by it):
  R1  the reference-angle constraint is dropped (the model is invariant under V -> e^{it} V);
  R2  tan(angmax), tan(angmin), cos(.) are replaced by outward rational enclosures.
"""
import gzip, hashlib, json, re, sys, zlib
from fractions import Fraction as F

PINNED = {
 'pglib_opf_case3_lmbd.m': '168f73f389aa8abd7707fae04d26ee2046ef3622e8ea2f6661a89d815e9c637d',
 'api/pglib_opf_case3_lmbd__api.m': '09d6e1894731c8a34cfd429286752c0dd06eadf9111a6d40be11e243c8e7006b',
 'api/pglib_opf_case5_pjm__api.m': 'f672aa36ff5645bb569fb0866967c66690ce0dd37c830ee55a3fe5b2dd0cb7d6',
 'api/pglib_opf_case14_ieee__api.m': '6e007be95df3f7171d0c9494c8cc3db1aca1a3a0f2073c3ffbfa43e7b0cd49a2',
 'sad/pglib_opf_case24_ieee_rts__sad.m': '5a216730e3eabac2aa2721cacd8c5e0f4a62c64b8ebd66bab2e4f6f66b026e42',
 'api/pglib_opf_case30_as__api.m': 'feda7cca508bd20e7fd6d9769674e5dbabd019a544a604c008d120188d27d4cf',
 'sad/pglib_opf_case30_ieee__sad.m': '221a62959b918b0e51b94f6cd40f23f8eeb80cdff94d810cbb4643448c4fbf99',
 'api/pglib_opf_case57_ieee__api.m': 'cebfab0abc5daff48b1d58cb9026d11d018e389941c9853c1398d464990e0b76',
 'sad/pglib_opf_case118_ieee__sad.m': '7692f3ad0bdc716e206f616d57135e72983bb81e7032270016a34ef3d3092aa2',
 'api/pglib_opf_case118_ieee__api.m': '8a2c3bc2f086181a67d786b93397477189563d3c5615fc47c7df063f5a64a7ef',
}
Z0 = (F(0), F(0))
ONE = ((), ())


class Reject(Exception):
    pass

def need(c, msg):
    if not c:
        raise Reject(msg)

# ------------------------------------------------------------------ case file
NUM = re.compile(r'[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?\Z')

def dec(tok):
    need(NUM.match(tok) is not None, 'bad numeric token %r' % tok)
    return F(tok)

def table(lines, name):
    rows, on = [], False
    for ln in lines:
        if not on:
            if re.match(r'\s*mpc\.%s\s*=\s*\[\s*\Z' % name, ln):
                need(not rows, 'duplicate table ' + name); on = True
            continue
        if ln.strip().startswith(']'):
            on = False; continue
        for part in ln.split(';'):
            if part.split():
                rows.append([dec(t) for t in part.split()])
    need(rows and not on, 'missing or unterminated table ' + name)
    return rows

def integer(x):
    need(x.denominator == 1, 'expected integer'); return x.numerator

def read_case(raw):
    lines = [ln.split('%', 1)[0].rstrip() for ln in raw.decode('utf-8').splitlines()]
    for ln in lines:
        m = re.match(r'\s*mpc\.(\w+)', ln)
        need(m is None or m.group(1) in ('version', 'baseMVA', 'areas', 'bus', 'gen', 'gencost', 'branch'),
             'unsupported mpc field')
    bm = [re.match(r'\s*mpc\.baseMVA\s*=\s*(\S+?)\s*;', ln) for ln in lines]
    bm = [m for m in bm if m]
    need(len(bm) == 1, 'baseMVA'); base = dec(bm[0].group(1)); need(base > 0, 'baseMVA')
    bus, order = {}, []
    for r in table(lines, 'bus'):
        need(len(r) >= 13, 'bus row'); k = integer(r[0])
        need(k not in bus, 'duplicate bus'); need(r[1] in (1, 2, 3), 'bus type')
        need(0 < r[12] <= r[11], 'voltage bounds')
        bus[k] = {'P': r[2]/base, 'Q': r[3]/base, 'gs': r[4]/base, 'bs': r[5]/base, 'hi': r[11], 'lo': r[12]}
        order.append(k)
    gr, cr = table(lines, 'gen'), table(lines, 'gencost')
    need(len(gr) == len(cr), 'gencost rows'); gens = []
    for r, c in zip(gr, cr):
        need(len(r) >= 10 and len(c) == 7, 'gen row'); need(r[7] in (0, 1), 'gen status')
        if r[7] == 0:
            continue
        need(c[0] == 2 and c[3] == 3, 'only quadratic polynomial costs are supported'); need(c[4] >= 0, 'nonconvex cost')
        k = integer(r[0]); need(k in bus, 'gen bus'); need(r[9] <= r[8] and r[4] <= r[3], 'gen box')
        # cost is c2 (base p)^2 + c1 (base p) + c0 with p in per unit
        gens.append({'k': k, 'P': (r[9]/base, r[8]/base), 'Q': (r[4]/base, r[3]/base),
                     'c': (c[4]*base*base, c[5]*base, c[6])})
    brs = []
    for r in table(lines, 'branch'):
        need(len(r) >= 13, 'branch row'); need(r[10] in (0, 1), 'branch status')
        if r[10] == 0:
            continue
        need(r[9] == 0, 'phase shifters are not supported (none in the certified cases)')
        i, j = integer(r[0]), integer(r[1]); need(i in bus and j in bus and i != j, 'branch bus')
        need(r[2]**2 + r[3]**2 > 0, 'zero impedance'); need(r[8] >= 0 and r[5] >= 0, 'tap/rate')
        need(-90 < r[11] <= 0 <= r[12] < 90, 'angle limits')
        brs.append({'i': i, 'j': j, 'r': r[2], 'x': r[3], 'bc': r[4], 'tap': r[8] or F(1), 's': r[5]/base,
                    'amin': r[11], 'amax': r[12]})
    return {'bus': bus, 'order': order, 'gens': gens, 'br': brs}

# ------------------------------------------------------------------ rational trig enclosures
def _atan_inv(n, terms):
    """[lo, hi] for arctan(1/n), alternating series"""
    s = F(0)
    for t in range(terms):
        s += F((-1)**t, (2*t+1)*n**(2*t+1))
    e = F(1, (2*terms+1)*n**(2*terms+1))
    return s-e, s+e

def pi_enclosure():
    a, b = _atan_inv(5, 40), _atan_inv(239, 12)      # Machin: pi = 16 atan(1/5) - 4 atan(1/239)
    return 16*a[0]-4*b[1], 16*a[1]-4*b[0]

def _down(x, bits=80):
    return F((x.numerator << bits)//x.denominator, 1 << bits)

def _up(x, bits=80):
    return -_down(-x, bits)

def trig(deg):
    """deg >= 0: outward enclosures (tan_lo, tan_hi, cos_lo, cos_hi) of tan/cos(deg degrees), 0 <= deg < 90"""
    need(0 <= deg < 90, 'angle range'); lo, hi = pi_enclosure()
    lo, hi = _down(deg*lo/180), _up(deg*hi/180)
    need(0 <= lo <= hi < 2, 'angle enclosure')
    def ser(x, k0):             # truncated alternating series, |error| <= next term (terms decrease for x < 2, k >= 2)
        s, term, k = F(0), (x if k0 else F(1)), k0
        for _ in range(24):
            s += term; term = -term*x*x/((k+1)*(k+2)); k += 2
        return s-abs(term), s+abs(term)
    s_lo, s_hi = ser(lo, 1)[0], ser(hi, 1)[1]        # sin increasing on [0, pi/2)
    c_lo, c_hi = ser(hi, 0)[0], ser(lo, 0)[1]        # cos decreasing
    s_lo = max(s_lo, F(0)); need(c_lo > 0, 'cos enclosure')
    return _down(s_lo/c_hi), _up(s_hi/c_lo), _down(c_lo), _up(c_hi)

# ------------------------------------------------------------------ polynomials over Q(i) in V, conj V
def acc(p, key, re_, im_):
    a, b = p.get(key, Z0); p[key] = (a+re_, b+im_)

def mul(p, q):
    r = {}
    for (a, b), (x, y) in p.items():
        for (c, d), (u, v) in q.items():
            acc(r, (tuple(sorted(a+c)), tuple(sorted(b+d))), x*u-y*v, x*v+y*u)
    return r

def star(p):
    return {(b, a): (x, -y) for (a, b), (x, y) in p.items()}

def lin(*ts):
    """sum of c * poly for (c, poly), c rational"""
    r = {}
    for c, p in ts:
        for k, (x, y) in p.items():
            acc(r, k, c*x, c*y)
    return r

def cst(c):
    return {ONE: (F(c), F(0))}

def w(i, j):
    return ((i,), (j,))


class Model:
    def __init__(self, raw):
        c = read_case(raw); self.c = c; self.cache = {}
        self.S = []; self.inj = {k: {w(k, k): (b['gs'], -b['bs'])} for k, b in c['bus'].items()}
        self.adj = {k: {k} for k in c['bus']}
        for b in c['br']:
            i, j = b['i'], b['j']; d = b['r']**2+b['x']**2; yr, yi = b['r']/d, b['x']/d     # conj(Y) = (r + i x)/|z|^2
            y2 = yi - b['bc']/2; t = b['tap']
            sf = {w(i, i): (yr/t**2, y2/t**2), w(i, j): (-yr/t, -yi/t)}
            st = {w(j, j): (yr, y2), w(j, i): (-yr/t, -yi/t)}
            self.S.append({'f': sf, 't': st})
            self.inj[i] = lin((1, self.inj[i]), (1, sf)); self.inj[j] = lin((1, self.inj[j]), (1, st))
            self.adj[i].add(j); self.adj[j].add(i)

    def part(self, k, x):
        """real polynomial P_k(V) or Q_k(V): network + shunt withdrawal at bus k"""
        S = self.inj[k]
        if x == 'P':
            return lin((F(1, 2), S), (F(1, 2), star(S)))
        T = lin((F(1, 2), S), (F(-1, 2), star(S)))
        return {a: (v, -u) for a, (u, v) in T.items()}    # multiply by -i

    def box(self, k, x):
        g = [h[x] for h in self.c['gens'] if h['k'] == k]
        return sum((a for a, _ in g), F(0)), sum((b for _, b in g), F(0))

    def con(self, name):
        """(polynomial, kind); kind 'ge' means >= 0, 'eq' means == 0 at every feasible point"""
        need(isinstance(name, list) and len(name) == 2 and type(name[0]) is str and type(name[1]) is int, 'constraint name')
        key = (name[0], name[1])
        if key not in self.cache:
            self.cache[key] = self._con(*key)
        return self.cache[key]

    def _con(self, t, a):
        bus, br = self.c['bus'], self.c['br']
        if t in ('vmax', 'vmin'):
            need(a in bus, 'bus id'); W = {w(a, a): (F(1), F(0))}
            return (lin((1, cst(bus[a]['hi']**2)), (-1, W)) if t == 'vmax' else lin((1, W), (-1, cst(bus[a]['lo']**2)))), 'ge'
        if t in ('angu', 'angl', 'cosl', 'thf', 'tht'):
            need(0 <= a < len(br), 'branch id'); b = br[a]; i, j = b['i'], b['j']
            if t in ('thf', 'tht'):                       # |S|^2 <= rate^2
                need(b['s'] > 0, 'unlimited branch'); S = self.S[a][t[2]]
                return lin((1, cst(b['s']**2)), (-1, mul(S, star(S)))), 'ge'
            hf = F(1, 2)
            if t == 'angu':                               # tan(amax) Re W - Im W >= 0
                T = trig(b['amax'])[1]; return {w(i, j): (T/2, hf), w(j, i): (T/2, -hf)}, 'ge'
            if t == 'angl':                               # Im W - tan(amin) Re W >= 0
                T = trig(-b['amin'])[1]; return {w(i, j): (T/2, -hf), w(j, i): (T/2, hf)}, 'ge'
            cl = min(trig(b['amax'])[2], trig(-b['amin'])[2])     # Re W = |Vi||Vj| cos >= cos_lo lo_i lo_j
            return {w(i, j): (hf, F(0)), w(j, i): (hf, F(0)), ONE: (-cl*bus[i]['lo']*bus[j]['lo'], F(0))}, 'ge'
        need(t in ('balP', 'balQ', 'minP', 'minQ', 'maxP', 'maxQ') and a in bus, 'unknown constraint')
        x = t[3]; lo, hi = self.box(a, x); P = lin((1, self.part(a, x)), (1, cst(bus[a][x])))   # = sum of generation
        if t[:3] == 'bal':
            need(lo == hi, 'balance multiplier needs fixed generation'); return lin((1, P), (-1, cst(lo))), 'eq'
        if t[:3] == 'min':
            return lin((1, P), (-1, cst(lo))), 'ge'
        return lin((1, cst(hi)), (-1, P)), 'ge'


def basis(kind, C):
    if kind == 'mom1':
        return [{((i,), ()): (F(1), F(0))} for i in C]
    if kind == 'mom2':
        return [{((i, j), ()): (F(1), F(0))} for x, i in enumerate(C) for j in C[x:]]
    B = [cst(1)] + [{w(i, i): (F(1), F(0))} for i in C]
    for x, i in enumerate(C):
        for j in C[x+1:]:
            B.append({w(i, j): (F(1), F(0)), w(j, i): (F(1), F(0))})       # 2 Re
            B.append({w(i, j): (F(0), F(-1)), w(j, i): (F(0), F(1))})      # 2 Im
    return B

# ------------------------------------------------------------------ exact PSD test
def is_psd(A):
    """Symmetric integer matrix.  Fraction-free LDL^T (Bareiss): the k-th pivot is the exact integer
    prod_{i<=k} D_ii of the rational LDL^T, so D_ii >= 0 for all i is read off pivot signs.
    A zero pivot is accepted only if its whole remaining row vanishes."""
    A = [r[:] for r in A]; n = len(A); prev = 1
    for k in range(n):
        p = A[k][k]
        if p < 0:
            return False
        if p == 0:
            if any(A[i][k] for i in range(k+1, n)):
                return False
            continue
        rk = [A[i][k] for i in range(n)]
        for i in range(k+1, n):
            a, Ri = rk[i], A[i]
            for j in range(k+1, i+1):
                Ri[j] = (p*Ri[j]-a*rk[j])//prev
        prev = p
    return True

def ints(v, n, what):
    need(type(v) is list and len(v) == n and all(type(x) is int for x in v), 'bad integer array: ' + what)
    return v

def gram(t, k, real):
    need(type(t.get('k')) is int and t['k'] == k, 'gram size')
    re_ = ints(t.get('re'), k*(k+1)//2, 're'); need(('im' in t) != real, 'im part')
    G = [[(0, 0)]*k for _ in range(k)]; it = iter(re_); im = iter(ints(t['im'], k*(k-1)//2, 'im')) if not real else None
    for a in range(k):
        for b in range(a+1):
            x = next(it); y = next(im) if (im is not None and b < a) else 0
            G[a][b] = (x, y); G[b][a] = (x, -y)
    return G

def gram_psd(G, real):
    k = len(G)
    if real:
        return is_psd([[G[a][b][0] for b in range(k)] for a in range(k)])
    M = [[G[a][b][0] for b in range(k)]+[-G[a][b][1] for b in range(k)] for a in range(k)]
    M += [[G[a][b][1] for b in range(k)]+[G[a][b][0] for b in range(k)] for a in range(k)]
    return is_psd(M)

def quad(G, m):
    """sum_ab G_ab conj(m_a) m_b  ( = m^* G m, >= 0 pointwise when G is PSD ), integer-valued"""
    r = {}; ms = [star(p) for p in m]
    fl = [[(k, int(x), int(y)) for k, (x, y) in p.items()] for p in m]
    fs = [[(k, int(x), int(y)) for k, (x, y) in p.items()] for p in ms]
    for a in range(len(m)):
        for b in range(len(m)):
            # <S, m m^*> = sum_ab conj(S_ab) m_a conj(m_b), with S = G as written by the certificate
            u, v = G[a][b]; v = -v
            if not (u or v):
                continue
            for (a1, a2), x, y in fl[a]:
                for (b1, b2), p, q in fs[b]:
                    key = (tuple(sorted(a1+b1)), tuple(sorted(a2+b2)))
                    c, d = x*p-y*q, x*q+y*p
                    s = r.get(key, (0, 0)); r[key] = (s[0]+c*u-d*v, s[1]+c*v+d*u)
    return r


def poly_deg(p):
    return max((len(I)+len(J) for (I, J), (x, y) in p.items() if x != 0 or y != 0), default=0)


def no_dup_pairs(pairs):
    d = {}
    for k, v in pairs:
        need(k not in d, 'duplicate JSON key: %s' % json.dumps(k, ensure_ascii=True)[1:-1])
        d[k] = v
    return d


def load_cert_json(raw_bytes):
    return json.loads(raw_bytes, parse_float=lambda s: need(False, 'float in certificate'),
                      parse_constant=lambda s: need(False, 'float in certificate'),
                      object_pairs_hook=no_dup_pairs)


def derive(raw, cert, check_psd=True):
    """returns the largest gamma proved by the multipliers in cert (exact Fraction) plus statistics"""
    mod = Model(raw); c = mod.c; bus = c['bus']; n = len(c['order'])
    level = cert.get('level')
    need(type(level) is int and level in (1, 2), 'level'); max_deg = 2*level
    need(type(cert.get('shift')) is int and 0 <= cert['shift'] <= 512, 'shift'); den = 1 << cert['shift']
    lam = dict(zip(c['order'], ints(cert.get('lam'), n, 'lam'))); mu = dict(zip(c['order'], ints(cert.get('mu'), n, 'mu')))
    # ---- generator part: min over the box of c(p) - lam p - mu q, as an explicit identity
    phi = F(0); ident = []
    for g in c['gens']:
        l, m = F(lam[g['k']], den), F(mu[g['k']], den); c2, c1, c0 = g['c']; (pl, pu), (ql, qu) = g['P'], g['Q']
        if c2 > 0:
            ps = min(max((l-c1)/(2*c2), pl), pu)
        else:
            ps = pl if c1-l >= 0 else pu
        a = 2*c2*ps+c1-l; qs = ql if -m >= 0 else qu
        need(pl <= ps <= pu and (a == 0 or (a > 0 and ps == pl) or (a < 0 and ps == pu)), 'generator KKT')
        val = c2*ps*ps+(c1-l)*ps+c0-m*qs
        # c2 p^2 + (c1-l) p + c0 - m q  ==  val + c2 (p-ps)^2 + a (p-ps) - m (q-qs)
        need(-2*c2*ps+a == c1-l and val+c2*ps*ps-a*ps+m*qs == c0, 'generator identity'); phi += val
    for k in c['order']:
        phi += (lam[k]*bus[k]['P']+mu[k]*bus[k]['Q'])/den
    # ---- voltage part (all in units of 1/den):  R = sum lam P_k + mu Q_k - sum_t (nonnegative term t)
    R = lin(*([(lam[k], mod.part(k, 'P')) for k in c['order']]+[(mu[k], mod.part(k, 'Q')) for k in c['order']]))
    st = {'psd': 0, 'maxpsd': 0, 'scalar': 0, 'eq': 0, 'deg4': 0}
    def sub(p, count_deg=True):
        d = poly_deg(p)
        need(d <= max_deg, 'term voltage degree %d exceeds level-%d limit %d' % (d, level, max_deg))
        for k, (x, y) in p.items():
            acc(R, k, -x, -y)
        if count_deg and d > 2:
            st['deg4'] += 1
    need(type(cert.get('terms')) is list, 'terms')
    for t in cert['terms']:
        need(type(t) is dict, 'term'); ty = t.get('t'); C = None
        if ty in ('mom0', 'mom1', 'mom2', 'loc', 'eq', 'cur'):
            C = t.get('C'); need(type(C) is list and C and all(type(i) is int and i in bus for i in C) and C == sorted(set(C)), 'clique')
        if ty in ('mom0', 'mom1', 'mom2', 'loc'):
            real = ty == 'mom0'; m = basis('mom1' if ty == 'loc' else ty, C); G = gram(t, len(m), real)
            need(not check_psd or gram_psd(G, real), 'Gram matrix is not PSD: %s %s' % (ty, C))
            p = quad(G, m)
            if ty == 'loc':
                need(type(t.get('g')) is list and len(t['g']) == 1, 'loc')
                need(type(t['g'][0]) is list and t['g'][0] and t['g'][0][0] not in ('thf', 'tht'), 'quartic thermal slack not allowed in loc')
                g, kind = mod.con(t['g'][0]); need(kind == 'ge', 'loc kind')
                p = mul(p, g)
            sub(p); st['psd'] += 1; st['maxpsd'] = max(st['maxpsd'], len(m)*(1 if real else 2))
        elif ty == 'th2':                                  # <G, [[s, conj S], [S, s]]> with |S| <= s
            need(type(t.get('br')) is int and 0 <= t['br'] < len(c['br']) and t.get('end') in ('f', 't'), 'th2')
            s = c['br'][t['br']]['s']; need(s > 0, 'unlimited branch'); S = mod.S[t['br']][t['end']]
            G = gram(t, 2, False); need(not check_psd or gram_psd(G, False), 'Gram matrix is not PSD: th2')
            x, y = G[1][0]; T = {k: (u*x+v*y, v*x-u*y) for k, (u, v) in S.items()}    # conj(G10) S
            sub(lin((1, cst(s*(G[0][0][0]+G[1][1][0]))), (1, T), (1, star(T)))); st['psd'] += 1; st['maxpsd'] = max(st['maxpsd'], 4)
        elif ty == 'sc':
            need(type(t.get('v')) is int and t['v'] >= 0, 'negative scalar multiplier')
            need(type(t.get('g')) is list and 1 <= len(t['g']) <= 2, 'sc')
            if len(t['g']) == 2:
                need(all(type(nm) is list and nm and nm[0] not in ('thf', 'tht') for nm in t['g']), 'quartic thermal slack not allowed in two-factor sc')
            p = cst(t['v'])
            for nm in t['g']:
                g, kind = mod.con(nm); need(kind == 'ge', 'sc kind'); p = mul(p, g)
            sub(p); st['scalar'] += 1
        elif ty == 'eq':
            h, kind = mod.con(t.get('g')); need(kind == 'eq', 'eq kind'); B = basis('mom0', C); v = ints(t.get('v'), len(B), 'eq')
            sub(mul(h, lin(*zip(v, B)))); st['eq'] += len(B)
        elif ty == 'cur':
            k = t.get('k'); need(type(k) is int and k in bus, 'cur bus'); need(bus[k]['lo'] > 0, 'cur vmin')
            for x in 'PQ':
                need(mod.box(k, x) == (bus[k][x], bus[k][x]), 'current relation needs a zero-injection bus')
            need(all(I == (k,) for I, J in mod.inj[k]), 'injection form'); cI = {((), J): v for (I, J), v in mod.inj[k].items()}
            ms = [((j,), ()) for j in C]+[((j, l), (m,)) for x, j in enumerate(C) for l in C[x:] for m in C]
            re_, im_ = ints(t.get('re'), len(ms), 'cur'), ints(t.get('im'), len(ms), 'cur')
            # u Re(p) + w Im(p) = Re((u - i w) p) = (z p + conj(z p))/2 with z = u - i w
            p = mul(cI, {m: (F(u, 2), F(-v, 2)) for m, u, v in zip(ms, re_, im_)})
            sub(lin((1, p), (1, star(p)))); st['eq'] += 2*len(ms)
        else:
            raise Reject('unknown term type')
    # ---- box absorption of the remainder R (R is Hermitian: checked)
    r0 = R.pop(ONE, Z0); need(r0[1] == 0, 'imaginary constant'); loss = F(0); nz = 0
    for (I, J), (x, y) in R.items():
        o = R.get((J, I), Z0); need(o == (x, -y), 'remainder is not a real polynomial')
        if x == 0 and y == 0:
            continue
        b = F(1)
        for i in I+J:
            b *= bus[i]['hi']
        loss += (abs(x)+abs(y))*b; nz += 1                 # |Re m|, |Im m| <= B; (I,J),(J,I) counted once each
    # exact zero-residual replay: R + absorption multipliers cancel monomial by monomial by construction of `loss`
    st.update(monomials=len(R), absorbed=nz, absorption_loss=loss/den, gens=len(c['gens']), buses=n, branches=len(c['br']))
    return {'gamma': phi+(r0[0]-loss)/den, 'stats': st}


def verify(raw, cert, pins=PINNED):
    need(type(cert) is dict and cert.get('format') == 'opf-sos-cert-1', 'format')
    case = cert.get('case')
    need(type(case) is str, 'case')
    level = cert.get('level')
    need(type(level) is int and level in (1, 2), 'level')
    sha = hashlib.sha256(raw).hexdigest()
    need(case in pins and pins[case] == sha and cert.get('sha256') == sha, 'case file SHA-256 mismatch')
    try:
        r = derive(raw, cert)
    except (KeyError, IndexError, TypeError, ValueError, AttributeError, ZeroDivisionError) as e:
        raise Reject('malformed certificate (%s)' % type(e).__name__)
    inferred_level = 1 if r['stats']['deg4'] == 0 else 2
    need(level == inferred_level, 'level mismatch (declared %d, derived %d)' % (level, inferred_level))
    g = cert.get('gamma')
    need(type(g) is list and len(g) == 2 and all(type(s) is str and re.match(r'-?\d+\Z', s) for s in g), 'gamma')
    need(int(g[1]) > 0, 'gamma denominator'); g = F(int(g[0]), int(g[1]))
    need(g <= r['gamma'], 'claimed gamma exceeds the bound proved by the certificate')
    r['claimed'] = g
    r['level'] = level
    return r

def show(x, d=6):
    """exact floor to d decimals, as text"""
    s = (x.numerator*10**d)//x.denominator; sg = '-' if s < 0 else ''; s = abs(s)
    return '%s%d.%0*d' % (sg, s//10**d, d, s % 10**d)

def main(argv):
    if len(argv) < 3:
        print('usage: verify_opf_sos.py <pglib-opf v23.07 checkout> cert.json.gz ...'); return 2
    sys.set_int_max_str_digits(0); bad = 0
    for path in argv[2:]:
        try:
            with gzip.open(path, 'rb') as fh:
                cert = load_cert_json(fh.read())
            need(type(cert) is dict and type(cert.get('case')) is str and cert['case'] in PINNED, 'unknown case')
            with open(argv[1].rstrip('/')+'/'+cert['case'], 'rb') as fh:
                raw = fh.read()
            r = verify(raw, cert); s = r['stats']
            print('PASS %s level=%d buses=%d gamma>=%s psd_blocks=%d max_psd=%d monomials=%d deg4_terms=%d absorption_loss<=%s' % (
                cert['case'], r['level'], s['buses'], show(r['claimed']), s['psd'], s['maxpsd'], s['monomials'], s['deg4'],
                show(s['absorption_loss']+F(1, 10**9), 9)))
        except (Reject, OSError, EOFError, ValueError, AttributeError, TypeError, RecursionError, zlib.error) as e:
            bad += 1; print('REJECT %s: %s' % (path, e))
    return 1 if bad else 0

if __name__ == '__main__':
    sys.exit(main(sys.argv))
