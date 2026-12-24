#!/usr/bin/env python3
"""Negative tamper suite + positive controls.  Stdlib only; run with python3 -I -O -B.
usage: test_tamper_suite.py <upstream checkout> <certs dir>
A mutant counts only if it raises verify_opf_sos.Reject (any other exception is a suite failure)."""
import copy, gzip, hashlib, importlib.util, json, os, random, shutil, subprocess, sys, tempfile
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('verify_opf_sos', HERE+'/verify_opf_sos.py')
V = importlib.util.module_from_spec(spec); spec.loader.exec_module(V)
sys.set_int_max_str_digits(0)
UP, CD = os.path.abspath(sys.argv[1]).rstrip('/')+'/', os.path.abspath(sys.argv[2]).rstrip('/')+'/'
res = {'pos': 0, 'neg': 0, 'fail': 0}

def load(name):
    c = json.loads(gzip.open(CD+name, 'rb').read()); return open(UP+c['case'], 'rb').read(), c

def say(ok, kind, name, msg):
    res[kind if ok else 'fail'] += 1; print('%s %s %-58s %s' % ('ok  ' if ok else 'FAIL', kind, name, msg))

def pos(name, f):
    try: say(True, 'pos', name, f() or '')
    except Exception as e: say(False, 'pos', name, repr(e))

def neg(name, raw, cert, want='', pins=None):
    try: V.verify(raw, cert, pins or V.PINNED)
    except V.Reject as e: say(want in str(e), 'neg', name, str(e)); return
    except Exception as e: say(False, 'neg', name, 'crash '+repr(e)); return
    say(False, 'neg', name, 'ACCEPTED')

def expect(c, msg):
    if not c: raise RuntimeError(msg)

def mut(c, f):
    d = copy.deepcopy(c); f(d)
    if json.dumps(d) == json.dumps(c): raise RuntimeError('mutant is identical to the original certificate')
    return d

def first(c, t, pred=lambda x: True):
    return next(x for x in c['terms'] if x['t'] == t and pred(x))

def setg(c, g): c['gamma'] = [str(g.numerator), str(g.denominator)]
def getg(c): return F(int(c['gamma'][0]), int(c['gamma'][1]))

raw, C = load('case3_lmbd__api_L2.json.gz'); raw5, C5 = load('case5_pjm__api_L2.json.gz'); raw14, C14 = load('case14_ieee__api_L2.json.gz')
G0 = getg(C)

# ------------------------------------------------------------ positive controls
for nm, r, c in (('case3', raw, C), ('case5', raw5, C5), ('case14', raw14, C14)):
    pos('accept %s level-2 certificate' % nm, lambda: 'gamma=' + V.show(V.verify(r, c)['claimed']))
pos('accept a weaker claim (gamma - 1)', lambda: V.verify(raw, mut(C, lambda d: setg(d, G0-1))) and '')
pos('claimed gamma equals derived gamma exactly', lambda: expect(V.derive(raw, C)['gamma'] == G0, 'neq'))

def ident():
    """evaluate both sides of the certificate identity at random rational (V, p, q); terms are evaluated numerically,
    not through the verifier's polynomial expansion of the products"""
    rng = random.Random(7); mod = V.Model(raw); c = mod.c; den = 1 << C['shift']; d = V.derive(raw, C)
    def ev(p, v):
        s = [F(0), F(0)]
        for (I, J), (x, y) in p.items():
            for i in I: x, y = x*v[i][0]-y*v[i][1], x*v[i][1]+y*v[i][0]
            for i in J: x, y = x*v[i][0]+y*v[i][1], y*v[i][0]-x*v[i][1]
            s[0] += x; s[1] += y
        return s
    for _ in range(3):
        v = {k: (F(rng.randint(-99, 99), 97), F(rng.randint(-99, 99), 89)) for k in c['order']}
        ps = [(F(rng.randint(-50, 300), 61), F(rng.randint(-50, 300), 53)) for _ in c['gens']]
        inj = {k: ev(mod.inj[k], v) for k in c['order']}
        cost = sum(g['c'][0]*p*p+g['c'][1]*p+g['c'][2] for g, (p, q) in zip(c['gens'], ps))
        lagr = cost; phi = F(0)
        for i, k in enumerate(c['order']):
            hp = sum((p for g, (p, q) in zip(c['gens'], ps) if g['k'] == k), F(0))-c['bus'][k]['P']-inj[k][0]
            hq = sum((q for g, (p, q) in zip(c['gens'], ps) if g['k'] == k), F(0))-c['bus'][k]['Q']-inj[k][1]
            lagr -= (C['lam'][i]*hp+C['mu'][i]*hq)/F(den)
        for t in C['terms']:
            if t['t'] == 'sc':
                val = F(t['v'])
                for n in t['g']: val *= ev(mod.con(n)[0], v)[0]
            elif t['t'] == 'eq':
                val = ev(mod.con(t['g'])[0], v)[0]*sum(a*ev(b, v)[0] for a, b in zip(t['v'], V.basis('mom0', t['C'])))
            else:
                if t['t'] == 'th2':
                    S = ev(mod.S[t['br']][t['end']], v); s = c['br'][t['br']]['s']; M = [[(s, 0), (S[0], -S[1])], [(S[0], S[1]), (s, 0)]]
                else:
                    m = [ev(b, v) for b in V.basis('mom1' if t['t'] == 'loc' else t['t'], t['C'])]
                    M = [[(a[0]*b[0]+a[1]*b[1], a[1]*b[0]-a[0]*b[1]) for b in m] for a in m]
                G = V.gram(t, len(M), t['t'] == 'mom0')
                val = sum(G[a][b][0]*M[a][b][0]+G[a][b][1]*M[a][b][1] for a in range(len(M)) for b in range(len(M)))
                if t['t'] == 'loc': val *= ev(mod.con(t['g'][0])[0], v)[0]
            lagr -= F(val)/den
        # lagr must equal generator part + demand part + remainder; |remainder| is what the absorption charges for
        gen = F(0)
        for g, (p, q) in zip(c['gens'], ps):
            gen += g['c'][0]*p*p+(g['c'][1]-F(C['lam'][c['order'].index(g['k'])], den))*p+g['c'][2]-F(C['mu'][c['order'].index(g['k'])], den)*q
        dem = sum(F(C['lam'][i], den)*c['bus'][k]['P']+F(C['mu'][i], den)*c['bus'][k]['Q'] for i, k in enumerate(c['order']))
        gmin = F(0)
        for g in c['gens']:
            l, m = F(C['lam'][c['order'].index(g['k'])], den), F(C['mu'][c['order'].index(g['k'])], den); f = lambda p: g['c'][0]*p*p+(g['c'][1]-l)*p+g['c'][2]
            cand = list(g['P'])+([x] if g['c'][0] > 0 and g['P'][0] < (x := (l-g['c'][1])/(2*g['c'][0])) < g['P'][1] else [])
            gmin += min(map(f, cand))-max(m*g['Q'][0], m*g['Q'][1])
        rem = lagr-gen-dem                       # = R(V), constant included
        const = G0+d['stats']['absorption_loss']-gmin-dem
        big = max(F(1), max(x*x+y*y for x, y in v.values()))**2
        expect(abs(rem-const) <= d['stats']['absorption_loss']*big, 'identity violated by %s' % float(rem-const))
    return 'cost - gamma identity replayed at 3 random rational points'
pos('numeric replay of the identity', ident)

def psd_unit():
    rng = random.Random(3)
    for n in (1, 2, 5, 9):
        L = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(n)]
        A = [[sum(a*b for a, b in zip(r, s)) for s in L] for r in L]; expect(V.is_psd(A), 'gram'); B = [r[:] for r in A]; B[0][0] = -1; expect(not V.is_psd(B), 'neg')
    one = [[1, 1], [1, 1]]; expect(V.is_psd(one) and not V.is_psd([[0, 1], [1, 5]]) and not V.is_psd([[1, 2], [2, 3]]) and V.is_psd([[0, 0], [0, 0]]), 'edge')
pos('exact PSD test unit cases', psd_unit)

def primal(rel, x):
    """the verifier's own model evaluated exactly at the (float, IPOPT) primal point read as exact rationals"""
    mod = V.Model(open(UP+rel, 'rb').read()); c = mod.c; n = len(c['order']); ng = len(c['gens']); tol = F(1, 10**8)
    v = {k: (x[i], x[n+i]) for i, k in enumerate(c['order'])}; p, q = x[2*n:2*n+ng], x[2*n+ng:]
    def ev(poly):
        s = F(0)
        for (I, J), (a, b) in poly.items():
            for i in I: a, b = a*v[i][0]-b*v[i][1], a*v[i][1]+b*v[i][0]
            for i in J: a, b = a*v[i][0]+b*v[i][1], b*v[i][0]-a*v[i][1]
            s += a
        return s
    worst = F(0)
    for i, g in enumerate(c['gens']): worst = max(worst, g['P'][0]-p[i], p[i]-g['P'][1], g['Q'][0]-q[i], q[i]-g['Q'][1])
    for k in c['order']:
        for y, val in (('P', p), ('Q', q)): worst = max(worst, abs(sum((val[i] for i, g in enumerate(c['gens']) if g['k'] == k), F(0))-c['bus'][k][y]-ev(mod.part(k, y))))
        for t in ('vmax', 'vmin', 'minP', 'maxP', 'minQ', 'maxQ'): worst = max(worst, -ev(mod.con([t, k])[0]))
    for l, b in enumerate(c['br']):
        for t in ('angu', 'angl', 'cosl')+(('thf', 'tht') if b['s'] else ()): worst = max(worst, -ev(mod.con([t, l])[0]))
    expect(worst < tol, 'violation %s' % V.show(worst, 12))
    cost = sum(g['c'][0]*p[i]**2+g['c'][1]*p[i]+g['c'][2] for i, g in enumerate(c['gens']))
    for l in (1, 2):
        r, d = load(os.path.basename(rel)[10:-2]+'_L%d.json.gz' % l); expect(getg(d) < cost+F(1, 100), 'gamma above a feasible cost')
    return 'cost=%s max violation<=%s' % (V.show(cost, 3), V.show(worst+F(1, 10**12), 12))
for rel, r in json.loads(open(HERE+'/primal_float.json').read(), parse_float=F).items():
    pos('verifier model at primal point: '+os.path.basename(rel)[10:-2], lambda: primal(rel, [F(t) for t in r['x']]))

def trig():
    for d in (F(0), F(30), F('7.38613520364'), F('10.4187716451'), F('9.20837380834'), F(60)):
        a, b, c, e = V.trig(d); expect(a <= b and c <= e and b-a < F(1, 10**15) and e-c < F(1, 10**15), 'width')
        expect((1+a*a)*c*c <= 1 <= (1+b*b)*e*e, 'tan/cos consistency')
    a, b, c, e = V.trig(F(30)); expect(3*a*a <= 1 <= 3*b*b and 4*c*c <= 3 <= 4*e*e, 'tan 30, cos 30')
pos('rational trig enclosures (tan^2 30 = 1/3, cos^2 30 = 3/4)', trig)

# boundary PSD certificate: replace one localizing Gram by a rank-one matrix on the PSD boundary, at resolution 2^-60 < 1e-15
def boundary(delta):
    d = copy.deepcopy(C); up = 1 << (60-d['shift']); d['shift'] = 60
    d['lam'] = [x*up for x in d['lam']]; d['mu'] = [x*up for x in d['mu']]
    for t in d['terms']:
        for k in ('re', 'im'):
            if k in t: t[k] = [x*up for x in t[k]]
        if t['t'] == 'sc': t['v'] *= up
        if t['t'] == 'eq': t['v'] = [x*up for x in t['v']]
    t = first(d, 'loc'); k = t['k']; t['re'] = [1 << 50]*(k*(k+1)//2); t['im'] = [0]*(k*(k-1)//2); t['re'][-1] -= delta
    setg(d, V.derive(raw, d, check_psd=False)['gamma']); return d
pos('accept rank-one Gram exactly on the PSD boundary', lambda: V.verify(raw, boundary(0)) and '')
neg('boundary Gram diagonal lowered by 2^-60 (< 1e-15)', raw, boundary(1), 'not PSD')
neg('boundary Gram diagonal lowered by 1152 * 2^-60 (~1e-15)', raw, boundary(1152), 'not PSD')

# ------------------------------------------------------------ claim / format
for e in (12, 15, 30):
    neg('gamma inflated by 1e-%d' % e, raw, mut(C, lambda d: setg(d, G0+F(1, 10**e))), 'exceeds')
neg('gamma inflated by 1', raw, mut(C, lambda d: setg(d, G0+1)), 'exceeds')
neg('gamma denominator zero', raw, mut(C, lambda d: d['gamma'].__setitem__(1, '0')))
neg('gamma denominator negative', raw, mut(C, lambda d: d['gamma'].__setitem__(1, '-1')))
neg('gamma as float text', raw, mut(C, lambda d: d.__setitem__('gamma', ['1e4', '1'])))
neg('gamma missing', raw, mut(C, lambda d: d.pop('gamma')))
neg('unknown format tag', raw, mut(C, lambda d: d.__setitem__('format', 'x')))
neg('level relabelled 2->1 on L2 cert', raw, mut(C, lambda d: d.__setitem__('level', 1)), 'exceeds level-1 limit 2')
raw_l1, C_l1 = load('case3_lmbd__api_L1.json.gz')
neg('level relabelled 1->2 on L1 cert', raw_l1, mut(C_l1, lambda d: d.__setitem__('level', 2)), 'level mismatch')
raw30s_l1, C30s_l1 = load('case30_ieee__sad_L1.json.gz')
_, C30s_l2 = load('case30_ieee__sad_L2.json.gz')
def b1_deg8(d):
    d['level'] = 2; d['gamma'] = list(C30s_l2['gamma'])
    d['terms'].append({'t': 'sc', 'g': [['thf', 0], ['tht', 0]], 'v': 1})
neg('B1: degree-8 thermal product sc claimed as level 2', raw30s_l1, mut(C30s_l1, b1_deg8), 'quartic thermal slack')
neg('B1: degree-6 thermal localizer loc claimed as level 2', raw, mut(C, lambda d: first(d, 'loc').__setitem__('g', [['thf', 0]])), 'quartic thermal slack')
def b1_zeropad(d):
    d['level'] = 2; d['terms'].append({'t': 'sc', 'g': [['vmax', 1], ['vmin', 1]], 'v': 0})
neg('B1: zero-weight deg4 padding on L1 claimed as level 2', raw_l1, mut(C_l1, b1_zeropad), 'level mismatch')
def b1_wrapper():
    with tempfile.TemporaryDirectory() as td:
        shutil.copy2(HERE+'/verify_opf_sos.py', td+'/verify_opf_sos.py')
        shutil.copy2(HERE+'/verify_all.sh', td+'/verify_all.sh')
        os.makedirs(td+'/certs')
        for fn in os.listdir(CD):
            if fn.endswith('.json.gz'):
                shutil.copy2(CD+fn, td+'/certs/'+fn)
        bad_c = mut(C30s_l1, b1_deg8)
        with gzip.open(td+'/certs/case30_ieee__sad_L2.json.gz', 'wb') as fh:
            fh.write(json.dumps(bad_c).encode())
        env = dict(os.environ, PYTHON=sys.executable)
        p = subprocess.run(['sh', td+'/verify_all.sh', UP.rstrip('/')], capture_output=True, text=True, env=env)
        lines = [ln for ln in p.stdout.splitlines() if ln.strip()]
        passes = {tuple(ln.split()[1:3]) for ln in lines if ln.startswith('PASS ')}
        rejects = [ln for ln in lines if ln.startswith('REJECT ')]
        if p.returncode != 1 or len(passes) != 19 or len(rejects) != 1 or 'case30_ieee__sad_L2.json.gz' not in rejects[0] or 'quartic thermal slack' not in rejects[0]:
            raise RuntimeError('unexpected wrapper output: rc=%d passes=%d rejects=%r' % (p.returncode, len(passes), rejects))
        raise V.Reject('wrapper rejected B1 degree-8 substitution (19 distinct PASS, 1 target REJECT)')
try:
    b1_wrapper()
except V.Reject as e:
    say(True, 'neg', 'B1: verify_all.sh rejects degree-8 L2 substitution', str(e))
except Exception as e:
    say(False, 'neg', 'B1: verify_all.sh rejects degree-8 L2 substitution', repr(e))
try:
    V.load_cert_json(b'{"gamma":["999999","1"],"gamma":["1","1"]}')
    say(False, 'neg', 'm2: duplicate JSON key rejected', 'ACCEPTED')
except V.Reject as e:
    say('duplicate JSON key' in str(e), 'neg', 'm2: duplicate JSON key rejected', str(e))
except Exception as e:
    say(False, 'neg', 'm2: duplicate JSON key rejected', 'crash '+repr(e))
try:
    V.load_cert_json(rb'{"a\nPASS forged":1,"a\nPASS forged":2}')
    say(False, 'neg', 'duplicate JSON key with newline sanitized', 'ACCEPTED')
except V.Reject as e:
    say('\n' not in str(e) and 'duplicate JSON key' in str(e), 'neg', 'duplicate JSON key with newline sanitized', str(e))
except Exception as e:
    say(False, 'neg', 'duplicate JSON key with newline sanitized', 'crash '+repr(e))
try:
    V.load_cert_json(rb'{"\ud800":1,"\ud800":2}')
    say(False, 'neg', 'duplicate JSON key with lone surrogate sanitized', 'ACCEPTED')
except V.Reject as e:
    say(str(e).isascii() and 'duplicate JSON key' in str(e), 'neg', 'duplicate JSON key with lone surrogate sanitized', str(e))
except Exception as e:
    say(False, 'neg', 'duplicate JSON key with lone surrogate sanitized', 'crash '+repr(e))
neg('level missing', raw, mut(C, lambda d: d.pop('level')), 'level')
neg('level as forged string', raw, mut(C, lambda d: d.__setitem__('level', '1\nPASS forged')), 'level')
neg('level as bool', raw, mut(C, lambda d: d.__setitem__('level', True)), 'level')
neg('case field unhashable list', raw, mut(C, lambda d: d.__setitem__('case', [])), 'case')
neg('shift enlarged by one (all multipliers halved)', raw, mut(C, lambda d: d.__setitem__('shift', d['shift']+1)))
neg('shift reduced by one (all multipliers doubled)', raw, mut(C, lambda d: d.__setitem__('shift', d['shift']-1)))
neg('shift is a bool', raw, mut(C, lambda d: d.__setitem__('shift', True)))
neg('unknown term type', raw, mut(C, lambda d: d['terms'][0].__setitem__('t', 'magic')))
neg('terms emptied', raw, mut(C, lambda d: d.__setitem__('terms', [])))

# ------------------------------------------------------------ case data
neg('.m file: one byte appended', raw+b'\n', C, 'SHA-256')
neg('.m file: demand digit changed', raw.replace(b'110.0', b'111.0', 1) if b'110.0' in raw else raw[:-1], C, 'SHA-256')
neg('certificate sha256 corrupted', raw, mut(C, lambda d: d.__setitem__('sha256', '0'*64)), 'SHA-256')
neg('certificate names another pinned case', raw, mut(C, lambda d: d.__setitem__('case', C5['case'])), 'SHA-256')
neg('certificate names an unpinned case', raw, mut(C, lambda d: d.__setitem__('case', 'x.m')), 'SHA-256')
neg('case5 certificate transplanted onto case3', raw, mut(C5, lambda d: d.update(case=C['case'], sha256=C['sha256'])))

def edit(name, sect, row, col, val, want='', src=raw, cert=C):
    """change model data AND re-pin the hash: only the mathematics can reject now"""
    L = src.decode().splitlines(); i = next(i for i, l in enumerate(L) if l.startswith('mpc.%s = [' % sect))+1+row
    f = L[i].split('%')[0].replace(';', ' ').split(); f[col] = val; L[i] = '\t'+'\t '.join(f)+';'; new = '\n'.join(L).encode()
    h = hashlib.sha256(new).hexdigest(); neg('re-pinned model: '+name, new, mut(cert, lambda d: d.__setitem__('sha256', h)), want, {cert['case']: h})
edit('bus 1 demand lowered', 'bus', 0, 2, '1.0', 'exceeds')
edit('bus 2 Vmax raised', 'bus', 1, 11, '1.2', 'exceeds')
edit('bus 3 Vmin lowered', 'bus', 2, 12, '0.5', 'exceeds')
edit('gen 1 Pmax raised', 'gen', 0, 8, '9000', 'exceeds')
edit('gen 1 linear cost lowered', 'gencost', 0, 5, '0.5', 'exceeds')
edit('nonconvex cost', 'gencost', 0, 4, '-0.1', 'nonconvex')
edit('piecewise-linear cost model', 'gencost', 0, 0, '1', 'only quadratic')
edit('phase shifter inserted', 'branch', 0, 9, '5.0', 'phase shifters')
edit('branch switched off', 'branch', 0, 10, '0')
edit('branch reactance changed', 'branch', 1, 3, '0.8')
edit('transformer tap changed', 'branch', 1, 8, '1.05')
edit('angle limit of 95 degrees', 'branch', 0, 12, '95.0', 'angle limits')
edit('nan token in the data', 'bus', 0, 2, 'nan', 'numeric token')
for l in range(3):
    if any(t['t'] == 'th2' and t['br'] == l and max(t['re']) > 1 << (C['shift']+4) for t in C['terms']):
        edit('thermal limit of branch %d relaxed' % l, 'branch', l, 5, '9999', 'exceeds')

# ------------------------------------------------------------ Gram matrices and multipliers
D = lambda k: k*(k+1)//2-1          # index of last diagonal entry
for ty in ('mom0', 'mom1', 'mom2', 'loc', 'th2'):
    neg('%s: negative diagonal' % ty, raw, mut(C, lambda d: first(d, ty)['re'].__setitem__(0, -1)), 'not PSD')
    neg('%s: last diagonal zeroed' % ty, raw, mut(C, lambda d: first(d, ty)['re'].__setitem__(-1, 0)), 'not PSD')
    neg('%s: truncated Gram array' % ty, raw, mut(C, lambda d: first(d, ty)['re'].pop()), 'bad integer array')
    neg('%s: float Gram entry' % ty, raw, mut(C, lambda d: first(d, ty)['re'].__setitem__(0, 1.5)), 'bad integer array')
off = [a*(a+1)//2+b for a in range(first(C, 'mom0')['k']) for b in range(a)]
OFF = max(off, key=lambda i: abs(first(C, 'mom0')['re'][i]))      # largest off-diagonal entry (facial reduction leaves some rows zero)
neg('mom0: off-diagonal sign flipped', raw, mut(C, lambda d: first(d, 'mom0')['re'].__setitem__(OFF, -first(d, 'mom0')['re'][OFF])))
neg('mom0: off-diagonal residual mismatch', raw, mut(C, lambda d: first(d, 'mom0')['re'].__setitem__(OFF, first(d, 'mom0')['re'][OFF]+(1 << 44))))
neg('mom2: imaginary part negated', raw, mut(C, lambda d: first(d, 'mom2').__setitem__('im', [-x-(1 << 40) for x in first(d, 'mom2')['im']])))
neg('mom0: declared size wrong', raw, mut(C, lambda d: first(d, 'mom0').__setitem__('k', 9)), 'gram size')
neg('mom0: imaginary part smuggled in', raw, mut(C, lambda d: first(d, 'mom0').__setitem__('im', [1])), 'im part')
neg('mom2: imaginary part missing', raw, mut(C, lambda d: first(d, 'mom2').pop('im')), 'im part')
neg('clique with repeated bus', raw, mut(C, lambda d: first(d, 'mom0').__setitem__('C', [1, 1, 2])), 'clique')
neg('clique with unknown bus', raw, mut(C, lambda d: first(d, 'mom0').__setitem__('C', [1, 2, 77])), 'clique')
big = max((t for t in C['terms'] if t['t'] == 'sc'), key=lambda t: t['v'])
neg('scalar multiplier -1 unit', raw, mut(C, lambda d: first(d, 'sc').__setitem__('v', -1)), 'negative scalar')
neg('largest scalar multiplier negated', raw, mut(C, lambda d: next(t for t in d['terms'] if t == big).__setitem__('v', -big['v'])), 'negative scalar')
neg('largest scalar multiplier doubled', raw, mut(C, lambda d: next(t for t in d['terms'] if t == big).__setitem__('v', 2*big['v'])), 'exceeds')
neg('largest scalar multiplier is a bool', raw, mut(C, lambda d: next(t for t in d['terms'] if t == big).__setitem__('v', True)))
neg('three-fold constraint product', raw, mut(C, lambda d: first(d, 'sc').__setitem__('g', [['vmax', 1]]*3)))
neg('unknown constraint name', raw, mut(C, lambda d: first(d, 'sc').__setitem__('g', [['free', 1]])), 'unknown constraint')
neg('branch index out of range', raw, mut(C, lambda d: first(d, 'th2').__setitem__('br', 99)), 'th2')
neg('negative branch index', raw, mut(C, lambda d: first(d, 'th2').__setitem__('br', -1)), 'th2')
flip = {'vmax': 'vmin', 'vmin': 'vmax', 'angu': 'angl', 'angl': 'angu'}
def rename(sel):
    def f(d):
        for t in d['terms']:
            if t['t'] in ('sc', 'loc'):
                for n in t['g']:
                    if n[0] in sel: n[0] = flip[n[0]]
    return f
neg('voltage constraint signs flipped', raw, mut(C, rename(('vmax', 'vmin'))), 'exceeds')
neg('angle constraint signs flipped', raw, mut(C, rename(('angu', 'angl'))), 'exceeds')
def drop(ty=None, pre=None):
    def f(d): d['terms'] = [t for t in d['terms'] if not ((ty and t['t'] == ty) or (pre and t['t'] in ('sc', 'loc') and any(n[0][:len(pre)] == pre for n in t['g'])))]
    return f
neg('thermal-limit terms dropped', raw, mut(C, lambda d: (drop('th2')(d), drop(pre='th')(d))), 'exceeds')
neg('angle-limit terms dropped', raw, mut(C, drop(pre='ang')), 'exceeds')
neg('voltage-limit terms dropped', raw, mut(C, drop(pre='v')), 'exceeds')
neg('level-2 moment block dropped', raw, mut(C, drop('mom0')), 'exceeds')
neg('active balance multiplier + 1/16', raw, mut(C, lambda d: d['lam'].__setitem__(0, d['lam'][0]+(1 << (d['shift']-4)))), 'exceeds')
neg('active balance multipliers negated', raw, mut(C, lambda d: d.__setitem__('lam', [-x for x in d['lam']])), 'exceeds')
neg('reactive balance multiplier + 1', raw, mut(C, lambda d: d['mu'].__setitem__(1, d['mu'][1]+(1 << d['shift']))), 'exceeds')
neg('balance multiplier list too short', raw, mut(C, lambda d: d['lam'].pop()), 'bad integer array')
neg('balance multiplier used as an inequality at a generator bus', raw, mut(C, lambda d: first(d, 'sc').__setitem__('g', [['balP', 1]])), 'fixed generation')
eq = [t for t in C14['terms'] if t['t'] == 'eq']
neg('case14: equality multipliers dropped', raw14, mut(C14, drop('eq')), 'exceeds')
neg('case14: equality multiplier perturbed', raw14, mut(C14, lambda d: first(d, 'eq')['v'].__setitem__(1, first(d, 'eq')['v'][1]+(1 << (d['shift']+4)))), 'exceeds')
neg('case14: equality used as inequality', raw14, mut(C14, lambda d: d['terms'].append(dict(t='sc', v=1, g=[eq[0]['g']]))), 'sc kind')
neg('case14: gamma inflated by 1e-12', raw14, mut(C14, lambda d: setg(d, getg(C14)+F(1, 10**12))), 'exceeds')
neg('case5: gamma inflated by 1e-12', raw5, mut(C5, lambda d: setg(d, getg(C5)+F(1, 10**12))), 'exceeds')

# ------------------------------------------------------------ Tier-1 certificates
for nm in ('case24_ieee_rts__sad', 'case30_as__api'):
    rT, cT = load(nm+'_L2.json.gz')
    neg(nm+': gamma inflated by 1e-12', rT, mut(cT, lambda d: setg(d, getg(cT)+F(1, 10**12))), 'exceeds')
    neg(nm+': level-2 moment blocks dropped', rT, mut(cT, drop('mom0')), 'exceeds')
    neg(nm+': angle-limit terms dropped', rT, mut(cT, drop(pre='ang')), 'exceeds')
    neg(nm+': largest Gram block diagonal -1', rT, mut(cT, lambda d: max(d['terms'], key=lambda t: t.get('k', 0))['re'].__setitem__(-1, -1)), 'not PSD')
r24, c24 = load('case24_ieee_rts__sad_L2.json.gz')
neg('case24: thermal-limit terms dropped', r24, mut(c24, lambda d: (drop('th2')(d), drop(pre='th')(d))))
neg('case24: zero-current multipliers dropped', r24, mut(c24, drop('cur')), 'exceeds')
neg('case24: zero-current multiplier perturbed', r24, mut(c24, lambda d: first(d, 'cur')['re'].__setitem__(9, first(d, 'cur')['re'][9]+(1 << (d['shift']+6)))), 'exceeds')
neg('case24: zero-current relation claimed at a load bus', r24, mut(c24, lambda d: first(d, 'cur').__setitem__('k', 10)), 'zero-injection')
neg('case24: zero-current relation claimed at a generator bus', r24, mut(c24, lambda d: first(d, 'cur').__setitem__('k', 23)), 'zero-injection')
neg('term without clique', raw, mut(C, lambda d: first(d, 'loc').pop('C')), 'clique')
neg('term without constraint list', raw, mut(C, lambda d: first(d, 'loc').pop('g')), 'loc')
neg('term is not an object', raw, mut(C, lambda d: d['terms'].append(3)), 'term')

pyc = [r for r, ds, _ in os.walk(HERE) if os.path.basename(r) == '__pycache__' and '/.venv/' not in r and '/_upstream' not in r]
say(not pyc, 'pos', 'no __pycache__ in the deliverable tree', str(pyc) if pyc else '')
print('SUMMARY positive=%(pos)d negative_rejected=%(neg)d failures=%(fail)d' % res)
sys.exit(1 if res['fail'] or res['neg'] < 50 else 0)
