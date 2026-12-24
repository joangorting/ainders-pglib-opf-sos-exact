"""Local AC-NLP upper bounds (IPOPT via casadi), float; heuristic primal side only."""
import sys, json, math, casadi as ca, opf_sos_core as K
def run(rel, start=0):
    M = K.parse(K.UP+rel); N = M['buses']; ng = len(M['gens'])
    e = {k: ca.SX.sym(f'e{k}') for k in N}; f = {k: ca.SX.sym(f'f{k}') for k in N}
    p = ca.SX.sym('p', ng); q = ca.SX.sym('q', ng); g, lo, hi = [], [], []
    def c(x, a, b): g.append(x); lo.append(float(a)); hi.append(float(b))
    net = K.Net(M)
    def ev(poly):
        re = im = 0
        for (I, J), v in poly.items():
            i, j = I[0], J[0]; wr = e[i]*e[j]+f[i]*f[j]; wi = f[i]*e[j]-e[i]*f[j]
            re += v.real*wr-v.imag*wi; im += v.real*wi+v.imag*wr
        return re, im
    for k in N:
        re, im = ev(net.inj[k]); d = M['bus'][k]
        c(sum(p[i] for i in range(ng) if M['gens'][i]['bus'] == k)-float(d['pd'])-re, 0, 0)
        c(sum(q[i] for i in range(ng) if M['gens'][i]['bus'] == k)-float(d['qd'])-im, 0, 0)
        c(e[k]**2+f[k]**2, d['vl']**2, d['vu']**2)
    for l, br in enumerate(M['branches']):
        for S in net.flow[l]:
            if br['s'] > 0: re, im = ev(S); c(re**2+im**2, 0, br['s']**2)
        re, im = ev({K.W(br['f'], br['t']): 1+0j})
        c(math.tan(math.radians(br['amax']))*re-im, 0, 1e9); c(im-math.tan(math.radians(br['amin']))*re, 0, 1e9)
    obj = sum(float(G['c2'])*p[i]**2+float(G['c1'])*p[i]+float(G['c0']) for i, G in enumerate(M['gens']))
    x = ca.vertcat(*e.values(), *f.values(), p, q)
    S = ca.nlpsol('s', 'ipopt', dict(x=x, f=obj, g=ca.vertcat(*g)), {'print_time': 0, 'ipopt.print_level': 0, 'ipopt.sb': 'yes', 'ipopt.tol': 1e-10, 'ipopt.bound_relax_factor': 0})
    n = len(N); inf = 1e9
    import random; rng = random.Random(start); w = 0.0 if start == 0 else 0.1
    r = S(x0=[1+w*rng.uniform(-1, 1) for _ in N]+[w*rng.uniform(-1, 1) for _ in N]+[float((G['pl']+G['pu'])/2) for G in M['gens']]+[float((G['ql']+G['qu'])/2) for G in M['gens']],
          lbx=[-inf]*2*n+[float(G['pl']) for G in M['gens']]+[float(G['ql']) for G in M['gens']],
          ubx=[inf]*2*n+[float(G['pu']) for G in M['gens']]+[float(G['qu']) for G in M['gens']], lbg=lo, ubg=hi)
    gv = [float(t) for t in ca.DM(r['g']).full().ravel()]
    viol = max(max(a-v, v-b, 0) for a, v, b in zip(lo, gv, hi))
    return dict(case=rel, obj=float(r['f']), max_violation=viol, status=S.stats()['return_status'], x=[float(t) for t in ca.DM(r['x']).full().ravel()])
if __name__ == '__main__':
    out = {}
    for rel in sys.argv[1:]:
        r = min((run(rel, t) for t in range(4)), key=lambda r: (r['max_violation'] > 1e-8, r['obj'])); out[rel] = r; print(rel, r['obj'], r['status'], '%.1e' % r['max_violation'], flush=True)
    json.dump(out, open('primal_float.json', 'w'))
