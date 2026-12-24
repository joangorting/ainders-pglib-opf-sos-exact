"""results.json / results table from the exact certificates (gamma) and the FLOAT primal / float level-1 values."""
import gzip, json, re, sys, glob, os
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
prim = json.load(open('primal_float.json')); rows = {}
base = open('_upstream_pglib_opf/BASELINE.md').read()
for p in sorted(glob.glob('certs/*.json.gz')):
    c = json.load(gzip.open(p)); g = F(int(c['gamma'][0]), int(c['gamma'][1])); n = os.path.basename(c['case'])[:-2]
    b = re.search(r'\| %s \|([^\n]*)' % n, base).group(1).split('|')
    r = rows.setdefault(c['case'], dict(baseline_ac=b[3].strip(), baseline_qc_gap=float(b[4]), baseline_soc_gap=float(b[5]),
                                        primal_float=prim[c['case']]['obj'], primal_violation=prim[c['case']]['max_violation']))
    k = 'L%d' % c['level']; r[k+'_gamma_exact'] = float(g); r[k+'_gap_pct_vs_primal'] = 100*(1-float(g)/r['primal_float'])
    r[k+'_float'] = c.get('float_info'); r[k+'_cert'] = p; r[k+'_max_clique'] = c['max_clique']
json.dump(rows, open('results.json', 'w'), indent=1)
print('| case | baseline AC | primal (float) | SOC gap | QC gap | L1 exact | L1 gap | L2 exact | L2 gap |\n|---|---|---|---|---|---|---|---|---|')
for k, r in rows.items():
    print('| %s | %s | %.3f | %.2f%% | %.2f%% | %.3f | %.4f%% | %.3f | %.4f%% |' % (k, r['baseline_ac'], r['primal_float'], r['baseline_soc_gap'], r['baseline_qc_gap'],
          r['L1_gamma_exact'], r['L1_gap_pct_vs_primal'], r['L2_gamma_exact'], r['L2_gap_pct_vs_primal']))
