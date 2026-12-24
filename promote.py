"""copy the best raw certificate per (case, level) into certs/ (selection only; trust comes from verify_opf_sos.py)"""
import glob, gzip, json, os, shutil, sys
from fractions import Fraction as F
sys.set_int_max_str_digits(0); best = {}
for p in glob.glob('raw/*.json.gz'):
    try: c = json.load(gzip.open(p))
    except Exception: continue
    if 'gamma' not in c or 'argv' not in c.get('float_info', {}): continue      # only certificates that record their command line
    g = F(int(c['gamma'][0]), int(c['gamma'][1])); k = (c['case'], c['level'])
    if k not in best or g > best[k][0]: best[k] = (g, p)
for (case, lv), (g, p) in sorted(best.items()):
    out = 'certs/%s_L%d.json.gz' % (os.path.basename(case)[len('pglib_opf_'):-2], lv); shutil.copy(p, out); print(out, p, '%.4f' % g)
