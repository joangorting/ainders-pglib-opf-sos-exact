#!/usr/bin/env python3
"""Fetch the pinned PGLib-OPF v23.07 case files (data: CC-BY-4.0, IEEE PES PGLib-OPF; not redistributed here).
usage: fetch_upstream.py DEST        download + verify into DEST
       fetch_upstream.py --check DIR verify an existing checkout, no network"""
import hashlib, os, sys, urllib.request
COMMIT = 'dc6be4b2f85ca0e776952ec22cbd4c22396ea5a3'      # tag v23.07 of github.com/power-grid-lib/pglib-opf
URL = 'https://raw.githubusercontent.com/power-grid-lib/pglib-opf/%s/%s'
FILES = {
 'BASELINE.md': '0634196fbf73cc0e19f6d19fa04032a26a218e42779e08e9265bc11b89dca62c',
 'MODEL.tex': '07ca55d8d92a1723d5958b24a5796dcb754765593e6d274c0fe256fe99699bec',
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

def main(a):
    check = len(a) == 3 and a[1] == '--check'
    if not check and len(a) != 2:
        print(__doc__); return 2
    root = a[-1]; bad = 0
    for rel, sha in FILES.items():
        p = os.path.join(root, rel)
        if check:
            with open(p, 'rb') as fh: raw = fh.read()
        else:
            with urllib.request.urlopen(URL % (COMMIT, rel), timeout=60) as r: raw = r.read()
        ok = hashlib.sha256(raw).hexdigest() == sha; bad += not ok
        if ok and not check:
            os.makedirs(os.path.dirname(p) or '.', exist_ok=True)
            with open(p, 'wb') as fh: fh.write(raw)
        print('OK      ' if ok else 'MISMATCH', sha, rel)
    return 1 if bad else 0

if __name__ == '__main__':
    sys.exit(main(sys.argv))
