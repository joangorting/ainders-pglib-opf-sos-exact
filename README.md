# Exact-$\mathbb{Q}$ Chordal-Sparse Level-2 Moment-SOS Lower-Bound Certificates for PGLib-OPF v23.07

**Author:** Anders Houlberg, Ainders Math Lab, Copenhagen, Denmark ([ORCID: 0009-0001-5943-3957](https://orcid.org/0009-0001-5943-3957))  
**License:** `MIT` (see [LICENSE](LICENSE)). Upstream `PGLib-OPF v23.07` case files (`CC-BY-4.0`) are **not** redistributed here and are fetched directly from `power-grid-lib/pglib-opf` with SHA-256 pinning via `fetch_upstream.py`.

## Overview

This repository provides **standalone, solver-free, exact-rational ($\mathbb{Q}$) global lower-bound certificates** for the non-convex AC Optimal Power Flow (AC-OPF) problem on high-gap meshed `PGLib-OPF v23.07` benchmarks, using a $U(1)$-symmetry-reduced, chordal-sparse **Level-2 Moment-SOS** hierarchy together with a zero-dependency pure Python standard-library verifier (`verify_opf_sos.py`).

All 20 certificates (10 Level-1 Shor/chordal SDP + 10 selective Level-2 Moment-SOS) are independently verified under `python3 -I -O -B` using **only exact integer and `fractions.Fraction` arithmetic**:
- Zero third-party imports (`fractions`, `gzip`, `hashlib`, `json`, `re`, `sys`, `zlib` only).
- Zero floating-point literals, zero `float()`/`complex()` conversions, zero `assert` soundness gates.
- Exact fraction-free Bareiss $LDL^\top$ positive semidefiniteness checks on every Gram matrix.
- Exact coefficient-by-coefficient polynomial identity checking over $\mathbb{Q}(i)[V, \bar{V}][p, q]$ with explicit outward rational trigonometric enclosures (Machin $\pi$ + alternating Taylor bounds, width $< 10^{-15}$) and rigorous $V_{\max}$ box absorption of rounding remainders (deducted from $\gamma$).
- Strict degree enforcement (`<= 2*level`) and duplicate-key JSON rejection (`object_pairs_hook`).

## Certified Benchmark Results (`PGLib-OPF v23.07`)

Exact-$\mathbb{Q}$ lower bounds $\gamma$ are rounded **down** to 3 decimal places for display; full exact rational fractions `[numerator, denominator]` are stored inside `certs/*.json.gz`.

### Tier-1 High-Gap Meshed Targets (24 to 118 Buses)

| Case (`PGLib-OPF v23.07`) | AC Primal (`$/h`, IPOPT float) | SOC / QC Gap (`BASELINE.md`) | Exact-$\mathbb{Q}$ L1 Bound | L1 Gap | Exact-$\mathbb{Q}$ L2 Bound | L2 Gap | L2 Status |
|---|---:|---:|---:|---:|---:|---:|---|
| `case24_ieee_rts__sad` | `76917.969` | `9.55% / 2.93%` | `73572.555` | `4.3493%` | **`76916.765`** | **`0.0016%`** | Strictly beats L1 (`< 1%`) |
| `case30_as__api` | `4996.211` | `44.61% / 44.61%` | `4925.845` | `1.4084%` | **`4996.164`** | **`0.0009%`** | Strictly beats L1 (`< 1%`) |
| `case57_ieee__api` | `36242.461` | `8.20% / 7.93%` | `36229.053` | `0.0370%` | **`36242.355`** | **`0.0003%`** | Strictly beats L1 (`< 1%`) |
| `case118_ieee__api` | `249614.524` | `26.17% / 26.07%` | `223943.501` | `10.2843%` | **`248654.771`** | **`0.3845%`** | Strictly beats L1 (`< 1%`) |
| `case118_ieee__sad` | `105155.054` | `8.17% / 6.79%` | `101752.004` | `3.2362%` | **`105054.851`** | **`0.0953%`** | Strictly beats L1 (`< 1%`) |
| `case30_ieee__sad` | `8208.515` | `9.70% / 5.94%` | `8208.481` | `0.0004%` | `8208.237` | `0.0034%` | Excluded (already L1-tight) |

### Calibration Rows ($\le 14$ Buses)

These four small instances overlap prior branch-and-bound exact-rational optimality intervals for all $\le 14$-bus PGLib-OPF v23.07 cases (Daugherty, Ward & Ryan, 2026, `doi:10.5281/zenodo.23617827`) and are reported strictly as calibration checks:

| Case (`PGLib-OPF v23.07`) | AC Primal (`$/h`, IPOPT float) | SOC / QC Gap (`BASELINE.md`) | Exact-$\mathbb{Q}$ L1 Bound | L1 Gap | Exact-$\mathbb{Q}$ L2 Bound | L2 Gap |
|---|---:|---:|---:|---:|---:|---:|
| `case3_lmbd` | `5812.643` | `1.32% / 1.22%` | `5789.913` | `0.3910%` | **`5812.642`** | `0.0000%` |
| `case3_lmbd__api` | `11242.126` | `9.32% / 5.63%` | `10416.562` | `7.3435%` | **`11242.125`** | `0.0000%` |
| `case5_pjm__api` | `78949.910` | `1.75% / 1.75%` | `78790.089` | `0.2024%` | **`78949.905`** | `0.0000%` |
| `case14_ieee__api` | `5999.363` | `5.13% / 5.13%` | `5999.363` | `0.0000%` | `5999.341` | `0.0004%` |

### Transparent Scope Disclosures

1. **Lower Bounds vs. Primal Gaps:** Every exact-$\mathbb{Q}$ lower bound $\gamma$ is an unconditional mathematical theorem verified in exact rational arithmetic for the pinned PGLib-OPF v23.07 model (`MODEL.tex`). The AC primal upper bounds (`primal_float.json`, computed with IPOPT via CasADi) are floating-point local solutions whose exact constraint violation in the verifier's rational model is $\le 2.5 \times 10^{-11}$ p.u. (well below $10^{-10}$ p.u. across all 10 cases); consequently, the reported `%` optimality gaps are numerical rather than certified upper-bound theorems.
2. **Excluded L1-Tight Cases:** `case30_ieee__sad` and `case14_ieee__api` are already tight at Level 1 (`0.0004%` and `0.0000%` gap, respectively); our rounded Level-2 bounds are slightly lower there due to finite-precision SDP solver accuracy and remainder absorption, so they are explicitly separated from the five Tier-1 Level-2 improvements.
3. **Prior Exact First-Order Catalogue:** All five 24-to-118-bus Tier-1 Level-2 exact lower bounds strictly exceed the published first-order lifted-SDP lower endpoints in the 60-case PGLib-OPF v23.07 catalogue of Daugherty, Ward & Ryan (2026, `doi:10.5281/zenodo.23592205`) by $> 13.5$ `$/h` (smallest margin on `case57_ieee__api`).
4. **Why Raw Floating-Point SDP Outputs Cannot Be Trusted:** Because `solve_opf_sos.py` minimizes over moments, Clarabel's `dual_obj` is the SDP lower-bound side. On three cases, Clarabel's floating-point Level-2 `dual_obj` strictly exceeds the feasible AC primal by $\ge 0.001$ `$/h` (`+0.293` on `case24_ieee_rts__sad`, `+0.071` on `case30_ieee__sad`, `+0.029` on `case57_ieee__api`), and by `+0.0006` `$/h` on `case14_ieee__api`. Exact-$\mathbb{Q}$ certification eliminates invalid floating-point bounds: reduced solver accuracy (`AlmostSolved`) can only make an exact-$\mathbb{Q}$ bound slightly weaker, never invalid.

## Quick Verification Replay (Zero Third-Party Dependencies)

```bash
# 1. Verify repository file integrity
shasum -a 256 -c MANIFEST.sha256

# 2. Fetch and SHA-256-verify the 12 pinned PGLib-OPF v23.07 upstream files (commit dc6be4b2...)
python3 -I -O -B fetch_upstream.py _upstream_pglib_opf
# (Or verify an existing checkout offline:)
# python3 -I -O -B fetch_upstream.py --check _upstream_pglib_opf

# 3. Independently verify all 20 exact-Q certificates (4 parallel workers, pure stdlib)
sh verify_all.sh _upstream_pglib_opf | diff -u reference_verify.log -

# 4. Verify a single certificate directly
python3 -I -O -B verify_opf_sos.py _upstream_pglib_opf certs/case118_ieee__api_L2.json.gz

# 5. Run the adversarial tamper suite (20 positive controls + 117 negative forgery tests)
python3 -I -O -B test_tamper_suite.py _upstream_pglib_opf certs
```

## Repository Contents

- `verify_opf_sos.py` — Standalone pure-stdlib exact-$\mathbb{Q}$ certificate verifier (trusted kernel).
- `verify_all.sh` — Portable POSIX shell runner checking all 20 certificates and enforcing 20 distinct `(case, level)` passes with 0 rejections.
- `test_tamper_suite.py` — Adversarial forgery and positive-control test suite (`20` positive controls + `117` negative tamper mutations, all rejected via `verify_opf_sos.Reject`).
- `fetch_upstream.py` — SHA-256-pinned fetcher/checker for the 12 upstream `PGLib-OPF v23.07` files (`power-grid-lib/pglib-opf` commit `dc6be4b2f85ca0e776952ec22cbd4c22396ea5a3`).
- `certs/*.json.gz` — 20 deterministic gzip-compressed exact-$\mathbb{Q}$ certificates (`10` Level-1 + `10` Level-2, format `opf-sos-cert-1`).
- `opf_sos_core.py`, `solve_opf_sos.py`, `primal.py`, `promote.py`, `make_summary.py`, `sweep.sh` — Untrusted certificate-generation (Clarabel SDP) and numerical primal (IPOPT/CasADi) scripts.
- `primal_float.json`, `results.json`, `reference_verify.log` — Numerical primal reference vectors, summary table JSON, and expected sorted verification log.
- `paper/pglib_opf_level2_sos_exact.tex`, `paper/pglib_opf_level2_sos_exact.pdf` — Companion manuscript source and deterministic compiled PDF.
- `MANIFEST.sha256` — SHA-256 checksums for all tracked repository files.

## AI-Assisted Research & Verification Disclosure

This work was conducted by **Anders Houlberg** (Research Lead, Ainders Math Lab, Copenhagen, Denmark) using Ainders Math Lab's AI-assisted mathematical research and formal-verification workflow, covering literature analysis, search-heuristic engineering, formalization, code synthesis, and independent multi-model adversarial review. Every mathematical claim and certificate in this repository is independently machine-checked by formal proof kernels and/or deterministic external verifiers, and the human author takes full responsibility for the release.
