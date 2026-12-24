# Authors and AI Contributions

## Human Author & Maintainer
- **Anders Houlberg** (ORCID: `0009-0001-5943-3957`, `anders@ainders.dk`, Ainders Math Lab, Copenhagen, Denmark) — Problem conception, scientific direction, benchmark selection, verification gate design, and repository maintenance.

## AI Research & Engineering Assistance
- **Ainders Math Lab Agent Workflow:** Assisted under human direction with the chordal-sparse $U(1)$-symmetry-reduced Moment-SOS solver scripts (`opf_sos_core.py`, `solve_opf_sos.py`), the standalone pure-stdlib exact-$\mathbb{Q}$ verifier (`verify_opf_sos.py`), the adversarial tamper test suite (`test_tamper_suite.py`), and companion manuscript drafting.

No AI system, numerical SDP solver (Clarabel), or nonlinear optimizer (IPOPT) enters the trusted computing base: every lower bound $\gamma \in \mathbb{Q}$ is independently proved from the pinned `PGLib-OPF v23.07` `.m` files by `verify_opf_sos.py` using Python standard-library integer and exact rational (`fractions.Fraction`) arithmetic only.
