# PC-1432: Exact Fast-Control Coefficient and Critical Copy-Number Scaling for Equally Noisy Quantum Controllers

- **Problem**: OpenPhysics Commons `PC-1432` (*Fundamental control limits and size scaling for equally noisy quantum controllers*)
- **Author**: Bo Chen (University of Hong Kong, GitHub: `bochencs`)
- **Status**: **Proved** (resolves the open fast-control coefficient and critical copy-number scaling questions beyond accepted Grade B submission `#8998`).

## Main Results

Under a total operator-norm cap $g$ on arbitrary multi-body controls over a system and $K$ equally noisy thermal copies at fixed horizon $T > 0$ with full-rank non-uniform Gibbs initial states:

1. **Exact Fast-Control Coefficient & Fixed-Budget Floor (`modules/GEODESIC.md`)**: Proves a strictly positive fixed-budget error floor whenever a jump exits the ground state, and establishes the exact first-order fast-control error coefficient $3\pi b/(16g)$ for thermal qubits (where $b$ is the upward jump rate), achieved using logarithmically many warm noisy copies via a high-likelihood error-correcting loading protocol.
2. **Critical Copy-Number Theorem (`modules/CRITICAL.md`)**: When jump operators generate the full matrix algebra, proves that the negative log-error scales asymptotically as $\min(K R(T), \log g)$ with regularized variational rate $R(T)$ and $O(\sqrt{K})$ finite-size control.
3. **Strict Improvement Over Static Gibbs Compression & Exact Static Criterion (`modules/STRICT.md`, `modules/ENTROPY.md`, `modules/TILT.md`)**: Proves the Gibbs compression exponent can be strictly improved, establishes a tensorized binary entropy bound for qubit registers, and gives an exact static block criterion for the copy exponent.

## Audit Scope and Verification

- Two independent reviews: `audit/REVIEW_GEODESIC.md` and `audit/REVIEW_INDEPENDENT.md`.
- Verification script `scripts/check_control.py` passes cleanly inside `scripts/` (checks all 1,369 matrix-unit pairs of the 9-site code and verifies exact free/charged/switched/proposed error bounds across $p \in [0.01, 0.499]$).
- Scope disclosure: The critical copy-number theorem assumes local jump operators generate the full matrix algebra, and the exact value of the fixed-budget error plateau remains open. Prior Grade B submission `#8998` established the qubit $O(1/g)$ order and logarithmic sufficiency; this submission proves the exact fast-control coefficient $3\pi b/(16g)$ and the critical copy-number scaling law.

## Repository Structure

- `paper.pdf` / `paper/main.pdf` (23 pages) and `paper/main.tex`
- `modules/` (`GEODESIC.md`, `CRITICAL.md`, `STRICT.md`, `ENTROPY.md`, `TILT.md`)
- `audit/` (`REVIEW_GEODESIC.md`, `REVIEW_INDEPENDENT.md`)
- `scripts/check_control.py`
- `trace/session_trace.jsonl`, `AI_TRAJECTORY.md`, `CITATION.cff`, `SHA256SUMS`
