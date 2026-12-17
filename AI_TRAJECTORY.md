# AI Trajectory — PC-90175 (Exponential Decay of Long-Range Conditional Mutual Information in Rapidly Mixing 1D Classical Jump Processes)

Date: 2026-12-17 UTC
Model: GPT-6 series (xhigh)
Full redacted session record: [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (341 chronological events, `2026-12-17T06:44:18.300Z` to `2026-12-17T07:08:23.103Z`)

**Timestamp provenance:** [`trace/session_trace.jsonl`](trace/session_trace.jsonl) carries the original per-event UTC wall-clock timestamps from the local session log (`2026-12-17T06:44:18.300Z` to `2026-12-17T07:08:23.103Z`; system clock outputs labeled `CST` reflect the local `UTC+8` timezone). In commit `860139a`, a headless JSON stdout export without per-line timestamps fell back to synthetic `2.1 s` sequential offsets anchored to the log file's completion `ctime`; all 341 event records and all proof, code, and verification files are unchanged.

## Chronological Summary of Working Sessions

1. **Infinite-volume stationarity and moving-boundary Poisson clock reassignment (`2026-12-17T06:44:18.300Z` – Stage 1)**:
   - Reviewed Gopalakrishnan (`arXiv:2610.38925v1`, §§4–5), Travers (`arXiv:1211.6181v2`), and Bérard (`arXiv:2106.07219v2`).
   - Proved infinite-volume time stationarity from local marginal convergence and constructed the moving-boundary Poisson clock reassignment decoupling shrinking core intervals from intervening gap groups (verified across `8^7 = 2,097,152` finite event paths).
2. **Multi-scale stage contraction, frozen-exterior gap resets, and exponential stopping radius (Stage 2)**:
   - Proved multi-scale shielded stage contraction reducing unlocked word freedom to `O(T^(1-d))` (`0 < d < 1/2`), combined with a protected half-unit reset using frozen-exterior irreducibility on finite intervals (requiring no strictly positive single-site flip rates) to build an independent-column backward sampling representation with exponential spatial stopping radius.
3. **Conditionally independent replica exchange and inside-out single-site telescoping (Stage 3)**:
   - Under the conditional replica measure `Q_B(D x E) = sum_w pi_B(w) lambda(D | Y_B = w) lambda(E | Y_B = w)` (preserving single-copy marginals `lambda`), proved that omitting all simultaneous isolated refresh holes makes the first non-crossing cut invariant under right-half splicing (verified across 167,320 ordered pairs including 4,096 two-cut pairs).
   - Applied single-site binary-entropy continuity to endpoint pairs conditioned inside-out on contiguous enlarged buffers `[1 - i, ell + j]`, summing `f(ell + i + j) <= K_1 e^(-kappa (ell + i + j))` uniformly over all `a, c >= 1`.
4. **Formal Lean 4.35.0 verification and non-reversible chain check (`2026-12-17T07:08:23.103Z` – Stage 4)**:
   - Formalized `commonMass`, `stage`, `swapBound`, `exchangeMeasure`, `eventBound`, `binaryEntropy`, `telescope`, and `uniformBound` in `Check.lean` (Lean 4.35.0, standard axioms only), verified in `verify_pc90175.py` alongside `nonreversible_chain_check.py`.
