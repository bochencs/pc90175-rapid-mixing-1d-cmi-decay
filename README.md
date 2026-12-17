# Exponential Decay of Long-Range Conditional Mutual Information in Rapidly Mixing One-Dimensional Classical Jump Processes

**PC-90175 · Statistical physics & interacting particle systems**

For every translation-invariant finite-range ($\le R$) continuous-time classical jump process on a finite alphabet $\Sigma$ over one-dimensional periodic rings of size $N$, irreducible on rings and on sufficiently large finite intervals with frozen exterior (without assuming detailed balance or a finite hidden-state representation), satisfying polynomial-prefactor exponential mixing

$$\sup_x \bigl\|P_t^{(N)}(x, \cdot) - \pi_N\bigr\|_{\mathrm{TV}} \le C N^k e^{-\gamma t} \qquad (t \ge 0)$$

whose local marginals converge to a stationary spatial law $\pi$ on $\mathbb{Z}$ with full local support, there exist process-dependent constants $K, \kappa > 0$ independent of block lengths $a, \ell, c \ge 1$ such that for all consecutive blocks $A, B, C'$ of lengths $a, \ell, c$,

$$\sup_{a, c \ge 1} I_\pi(A : C' \mid B) \le K e^{-\kappa \ell} \qquad (\ell \ge 1),$$

resolving the one-dimensional question of Gopalakrishnan ([arXiv:2610.38925v1](https://arxiv.org/abs/2610.38925v1), §§4–5).

## Proof Architecture

[PROOF.md](PROOF.md) establishes the theorem unconditionally:

1. **Moving-boundary Poisson clocks and multi-scale stage contraction (§§2–5):** Reassigning edge Poisson jump clocks to predictable moving core boundaries decouples shrinking cores from intervening gap groups while preserving the exact continuous-time spin generator. Successively shorter shielded coupling stages erode boundary discrepancies and contract unlocked word freedom to $O(T^{1-d})$ ($0 < d < 1/2$) before a final common-mass coupling.
2. **Frozen-exterior gap resets and exponential stopping certificates (§§5–6):** On growing gaps, pairing ring-to-interval comparisons with a protected half-unit reset using frozen-exterior irreducibility yields positive coupling probability without requiring strictly positive single-site flip rates. Backward slab iteration produces an independent-column sampling representation with exponential spatial stopping radius (extending Bérard's discrete-time positive-rate cellular-automaton strategy, [arXiv:2106.07219v2](https://arxiv.org/abs/2106.07219v2), to general continuous-time jump processes).
3. **Conditionally independent replica exchange and inside-out double telescoping (§§7–9):** Under the conditional replica measure $\mathbb{Q}_B(D \times E) = \sum_w \pi_B(w)\, \lambda(D \mid Y_B = w)\lambda(E \mid Y_B = w)$ (whose single-copy marginals equal $\lambda$, avoiding any $1/\min_w \pi_B(w)$ blowup), omitting all simultaneous isolated refresh holes makes the first non-crossing cut inside $B$ invariant under right-half splicing, defining a $\mathbb{Q}_B$-preserving involution outside an $O(e^{-c\ell})$ failure event. Applying single-site binary-entropy continuity to endpoint pairs conditioned inside-out on contiguous enlarged buffers $[1 - i, \ell + j]$ yields $f(\ell + i + j) \le K_1 e^{-\kappa(\ell + i + j)}$, which sums over all $i, j \ge 0$ to $K_1 (1 - e^{-\kappa})^{-2} e^{-\kappa\ell}$ uniformly in $a, c \ge 1$.

## Offline Verification

Formal Lean 4.35.0 verification of [Check.lean](Check.lean) (`commonMass`, `stage`, `swapBound`, `exchangeMeasure`, `eventBound`, `binaryEntropy`, `telescope`, `uniformBound`; Mathlib `v4.35.0`, standard axioms only), 2,097,152 moving-boundary event paths, 167,320 two-cut replica pairs, and an explicit non-reversible bond-overwrite chain check:

```sh
python3 -B verify_pc90175.py
python3 -B nonreversible_chain_check.py
shasum -a 256 -c SHA256SUMS.txt
```

If Mathlib `.olean` artifacts are not pre-populated in `MATHLIB_PACKAGES` or `MATHLIB_CACHE`, run `lake exe cache get && lake build` first (or pass `--python-only` to `verify_pc90175.py`).
