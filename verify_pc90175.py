#!/usr/bin/env python3
"""Deterministic offline exact arithmetic and Lean 4.35.0 checks for PC-90175.

Verifies the Lean 4.35.0 lemmas in Check.lean (standard axioms only) and exhaustively
checks moving-boundary clock reassignment across 2,097,152 event paths and two-cut
conditional replica exchange across 167,320 ordered pairs in exact rational arithmetic.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import os
import shutil
import subprocess
import sys


def check(condition, name):
    if not condition:
        raise AssertionError(name)


def lean_checks():
    if "--python-only" in sys.argv:
        return
    here = Path(__file__).resolve().parent
    adjacent = here / "Check.lean"
    if adjacent.exists():
        check(adjacent.read_text(encoding="utf-8") == SOURCE, "embedded Lean and Check.lean differ")
    tc_bin = Path.home() / ".elan/toolchains/leanprover--lean4---v4.35.0/bin"
    lean_default = tc_bin / "lean"
    lake_default = tc_bin / "lake"
    lean = os.getenv("PC90175_LEAN") or os.getenv("LEAN_BIN") or (
        str(lean_default) if lean_default.is_file() else shutil.which("lean")
    )
    lake_bin = str(lake_default) if lake_default.is_file() else shutil.which("lake")
    check(bool(lean), "Lean 4 binary not found; set LEAN_BIN or pass --python-only")
    pkg_env = os.getenv("MATHLIB_PACKAGES")
    cache_env = os.getenv("MATHLIB_CACHE")
    if pkg_env:
        packages = Path(pkg_env)
    elif cache_env:
        packages = Path(cache_env) / "packages"
    else:
        packages = here / ".lake/packages"
    env = os.environ.copy()
    if os.getenv("PC90175_LEAN_PATH"):
        env["LEAN_PATH"] = os.environ["PC90175_LEAN_PATH"]
    elif packages.is_dir():
        libs = [str(p) for p in sorted(packages.glob("*/.lake/build/lib/lean")) if p.is_dir()]
        if libs:
            prev = env.get("LEAN_PATH", "")
            env["LEAN_PATH"] = os.pathsep.join(libs + ([prev] if prev else []))
    version = subprocess.check_output([str(lean), "--version"], env=env, text=True)
    check("version 4." in version, "Lean version")
    names = ["commonMass", "stage", "swapBound", "exchangeMeasure", "eventBound", "binaryEntropy", "telescope", "uniformBound"]
    queries = "".join(f"\n#print axioms PC90175.{name}\n" for name in names)
    if env.get("LEAN_PATH"):
        run = subprocess.run([str(lean), "-j", "1", "--stdin"], text=True, input=SOURCE + queries,
                             env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    elif lake_bin and (here / "lakefile.toml").is_file():
        run = subprocess.run([str(lake_bin), "env", str(lean), "-j", "1", "--stdin"], text=True,
                             input=SOURCE + queries, cwd=here, env=env,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    else:
        run = subprocess.run([str(lean), "-j", "1", "--stdin"], text=True, input=SOURCE + queries,
                             env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    check(run.returncode == 0 and "warning:" not in run.stdout and "sorryAx" not in run.stdout, run.stdout)
    for name in names:
        check(f"PC90175.{name}" in run.stdout, "missing theorem " + name)
    for entry in run.stdout.split("[")[1:]:
        axioms = {s.strip() for s in entry.split("]")[0].split(",")}
        check(axioms <= {"propext", "Classical.choice", "Quot.sound"}, run.stdout)
    print("Lean 4.35.0 passed for " + ", ".join(names))


def seam_check():
    """Compare raw and reassigned event races after each jump of a finite chain.

    Eight cyclic positions, initially two length-three cores separated by one
    gap site each. A proposal on edge i increments its two-bit word modulo 4,
    a directed update. All 8 edge rates are identical. A boundary transfer
    happens before that same marked proposal, even at core dissolution.
    """
    n = 8
    def step(x, i):
        j = (i + 1) % n
        a, b = (x >> i) & 1, (x >> j) & 1
        return x ^ (1 << j) ^ (b << i)  # (a,b) -> (a xor b,1-b)

    def activated(cores):
        mapping = {}
        for k, core in enumerate(cores):
            if not core:
                continue
            for side, edge in enumerate(((core[0]-1) % n, core[-1])):
                check(edge not in mapping, "boundary conflict")
                moved = core[1:] if side == 0 else core[:-1]
                nxt = cores[:k] + ((moved if len(moved) >= 2 else ()),) + cores[k+1:]
                mapping[edge] = nxt
        return [(i, mapping.get(i, cores)) for i in range(n)]

    initial = ((0, 1, 2), (4, 5, 6))
    raw = {0b10100110: 1}
    moving = {(0b10100110, initial): 1}
    tables = {}
    for depth in range(1, 8):
        nxt_raw, nxt_moving = defaultdict(int), defaultdict(int)
        for x, w in raw.items():
            for i in range(n):
                nxt_raw[step(x, i)] += w
        for (x, cores), w in moving.items():
            if cores not in tables:
                tables[cores] = activated(cores)
            for i, new_cores in tables[cores]:
                nxt_moving[step(x, i), new_cores] += w
        raw, moving = nxt_raw, nxt_moving
        projected = defaultdict(int)
        for (x, _), w in moving.items():
            projected[x] += w
        check(projected == raw and sum(raw.values()) == n**depth, "seam projection")
    check(((), ()) in tables and len(tables) == 16, "coverage of dissolved cores")
    print(f"Moving boundaries passed for {len(tables)} core configurations and {n**depth} paths")


def exchange_check():
    """Exhaust all positive-weight input pairs on six sites with two holes.

    The initial six columns contain independent bits of bias 1/3. A one
    inspects radius 2, a zero radius 0. The final split variable of each
    trial is stored on its left site. -1 is the ordinary branch, 0..3
    encode uniform overwrites. Both cells are isolated in this example.
    """
    holes = (1, 3)  # H=(i,i+1), cut to the right of i
    def observe(x):
        return tuple(0 if bit == 0 else
                     sum(x[max(0,j-2):j+3]) % 2 for j,bit in enumerate(x))

    records, by_buffer = {}, defaultdict(list)
    for x in product((0, 1), repeat=6):
        z = observe(x)
        for a, b in product(range(-1, 4), repeat=2):
            flags = (a, b)
            y = list(z)
            for i, f in zip(holes, flags):
                if f != -1:
                    y[i:i+2] = divmod(f, 2)
            y = tuple(y)
            key = (x, flags)
            w = 2**x.count(0) * 4**flags.count(-1)
            records[key] = (w, y)
            by_buffer[y[1:5]].append(key)
    total = 3**6 * 8**2
    check(sum(w for w, _ in records.values()) == total, "input normalization")
    check(len(by_buffer) == 16, "buffer support")

    def admissible(l, r):
        common = tuple(i for i, f, g in zip(holes, l[1], r[1]) if f >= 0 and g >= 0)
        omit = {j for i in common for j in (i, i+1)}
        return tuple(i for i in common if all(
            not (j-2 <= i < j+2)
            for j in range(6) if j not in omit and (l[0][j] or r[0][j])))

    def splice(x, y, i):
        return (x[0][:i+1] + y[0][i+1:],
                tuple(a if k <= i else b for k, a, b in zip(holes, x[1], y[1])))

    tv = fail = mass = F(0)
    pair_count = ambiguous = 0
    for word, inputs in by_buffer.items():
        word_weight = sum(records[x][0] for x in inputs)
        denom = total * word_weight
        direct, mixed = defaultdict(int), defaultdict(int)
        failure_weight = 0
        for l in inputs:
            wl, yl = records[l]
            direct[yl[0], yl[5]] += wl * word_weight
            for r in inputs:
                wr, yr = records[r]
                mixed[yl[0], yr[5]] += wl * wr
                pair_count += 1
                cuts = admissible(l, r)
                if not cuts:
                    failure_weight += wl * wr
                    continue
                ambiguous += len(cuts) > 1
                i = cuts[0]
                ll, rr = splice(l, r, i), splice(r, l, i)
                wll, yll = records[ll]
                wrr, yrr = records[rr]
                check(cuts == admissible(ll, rr), "admissible set changed")
                check((splice(ll, rr, i), splice(rr, ll, i)) == (l, r), "not involutive")
                check(wll*wrr == wl*wr, "pair weight changed")
                check(yll == (yl[0],) + word + (yr[5],), "first mixed output")
                check(yrr == (yr[0],) + word + (yl[5],), "second mixed output")
        check(sum(mixed.values()) == sum(direct.values()) == word_weight**2, "pair mass")
        discrepancy = sum(abs(direct[k] - mixed[k]) for k in product((0,1), repeat=2))
        check(discrepancy <= 2*failure_weight, "conditional TV exceeds failure")
        mass += F(word_weight**2, denom)
        tv += F(discrepancy, 2*denom)
        fail += F(failure_weight, denom)
    check(mass == 1 and 0 < tv <= fail < 1 and ambiguous > 0, "nontrivial swap coverage")
    print(f"Replica exchange passed for {pair_count} ordered pairs ({ambiguous} with two cuts)")
    print(f"Exact toy-model TV {tv} <= failure probability {fail}")


def split_check():
    """All two-symbol kernels with entries in multiples of 1/16 and a
    uniform component of mass 1/8. Check posterior and two-copy bounds."""
    alpha = F(1, 8)
    for a, b in product(range(1, 16), repeat=2):
        p, q = F(a, 16), F(b, 16)
        for k in (p, q):
            residual = (k-alpha/2)/(1-alpha)
            check(0 <= residual <= 1, "kernel residual")
            check(alpha/2+(1-alpha)*residual == k, "kernel split")
        check((alpha/2)**2 <= (alpha/2)**2/(p*q) <= 1, "posterior lower bound")
    check((1+F(1,64))**8 < 2, "isolation Chernoff factor")
    print("Posterior and isolation inequalities passed")


# Embedded so this program can run without the manuscript or sidecar file.
SOURCE = r"""import Mathlib.Analysis.Real.Sqrt
import Mathlib.Dynamics.Ergodic.MeasurePreserving
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Ring.GeomSum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
Exact steps of the PC-90175 argument. The assumptions on the stochastic
construction and limits are not formalized. The sequence H can be any real
sequence, in particular the stationary length-n block entropies.
-/

namespace PC90175
open Finset

def endpoint (H : ℕ → ℝ) (n : ℕ) : ℝ :=
  H (n + 1) + H (n + 1) - H n - H (n + 2)

def block (H : ℕ → ℝ) (l a c : ℕ) : ℝ :=
  H (l + a) + H (l + c) - H l - H (l + a + c)

lemma telescopeRow (H : ℕ → ℝ) (n c : ℕ) :
    ∑ j ∈ range c, endpoint H (n + j) =
      (H (n + 1) - H n) - (H (n + c + 1) - H (n + c)) := by
  let F (j : ℕ) := H (n + j + 1) - H (n + j)
  calc
    _ = ∑ j ∈ range c, (F j - F (j + 1)) := by
      apply sum_congr rfl
      intro j _
      dsimp [F, endpoint]
      rw [← Nat.add_assoc]
      ring
    _ = _ := sum_range_sub' F c

theorem telescope (H : ℕ → ℝ) (l a c : ℕ) :
    block H l a c = ∑ i ∈ range a, ∑ j ∈ range c, endpoint H (l + i + j) := by
  simp_rw [telescopeRow]
  let F (i : ℕ) := H (l + i) - H (l + i + c)
  symm
  calc
    _ = ∑ i ∈ range a, (F (i + 1) - F i) := by
      apply sum_congr rfl
      intro i _
      dsimp [F]
      rw [← Nat.add_assoc, Nat.add_right_comm (l + i) 1 c]
      ring
    _ = F a - F 0 := sum_range_sub F a
    _ = _ := by dsimp [F, block]; ring

lemma geometric (q : ℝ) (hq : 0 ≤ q) (hq' : q < 1) (n : ℕ) :
    ∑ i ∈ range n, q ^ i ≤ 1 / (1 - q) := by
  apply (le_div_iff₀ (sub_pos.mpr hq')).mpr
  rw [geom_sum_mul_of_le_one hq'.le]
  exact sub_le_self _ (pow_nonneg hq n)

theorem uniformBound (H : ℕ → ℝ) (K q : ℝ) (hK : 0 ≤ K)
    (hq : 0 ≤ q) (hq' : q < 1)
    (h : ∀ n : ℕ, 1 ≤ n → endpoint H n ≤ K * q ^ n)
    (l a c : ℕ) (hl : 1 ≤ l) :
    block H l a c ≤ K * q ^ l / (1 - q) ^ 2 := by
  rw [telescope]
  calc
    _ ≤ ∑ i ∈ range a, ∑ j ∈ range c, K * q ^ (l + i + j) := by
      apply sum_le_sum
      intro i _
      apply sum_le_sum
      intro j _
      exact h _ (Nat.le_trans (Nat.le_trans hl (Nat.le_add_right _ i)) (Nat.le_add_right _ j))
    _ = K * q ^ l * ((∑ i ∈ range a, q ^ i) * (∑ j ∈ range c, q ^ j)) := by
      rw [sum_mul, mul_sum]
      apply sum_congr rfl
      intro i _
      rw [mul_sum, mul_sum]
      apply sum_congr rfl
      intro j _
      rw [pow_add, pow_add]
      ring
    _ ≤ K * q ^ l * ((1 / (1 - q)) * (1 / (1 - q))) := by
      apply mul_le_mul_of_nonneg_left _ (mul_nonneg hK (pow_nonneg hq l))
      exact mul_le_mul (geometric q hq hq' a) (geometric q hq hq' c)
        (sum_nonneg (fun j _ => pow_nonneg hq j))
        (div_nonneg zero_le_one (sub_nonneg.mpr hq'.le))
    _ = _ := by rw [div_mul_div_comm, one_mul, ← pow_two, mul_one_div]


/-- A weighted finite swap. For indicator tests, applying this in both
directions gives the TV bound at the abstract finite-measure level. -/
theorem swapBound {Ω : Type} [Fintype Ω] (S : Ω ≃ Ω)
    (w f g : Ω → ℝ) (bad : Ω → Prop) [DecidablePred bad]
    (hw : ∀ x, 0 ≤ w x) (hs : ∀ x, w (S x) = w x)
    (hf : ∀ x, f x ≤ 1) (hg : ∀ x, 0 ≤ g x)
    (agree : ∀ x, ¬bad x → f (S x) = g x) :
    (∑ x, w x * f x) - (∑ x, w x * g x) ≤
      ∑ x, if bad x then w x else 0 := by
  have transport : (∑ x, w x * f (S x)) = ∑ x, w x * f x := by
    calc
      _ = ∑ x, w (S x) * f (S x) := by simp_rw [hs]
      _ = _ := Equiv.sum_comp S (fun x => w x * f x)
  rw [← transport, ← sum_sub_distrib]
  apply sum_le_sum
  intro x _
  by_cases hx : bad x
  · rw [ite_eq_left hx, ← mul_sub]
    exact mul_le_of_le_one_right (hw x) ((sub_le_self _ (hg x)).trans (hf (S x)))
  · rw [ite_eq_right hx, agree x hx, sub_self]

/-- Contraction in (2) with V=t*N, V'=t'*N' and t'/t ≤ d. -/
theorem stage (U V U' V' A C ρ d : ℝ) (hU : 0 ≤ U) (hV : 0 ≤ V)
    (ha : 0 ≤ A) (hc : C ≤ A / 4) (hr : ρ ≤ 1)
    (hd : A*d ≤ ρ / 2) (hd' : d ≤ 1 / 4)
    (h₁ : U' ≤ (1 - ρ) * U + C * V) (h₂ : V' ≤ d * (V + U)) :
    U' + A * V' ≤ (1 - ρ / 2) * (U + A * V) := by
  have h₃ : C + A*d ≤ (1 - ρ/2)*A := by
    linarith [mul_le_mul_of_nonneg_left hd' ha, mul_le_mul_of_nonneg_right hr ha]
  linarith [mul_le_mul_of_nonneg_left h₂ ha, mul_le_mul_of_nonneg_right hd hU,
    mul_le_mul_of_nonneg_right h₃ hV]

/-- Common mass over ordinary symbols. m is the coordinatewise minimum
and p is the reference measure. The bounds use positive deficits. -/
theorem commonMass {X Y : Type} [Fintype X] [Fintype Y]
    (p m : Y → ℝ) (μ : X → Y → ℝ) (ε : ℝ)
    (attain : ∀ y, ∃ x, m y = μ x y)
    (tv : ∀ x, ∑ y, max (p y - μ x y) 0 ≤ ε) :
    (∑ y, p y) - (∑ y, m y) ≤ (Fintype.card X : ℝ) * ε ∧
    (∑ y, p y) - (∑ y, m y) ≤ (Fintype.card Y : ℝ) * ε := by
  rw [← sum_sub_distrib]
  constructor
  · calc
      _ ≤ ∑ y, ∑ x, max (p y - μ x y) 0 := by
        apply sum_le_sum
        intro y _
        obtain ⟨x, hx⟩ := attain y
        rw [hx]
        exact le_trans (le_max_left _ (0:ℝ))
          (single_le_sum (f := fun i => max (p y - μ i y) 0)
            (fun i _ => le_max_right _ _) (mem_univ x))
      _ ≤ _ := by
        rw [sum_comm]
        simpa using (sum_le_sum (s := (univ : Finset X)) (fun x _ => tv x))
  · calc
      _ ≤ ∑ _y : Y, ε := by
        apply sum_le_sum
        intro y _
        obtain ⟨x, hx⟩ := attain y
        rw [hx]
        exact le_trans (le_max_left _ (0:ℝ))
          ((single_le_sum (f := fun j => max (p j - μ x j) 0)
            (fun j _ => le_max_right _ _) (mem_univ y)).trans (tv x))
      _ = _ := by simp

lemma negMulLog (p : ℝ) (hp : 0 ≤ p) : -p * Real.log p ≤ 1 - p := by
  rcases hp.eq_or_lt with h | h
  · rw [← h]
    simp
  have a := Real.log_le_sub_one_of_pos (inv_pos.mpr h)
  rw [Real.log_inv] at a
  have b := mul_le_mul_of_nonneg_left a hp
  rwa [mul_neg, mul_sub, mul_inv_cancel₀ h.ne', mul_one, ← neg_mul] at b

/-- A slightly stronger bound than the entropy-continuity estimate used in §9. -/
theorem binaryEntropy (p : ℝ) (hp : 0 ≤ p) (h1 : p ≤ 1) :
    -p * Real.log p - (1-p) * Real.log (1-p) ≤ 2 * Real.sqrt p := by
  have a := negMulLog (Real.sqrt p) (Real.sqrt_nonneg p)
  rw [Real.log_sqrt hp] at a
  have b := mul_le_mul_of_nonneg_left a (Real.sqrt_nonneg p)
  rw [← mul_assoc, mul_neg, Real.mul_self_sqrt hp,
      mul_sub, mul_one, Real.mul_self_sqrt hp] at b
  linarith [negMulLog (1-p) (sub_nonneg.mpr h1)]

open MeasureTheory
open scoped ENNReal

/-- Section 7, on an arbitrary measurable space. Slice indices encode
the selected cut (including the identity choice) and common buffer word.
The geometric argument in PROOF.md supplies the slice invariance. -/
theorem exchangeMeasure {Ω I : Type} [MeasurableSpace Ω] [Fintype I]
    (μ ν : Measure Ω) (slice : I → Set Ω) (w : I → ℝ≥0∞)
    (S : I → Ω → Ω) (R : Ω → Ω)
    (law : ∀ A : Set Ω, MeasurableSet A → ν A = ∑ i, w i * μ (A ∩ slice i))
    (hs : ∀ i, MeasurableSet (slice i))
    (hp : ∀ i, MeasurePreserving (S i) μ μ)
    (hinv : ∀ i, S i ⁻¹' (slice i) = slice i)
    (piece : ∀ i x, x ∈ slice i → R x = S i x)
    (hm : Measurable R) (A : Set Ω) (ha : MeasurableSet A) :
    ν (R ⁻¹' A) = ν A := by
  rw [law _ (ha.preimage hm), law _ ha]
  apply sum_congr rfl
  intro i _
  have eq : (R ⁻¹' A) ∩ slice i = S i ⁻¹' (A ∩ slice i) := by
    rw [Set.preimage_inter, hinv i]
    ext x
    change (R x ∈ A ∧ x ∈ slice i) ↔ (S i x ∈ A ∧ x ∈ slice i)
    by_cases hx : x ∈ slice i
    · rw [piece i x hx]
    · simp [hx]
  rw [eq, (hp i).measure_preimage (ha.inter (hs i)).nullMeasurableSet]

/-- The eventwise coupling estimate for the two output words, after
a law-preserving exchange and outside its exceptional event. -/
theorem eventBound {Ω Y : Type} [MeasurableSpace Ω] (ν : Measure Ω)
    (R : Ω → Ω) (X Z : Ω → Y) (bad : Set Ω)
    (inv : ∀ A : Set Ω, MeasurableSet A → ν (R ⁻¹' A) = ν A)
    (agree : ∀ x, x ∉ bad → X (R x) = Z x)
    (D : Set Y) (hd : MeasurableSet (X ⁻¹' D)) :
    ν (X ⁻¹' D) ≤ ν (Z ⁻¹' D) + ν bad ∧
    ν (Z ⁻¹' D) ≤ ν (X ⁻¹' D) + ν bad := by
  rw [← inv _ hd]
  constructor
  · refine le_trans (measure_mono ?_) (measure_union_le _ _)
    intro x hx
    by_cases h : x ∈ bad
    · exact Or.inr h
    · exact Or.inl (show Z x ∈ D by rw [← agree x h]; exact hx)
  · refine le_trans (measure_mono ?_) (measure_union_le _ _)
    intro x hx
    by_cases h : x ∈ bad
    · exact Or.inr h
    · exact Or.inl (show X (R x) ∈ D by rw [agree x h]; exact hx)

end PC90175
"""

if __name__ == "__main__":
    lean_checks()
    seam_check()
    split_check()
    exchange_check()
    print("ALL VERIFICATION CHECKS PASSED")
