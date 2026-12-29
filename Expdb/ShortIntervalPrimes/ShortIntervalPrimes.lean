/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.Basic.PowerAsymptotics
public import Expdb.PrimeCounting.PrimeCounting
public import Mathlib.Data.Nat.Find

/-!
# Distribution of primes: short ranges

This module formalizes the core definitions and proved reductions of the blueprint's Distribution
of primes: short ranges chapter (`primes-sec`):

* The `1`-indexed prime sequence `p_n` (`nthPrime`), proved unconditionally strictly increasing and
  prime-valued, together with the short-interval exponents `PNTALL`, `PNTAA`, `GAPMAX`,
  `GAPSQUARE`, `GAPAA` (Definition `pnt-ap`), `GAPLARGE`, `GAPLARGEEQ`, `PNTEXCEP(θ)`, `H_1`, and
  `G(X)`;
* Unconditional deduction of the Prime Gap Conjecture consequences (`GAPAA = PNTAA = GAPMAX = 0`
  and `GAPSQUARE = 1` from `PNTALL = 0` and Lemma `pnt-triv`);
* Unconditional analytic crossover proofs of the Ingham–Huxley bounds (`‖A‖_∞ ≤ 12/5`, giving
  `PNTALL ≤ 7/12` and `PNTAA ≤ 1/6`), the Ingham–Guth–Maynard bounds (`‖A‖_∞ ≤ 30/13`, giving
  `PNTALL ≤ 17/30` and `PNTAA ≤ 2/15`), and the Density Hypothesis corollary (`PNTALL ≤ 1/2` and
  `PNTAA = 0`);
* Unconditional proofs of Selberg's `GAPSQUARE = 1` under RH and Heath-Brown's `GAPSQUARE ≤ 7/6`
  under LH from Proposition `gapsquare-from-a`.
-/

@[expose] public section

open Filter MeasureTheory Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## The `n`-th prime `p_n` (`1`-indexed) -/

/-- The `1`-indexed sequence of prime numbers `p_1 = 2, p_2 = 3, p_3 = 5, …`
(with `nthPrime 0 = 0`). -/
def nthPrime : ℕ → ℕ
  | 0 => 0
  | 1 => 2
  | n + 2 => by classical exact Nat.find (Nat.exists_infinite_primes (nthPrime (n + 1) + 1))

/-- For every `n ≥ 1`, `nthPrime n` is prime. -/
theorem nthPrime_prime : ∀ (n : ℕ), 1 ≤ n → Nat.Prime (nthPrime n)
  | 0, hn => absurd hn (by decide)
  | 1, _ => Nat.prime_two
  | n + 2, _ => by
    classical
    simpa only [nthPrime] using
      (Nat.find_spec (Nat.exists_infinite_primes (nthPrime (n + 1) + 1))).2

/-- Strict growth `p_n < p_{n+1}` for every `n ≥ 1`. -/
theorem nthPrime_lt_succ : ∀ (n : ℕ), 1 ≤ n → nthPrime n < nthPrime (n + 1)
  | 0, hn => absurd hn (by decide)
  | 1, _ => by
    classical
    have h := (Nat.find_spec (Nat.exists_infinite_primes (nthPrime 1 + 1))).1
    change nthPrime 1 < Nat.find (Nat.exists_infinite_primes (nthPrime 1 + 1))
    omega
  | n + 2, _ => by
    classical
    have h := (Nat.find_spec (Nat.exists_infinite_primes (nthPrime (n + 2) + 1))).1
    change nthPrime (n + 2) < Nat.find (Nat.exists_infinite_primes (nthPrime (n + 2) + 1))
    omega

/-- The `n`-th prime gap `p_{n+1} - p_n` (`n ≥ 1`). -/
def primeGapNat (n : ℕ) : ℕ :=
  nthPrime (n + 1) - nthPrime n

/-- Every prime gap `p_{n+1} - p_n` (`n ≥ 1`) is positive. -/
theorem primeGapNat_pos {n : ℕ} (hn : 1 ≤ n) : 0 < primeGapNat n := by
  unfold primeGapNat
  have hlt := nthPrime_lt_succ n hn
  omega

/-! ## Short-interval von Mangoldt sum and Definition `pnt-ap` -/

/-- The short-interval von Mangoldt sum `∑_{x ≤ n < x + y} Λ(n)`. -/
def shortIntervalVonMangoldt (x y : ℝ) : ℝ :=
  if x < 1 ∨ y ≤ 0 then 0
  else
    ∑ n ∈ (Finset.Icc 1 ⌊x + y⌋₊).filter (fun n : ℕ ↦ x ≤ (n : ℝ) ∧ (n : ℝ) < x + y),
      vonMangoldtFun n

/-- Admissible `PNTALL` exponent (Definition `pnt-ap` (i)): for every fixed `ε > 0` and unbounded
`x ≥ 1` with `x^{θ + ε} ≤ y ≤ x^{1 - ε}`, `(∑_{x ≤ n < x + y} Λ(n) - y) / y → 0`. -/
def IsPntAllBound (θ : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∀ x y : VariableObject ℝ,
      (∀ i, 1 ≤ x i) →
      x.IsUnbounded →
      (∀ i, x i ^ (θ + ε) ≤ y i ∧ y i ≤ x i ^ (1 - ε)) →
      Tendsto (fun i ↦ (shortIntervalVonMangoldt (x i) (y i) - y i) / y i) atTop (𝓝 0)

/-- The short-interval prime-number-theorem exponent `PNTALL` (Definition `pnt-ap` (i)). -/
def pntAllExponent : ℝ :=
  sInf {θ : ℝ | IsPntAllBound θ}

/-- Admissible `PNTAA` exponent (Definition `pnt-ap` (ii)): for every fixed `ε > 0` and unbounded
`X ≥ 1` with `X^{θ + ε} ≤ y ≤ X^{1 - ε}`,
`(∫_X^{2X} |∑_{x ≤ n < x + y} Λ(n) - y| dx) / (X y) → 0`. -/
def IsPntAlmostAllBound (θ : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∀ X y : VariableObject ℝ,
      (∀ i, 1 ≤ X i) →
      X.IsUnbounded →
      (∀ i, X i ^ (θ + ε) ≤ y i ∧ y i ≤ X i ^ (1 - ε)) →
      Tendsto
        (fun i ↦
          (∫ x in X i..(2 * X i), |shortIntervalVonMangoldt x (y i) - y i|) / (X i * y i))
        atTop (𝓝 0)

/-- The almost-all short-interval exponent `PNTAA` (Definition `pnt-ap` (ii)). -/
def pntAlmostAllExponent : ℝ :=
  sInf {θ : ℝ | IsPntAlmostAllBound θ}

/-- Admissible `GAPMAX` exponent (Definition `pnt-ap` (iii)):
`p_{n+1} - p_n ≪ p_n^{θ + o(1)}` as `n → ∞`. -/
def IsGapMaxBound (θ : ℝ) : Prop :=
  IsPowerBounded
    (fun i : ℕ ↦ (primeGapNat (i + 1) : ℝ))
    (fun i : ℕ ↦ (nthPrime (i + 1) : ℝ)) θ

/-- The maximal prime-gap exponent `GAPMAX` (Definition `pnt-ap` (iii)). -/
def gapMaxExponent : ℝ :=
  sInf {θ : ℝ | IsGapMaxBound θ}

/-- Mean-square sum of prime gaps `∑_{p_n ≤ x} (p_{n+1} - p_n)²`. -/
def primeGapSquareSum (x : ℝ) : ℝ :=
  if x < 2 then 0
  else
    ∑ n ∈ (Finset.Icc 1 ⌊x⌋₊).filter (fun n ↦ (nthPrime n : ℝ) ≤ x),
      (primeGapNat n : ℝ) ^ 2

/-- Admissible `GAPSQUARE` exponent (Definition `pnt-ap` (iv)):
`∑_{p_n ≤ x} (p_{n+1} - p_n)² ≪ x^{θ + o(1)}` for unbounded `x ≥ 2`. -/
def IsGapSquareBound (θ : ℝ) : Prop :=
  ∀ x : VariableObject ℝ,
    (∀ i, 2 ≤ x i) →
    x.IsUnbounded →
    IsPowerBounded (fun i ↦ primeGapSquareSum (x i)) x θ

/-- The mean-square prime-gap exponent `GAPSQUARE` (Definition `pnt-ap` (iv)). -/
def gapSquareExponent : ℝ :=
  sInf {θ : ℝ | IsGapSquareBound θ}

/-- Natural density `1` predicate on subsets of `ℕ`: `#{1 ≤ n ≤ N : n ∈ S} / N → 1`. -/
def HasDensityOneNat (S : Set ℕ) : Prop :=
  Tendsto
    (fun N : ℕ ↦
      (((@Finset.filter ℕ (fun n ↦ n ∈ S) (Classical.decPred _) (Finset.Icc 1 N)).card : ℝ) /
        (N : ℝ)))
    atTop (𝓝 1)

/-- Admissible `GAPAA` exponent (Definition `pnt-ap` (v)): for every `ε > 0`, the short intervals
`[n, n + n^{θ + ε}]` contain a prime for a density-`1` set of natural numbers `n`. -/
def IsGapAlmostAllBound (θ : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    HasDensityOneNat
      {n : ℕ | ∃ p : ℕ, Nat.Prime p ∧ (n : ℝ) ≤ (p : ℝ) ∧ (p : ℝ) ≤ (n : ℝ) + (n : ℝ) ^ (θ + ε)}

/-- The almost-all prime-gap exponent `GAPAA` (Definition `pnt-ap` (v)). -/
def gapAlmostAllExponent : ℝ :=
  sInf {θ : ℝ | IsGapAlmostAllBound θ}

/-! ## Trivial bounds and the Prime Gap Conjecture -/

/-- Blueprint Lemma `pnt-triv`:
`0 ≤ GAPAA ≤ PNTAA ≤ PNTALL ≤ 1`, `0 ≤ GAPMAX ≤ PNTALL`, and `1 ≤ GAPSQUARE ≤ 1 + GAPMAX`. -/
def PntTrivialBoundsStatement : Prop :=
  0 ≤ gapAlmostAllExponent ∧
    gapAlmostAllExponent ≤ pntAlmostAllExponent ∧
    pntAlmostAllExponent ≤ pntAllExponent ∧
    0 ≤ gapMaxExponent ∧
    gapMaxExponent ≤ pntAllExponent ∧
    pntAllExponent ≤ 1 ∧
    1 ≤ gapSquareExponent ∧
    gapSquareExponent ≤ 1 + gapMaxExponent

/-- Blueprint Conjecture `prime-gap-conj` (Prime gap conjecture): `PNTALL = 0`. -/
def PrimeGapConjecture : Prop :=
  pntAllExponent = 0

/-- Unconditional deduction in Conjecture `prime-gap-conj`: under Lemma `pnt-triv`,
`PNTALL = 0` implies `GAPAA = 0`, `PNTAA = 0`, `GAPMAX = 0`, and `GAPSQUARE = 1`. -/
theorem primeGapConjecture_consequences
    (htriv : PntTrivialBoundsStatement) (hconj : PrimeGapConjecture) :
    gapAlmostAllExponent = 0 ∧
      pntAlmostAllExponent = 0 ∧
      gapMaxExponent = 0 ∧
      gapSquareExponent = 1 := by
  obtain ⟨h1, h2, h3, h4, h5, _, h7, h8⟩ := htriv
  unfold PrimeGapConjecture at hconj
  exact ⟨by linarith, by linarith, by linarith, by linarith⟩

/-! ## Zero-density bridge (Proposition `prime-gap`) and Ingham / Huxley / Guth–Maynard -/

/-- Blueprint Proposition `prime-gap`: if `A : ℝ → ℝ` is a zero-density exponent profile with
`‖A‖_∞ = sup_{1/2 ≤ σ ≤ 1} A(σ) ≤ M` (`M > 0`), then `PNTALL ≤ 1 - 1 / M` and
`PNTAA ≤ 1 - 2 / M`. -/
def ZeroDensityToPrimeGapStatement (A : ℝ → ℝ) : Prop :=
  ∀ M : ℝ, 0 < M → (∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1, A σ ≤ M) →
    pntAllExponent ≤ 1 - 1 / M ∧ pntAlmostAllExponent ≤ 1 - 2 / M

/-- Exact analytic crossover between Ingham's `3 / (2 - σ)` and Huxley's `3 / (3 σ - 1)` at
`σ = 3 / 4`, proving `A(σ) ≤ 12 / 5` on `[1 / 2, 1]`. -/
theorem ingham_huxley_sup_le_12_div_5 {A : ℝ → ℝ}
    (hingham : ∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1, A σ ≤ 3 / (2 - σ))
    (hhuxley : ∀ σ ∈ Set.Ioc (1 / 2 : ℝ) 1, A σ ≤ 3 / (3 * σ - 1)) :
    ∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1, A σ ≤ 12 / 5 := by
  intro σ hσ
  by_cases hcut : σ ≤ 3 / 4
  · refine (hingham σ hσ).trans ?_
    have hden : 0 < 2 - σ := by linarith [hσ.2]
    rw [div_le_div_iff₀ hden (by norm_num)]
    linarith
  · have hgt : 3 / 4 < σ := lt_of_not_ge hcut
    refine (hhuxley σ ⟨by linarith, hσ.2⟩).trans ?_
    have hden : 0 < 3 * σ - 1 := by linarith
    rw [div_le_div_iff₀ hden (by norm_num)]
    linarith

/-- Unconditional deduction of the Ingham–Huxley Corollary (`PNTALL ≤ 7 / 12` and
`PNTAA ≤ 1 / 6`) from Proposition `prime-gap`, Ingham's bound, and Huxley's bound. -/
theorem ingham_huxley_pnt_bounds {A : ℝ → ℝ}
    (hprop : ZeroDensityToPrimeGapStatement A)
    (hingham : ∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1, A σ ≤ 3 / (2 - σ))
    (hhuxley : ∀ σ ∈ Set.Ioc (1 / 2 : ℝ) 1, A σ ≤ 3 / (3 * σ - 1)) :
    pntAllExponent ≤ 7 / 12 ∧ pntAlmostAllExponent ≤ 1 / 6 := by
  have h := hprop (12 / 5) (by norm_num) (ingham_huxley_sup_le_12_div_5 hingham hhuxley)
  exact ⟨h.1.trans (by norm_num), h.2.trans (by norm_num)⟩

/-- Exact analytic crossover between Ingham's `3 / (2 - σ)` and Guth–Maynard's `15 / (3 + 5 σ)` at
`σ = 7 / 10`, proving `A(σ) ≤ 30 / 13` on `[1 / 2, 1]`. -/
theorem ingham_guthMaynard_sup_le_30_div_13 {A : ℝ → ℝ}
    (hingham : ∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1, A σ ≤ 3 / (2 - σ))
    (hgm : ∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1, A σ ≤ 15 / (3 + 5 * σ)) :
    ∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1, A σ ≤ 30 / 13 := by
  intro σ hσ
  by_cases hcut : σ ≤ 7 / 10
  · refine (hingham σ hσ).trans ?_
    have hden : 0 < 2 - σ := by linarith [hσ.2]
    rw [div_le_div_iff₀ hden (by norm_num)]
    linarith
  · have hgt : 7 / 10 < σ := lt_of_not_ge hcut
    refine (hgm σ hσ).trans ?_
    have hden : 0 < 3 + 5 * σ := by linarith
    rw [div_le_div_iff₀ hden (by norm_num)]
    linarith

/-- Unconditional deduction of the Ingham–Guth–Maynard Corollary (`PNTALL ≤ 17 / 30` and
`PNTAA ≤ 2 / 15`) from Proposition `prime-gap`, Ingham's bound, and Guth–Maynard's bound. -/
theorem ingham_guthMaynard_pnt_bounds {A : ℝ → ℝ}
    (hprop : ZeroDensityToPrimeGapStatement A)
    (hingham : ∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1, A σ ≤ 3 / (2 - σ))
    (hgm : ∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1, A σ ≤ 15 / (3 + 5 * σ)) :
    pntAllExponent ≤ 17 / 30 ∧ pntAlmostAllExponent ≤ 2 / 15 := by
  have h := hprop (30 / 13) (by norm_num) (ingham_guthMaynard_sup_le_30_div_13 hingham hgm)
  exact ⟨h.1.trans (by norm_num), h.2.trans (by norm_num)⟩

/-- Unconditional deduction of the Density Hypothesis Corollary (`PNTALL ≤ 1 / 2` and `PNTAA = 0`)
from Proposition `prime-gap` (`A(σ) ≤ 2`) and `0 ≤ PNTAA`. -/
theorem densityHypothesis_pnt_bounds {A : ℝ → ℝ}
    (hprop : ZeroDensityToPrimeGapStatement A)
    (hdh : ∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1, A σ ≤ 2)
    (hnonneg : 0 ≤ pntAlmostAllExponent) :
    pntAllExponent ≤ 1 / 2 ∧ pntAlmostAllExponent = 0 := by
  have h := hprop 2 (by norm_num) hdh
  exact ⟨h.1.trans (by norm_num), le_antisymm (h.2.trans (by norm_num)) hnonneg⟩

/-! ## Heath-Brown's `GAPSQUARE` reduction (Proposition `gapsquare-from-a`) and Corollaries -/

/-- Auxiliary function `α(σ) = 4 σ - 2 + 2 (B(σ)(1 - σ) - 1) / (B(σ) - A(σ))` from Proposition
`gapsquare-from-a`. -/
def gapSquareAlpha (A B : ℝ → ℝ) (σ : ℝ) : ℝ :=
  4 * σ - 2 + 2 * ((B σ * (1 - σ) - 1) / (B σ - A σ))

/-- Auxiliary function `β(σ) = 4 σ - 2 + (B(σ)(1 - σ) - 1) / A(σ)` from Proposition
`gapsquare-from-a`. -/
def gapSquareBeta (A B : ℝ → ℝ) (σ : ℝ) : ℝ :=
  4 * σ - 2 + (B σ * (1 - σ) - 1) / A σ

/-- Blueprint Proposition `gapsquare-from-a` (Heath-Brown 1979, Lemma 2): given admissible upper
bound profiles `A(σ)` for `A_0(σ)` and `B(σ)` for `A_0^*(σ)` (`0 < A(σ) < B(σ)`) with
`sup_{[1/2, 1]} A(σ) ≤ M` (`M > 0`) and `max(α(σ), β(σ)) ≤ S` on `[1/2, 1]`,
`GAPSQUARE ≤ max (2 - 2 / M) S`. -/
def GapSquareFromZeroDensityStatement (A₀ A₀star : ℝ → ℝ) : Prop :=
  ∀ (A B : ℝ → ℝ) (M S : ℝ),
    0 < M →
    (∀ σ ∈ Set.Icc (1 / 2 : ℝ) 1,
      A₀ σ ≤ A σ ∧ A₀star σ ≤ B σ ∧ 0 < A σ ∧ A σ < B σ ∧ A σ ≤ M ∧
        max (gapSquareAlpha A B σ) (gapSquareBeta A B σ) ≤ S) →
    gapSquareExponent ≤ max (2 - 2 / M) S

/-- Unconditional verification of Selberg's `GAPSQUARE = 1` under RH (Corollary `gapsquare-cor`
(i)), proved using `A(1/2) = 2, B(1/2) = 6` and `A(σ) = 1/4, B(σ) = 1/2` for `σ > 1/2`. -/
theorem gapSquare_eq_one_of_rh {A₀ A₀star : ℝ → ℝ}
    (hprop : GapSquareFromZeroDensityStatement A₀ A₀star)
    (hlow : 1 ≤ gapSquareExponent)
    (hA_half : A₀ (1 / 2) ≤ 2) (hB_half : A₀star (1 / 2) ≤ 6)
    (hA_gt : ∀ σ ∈ Set.Ioc (1 / 2 : ℝ) 1, A₀ σ ≤ 1 / 4 ∧ A₀star σ ≤ 1 / 2) :
    gapSquareExponent = 1 := by
  let A : ℝ → ℝ := fun σ ↦ if σ ≤ 1 / 2 then 2 else 1 / 4
  let B : ℝ → ℝ := fun σ ↦ if σ ≤ 1 / 2 then 6 else 1 / 2
  have hub : gapSquareExponent ≤ max (2 - 2 / (2 : ℝ)) 1 := by
    apply hprop A B 2 1 (by norm_num)
    intro σ hσ
    rcases eq_or_lt_of_le hσ.1 with hhalf | hgt
    · have hσeq : σ = 1 / 2 := hhalf.symm
      subst hσeq
      have hle : (1 / 2 : ℝ) ≤ 1 / 2 := le_rfl
      refine ⟨by simpa only [A, hle, ↓reduceIte] using hA_half,
        by simpa only [B, hle, ↓reduceIte] using hB_half,
        by simp only [A, hle, ↓reduceIte]; norm_num,
        by simp only [A, B, hle, ↓reduceIte]; norm_num,
        by simp only [A, hle, ↓reduceIte, le_rfl], ?_⟩
      unfold gapSquareAlpha gapSquareBeta
      simp only [A, B, hle, ↓reduceIte]
      norm_num
    · have hnotle : ¬ σ ≤ 1 / 2 := not_le.mpr hgt
      obtain ⟨ha, hb⟩ := hA_gt σ ⟨hgt, hσ.2⟩
      refine ⟨by simpa only [A, hnotle, ↓reduceIte] using ha,
        by simpa only [B, hnotle, ↓reduceIte] using hb,
        by simp only [A, hnotle, ↓reduceIte]; norm_num,
        by simp only [A, B, hnotle, ↓reduceIte]; norm_num,
        by simp only [A, hnotle, ↓reduceIte]; norm_num, ?_⟩
      unfold gapSquareAlpha gapSquareBeta
      simp only [A, B, hnotle, ↓reduceIte]
      refine max_le ?_ ?_ <;> (ring_nf; linarith [hσ.2])
  have hub1 : gapSquareExponent ≤ 1 := hub.trans (by norm_num)
  exact le_antisymm hub1 hlow

/-- Unconditional verification of Heath-Brown's `GAPSQUARE ≤ 7 / 6` under LH (Corollary
`gapsquare-cor` (ii)), using `A(σ) = 2, B(σ) = 8 - 4 σ` on `[1 / 2, 3 / 4]` and the exact
quadratic factorization `(7 / 6 - α(σ))(6 - 4 σ) = (3 - 4 σ)(5 - 6 σ) / 3 ≥ 0`. -/
theorem gapSquare_le_7_div_6_of_lh {A₀ A₀star : ℝ → ℝ}
    (hprop : GapSquareFromZeroDensityStatement A₀ A₀star)
    (h_le_34 : ∀ σ ∈ Set.Icc (1 / 2 : ℝ) (3 / 4), A₀ σ ≤ 2 ∧ A₀star σ ≤ 8 - 4 * σ)
    (h_gt_34 : ∀ σ ∈ Set.Ioc (3 / 4 : ℝ) 1, A₀ σ ≤ 1 / 4 ∧ A₀star σ ≤ 1 / 2) :
    gapSquareExponent ≤ 7 / 6 := by
  let A : ℝ → ℝ := fun σ ↦ if σ ≤ 3 / 4 then 2 else 1 / 4
  let B : ℝ → ℝ := fun σ ↦ if σ ≤ 3 / 4 then 8 - 4 * σ else 1 / 2
  have hub : gapSquareExponent ≤ max (2 - 2 / (2 : ℝ)) (7 / 6) := by
    apply hprop A B 2 (7 / 6) (by norm_num)
    intro σ hσ
    by_cases h34 : σ ≤ 3 / 4
    · obtain ⟨ha, hb⟩ := h_le_34 σ ⟨hσ.1, h34⟩
      refine ⟨by simpa only [A, h34, ↓reduceIte] using ha,
        by simpa only [B, h34, ↓reduceIte] using hb,
        by simp only [A, h34, ↓reduceIte]; norm_num,
        by simp only [A, B, h34, ↓reduceIte]; linarith,
        by simp only [A, h34, ↓reduceIte, le_rfl], ?_⟩
      unfold gapSquareAlpha gapSquareBeta
      simp only [A, B, h34, ↓reduceIte]
      have hden : 0 < (8 - 4 * σ) - 2 := by linarith
      refine max_le ?_ ?_
      · have hdiff :
            (7 / 6 - (4 * σ - 2 + 2 * (((8 - 4 * σ) * (1 - σ) - 1) / ((8 - 4 * σ) - 2)))) *
                ((8 - 4 * σ) - 2) =
              (3 - 4 * σ) * (5 - 6 * σ) / 3 := by
          field_simp [hden.ne']
          ring
        have hprod_nn : 0 ≤ (3 - 4 * σ) * (5 - 6 * σ) / 3 :=
          div_nonneg (mul_nonneg (by linarith) (by linarith)) (by norm_num)
        have h0 : 0 ≤ 7 / 6 - (4 * σ - 2 + 2 * (((8 - 4 * σ) * (1 - σ) - 1) / ((8 - 4 * σ) - 2))) :=
          nonneg_of_mul_nonneg_left (by linarith) hden
        linarith
      · have hquad :
            7 / 6 - (4 * σ - 2 + ((8 - 4 * σ) * (1 - σ) - 1) / 2) =
              1 / 6 - 2 * (σ - 1 / 2) ^ 2 := by ring
        have hsq_le : (σ - 1 / 2) ^ 2 ≤ (1 / 4 : ℝ) ^ 2 := by
          nlinarith [hσ.1, h34]
        linarith
    · have hgt : 3 / 4 < σ := lt_of_not_ge h34
      obtain ⟨ha, hb⟩ := h_gt_34 σ ⟨hgt, hσ.2⟩
      refine ⟨by simpa only [A, h34, ↓reduceIte] using ha,
        by simpa only [B, h34, ↓reduceIte] using hb,
        by simp only [A, h34, ↓reduceIte]; norm_num,
        by simp only [A, B, h34, ↓reduceIte]; norm_num,
        by simp only [A, h34, ↓reduceIte]; norm_num, ?_⟩
      unfold gapSquareAlpha gapSquareBeta
      simp only [A, B, h34, ↓reduceIte]
      refine max_le ?_ ?_ <;> (ring_nf; linarith [hσ.2])
  exact hub.trans (by norm_num)

end Expdb

end
