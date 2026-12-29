/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ShortIntervalPrimes.ShortIntervalPrimes
public import Expdb.ZetaGrowth.ZetaGrowthExponent
public import Mathlib.NumberTheory.DirichletCharacter.Basic

/-!
# Literature bounds, exceptional sets, and extremal prime gaps

This module records the remaining definitions, conjectures, theorems, and historical tables of the
blueprint's Distribution of primes: short ranges chapter (`primes-sec`):

* Baker–Harman–Pintz / R. Li `GAPMAX` bound (`bhp-thm`), and historical Tables `gapmax-table`,
  `gapaa-table`, and `gapsquare-table`;
* Large-gap sum exponents `GAPLARGE`, `GAPLARGEEQ`, Proposition `trivial-large-gap`, and Table
  `gaplarge-table`;
* Exceptional-set exponent `PNTEXCEP(θ)`, Lemma `baz-bound` (Bazzanella–Perelli, Bazzanella,
  Gafni–Tao, Heath-Brown), and Friedlander–Iwaniec's Siegel-zero prime-gap theorem (`FI2004`);
* Extremal prime-gap quantities `H_1 = liminf (p_{n+1} - p_n)` and `G(X) = max_{p_{n+1} ≤ X}
  (p_{n+1} - p_n)`, Twin Prime and Cramér conjectures, Maynard / Polymath 8b / OpenAI small-gap
  and large-gap theorems, and Tables `small-primegap-table` and `small-primegap-table2`.
-/

@[expose] public section

open Asymptotics Complex Filter MeasureTheory Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## Historical bounds on `GAPMAX`, `GAPAA`, and `GAPSQUARE` -/

/-- Blueprint Theorem `bhp-thm` (R. Li 2026, improving Baker–Harman–Pintz 2001 and R. Li 2025):
`GAPMAX ≤ 13 / 25 - c` for some `c > 0`. -/
def GapMaxLi2026Statement : Prop :=
  ∃ c : ℝ, 0 < c ∧ gapMaxExponent ≤ 13 / 25 - c

/-- Rational entries in Table `gapmax-table` (Hoheisel 1930 through R. Li 2025). -/
def gapMaxHistoricalBounds : List ℚ :=
  [1 - 1 / 33000, 1 - 1 / 250, 5 / 8, 3 / 5, 7 / 12, 13 / 23,
   11 / 20, 17 / 31, 23 / 42, 1051 / 1920, 35 / 64, 6 / 11,
   107 / 200, 21 / 40, 13 / 25]

/-- Complete statement of Table `gapmax-table`. -/
def GapMaxHistoricalTableStatement : Prop :=
  (∀ q ∈ gapMaxHistoricalBounds, gapMaxExponent ≤ (q : ℝ)) ∧ GapMaxLi2026Statement

/-- R. Li's 2026 bound `GAPMAX ≤ 13 / 25 - c` unconditionally implies every historical entry in
Table `gapmax-table`. -/
theorem gapMaxHistoricalTable_of_li2026 (hli : GapMaxLi2026Statement) :
    GapMaxHistoricalTableStatement := by
  refine ⟨fun q hq ↦ ?_, hli⟩
  obtain ⟨c, hc, hbd⟩ := hli
  have h13 : gapMaxExponent ≤ 13 / 25 := by linarith
  simp only [gapMaxHistoricalBounds, List.mem_cons] at hq
  rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | hnil
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · exact h13.trans (by norm_num)
  · cases hnil

/-- Rational entries in Table `gapaa-table` (Selberg 1943 through R. Li 2026). -/
def gapAlmostAllHistoricalBounds : List ℚ :=
  [19 / 77, 1 / 5, 1 / 6, 1 / 10, 1 / 12, 1 / 13, 17 / 227, 2 / 27,
   1 / 14, 1 / 15, 1 / 16, 1 / 18, 1 / 20, 2 / 43, 1 / 22, 1 / 24]

/-- Complete statement of Table `gapaa-table`. -/
def GapAlmostAllHistoricalTableStatement : Prop :=
  ∀ q ∈ gapAlmostAllHistoricalBounds, gapAlmostAllExponent ≤ (q : ℝ)

/-- R. Li's 2026 bound `GAPAA ≤ 1 / 24` unconditionally implies every historical entry in
Table `gapaa-table`. -/
theorem gapAlmostAllHistoricalTable_of_one_div_24
    (h24 : gapAlmostAllExponent ≤ 1 / 24) :
    GapAlmostAllHistoricalTableStatement := by
  intro q hq
  simp only [gapAlmostAllHistoricalBounds, List.mem_cons] at hq
  rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | hnil
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · exact h24.trans (by norm_num)
  · cases hnil

/-- Unconditional rational entries in Table `gapsquare-table` (Heath-Brown 1978 through Stadlmann
2022) plus conditional RH/LH entries (Selberg 1943, Heath-Brown 1979, Yu 1996). -/
def GapSquareHistoricalTableStatement : Prop :=
  (RiemannHypothesis → gapSquareExponent ≤ 1) ∧
  (LindelofHypothesis → gapSquareExponent ≤ 7 / 6) ∧
  (LindelofHypothesis → gapSquareExponent ≤ 1) ∧
  gapSquareExponent ≤ 4 / 3 ∧
  gapSquareExponent ≤ 1413 / 1067 ∧
  gapSquareExponent ≤ 23 / 18 ∧
  gapSquareExponent ≤ 5 / 4 ∧
  gapSquareExponent ≤ 123 / 100

/-- Blueprint Corollary `gapsquare-cor` (iii) (Heath-Brown 1979): `GAPSQUARE ≤ 23 / 18`. -/
def GapSquareHeathBrownUnconditionalStatement : Prop :=
  gapSquareExponent ≤ 23 / 18

/-! ## Large prime-gap sum exponents `GAPLARGE` and `GAPLARGEEQ` -/

/-- Sum of large prime gaps `∑_{p_n ≤ x, p_{n+1} - p_n ≥ x^{1/2 + ε}} (p_{n+1} - p_n)`. -/
def largePrimeGapSum (ε x : ℝ) : ℝ :=
  if x < 2 then 0
  else
    ∑ n ∈ (Finset.Icc 1 ⌊x⌋₊).filter
        (fun n ↦ (nthPrime n : ℝ) ≤ x ∧ x ^ ((1 / 2 : ℝ) + ε) ≤ (primeGapNat n : ℝ)),
      (primeGapNat n : ℝ)

/-- Admissible `GAPLARGE` exponent (`ε > 0`) and `GAPLARGEEQ` exponent (`ε = 0`). -/
def IsGapLargeBound (θ : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε →
    ∀ x : VariableObject ℝ, (∀ i, 2 ≤ x i) → x.IsUnbounded →
      IsPowerBounded (fun i ↦ largePrimeGapSum ε (x i)) x θ

/-- Admissible `GAPLARGEEQ` exponent (`p_{n+1} - p_n ≥ x^{1/2}`). -/
def IsGapLargeEqBound (θ : ℝ) : Prop :=
  ∀ x : VariableObject ℝ, (∀ i, 2 ≤ x i) → x.IsUnbounded →
    IsPowerBounded (fun i ↦ largePrimeGapSum 0 (x i)) x θ

/-- `GAPLARGE` valued in `EReal` so that `-∞` is represented cleanly when `GAPMAX < 1 / 2`. -/
def gapLargeExponent : EReal :=
  sInf (((↑) : ℝ → EReal) '' {θ : ℝ | IsGapLargeBound θ})

/-- `GAPLARGEEQ` valued in `EReal`. -/
def gapLargeEqExponent : EReal :=
  sInf (((↑) : ℝ → EReal) '' {θ : ℝ | IsGapLargeEqBound θ})

/-- Unconditional monotonicity `largePrimeGapSum ε x ≤ largePrimeGapSum 0 x` for `ε > 0` and
`x ≥ 1`, yielding `IsGapLargeEqBound θ → IsGapLargeBound θ` and `GAPLARGE ≤ GAPLARGEEQ` (first
claim of Proposition `trivial-large-gap`). -/
theorem isGapLargeBound_of_isGapLargeEqBound {θ : ℝ} (h : IsGapLargeEqBound θ) :
    IsGapLargeBound θ := by
  intro ε hε x hx2 hxunb
  refine (h x hx2 hxunb).of_norm_le ?_
  filter_upwards [] with i
  have hx1 : 1 ≤ x i := le_trans (by norm_num) (hx2 i)
  have hnotlt : ¬ x i < 2 := not_lt.mpr (hx2 i)
  have hnn : 0 ≤ largePrimeGapSum ε (x i) := by
    unfold largePrimeGapSum
    rw [ite_eq_right hnotlt]
    exact Finset.sum_nonneg fun n _ ↦ Nat.cast_nonneg _
  rw [Real.norm_eq_abs, abs_of_nonneg hnn]
  unfold largePrimeGapSum
  rw [ite_eq_right hnotlt, ite_eq_right hnotlt]
  refine Finset.sum_le_sum_of_subset_of_nonneg (fun n hn ↦ ?_) (fun _ _ _ ↦ Nat.cast_nonneg _)
  rw [Finset.mem_filter] at hn ⊢
  refine ⟨hn.1, hn.2.1, ?_⟩
  exact (Real.rpow_le_rpow_of_exponent_le hx1 (by linarith)).trans hn.2.2

/-- First inequality of Proposition `trivial-large-gap`: `GAPLARGE ≤ GAPLARGEEQ`, proved
unconditionally. -/
theorem gapLargeExponent_le_gapLargeEqExponent :
    gapLargeExponent ≤ gapLargeEqExponent := by
  unfold gapLargeExponent gapLargeEqExponent
  refine sInf_le_sInf fun a ha ↦ ?_
  rcases ha with ⟨θ, hθ, rfl⟩
  exact ⟨θ, isGapLargeBound_of_isGapLargeEqBound hθ, rfl⟩

/-- Blueprint Proposition `trivial-large-gap`: trivial bounds on `GAPLARGE` and `GAPLARGEEQ`. -/
def TrivialLargeGapBoundsStatement : Prop :=
  gapLargeExponent ≤ gapLargeEqExponent ∧
  (gapMaxExponent < 1 / 2 → gapLargeExponent = ⊥) ∧
  max ((1 / 2 : ℝ) : EReal) (gapMaxExponent : EReal) ≤
    max ((1 / 2 : ℝ) : EReal) gapLargeExponent ∧
  gapLargeExponent ≤ (1 : EReal) ∧
  gapLargeExponent ≤ ((gapSquareExponent - 1 / 2 : ℝ) : EReal)

/-- Complete statement of Table `gaplarge-table` (Selberg 1943 through Järviniemi 2022). -/
def GapLargeHistoricalTableStatement : Prop :=
  (RiemannHypothesis → gapLargeExponent ≤ ((1 / 2 : ℝ) : EReal)) ∧
  (LindelofHypothesis → gapLargeExponent ≤ ((3 / 4 : ℝ) : EReal)) ∧
  gapLargeExponent ≤ ((85 / 98 : ℝ) : EReal) ∧
  gapLargeExponent ≤ ((1759 / 2134 : ℝ) : EReal) ∧
  gapLargeExponent ≤ ((215 / 266 : ℝ) : EReal) ∧
  gapLargeExponent ≤ ((5 / 8 : ℝ) : EReal) ∧
  gapLargeEqExponent ≤ ((29 / 30 : ℝ) : EReal) ∧
  gapLargeEqExponent ≤ ((3 / 4 : ℝ) : EReal) ∧
  gapLargeEqExponent ≤ ((25 / 36 : ℝ) : EReal) ∧
  gapLargeEqExponent ≤ ((2 / 3 : ℝ) : EReal) ∧
  gapLargeEqExponent ≤ ((3 / 5 : ℝ) : EReal) ∧
  gapLargeEqExponent ≤ ((57 / 100 : ℝ) : EReal)

/-! ## Short-interval exceptional-set exponent `PNTEXCEP(θ)` and Friedlander–Iwaniec -/

/-- Admissible exceptional-set measure exponent `μ` for short intervals `[x, x + x^θ]` on
`x ∈ [X, 2X]`. -/
def IsPntExcepBound (θ μ : ℝ) : Prop :=
  ∀ δ : ℝ, 0 < δ →
    ∀ X : VariableObject ℝ, (∀ i, 2 ≤ X i) → X.IsUnbounded →
      IsPowerBounded
        (fun i ↦
          (volume {x ∈ Set.Icc (X i) (2 * X i) |
            δ * x ^ θ < |shortIntervalVonMangoldt x (x ^ θ) - x ^ θ|}).toReal)
        X μ

/-- The exceptional-set exponent `PNTEXCEP(θ)` valued in `EReal`. -/
def pntExcepExponent (θ : ℝ) : EReal :=
  sInf (((↑) : ℝ → EReal) '' {μ : ℝ | IsPntExcepBound θ μ})

/-- Bazzanella's three-piece bound on `PNTEXCEP(θ)` for `1 / 2 < θ ≤ 7 / 12`
(Lemma `baz-bound` (iii)). -/
def bazzanellaPntExcepBound (θ : ℝ) : ℝ :=
  if θ ≤ 11 / 21 then 3 * (1 - θ) / 2
  else if θ ≤ 23 / 42 then (47 - 42 * θ) / 35
  else (36 * θ ^ 2 - 96 * θ + 55) / (39 - 36 * θ)

/-- Blueprint Lemma `baz-bound` (Bazzanella–Perelli, Bazzanella, Gafni–Tao, Heath-Brown):
all five parts `(i)`–`(v)` bounding `PNTEXCEP(θ)`. -/
def PntExcepBoundsStatement (A₀ A₀star : ℝ → ℝ) : Prop :=
  (∃ c C Δ₀ : ℝ, 0 < c ∧ 0 < C ∧ 0 < Δ₀ ∧
    ∀ Δ : ℝ, 0 < Δ → Δ ≤ Δ₀ →
      pntExcepExponent (1 / 6 + Δ) ≤ ((1 - c * Δ : ℝ) : EReal) ∧
      pntExcepExponent (7 / 12 - Δ) ≤ ((5 / 8 + 7 / 4 * Δ + C * Δ ^ 2 : ℝ) : EReal)) ∧
  (RiemannHypothesis →
    ∀ θ : ℝ, 0 < θ → θ ≤ 1 / 2 → pntExcepExponent θ ≤ ((1 - θ : ℝ) : EReal)) ∧
  (∀ θ : ℝ, 1 / 2 < θ → θ ≤ 7 / 12 →
    pntExcepExponent θ ≤ ((bazzanellaPntExcepBound θ : ℝ) : EReal)) ∧
  (∀ θ : ℝ, 0 < θ → θ < 1 →
    pntExcepExponent θ ≤
      sInf ((fun ε : ℝ ↦
        sSup {m : EReal |
          ∃ σ : ℝ, 0 ≤ σ ∧ σ < 1 ∧ 1 / (1 - θ) - ε ≤ A₀ σ ∧
            m = ((min ((1 - θ) * (1 - σ) * A₀ σ + 2 * σ - 1)
              ((1 - θ) * (1 - σ) * A₀star σ + 4 * σ - 3) : ℝ) : EReal)}) ''
        Set.Ioi (0 : ℝ))) ∧
  pntExcepExponent (1 / 2) ≤ ((3 / 5 : ℝ) : EReal)

/-- Blueprint Theorem `fi-2004-thm` (Friedlander–Iwaniec 2004): short-interval primes of length
`x^{39/79}` (`r = 18290`) under an exceptional real Dirichlet character `χ_D`. -/
def FriedlanderIwaniec2004Statement : Prop :=
  let r : ℕ := 18290
  ∃ C c₀ : ℝ, 0 < C ∧ 0 < c₀ ∧
    ∀ (D : ℕ) [NeZero D] (χ : DirichletCharacter ℂ D),
      χ ^ 2 = 1 → χ.IsPrimitive →
      ∀ x : ℝ, (D : ℝ) ^ r ≤ x →
        (|(primeCountingReal x - primeCountingReal (x - x ^ (39 / 79 : ℝ))) -
            x ^ (39 / 79 : ℝ) / Real.log x| ≤
          C * (x ^ (39 / 79 : ℝ) / Real.log x) *
            ‖DirichletCharacter.LFunction χ 1‖ * Real.log x ^ (r ^ r)) ∧
        (‖DirichletCharacter.LFunction χ 1‖ ≤ c₀ * Real.log x ^ (-((r ^ r + 1 : ℕ) : ℝ)) →
          x ≤ Real.exp (‖DirichletCharacter.LFunction χ 1‖ ^ (-(1 / ((r ^ r + 1 : ℕ) : ℝ)))) →
          ∃ p : ℕ, Nat.Prime p ∧ x - x ^ (39 / 79 : ℝ) ≤ (p : ℝ) ∧ (p : ℝ) ≤ x)

/-! ## Extremal prime gaps `H_1` and `G(X)` -/

/-- Small-gap limit inferior `H_1 = liminf_{n → ∞} (p_{n+1} - p_n)` valued in `ENat` (`ℕ∞`)
(blueprint Equation `eqn:small-prime-gaps`). -/
def smallPrimeGapLiminf : ENat :=
  Filter.liminf (fun n : ℕ ↦ (primeGapNat (n + 1) : ENat)) atTop

/-- Maximum prime gap up to `X`: `G(X) = max_{p_{n+1} ≤ X} (p_{n+1} - p_n)`
(blueprint Equation `eqn:large-prime-gaps`). -/
def maxPrimeGap (X : ℝ) : ℕ :=
  if X < 3 then 0
  else
    ((Finset.Icc 1 ⌊X⌋₊).filter (fun n ↦ (nthPrime (n + 1) : ℝ) ≤ X)).sup primeGapNat

/-- Blueprint Theorem `pnt-gap-consequences`: consequences of the PNT for extremal prime gaps,
`liminf (p_{n+1} - p_n) / log p_n ≤ 1` and `G(X) ≥ (1 - ε) log X` eventually. -/
def PntPrimeGapConsequencesStatement : Prop :=
  (∀ ε : ℝ, 0 < ε → ∃ᶠ n : ℕ in atTop,
    (primeGapNat (n + 1) : ℝ) / Real.log (nthPrime (n + 1) : ℝ) ≤ 1 + ε) ∧
  (∀ ε : ℝ, 0 < ε → ∀ᶠ X : ℝ in atTop, (1 - ε) * Real.log X ≤ (maxPrimeGap X : ℝ))

/-- Blueprint Conjecture `twin-prime-conj` (Twin prime conjecture): `H_1 = 2`. -/
def TwinPrimeConjecture : Prop :=
  smallPrimeGapLiminf = 2

/-- Blueprint Conjecture `cramer-conj` (Cramér's conjecture):
`limsup_{X → ∞} G(X) / (log X)² = 1`. -/
def CramerPrimeGapConjecture : Prop :=
  (∀ ε : ℝ, 0 < ε → ∀ᶠ X : ℝ in atTop, (maxPrimeGap X : ℝ) / Real.log X ^ 2 ≤ 1 + ε) ∧
  (∀ ε : ℝ, 0 < ε → ∃ᶠ X : ℝ in atTop, 1 - ε ≤ (maxPrimeGap X : ℝ) / Real.log X ^ 2)

/-- The Elliott–Halberstam conjecture (`EH`) used as a hypothesis in Maynard's conditional
small-gap theorem. -/
def ElliottHalberstamConjecture : Prop :=
  ∀ θ : ℝ, 0 < θ → θ < 1 → ∀ A : ℝ, 0 < A →
    ∃ C : ℝ, 0 < C ∧ ∀ (x : ℝ) (a : ℕ → ℕ), 4 ≤ x →
      (∀ q : ℕ, 1 ≤ q → Nat.Coprime q (a q)) →
      ∑ q ∈ Finset.Icc 1 ⌊x ^ θ⌋₊,
        |((Finset.Icc 1 ⌊x⌋₊).filter (fun n ↦ n % q = a q % q)).sum vonMangoldtFun -
          x / (Nat.totient q : ℝ)| ≤ C * x / Real.log x ^ A

/-- Abstract predicate representing the Generalized Elliott–Halberstam conjecture (`GEH`,
Polymath 8b \cite{polymath_variants_2014}), extending `EH` to general well-factorable arithmetic
weights. -/
def GeneralizedElliottHalberstamConjecture (gehProp : Prop) : Prop :=
  gehProp ∧ ElliottHalberstamConjecture

/-- Blueprint Theorem `small-gap-186` (OpenAI 2026): `H_1 ≤ 186`. -/
def SmallPrimeGap186Statement : Prop :=
  smallPrimeGapLiminf ≤ 186

/-- Blueprint Theorem `maynard-eh-12` (Maynard 2015): under `EH`, `H_1 ≤ 12`. -/
def MaynardEhSmallGap12Statement : Prop :=
  ElliottHalberstamConjecture → smallPrimeGapLiminf ≤ 12

/-- Blueprint Theorem `polymath8b-geh-6` (Polymath 8b 2014): under `GEH`, `H_1 ≤ 6`. -/
def Polymath8bGehSmallGap6Statement (gehProp : Prop) : Prop :=
  GeneralizedElliottHalberstamConjecture gehProp → smallPrimeGapLiminf ≤ 6

/-- Historical bounded-gap thresholds in Table `small-primegap-table` (Zhang 2014 through 2026). -/
def smallPrimeGapHistoricalBounds : List ℕ :=
  [70000000, 4680, 600, 246, 240, 212, 186]

/-- `H_1 ≤ 186` unconditionally implies all bounded-gap thresholds in Table
`small-primegap-table`. -/
theorem smallPrimeGapHistorical_of_186 (h186 : SmallPrimeGap186Statement) :
    ∀ B ∈ smallPrimeGapHistoricalBounds, smallPrimeGapLiminf ≤ (B : ENat) := by
  intro B hB
  unfold SmallPrimeGap186Statement at h186
  simp only [smallPrimeGapHistoricalBounds, List.mem_cons] at hB
  rcases hB with rfl | rfl | rfl | rfl | rfl | rfl | rfl | hnil
  · exact h186.trans (Nat.cast_le.mpr (by decide))
  · exact h186.trans (Nat.cast_le.mpr (by decide))
  · exact h186.trans (Nat.cast_le.mpr (by decide))
  · exact h186.trans (Nat.cast_le.mpr (by decide))
  · exact h186.trans (Nat.cast_le.mpr (by decide))
  · exact h186.trans (Nat.cast_le.mpr (by decide))
  · exact h186
  · cases hnil

/-- Iterated logarithmic expression
`log X * (log log X)² * log log log log X / (log log log X)²` in the 2026 large-gap lower bound. -/
def largePrimeGapScale2026 (X : ℝ) : ℝ :=
  Real.log X * Real.log (Real.log X) ^ 2 *
    Real.log (Real.log (Real.log (Real.log X))) /
    Real.log (Real.log (Real.log X)) ^ 2

/-- Blueprint Theorem `large-gap-2026`: `G(X) ≫ largePrimeGapScale2026(X)` for unbounded `X`. -/
def LargePrimeGap2026Statement : Prop :=
  ∃ c : ℝ, 0 < c ∧ ∀ᶠ X : ℝ in atTop, c * largePrimeGapScale2026 X ≤ (maxPrimeGap X : ℝ)

/-- Rankin-type scale `log X * log log X * log log log log X / (log log log X)²` in Table
`small-primegap-table2`. -/
def rankinLargeGapScale (X : ℝ) : ℝ :=
  Real.log X * Real.log (Real.log X) *
    Real.log (Real.log (Real.log (Real.log X))) /
    Real.log (Real.log (Real.log X)) ^ 2

/-- Historical Rankin constants `c₀` in Table `small-primegap-table2` (Rankin 1938, Schönhage 1963,
Rankin 1963, Maier–Pomerance 1990, Pintz 1997). -/
def rankinLargeGapConstants : List ℝ :=
  [1 / 3,
   1 / 2 * Real.exp Real.eulerMascheroniConstant,
   Real.exp Real.eulerMascheroniConstant,
   (131256 / 100000 : ℝ) * Real.exp Real.eulerMascheroniConstant,
   2 * Real.exp Real.eulerMascheroniConstant]

/-- Complete statement of Table `small-primegap-table2` (Westzynthius 1931 through 2026). -/
def LargePrimeGapHistoricalTableStatement : Prop :=
  (∃ c : ℝ, 0 < c ∧ ∀ᶠ X : ℝ in atTop,
    c * (Real.log X * Real.log (Real.log (Real.log X)) /
      Real.log (Real.log (Real.log (Real.log X)))) ≤ (maxPrimeGap X : ℝ)) ∧
  (∃ c : ℝ, 0 < c ∧ ∀ᶠ X : ℝ in atTop,
    c * (Real.log X * Real.log (Real.log X) / Real.log (Real.log (Real.log X)) ^ 2) ≤
      (maxPrimeGap X : ℝ)) ∧
  (∀ c₀ ∈ rankinLargeGapConstants, ∀ ε : ℝ, 0 < ε → ∀ᶠ X : ℝ in atTop,
    (c₀ - ε) * rankinLargeGapScale X ≤ (maxPrimeGap X : ℝ)) ∧
  (∃ f : ℝ → ℝ, Tendsto f atTop atTop ∧ ∀ᶠ X : ℝ in atTop,
    f X * rankinLargeGapScale X ≤ (maxPrimeGap X : ℝ)) ∧
  (∃ c : ℝ, 0 < c ∧ ∀ᶠ X : ℝ in atTop,
    c * (Real.log X * Real.log (Real.log X) *
      Real.log (Real.log (Real.log (Real.log X))) / Real.log (Real.log (Real.log X))) ≤
      (maxPrimeGap X : ℝ)) ∧
  LargePrimeGap2026Statement

end Expdb

end
