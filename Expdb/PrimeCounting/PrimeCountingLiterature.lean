/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.PrimeCounting.PrimeCounting

/-!
# Literature theorems, error bounds, and Ω-results for prime-counting functions

This module formalizes the Prime Number Theorem, error-term bounds (Korobov–Vinogradov, Koch under
RH, Heath-Brown under pair-correlation, Table `prime-error-table`), Ingham's zero-free-to-PNT
reduction (`zero_free_to_pnt`) and Table `zero-free-pnt-table`, Turán's converse theorem, and the
Schmidt, Littlewood, and Grosswald `Ω`-results from the blueprint's Distribution of primes: long
ranges chapter (`chap:prime_counting_function`).
-/

@[expose] public section

open Asymptotics Complex Filter Topology

noncomputable section

namespace Expdb

/-! ## The Prime Number Theorem and equivalent formulations -/

/-- Blueprint Theorem `pnt-thm` (Prime Number Theorem):
`π(x) ~ x / log x` and `π(x) ~ li(x)` as `x → ∞`. -/
def PrimeNumberTheoremStatement : Prop :=
  (primeCountingReal ~[atTop] fun x : ℝ ↦ x / Real.log x) ∧
    (primeCountingReal ~[atTop] logarithmicIntegral)

/-- Because `li(x) ~ x / log x` holds unconditionally (`isEquivalent_logarithmicIntegral`),
`π(x) ~ x / log x` alone implies the full `PrimeNumberTheoremStatement`. -/
theorem primeNumberTheorem_of_x_div_log
    (h : primeCountingReal ~[atTop] fun x : ℝ ↦ x / Real.log x) :
    PrimeNumberTheoremStatement :=
  ⟨h, primeCountingReal_isEquivalent_iff_li.mp h⟩

/-- Blueprint Theorem `pnt-alt-thm` (alternative Chebyshev formulations of the PNT):
`ψ(x) ~ x` and `θ(x) ~ x` as `x → ∞`. -/
def PrimeNumberTheoremChebyshevStatement : Prop :=
  (chebyshevPsi ~[atTop] fun x : ℝ ↦ x) ∧
    (chebyshevTheta ~[atTop] fun x : ℝ ↦ x)

/-! ## Error bounds on `ψ(x)`, `θ(x)`, and `π(x)` -/

/-- The Korobov–Vinogradov error weight
`x exp(-A (log x)^{3/5} / (log log x)^{1/5})`. -/
def korobovVinogradovWeight (A x : ℝ) : ℝ :=
  x * Real.exp (-A * (Real.log x ^ (3 / 5 : ℝ) / Real.log (Real.log x) ^ (1 / 5 : ℝ)))

/-- Blueprint Theorem `korobov-vinogradov-pnt`: there exists `A > 0` such that `ψ(x) - x`,
`θ(x) - x`, and `π(x) - li(x)` are `O(x exp(-A (log x)^{3/5} / (log log x)^{1/5}))`. -/
def KorobovVinogradovPntStatement : Prop :=
  ∃ A : ℝ, 0 < A ∧
    ((fun x : ℝ ↦ chebyshevPsi x - x) =O[atTop] korobovVinogradovWeight A) ∧
    ((fun x : ℝ ↦ chebyshevTheta x - x) =O[atTop] korobovVinogradovWeight A) ∧
    ((fun x : ℝ ↦ primeCountingReal x - logarithmicIntegral x) =O[atTop]
      korobovVinogradovWeight A)

/-- Complete statement of Table `prime-error-table` (Chebyshev, Hadamard / de la Vallée Poussin,
de la Vallée Poussin 1899, Littlewood 1922, Korobov–Vinogradov 1958). -/
def PrimeErrorHistoricalTableStatement : Prop :=
  (∃ c₁ c₂ : ℝ, 0 < c₁ ∧ c₁ < 1 ∧ 1 < c₂ ∧
    ∀ᶠ x : ℝ in atTop,
      c₁ * (x / Real.log x) ≤ primeCountingReal x ∧
        primeCountingReal x ≤ c₂ * (x / Real.log x)) ∧
  (primeCountingReal ~[atTop] fun x : ℝ ↦ x / Real.log x) ∧
  (∃ A : ℝ, 0 < A ∧
    (fun x : ℝ ↦ primeCountingReal x - logarithmicIntegral x) =O[atTop]
      fun x : ℝ ↦ x * Real.exp (-A * Real.sqrt (Real.log x))) ∧
  (∃ A : ℝ, 0 < A ∧
    (fun x : ℝ ↦ primeCountingReal x - logarithmicIntegral x) =O[atTop]
      fun x : ℝ ↦ x * Real.exp (-A * Real.sqrt (Real.log x * Real.log (Real.log x)))) ∧
  (∃ A : ℝ, 0 < A ∧
    (fun x : ℝ ↦ primeCountingReal x - logarithmicIntegral x) =O[atTop]
      korobovVinogradovWeight A)

/-- Blueprint Theorem `koch-rh-pnt` (Koch 1901): under `RiemannHypothesis`,
`ψ(x) - x, θ(x) - x ≪ x^{1/2} (log x)²` and `π(x) - li(x) ≪ x^{1/2} log x`. -/
def KochRhPntStatement : Prop :=
  RiemannHypothesis →
    ((fun x : ℝ ↦ chebyshevPsi x - x) =O[atTop]
      fun x : ℝ ↦ x ^ (1 / 2 : ℝ) * Real.log x ^ 2) ∧
    ((fun x : ℝ ↦ chebyshevTheta x - x) =O[atTop]
      fun x : ℝ ↦ x ^ (1 / 2 : ℝ) * Real.log x ^ 2) ∧
    ((fun x : ℝ ↦ primeCountingReal x - logarithmicIntegral x) =O[atTop]
      fun x : ℝ ↦ x ^ (1 / 2 : ℝ) * Real.log x)

/-- Montgomery's pair-correlation sum `F_T(X)` hypothesis `F_T(X) = o(T² (log T)²)` used in
Heath-Brown's 1982 theorem (blueprint Theorem `hb-pair-corr-pnt`). -/
def ZeroPairCorrelationSmallStatement (zeroOrdinatesUpTo : ℝ → Finset ℝ) : Prop :=
  (∀ T : ℝ, ∀ γ ∈ zeroOrdinatesUpTo T,
    0 < γ ∧ γ ≤ T ∧ riemannZeta ((1 / 2 : ℂ) + (γ : ℂ) * I) = 0) →
  ∀ X : ℝ → ℝ,
    (fun T : ℝ ↦
      ∑ γ₁ ∈ zeroOrdinatesUpTo T, ∑ γ₂ ∈ zeroOrdinatesUpTo T,
        Complex.exp (2 * Real.pi * I * (((γ₁ - γ₂) * X T : ℝ) : ℂ)) /
          ((1 + (γ₁ - γ₂) ^ 2 / 4 : ℝ) : ℂ)) =o[atTop]
    fun T : ℝ ↦ T ^ 2 * Real.log T ^ 2

/-- Blueprint Theorem `hb-pair-corr-pnt` (Heath-Brown 1982, Gallagher–Mueller 1978): under RH and
weak pair-correlation `F_T(X) = o(T² (log T)²)`, `ψ(x) - x = o(x^{1/2} (log x)²)`. -/
def HeathBrownPairCorrelationPntStatement (zeroOrdinatesUpTo : ℝ → Finset ℝ) : Prop :=
  RiemannHypothesis → ZeroPairCorrelationSmallStatement zeroOrdinatesUpTo →
    (fun x : ℝ ↦ chebyshevPsi x - x) =o[atTop]
      fun x : ℝ ↦ x ^ (1 / 2 : ℝ) * Real.log x ^ 2

/-! ## Relation to zero-free regions of `ζ(s)` and Turán's converse -/

/-- Blueprint Lemma `zero_free_to_pnt` (Ingham): if `η : ℝ → ℝ` is positive and non-increasing on
`[1, ∞)` and `ζ(σ + i t) ≠ 0` whenever `t ≥ 1` and `σ ≥ 1 - η(t)`, then there exists `A > 0` such
that `ψ(x) - x ≪ x exp(-A ω_η(x))`. -/
def ZeroFreeToPntStatement : Prop :=
  ∀ η : ℝ → ℝ,
    (∀ t : ℝ, 1 ≤ t → 0 < η t) →
    AntitoneOn η (Set.Ici (1 : ℝ)) →
    IsZeroFreeRegion {s : ℂ | 1 ≤ s.im ∧ 1 - η s.im ≤ s.re} →
    ∃ A : ℝ, 0 < A ∧
      (fun x : ℝ ↦ chebyshevPsi x - x) =O[atTop]
        fun x : ℝ ↦ x * Real.exp (-A * zeroFreeOmega η x)

/-- Unconditional deduction of Row 1 of Table `zero-free-pnt-table`
(`ψ(x) - x ≪ x exp(-A' √(log x))`) from `ZeroFreeToPntStatement` applied to a classical zero-free
region `η(t) = c / max (log t) 1`. -/
theorem classicalPntError_of_zeroFreeToPnt
    (hzfr_to_pnt : ZeroFreeToPntStatement)
    {c : ℝ} (hc : 0 < c)
    (hregion : IsZeroFreeRegion {s : ℂ | 1 ≤ s.im ∧ 1 - c / max (Real.log s.im) 1 ≤ s.re}) :
    ∃ A' : ℝ, 0 < A' ∧
      (fun x : ℝ ↦ chebyshevPsi x - x) =O[atTop]
        fun x : ℝ ↦ x * Real.exp (-A' * Real.sqrt (Real.log x)) := by
  let η : ℝ → ℝ := fun t ↦ c / max (Real.log t) 1
  have hη_pos : ∀ t : ℝ, 1 ≤ t → 0 < η t := fun t _ ↦ by
    dsimp only [η]
    exact div_pos hc (lt_of_lt_of_le zero_lt_one (le_max_right _ _))
  have hη_anti : AntitoneOn η (Set.Ici (1 : ℝ)) := by
    intro t₁ ht₁ t₂ ht₂ h12
    dsimp only [η]
    have hm1 : 0 < max (Real.log t₁) 1 := lt_of_lt_of_le zero_lt_one (le_max_right _ _)
    have hle : max (Real.log t₁) 1 ≤ max (Real.log t₂) 1 :=
      max_le_max_right 1 (Real.log_le_log (lt_of_lt_of_le zero_lt_one ht₁) h12)
    exact div_le_div_of_nonneg_left hc.le hm1 hle
  obtain ⟨A, hApos, hO⟩ := hzfr_to_pnt η hη_pos hη_anti hregion
  refine ⟨A * Real.sqrt c, mul_pos hApos (Real.sqrt_pos.mpr hc), hO.trans ?_⟩
  apply Asymptotics.IsBigO.of_bound 1
  filter_upwards [eventually_ge_atTop (max 1 (Real.exp (1 / c)))] with x hx
  have hx1 : 1 ≤ x := (le_max_left _ _).trans hx
  have hxexp : Real.exp (1 / c) ≤ x := (le_max_right _ _).trans hx
  have hclog : 1 ≤ c * Real.log x := by
    have hlog_ge : 1 / c ≤ Real.log x := by
      rw [← Real.log_exp (1 / c)]
      exact Real.log_le_log (Real.exp_pos _) hxexp
    have := (div_le_iff₀ hc).mp hlog_ge
    linarith
  have homega := sqrt_mul_log_le_zeroFreeOmega_classical hc hx1 hclog
  rw [one_mul, Real.norm_eq_abs, Real.norm_eq_abs,
    abs_of_nonneg (mul_nonneg (zero_le_one.trans hx1) (Real.exp_pos _).le),
    abs_of_nonneg (mul_nonneg (zero_le_one.trans hx1) (Real.exp_pos _).le)]
  refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr ?_) (zero_le_one.trans hx1)
  rw [Real.sqrt_mul hc.le] at homega
  nlinarith

/-- Complete statement of all four rows of Table `zero-free-pnt-table`. -/
def ZeroFreePntTableStatement : Prop :=
  (∃ A : ℝ, 0 < A ∧
    (fun x : ℝ ↦ (chebyshevPsi x - x) / x) =O[atTop]
      fun x : ℝ ↦ Real.exp (-A * Real.sqrt (Real.log x))) ∧
  (∃ A : ℝ, 0 < A ∧
    (fun x : ℝ ↦ (chebyshevPsi x - x) / x) =O[atTop]
      fun x : ℝ ↦ Real.exp (-A * Real.sqrt (Real.log x * Real.log (Real.log x)))) ∧
  (∀ ε : ℝ, 0 < ε → ∃ A : ℝ, 0 < A ∧
    (fun x : ℝ ↦ (chebyshevPsi x - x) / x) =O[atTop]
      fun x : ℝ ↦ Real.exp (-A * Real.log x ^ ((4 / 7 : ℝ) - ε))) ∧
  (∃ A : ℝ, 0 < A ∧
    (fun x : ℝ ↦ (chebyshevPsi x - x) / x) =O[atTop]
      fun x : ℝ ↦ Real.exp (-A * (Real.log x ^ (3 / 5 : ℝ) / Real.log (Real.log x) ^ (1 / 5 : ℝ))))

/-- Blueprint Theorem `turan-converse-zfr` (Turán 1984, Theorem 40.1): a PNT error bound
`ψ(x) - x ≪ x exp(-A (log x)^{1/(1 + α)})` (`0 < α ≤ 1`) implies a zero-free region
`σ > 1 - A' / (log t)^α` for sufficiently large `t`. -/
def TuranConverseZeroFreeStatement : Prop :=
  ∀ α A : ℝ, 0 < α → α ≤ 1 → 0 < A →
    ((fun x : ℝ ↦ chebyshevPsi x - x) =O[atTop]
      fun x : ℝ ↦ x * Real.exp (-A * Real.log x ^ (1 / (1 + α)))) →
    ∃ A' T₀ : ℝ, 0 < A' ∧ 2 ≤ T₀ ∧
      IsZeroFreeRegion {s : ℂ | T₀ ≤ s.im ∧ 1 - A' / Real.log s.im ^ α < s.re}

/-! ## Omega results (Schmidt, Littlewood, Grosswald) -/

/-- Hardy–Littlewood `Ω`-relation `f(x) = Ω(g(x))` as `x → ∞`: there exists `c > 0` such that
`|f(x)| ≥ c g(x)` for arbitrarily large `x`. -/
def IsOmegaAtTop (f g : ℝ → ℝ) : Prop :=
  ∃ c : ℝ, 0 < c ∧ ∃ᶠ x : ℝ in atTop, c * g x ≤ |f x|

/-- Monotonicity of `IsOmegaAtTop` when `g₁ ≤ g₂` eventually (`c > 0`). -/
theorem IsOmegaAtTop.of_eventually_ge {f g₁ g₂ : ℝ → ℝ}
    (h : IsOmegaAtTop f g₂) (hge : ∀ᶠ x : ℝ in atTop, g₁ x ≤ g₂ x) :
    IsOmegaAtTop f g₁ := by
  obtain ⟨c, hc, hfreq⟩ := h
  refine ⟨c, hc, (hfreq.and_eventually hge).mono fun x ⟨hfx, hg⟩ ↦ ?_⟩
  exact (mul_le_mul_of_nonneg_left hg hc.le).trans hfx

/-- Blueprint Theorem `schmidt-omega` (Schmidt 1903): `ψ(x) - x = Ω(x^{1/2})`. -/
def SchmidtOmegaStatement : Prop :=
  IsOmegaAtTop (fun x : ℝ ↦ chebyshevPsi x - x) (fun x : ℝ ↦ x ^ (1 / 2 : ℝ))

/-- Blueprint Theorem `littlewood-omega` (Littlewood 1914): under `RiemannHypothesis`,
`|π(x) - li(x)| = Ω(x^{1/2} log log log x / log x)`. -/
def LittlewoodOmegaStatement : Prop :=
  RiemannHypothesis →
    IsOmegaAtTop (fun x : ℝ ↦ primeCountingReal x - logarithmicIntegral x)
      (fun x : ℝ ↦ x ^ (1 / 2 : ℝ) * Real.log (Real.log (Real.log x)) / Real.log x)

/-- Blueprint Theorem `grosswald-omega` (Grosswald 1965): if
`θ = sup {Re ρ : ζ(ρ) = 0} > 1 / 2`, then `ψ(x) - x = Ω(x^θ)`. -/
def GrosswaldOmegaStatement : Prop :=
  let θ : ℝ := sSup {σ : ℝ | ∃ ρ : ℂ, riemannZeta ρ = 0 ∧ ρ.re = σ}
  1 / 2 < θ → IsOmegaAtTop (fun x : ℝ ↦ chebyshevPsi x - x) (fun x : ℝ ↦ x ^ θ)

end Expdb

end
