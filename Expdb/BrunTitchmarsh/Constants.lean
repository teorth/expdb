/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.Basic.PowerAsymptotics
public import Expdb.BrunTitchmarsh.SelbergSieve
public import Mathlib.NumberTheory.DirichletCharacter.Basic

/-!
# Asymptotic constants for primes in arithmetic progressions and short intervals

This module formalizes the asymptotic constants and baseline bounds from the blueprint's
Brun–Titchmarsh type theorems chapter (`brun-titchmarsh-chapter`):

- `Expdb.brunTitchmarshConstant`: `C_θ` (blueprint Definition `bt-ctheta-def`), together with
  well-definedness (`Expdb.isLeast_brunTitchmarshConstant`) and the Selberg / Montgomery–Vaughan /
  van Lint–Richert bound `C_θ ≤ 2 / (1 - θ)` (`Expdb.brunTitchmarshConstant_le_two_div_one_sub`).
- `Expdb.shortIntervalPrimeConstant`: `C'_θ` (blueprint Definition `bt-ctheta-prime-def`), together
  with well-definedness (`Expdb.isLeast_shortIntervalPrimeConstant`) and the Montgomery–Vaughan
  bound `C'_θ ≤ 2 / θ` (`Expdb.shortIntervalPrimeConstant_le_two_div`).
- `Expdb.characterSumExponent`: the character-sum exponent `θ_char`
  (blueprint Definition `bt-theta-char-def`).
- `Expdb.linnikConstant`: Linnik's constant `L` (blueprint Definition `linnik-constant-def`).
-/

@[expose] public section

open Filter Topology
open scoped Expdb

noncomputable section

namespace Expdb

/-! ## The Brun–Titchmarsh constant `C_θ` -/

/-- Admissibility of `C ≥ 0` as an asymptotic upper-bound constant for `π(x; q, a)` at polynomial
scale `q = x ^ (θ + o(1))` (blueprint Definition `bt-ctheta-def`). -/
def IsBrunTitchmarshConstantBound (θ C : ℝ) : Prop :=
  0 ≤ C ∧
    ∀ (x : VariableObject ℝ) (q : VariableObject ℕ) (a : VariableObject ℤ),
      (∀ i, 2 ≤ x i) →
      x.IsUnbounded →
      (∀ i, 0 < q i) →
      IsPowerAsymptotic (fun i ↦ (q i : ℝ)) x θ →
      (∀ i, Int.gcd (a i) (q i : ℤ) = 1) →
      ∀ ε : ℝ, 0 < ε →
        ∀ᶠ i in atTop,
          (primeCountingAP (x i) (q i : ℤ) (a i) : ℝ) ≤
            (C + ε) * x i / ((Nat.totient (q i) : ℝ) * Real.log (x i))

/-- The set of admissible Brun–Titchmarsh constants at exponent `θ`. -/
def brunTitchmarshConstantBounds (θ : ℝ) : Set ℝ :=
  {C : ℝ | IsBrunTitchmarshConstantBound θ C}

/-- The Brun–Titchmarsh constant `C_θ` (blueprint Definition `bt-ctheta-def`). -/
def brunTitchmarshConstant (θ : ℝ) : ℝ :=
  sInf (brunTitchmarshConstantBounds θ)

/-- Every admissible bound for `C_θ` is upward-closed. -/
theorem IsBrunTitchmarshConstantBound.mono {θ C₁ C₂ : ℝ}
    (h : IsBrunTitchmarshConstantBound θ C₁) (hle : C₁ ≤ C₂) :
    IsBrunTitchmarshConstantBound θ C₂ := by
  refine ⟨h.1.trans hle, fun x q a hx hunb hq hpow hcop ε hε ↦ ?_⟩
  filter_upwards [h.2 x q a hx hunb hq hpow hcop ε hε] with i hi
  have hx_pos : 0 ≤ x i := by linarith [hx i]
  have hden_pos : 0 ≤ (Nat.totient (q i) : ℝ) * Real.log (x i) :=
    mul_nonneg (by positivity) (Real.log_nonneg (by linarith [hx i]))
  refine hi.trans (div_le_div_of_nonneg_right ?_ hden_pos)
  exact mul_le_mul_of_nonneg_right (by linarith) hx_pos

/-- The set of admissible Brun–Titchmarsh constants is bounded below by `0`. -/
theorem bddBelow_brunTitchmarshConstantBounds (θ : ℝ) :
    BddBelow (brunTitchmarshConstantBounds θ) :=
  ⟨0, fun _ h ↦ h.1⟩

/-- The set of admissible Brun–Titchmarsh constants is closed. -/
theorem isClosed_brunTitchmarshConstantBounds (θ : ℝ) :
    IsClosed (brunTitchmarshConstantBounds θ) := by
  rw [← closure_subset_iff_isClosed]
  intro C hC
  have hC0 : 0 ≤ C := by
    have hsub : closure (brunTitchmarshConstantBounds θ) ⊆ Set.Ici (0 : ℝ) :=
      isClosed_Ici.closure_subset_iff.mpr fun _ h ↦ h.1
    exact hsub hC
  refine ⟨hC0, fun x q a hx hunb hq hpow hcop ε hε ↦ ?_⟩
  obtain ⟨C', hC'S, hdist⟩ := Metric.mem_closure_iff.mp hC (ε / 2) (half_pos hε)
  rw [Real.dist_eq] at hdist
  have hC'_le : C' + ε / 2 ≤ C + ε := by linarith [(abs_lt.mp hdist).1]
  filter_upwards [hC'S.2 x q a hx hunb hq hpow hcop (ε / 2) (half_pos hε)] with i hi
  have hx_pos : 0 ≤ x i := by linarith [hx i]
  have hden_pos : 0 ≤ (Nat.totient (q i) : ℝ) * Real.log (x i) :=
    mul_nonneg (by positivity) (Real.log_nonneg (by linarith [hx i]))
  refine hi.trans (div_le_div_of_nonneg_right ?_ hden_pos)
  exact mul_le_mul_of_nonneg_right hC'_le hx_pos

/-- The Selberg / Montgomery–Vaughan / van Lint–Richert constant `2 / (1 - θ)` is an admissible
Brun–Titchmarsh bound for every `0 < θ < 1`. -/
theorem isBrunTitchmarshConstantBound_two_div_one_sub {θ : ℝ} (_hθ0 : 0 < θ) (hθ1 : θ < 1) :
    IsBrunTitchmarshConstantBound θ (2 / (1 - θ)) := by
  have h1θ : 0 < 1 - θ := by linarith
  refine ⟨by positivity, fun x q a hx hunb hq hpow hcop ε hε ↦ ?_⟩
  let η : ℝ := min ((1 - θ) / 2) ((1 - θ) ^ 2 * ε / (2 * (4 + (1 - θ) * ε)))
  have hη_pos : 0 < η := by positivity
  have hη_half : η ≤ (1 - θ) / 2 := min_le_left _ _
  have h1θη_pos : 0 < 1 - θ - η := by linarith
  let ε₁ : ℝ := (1 - θ - η) * (2 / (1 - θ) + ε) - 2
  have hε₁_pos : 0 < ε₁ := by
    have hη_bd : η ≤ (1 - θ) ^ 2 * ε / (2 * (4 + (1 - θ) * ε)) := min_le_right _ _
    have hmul : η * (2 * (4 + (1 - θ) * ε)) ≤ (1 - θ) ^ 2 * ε :=
      (le_div_iff₀ (by positivity)).mp hη_bd
    dsimp [ε₁]
    have hrew : (1 - θ - η) * (2 / (1 - θ) + ε) - 2 =
        ((1 - θ) ^ 2 * ε - η * (2 + (1 - θ) * ε)) / (1 - θ) := by
      rw [eq_div_iff h1θ.ne']
      calc
        ((1 - θ - η) * (2 / (1 - θ) + ε) - 2) * (1 - θ)
          = (1 - θ - η) * ((2 / (1 - θ)) * (1 - θ) + ε * (1 - θ)) - 2 * (1 - θ) := by ring
        _ = (1 - θ - η) * (2 + ε * (1 - θ)) - 2 * (1 - θ) := by
          rw [div_mul_cancel₀ 2 h1θ.ne']
        _ = (1 - θ) ^ 2 * ε - η * (2 + (1 - θ) * ε) := by ring
    rw [hrew]
    refine div_pos ?_ h1θ
    nlinarith [hη_pos, hmul]
  obtain ⟨U₀, hU₀, hbt⟩ := eventually_primeCountingAP_sub_le hε₁_pos
  have hx1 : ∀ᶠ i in atTop, 1 ≤ x i :=
    Filter.Eventually.of_forall fun i ↦ by linarith [hx i]
  have hq_btw := hpow.eventually_between hx1 hη_pos
  let X₁ : ℝ := max 2 (U₀ ^ (1 / (1 - θ - η)))
  have hx_large : ∀ᶠ i in atTop, X₁ ≤ x i := by
    have hnorm := (VariableObject.isUnbounded_iff_forall_eventually_norm_ge x).mp hunb X₁
    filter_upwards [hnorm] with i hi
    simpa [Real.norm_eq_abs, abs_of_nonneg (by linarith [hx i] : 0 ≤ x i)] using hi
  filter_upwards [hq_btw, hx_large] with i hqi hxi
  have hx_pos : 0 < x i := by linarith [hx i]
  have hlogx_pos : 0 < Real.log (x i) := Real.log_pos (by linarith [hx i])
  have hq_pos_R : (0 : ℝ) < (q i : ℝ) := Nat.cast_pos.mpr (hq i)
  have hφq_pos : (0 : ℝ) < (Nat.totient (q i) : ℝ) :=
    Nat.cast_pos.mpr (Nat.totient_pos.mpr (hq i))
  have hUx : U₀ ^ (1 / (1 - θ - η)) ≤ x i := (le_max_right _ _).trans hxi
  have hU_le : U₀ ≤ (x i) ^ (1 - θ - η) := by
    calc
      U₀ = (U₀ ^ (1 / (1 - θ - η))) ^ (1 - θ - η) := by
        rw [← Real.rpow_mul (by linarith [hU₀]),
          show (1 / (1 - θ - η)) * (1 - θ - η) = 1 by field_simp [h1θη_pos.ne'], Real.rpow_one]
      _ ≤ (x i) ^ (1 - θ - η) :=
        Real.rpow_le_rpow (Real.rpow_nonneg (by linarith [hU₀]) _) hUx h1θη_pos.le
  have hxq_ge : (x i) ^ (1 - θ - η) ≤ x i / (q i : ℝ) := by
    have hsub : (x i) ^ (1 - θ - η) = x i / (x i) ^ (θ + η) := by
      rw [show 1 - θ - η = 1 - (θ + η) by ring, Real.rpow_sub hx_pos, Real.rpow_one]
    rw [hsub]
    exact div_le_div_of_nonneg_left hx_pos.le hq_pos_R hqi.2
  have hUq : U₀ * (q i : ℝ) ≤ x i := (le_div_iff₀ hq_pos_R).mp (hU_le.trans hxq_ge)
  have hpi0 : primeCountingAP 0 (q i : ℤ) (a i) = 0 := by
    rw [primeCountingAP_of_nonneg le_rfl, Finset.card_eq_zero, Finset.filter_eq_empty_iff]
    intro p hp
    have hp0 : p = 0 := by simp at hp; omega
    subst hp0
    exact fun ⟨h0, _⟩ ↦ Nat.not_prime_zero h0
  have hraw := hbt 0 (x i) (q i) (a i) le_rfl (hq i) (hcop i) hUq
  rw [zero_add, hpi0, Nat.sub_zero] at hraw
  have hlog_xq : (1 - θ - η) * Real.log (x i) ≤ Real.log (x i / (q i : ℝ)) := by
    calc
      (1 - θ - η) * Real.log (x i) = Real.log ((x i) ^ (1 - θ - η)) :=
        (Real.log_rpow hx_pos _).symm
      _ ≤ Real.log (x i / (q i : ℝ)) := Real.log_le_log (by positivity) hxq_ge
  calc
    (primeCountingAP (x i) (q i : ℤ) (a i) : ℝ)
      ≤ (2 + ε₁) * x i / ((Nat.totient (q i) : ℝ) * Real.log (x i / (q i : ℝ))) := hraw
    _ ≤ (2 + ε₁) * x i / ((Nat.totient (q i) : ℝ) * ((1 - θ - η) * Real.log (x i))) :=
        div_le_div_of_nonneg_left (by positivity)
          (mul_pos hφq_pos (mul_pos h1θη_pos hlogx_pos))
          (mul_le_mul_of_nonneg_left hlog_xq hφq_pos.le)
    _ = (2 / (1 - θ) + ε) * x i / ((Nat.totient (q i) : ℝ) * Real.log (x i)) := by
        have hsum : 2 + ε₁ = (1 - θ - η) * (2 / (1 - θ) + ε) := by dsimp [ε₁]; ring
        rw [hsum]
        field_simp [hφq_pos.ne', h1θη_pos.ne', hlogx_pos.ne']

private theorem isBrunTitchmarshConstantBound_of_forall_gt {θ C : ℝ} (hC0 : 0 ≤ C)
    (h : ∀ C' : ℝ, C < C' → IsBrunTitchmarshConstantBound θ C') :
    IsBrunTitchmarshConstantBound θ C := by
  refine ⟨hC0, fun x q a hx hunb hq hpow hcop ε hε ↦ ?_⟩
  filter_upwards [(h (C + ε / 2) (by linarith)).2 x q a hx hunb hq hpow hcop
    (ε / 2) (half_pos hε)] with i hi
  simpa only [show C + ε / 2 + ε / 2 = C + ε by ring] using hi

/-- For `0 < θ < 1`, `C_θ` is the least admissible Brun–Titchmarsh constant. -/
theorem isLeast_brunTitchmarshConstant {θ : ℝ} (hθ0 : 0 < θ) (hθ1 : θ < 1) :
    IsLeast (brunTitchmarshConstantBounds θ) (brunTitchmarshConstant θ) := by
  have hne : (brunTitchmarshConstantBounds θ).Nonempty :=
    ⟨2 / (1 - θ), isBrunTitchmarshConstantBound_two_div_one_sub hθ0 hθ1⟩
  refine ⟨isBrunTitchmarshConstantBound_of_forall_gt (le_csInf hne fun _ h ↦ h.1)
      fun C' hC' ↦ ?_,
    fun _ h ↦ csInf_le (bddBelow_brunTitchmarshConstantBounds θ) h⟩
  obtain ⟨C, hC, hCC'⟩ := exists_lt_of_csInf_lt hne hC'
  exact hC.mono hCC'.le

/-- **Classical Brun–Titchmarsh bound on `C_θ`** (van Lint–Richert 1965; Montgomery–Vaughan 1973;
Selberg 1991; blueprint Table `bt-ctheta-table`): for `0 < θ < 1`, `C_θ ≤ 2 / (1 - θ)`. -/
theorem brunTitchmarshConstant_le_two_div_one_sub {θ : ℝ} (hθ0 : 0 < θ) (hθ1 : θ < 1) :
    brunTitchmarshConstant θ ≤ 2 / (1 - θ) :=
  (isLeast_brunTitchmarshConstant hθ0 hθ1).2 (isBrunTitchmarshConstantBound_two_div_one_sub hθ0 hθ1)

/-! ## The short-interval prime constant `C'_θ` -/

/-- Admissibility of `C ≥ 0` for short-interval prime counts `π(x + x ^ θ) - π(x)`
(blueprint Definition `bt-ctheta-prime-def`). -/
def IsShortIntervalPrimeConstantBound (θ C : ℝ) : Prop :=
  0 ≤ C ∧
    ∀ x : VariableObject ℝ,
      (∀ i, 2 ≤ x i) →
      x.IsUnbounded →
      ∀ ε : ℝ, 0 < ε →
        ∀ᶠ i in atTop,
          ((primeCountingAP (x i + (x i) ^ θ) 1 1 - primeCountingAP (x i) 1 1 : ℕ) : ℝ) ≤
            (C + ε) * (x i) ^ θ / Real.log (x i)

/-- The set of admissible short-interval prime constants at exponent `θ`. -/
def shortIntervalPrimeConstantBounds (θ : ℝ) : Set ℝ :=
  {C : ℝ | IsShortIntervalPrimeConstantBound θ C}

/-- The short-interval prime constant `C'_θ` (blueprint Definition `bt-ctheta-prime-def`). -/
def shortIntervalPrimeConstant (θ : ℝ) : ℝ :=
  sInf (shortIntervalPrimeConstantBounds θ)

/-- The set of admissible short-interval prime constants is bounded below by `0`. -/
theorem bddBelow_shortIntervalPrimeConstantBounds (θ : ℝ) :
    BddBelow (shortIntervalPrimeConstantBounds θ) :=
  ⟨0, fun _ h ↦ h.1⟩

/-- The set of admissible short-interval prime constants is closed. -/
theorem isClosed_shortIntervalPrimeConstantBounds (θ : ℝ) :
    IsClosed (shortIntervalPrimeConstantBounds θ) := by
  rw [← closure_subset_iff_isClosed]
  intro C hC
  have hC0 : 0 ≤ C := by
    have hsub : closure (shortIntervalPrimeConstantBounds θ) ⊆ Set.Ici (0 : ℝ) :=
      isClosed_Ici.closure_subset_iff.mpr fun _ h ↦ h.1
    exact hsub hC
  refine ⟨hC0, fun x hx hunb ε hε ↦ ?_⟩
  obtain ⟨C', hC'S, hdist⟩ := Metric.mem_closure_iff.mp hC (ε / 2) (half_pos hε)
  rw [Real.dist_eq] at hdist
  have hC'_le : C' + ε / 2 ≤ C + ε := by linarith [(abs_lt.mp hdist).1]
  filter_upwards [hC'S.2 x hx hunb (ε / 2) (half_pos hε)] with i hi
  have hxθ_pos : 0 ≤ (x i) ^ θ := Real.rpow_nonneg (by linarith [hx i]) θ
  have hlog_pos : 0 ≤ Real.log (x i) := Real.log_nonneg (by linarith [hx i])
  refine hi.trans (div_le_div_of_nonneg_right ?_ hlog_pos)
  exact mul_le_mul_of_nonneg_right hC'_le hxθ_pos

/-- The Montgomery–Vaughan constant `2 / θ` is an admissible short-interval prime bound for every
`0 < θ < 1`. -/
theorem isShortIntervalPrimeConstantBound_two_div {θ : ℝ} (hθ0 : 0 < θ) :
    IsShortIntervalPrimeConstantBound θ (2 / θ) := by
  refine ⟨by positivity, fun x hx hunb ε hε ↦ ?_⟩
  obtain ⟨U₀, hU₀, hbt⟩ := eventually_primeCountingAP_sub_le (mul_pos hθ0 hε)
  let X₁ : ℝ := max 2 (U₀ ^ (1 / θ))
  have hx_large : ∀ᶠ i in atTop, X₁ ≤ x i := by
    have hnorm := (VariableObject.isUnbounded_iff_forall_eventually_norm_ge x).mp hunb X₁
    filter_upwards [hnorm] with i hi
    simpa [Real.norm_eq_abs, abs_of_nonneg (by linarith [hx i] : 0 ≤ x i)] using hi
  filter_upwards [hx_large] with i hxi
  have hx_pos : 0 < x i := by linarith [hx i]
  have hlogx_pos : 0 < Real.log (x i) := Real.log_pos (by linarith [hx i])
  have hUx : U₀ ^ (1 / θ) ≤ x i := (le_max_right _ _).trans hxi
  have hU_le : U₀ * (1 : ℕ) ≤ (x i) ^ θ := by
    rw [Nat.cast_one, mul_one]
    calc
      U₀ = (U₀ ^ (1 / θ)) ^ θ := by
        rw [← Real.rpow_mul (by linarith [hU₀]),
          show (1 / θ) * θ = 1 by field_simp [hθ0.ne'], Real.rpow_one]
      _ ≤ (x i) ^ θ :=
        Real.rpow_le_rpow (Real.rpow_nonneg (by linarith [hU₀]) _) hUx hθ0.le
  have hraw := hbt (x i) ((x i) ^ θ) 1 1 hx_pos.le Nat.one_pos rfl hU_le
  have hden_eq :
      (Nat.totient 1 : ℝ) * Real.log ((x i) ^ θ / ((1 : ℕ) : ℝ)) = θ * Real.log (x i) := by
    rw [Nat.cast_one, div_one, Real.log_rpow hx_pos θ, Nat.totient_one, Nat.cast_one, one_mul]
  have hcast_z : ((1 : ℕ) : ℤ) = 1 := Nat.cast_one
  rw [hcast_z, hden_eq] at hraw
  refine hraw.trans_eq ?_
  rw [div_eq_div_iff (mul_ne_zero hθ0.ne' hlogx_pos.ne') hlogx_pos.ne']
  calc
    (2 + θ * ε) * (x i) ^ θ * Real.log (x i)
      = ((2 / θ) * θ + θ * ε) * (x i) ^ θ * Real.log (x i) := by
        rw [div_mul_cancel₀ 2 hθ0.ne']
    _ = (2 / θ + ε) * (x i) ^ θ * (θ * Real.log (x i)) := by ring

private theorem isShortIntervalPrimeConstantBound_mono {θ C₁ C₂ : ℝ}
    (h : IsShortIntervalPrimeConstantBound θ C₁) (hle : C₁ ≤ C₂) :
    IsShortIntervalPrimeConstantBound θ C₂ := by
  refine ⟨h.1.trans hle, fun x hx hunb ε hε ↦ ?_⟩
  filter_upwards [h.2 x hx hunb ε hε] with i hi
  have hxθ_pos : 0 ≤ (x i) ^ θ := Real.rpow_nonneg (by linarith [hx i]) θ
  have hlog_pos : 0 ≤ Real.log (x i) := Real.log_nonneg (by linarith [hx i])
  refine hi.trans (div_le_div_of_nonneg_right ?_ hlog_pos)
  exact mul_le_mul_of_nonneg_right (by linarith) hxθ_pos

private theorem isShortIntervalPrimeConstantBound_of_forall_gt {θ C : ℝ} (hC0 : 0 ≤ C)
    (h : ∀ C' : ℝ, C < C' → IsShortIntervalPrimeConstantBound θ C') :
    IsShortIntervalPrimeConstantBound θ C := by
  refine ⟨hC0, fun x hx hunb ε hε ↦ ?_⟩
  filter_upwards [(h (C + ε / 2) (by linarith)).2 x hx hunb (ε / 2) (half_pos hε)] with i hi
  simpa only [show C + ε / 2 + ε / 2 = C + ε by ring] using hi

/-- For `0 < θ`, `C'_θ` is the least admissible short-interval prime constant. -/
theorem isLeast_shortIntervalPrimeConstant {θ : ℝ} (hθ0 : 0 < θ) :
    IsLeast (shortIntervalPrimeConstantBounds θ) (shortIntervalPrimeConstant θ) := by
  have hne : (shortIntervalPrimeConstantBounds θ).Nonempty :=
    ⟨2 / θ, isShortIntervalPrimeConstantBound_two_div hθ0⟩
  refine ⟨isShortIntervalPrimeConstantBound_of_forall_gt (le_csInf hne fun _ h ↦ h.1)
      fun C' hC' ↦ ?_,
    fun _ h ↦ csInf_le (bddBelow_shortIntervalPrimeConstantBounds θ) h⟩
  obtain ⟨C, hC, hCC'⟩ := exists_lt_of_csInf_lt hne hC'
  exact isShortIntervalPrimeConstantBound_mono hC hCC'.le

/-- **Montgomery–Vaughan bound on `C'_θ`** (1973; blueprint Table `bt-ctheta'-table`):
for `0 < θ < 1`, `C'_θ ≤ 2 / θ`. -/
theorem shortIntervalPrimeConstant_le_two_div {θ : ℝ} (hθ0 : 0 < θ) (_hθ1 : θ < 1) :
    shortIntervalPrimeConstant θ ≤ 2 / θ :=
  (isLeast_shortIntervalPrimeConstant hθ0).2 (isShortIntervalPrimeConstantBound_two_div hθ0)

/-! ## Character-sum exponent `θ_char` and Linnik's constant `L` -/

/-- Admissibility of `θ_char ≥ 0` as a power-saving threshold for short Dirichlet character sums
(blueprint Definition `bt-theta-char-def`). -/
def IsCharacterSumExponentBound (θ_char : ℝ) : Prop :=
  0 ≤ θ_char ∧
    ∀ ε : ℝ, 0 < ε →
      ∃ δ : ℝ, 0 < δ ∧
        ∃ C : ℝ, 0 < C ∧
          ∀ (q : ℕ) (χ : DirichletCharacter ℂ q) (L : ℝ),
            1 ≤ q → χ ≠ 1 → (q : ℝ) ^ (θ_char + ε) ≤ L →
            ‖∑ l ∈ Finset.Icc 1 ⌊L⌋₊, χ l‖ ≤ C * L * (q : ℝ) ^ (-δ)

/-- The character-sum exponent `θ_char` (blueprint Definition `bt-theta-char-def`). -/
def characterSumExponent : ℝ :=
  sInf {θ_char : ℝ | IsCharacterSumExponentBound θ_char}

/-- The character-sum exponent `θ_char` is nonnegative. -/
theorem characterSumExponent_nonneg : 0 ≤ characterSumExponent := by
  unfold characterSumExponent
  by_cases hne : {θ_char : ℝ | IsCharacterSumExponentBound θ_char}.Nonempty
  · exact le_csInf hne fun _ h ↦ h.1
  · simp [Set.not_nonempty_iff_eq_empty.mp hne]

/-- Admissibility of `L' > 0` as an upper bound for Linnik's least-prime exponent in arithmetic
progressions (blueprint Definition `linnik-constant-def`). -/
def IsLinnikConstantBound (L' : ℝ) : Prop :=
  0 < L' ∧
    ∃ q₀ : ℕ, 0 < q₀ ∧
      ∀ (q : ℕ) (a : ℤ) (x : ℝ),
        q₀ ≤ q → Int.gcd a (q : ℤ) = 1 → (q : ℝ) ^ L' < x →
        0 < primeCountingAP x (q : ℤ) a

/-- Admissible bounds for Linnik's constant are upward-closed. -/
theorem IsLinnikConstantBound.mono {L₁ L₂ : ℝ}
    (h : IsLinnikConstantBound L₁) (hle : L₁ ≤ L₂) :
    IsLinnikConstantBound L₂ := by
  obtain ⟨hL₁, q₀, hq₀, hbound⟩ := h
  refine ⟨hL₁.trans_le hle, q₀, hq₀, fun q a x hq hcop hx ↦ ?_⟩
  have hq1 : (1 : ℝ) ≤ (q : ℝ) := by exact_mod_cast (hq₀.trans_le hq)
  exact hbound q a x hq hcop ((Real.rpow_le_rpow_of_exponent_le hq1 hle).trans_lt hx)

/-- Linnik's constant `L` (blueprint Definition `linnik-constant-def`). -/
def linnikConstant : ℝ :=
  sInf {L' : ℝ | IsLinnikConstantBound L'}

/-- Linnik's constant `L` is nonnegative. -/
theorem linnikConstant_nonneg : 0 ≤ linnikConstant := by
  unfold linnikConstant
  by_cases hne : {L' : ℝ | IsLinnikConstantBound L'}.Nonempty
  · exact le_csInf hne fun _ h ↦ h.1.le
  · simp [Set.not_nonempty_iff_eq_empty.mp hne]

end Expdb

end
