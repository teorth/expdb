/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ZeroFreeRegion.ZeroFreeRegionGrowth
public import Mathlib.Analysis.Asymptotics.Defs
public import Mathlib.Analysis.Asymptotics.Lemmas
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Data.Nat.Prime.Basic
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
public import Mathlib.NumberTheory.PrimeCounting
public import Mathlib.Order.Interval.Finset.Nat

/-!
# Distribution of primes: long ranges

This module formalizes the core definitions and proved analytic properties of the blueprint's
Distribution of primes: long ranges chapter (`chap:prime_counting_function`):

* The von Mangoldt function `Λ(n)` (`vonMangoldtFun`), the Chebyshev functions `ψ(x)`, `θ(x)`,
  `π(x)` (`chebyshevPsi`, `chebyshevTheta`, `primeCountingReal`), and the logarithmic integral
  `li(x) = ∫_2^x dt / log t` (`logarithmicIntegral`);
* Unconditional proofs of `0 ≤ θ(x) ≤ ψ(x)`, `θ(x) ≤ π(x) log x`, `li(x) ~ x / log x`, and the
  equivalence `π(x) ~ x / log x ↔ π(x) ~ li(x)`;
* Ingham's zero-free-region optimization functional `ω(x) = inf_{t ≥ 1} (η(t) log x + log t)`
  (`zeroFreeOmega`), together with unconditional lower bounds on `ω(x)` for the classical de la
  Vallée Poussin zero-free region (`√(c log x)`) and the Vinogradov–Korobov zero-free region
  (`min(c, 1) (log x)^{3/5} / (log log x)^{1/5}`).
-/

@[expose] public section

open Asymptotics Filter MeasureTheory Topology

noncomputable section

namespace Expdb

/-! ## Von Mangoldt function and Chebyshev prime-counting functions -/

/-- Predicate that `n` is a prime power `p ^ m` with `p` prime and `m ≥ 1`. -/
def IsPrimePowerNat (n : ℕ) : Prop :=
  ∃ p m : ℕ, Nat.Prime p ∧ 1 ≤ m ∧ p ^ m = n

/-- For any prime power `p ^ m` (`p` prime, `m ≥ 1`), `(p ^ m).minFac = p`. -/
theorem minFac_prime_pow {p m : ℕ} (hp : Nat.Prime p) (hm : 1 ≤ m) :
    (p ^ m).minFac = p := by
  have hge2 : 2 ≤ p ^ m := by
    calc
      2 ≤ p ^ 1 := by simpa only [pow_one] using hp.two_le
      _ ≤ p ^ m := Nat.pow_le_pow_right hp.pos hm
  have hmf_prime : Nat.Prime (p ^ m).minFac := Nat.minFac_prime (by omega)
  have hdvd_p : (p ^ m).minFac ∣ p :=
    hmf_prime.dvd_of_dvd_pow (Nat.minFac_dvd (p ^ m))
  rcases (Nat.dvd_prime hp).mp hdvd_p with h1 | heq
  · exact absurd h1 hmf_prime.ne_one
  · exact heq

/-- The von Mangoldt function `Λ(n)`, equal to `log p` when `n = p ^ m` (`p` prime, `m ≥ 1`) and
`0` otherwise (blueprint Chapter `chap:prime_counting_function`). -/
def vonMangoldtFun (n : ℕ) : ℝ :=
  by classical exact if IsPrimePowerNat n then Real.log (n.minFac : ℝ) else 0

/-- Evaluation `Λ(p ^ m) = log p` for prime `p` and `m ≥ 1`. -/
theorem vonMangoldtFun_prime_pow {p m : ℕ} (hp : Nat.Prime p) (hm : 1 ≤ m) :
    vonMangoldtFun (p ^ m) = Real.log (p : ℝ) := by
  have hpp : IsPrimePowerNat (p ^ m) := ⟨p, m, hp, hm, rfl⟩
  rw [vonMangoldtFun, ite_eq_left hpp, minFac_prime_pow hp hm]

/-- Evaluation `Λ(p) = log p` for prime `p`. -/
theorem vonMangoldtFun_prime {p : ℕ} (hp : Nat.Prime p) :
    vonMangoldtFun p = Real.log (p : ℝ) := by
  simpa only [pow_one] using vonMangoldtFun_prime_pow hp le_rfl

/-- Nonnegativity `0 ≤ Λ(n)` for all `n : ℕ`. -/
theorem vonMangoldtFun_nonneg (n : ℕ) : 0 ≤ vonMangoldtFun n := by
  unfold vonMangoldtFun
  split_ifs with hpp
  · obtain ⟨p, m, hp, hm, rfl⟩ := hpp
    rw [minFac_prime_pow hp hm]
    exact Real.log_nonneg (by exact_mod_cast hp.one_le)
  · exact le_rfl

/-- Chebyshev's first prime-counting function `ψ(x) = ∑_{1 ≤ n ≤ x} Λ(n)`
(blueprint Definition `chebyshev-def`). -/
def chebyshevPsi (x : ℝ) : ℝ :=
  if x < 1 then 0 else ∑ n ∈ Finset.Icc 1 ⌊x⌋₊, vonMangoldtFun n

/-- Chebyshev's second prime-counting function `θ(x) = ∑_{p ≤ x} log p`
(blueprint Definition `chebyshev-def`). -/
def chebyshevTheta (x : ℝ) : ℝ :=
  by classical exact
    if x < 1 then 0
    else ∑ p ∈ (Finset.Icc 1 ⌊x⌋₊).filter Nat.Prime, Real.log (p : ℝ)

/-- Real-valued prime-counting function `π(x) = #{p ≤ x : p prime}`
(blueprint Definition `chebyshev-def`). -/
def primeCountingReal (x : ℝ) : ℝ :=
  if x < 0 then 0 else (Nat.primeCounting ⌊x⌋₊ : ℝ)

/-- For `x ≥ 1`, `π(x)` equals the cardinality of primes in `[1, ⌊x⌋₊]`. -/
theorem primeCountingReal_eq_card_filter {x : ℝ} (hx : 1 ≤ x) :
    primeCountingReal x =
      by classical exact (((Finset.Icc 1 ⌊x⌋₊).filter Nat.Prime).card : ℝ) := by
  classical
  have hx0 : ¬ x < 0 := by linarith
  rw [primeCountingReal, ite_eq_right hx0, Nat.primeCounting, Nat.primeCounting',
    Nat.count_eq_card_filter_range]
  congr 2
  ext p
  simp only [Finset.mem_range, Finset.mem_filter, Finset.mem_Icc]
  refine ⟨fun ⟨hlt, hp⟩ ↦ ⟨⟨hp.one_le, by omega⟩, hp⟩,
    fun ⟨⟨_, hle⟩, hp⟩ ↦ ⟨by omega, hp⟩⟩

/-- Nonnegativity `0 ≤ θ(x)` for all `x : ℝ`. -/
theorem chebyshevTheta_nonneg (x : ℝ) : 0 ≤ chebyshevTheta x := by
  classical
  unfold chebyshevTheta
  split_ifs
  · exact le_rfl
  · refine Finset.sum_nonneg fun p hp ↦ ?_
    have hprime : Nat.Prime p := (Finset.mem_filter.mp hp).2
    exact Real.log_nonneg (by exact_mod_cast hprime.one_le)

/-- Pointwise inequality `θ(x) ≤ ψ(x)` for all `x : ℝ`. -/
theorem chebyshevTheta_le_chebyshevPsi (x : ℝ) : chebyshevTheta x ≤ chebyshevPsi x := by
  classical
  unfold chebyshevTheta chebyshevPsi
  split_ifs
  · exact le_rfl
  · have hrew :
        ∑ p ∈ (Finset.Icc 1 ⌊x⌋₊).filter Nat.Prime, Real.log (p : ℝ) =
          ∑ p ∈ (Finset.Icc 1 ⌊x⌋₊).filter Nat.Prime, vonMangoldtFun p :=
      Finset.sum_congr rfl fun p hp ↦ (vonMangoldtFun_prime (Finset.mem_filter.mp hp).2).symm
    rw [hrew]
    exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
      fun n _ _ ↦ vonMangoldtFun_nonneg n

/-- Elementary Chebyshev upper bound `θ(x) ≤ π(x) log x` for `x ≥ 1`. -/
theorem chebyshevTheta_le_primeCountingReal_mul_log {x : ℝ} (hx : 1 ≤ x) :
    chebyshevTheta x ≤ primeCountingReal x * Real.log x := by
  classical
  have hnotlt : ¬ x < 1 := not_lt.mpr hx
  rw [chebyshevTheta, ite_eq_right hnotlt, primeCountingReal_eq_card_filter hx]
  calc
    ∑ p ∈ (Finset.Icc 1 ⌊x⌋₊).filter Nat.Prime, Real.log (p : ℝ) ≤
        ∑ _p ∈ (Finset.Icc 1 ⌊x⌋₊).filter Nat.Prime, Real.log x := by
      refine Finset.sum_le_sum fun p hp ↦ ?_
      have hp_mem := Finset.mem_filter.mp hp
      have hp_pos : (0 : ℝ) < (p : ℝ) := by exact_mod_cast hp_mem.2.pos
      have hp_le : (p : ℝ) ≤ x :=
        (Nat.cast_le.mpr (Finset.mem_Icc.mp hp_mem.1).2).trans
          (Nat.floor_le (zero_le_one.trans hx))
      exact Real.log_le_log hp_pos hp_le
    _ = (((Finset.Icc 1 ⌊x⌋₊).filter Nat.Prime).card : ℝ) * Real.log x := by
      rw [Finset.sum_const, nsmul_eq_mul]

/-! ## The logarithmic integral `li(x)` and `li(x) ~ x / log x` -/

/-- The offset logarithmic integral `li(x) = ∫_2^x dt / log t`
(blueprint Theorem `pnt-thm`). -/
def logarithmicIntegral (x : ℝ) : ℝ :=
  ∫ t in (2 : ℝ)..x, 1 / Real.log t

private lemma continuousOn_one_div_log_Icc {a b : ℝ} (ha : 2 ≤ a) (hab : a ≤ b) :
    ContinuousOn (fun u : ℝ ↦ 1 / Real.log u) (Set.uIcc a b) := by
  rw [Set.uIcc_of_le hab]
  refine continuousOn_const.div (Real.continuousOn_log.mono ?_) ?_
  · intro u hu
    exact Set.mem_compl_singleton_iff.mpr (by linarith [hu.1])
  · intro u hu
    exact (Real.log_pos (by linarith [hu.1])).ne'

private lemma log_le_const_mul_rpow_of_large {δ A : ℝ} (hδ : 0 < δ) (hA : 0 < A) :
    ∃ X₀ : ℝ, 4 ≤ X₀ ∧ ∀ x : ℝ, X₀ ≤ x → Real.log x ≤ A * x ^ δ := by
  let X₀ : ℝ := max 4 ((2 / (A * δ)) ^ (2 / δ))
  refine ⟨X₀, le_max_left _ _, fun x hx ↦ ?_⟩
  have hx4 : 4 ≤ x := (le_max_left 4 _).trans hx
  have hxpos : 0 < x := by linarith
  have hhalf : 0 < δ / 2 := half_pos hδ
  have hlog := Real.log_le_rpow_div hxpos.le hhalf
  have hpow_ge : 2 / (A * δ) ≤ x ^ (δ / 2) := by
    have hbase : (2 / (A * δ)) ^ (2 / δ) ≤ x := (le_max_right 4 _).trans hx
    have h1 := Real.rpow_le_rpow (by positivity) hbase hhalf.le
    rw [← Real.rpow_mul (by positivity)] at h1
    have hexp : (2 / δ) * (δ / 2) = 1 := by field_simp [hδ.ne']
    rwa [hexp, Real.rpow_one] at h1
  have hmul : 2 / δ ≤ A * x ^ (δ / 2) := by
    have hAδ : 0 < A * δ := mul_pos hA hδ
    have h2 : 2 ≤ x ^ (δ / 2) * (A * δ) := (div_le_iff₀ hAδ).mp hpow_ge
    exact (div_le_iff₀ hδ).mpr (by linarith)
  calc
    Real.log x ≤ x ^ (δ / 2) / (δ / 2) := hlog
    _ = (2 / δ) * x ^ (δ / 2) := by ring
    _ ≤ (A * x ^ (δ / 2)) * x ^ (δ / 2) :=
      mul_le_mul_of_nonneg_right hmul (Real.rpow_nonneg hxpos.le _)
    _ = A * (x ^ (δ / 2) * x ^ (δ / 2)) := by ring
    _ = A * x ^ δ := by
      rw [← Real.rpow_add hxpos]
      congr 2
      ring

/-- Unconditional asymptotic equivalence `li(x) ~ x / log x` as `x → ∞`
(second asymptotic in blueprint Theorem `pnt-thm`). -/
theorem isEquivalent_logarithmicIntegral :
    logarithmicIntegral ~[atTop] (fun x : ℝ ↦ x / Real.log x) := by
  rw [Asymptotics.IsEquivalent, Asymptotics.isLittleO_iff]
  intro c hc
  let δ : ℝ := min (1 / 2) ((c / 2) / (1 + c / 2))
  have hδ_pos : 0 < δ := lt_min (by norm_num) (by positivity)
  have hδ_half : δ ≤ 1 / 2 := min_le_left _ _
  have h1δ_pos : 0 < 1 - δ := by linarith
  have h1δ_inv : 1 / (1 - δ) ≤ 1 + c / 2 := by
    rw [div_le_iff₀ h1δ_pos]
    have hle : δ ≤ (c / 2) / (1 + c / 2) := min_le_right _ _
    have hden : 0 < 1 + c / 2 := by linarith
    have := (le_div_iff₀ hden).mp hle
    nlinarith
  have hlog2_pos : 0 < Real.log 2 := Real.log_pos (by norm_num)
  obtain ⟨X₁, hX₁4, hX₁⟩ :=
    log_le_const_mul_rpow_of_large hδ_pos (mul_pos (half_pos hc) hlog2_pos)
  filter_upwards [eventually_ge_atTop (max X₁ (4 / c))] with x hx
  have hxX₁ : X₁ ≤ x := (le_max_left _ _).trans hx
  have hx4c : 4 / c ≤ x := (le_max_right _ _).trans hx
  have hx4 : 4 ≤ x := hX₁4.trans hxX₁
  have hxpos : 0 < x := by linarith
  have hlogx_pos : 0 < Real.log x := Real.log_pos (by linarith)
  have hxdiv_pos : 0 < x / Real.log x := div_pos hxpos hlogx_pos
  have hlow_int : (x - 2) * (1 / Real.log x) ≤ logarithmicIntegral x := by
    have hconst : ∫ _u in (2 : ℝ)..x, (1 / Real.log x) = (x - 2) * (1 / Real.log x) := by
      simp [intervalIntegral.integral_const, smul_eq_mul]
    rw [← hconst]
    unfold logarithmicIntegral
    refine intervalIntegral.integral_mono_on (by linarith) intervalIntegrable_const
      (continuousOn_one_div_log_Icc le_rfl (by linarith)).intervalIntegrable fun u hu ↦ ?_
    exact one_div_le_one_div_of_le (Real.log_pos (by linarith [hu.1]))
      (Real.log_le_log (by linarith [hu.1]) hu.2)
  have hlower : x / Real.log x - logarithmicIntegral x ≤ c * (x / Real.log x) := by
    have h2cx : (2 : ℝ) ≤ c * x := by linarith [(div_le_iff₀ hc).mp hx4c]
    have h2div : 2 / Real.log x ≤ c * (x / Real.log x) := by
      rw [mul_div_assoc']
      exact div_le_div_of_nonneg_right h2cx hlogx_pos.le
    have hrew : (x - 2) * (1 / Real.log x) = x / Real.log x - 2 / Real.log x := by ring
    linarith
  let m : ℝ := x ^ (1 - δ)
  have hm2 : (2 : ℝ) ≤ m := by
    have h24 : (2 : ℝ) = (4 : ℝ) ^ (1 / 2 : ℝ) := by
      rw [show (4 : ℝ) = (2 : ℝ) ^ (2 : ℕ) by norm_num, ← Real.rpow_natCast,
        ← Real.rpow_mul (by norm_num)]
      norm_num
    calc
      (2 : ℝ) = (4 : ℝ) ^ (1 / 2 : ℝ) := h24
      _ ≤ x ^ (1 / 2 : ℝ) := Real.rpow_le_rpow (by norm_num) hx4 (by norm_num)
      _ ≤ x ^ (1 - δ) := Real.rpow_le_rpow_of_exponent_le (by linarith) (by linarith)
  have hmx : m ≤ x := by
    calc
      x ^ (1 - δ) ≤ x ^ (1 : ℝ) := Real.rpow_le_rpow_of_exponent_le (by linarith) (by linarith)
      _ = x := Real.rpow_one x
  have hsplit : logarithmicIntegral x =
      (∫ u in (2 : ℝ)..m, 1 / Real.log u) + (∫ u in m..x, 1 / Real.log u) := by
    unfold logarithmicIntegral
    exact (intervalIntegral.integral_add_adjacent_intervals
      (continuousOn_one_div_log_Icc le_rfl hm2).intervalIntegrable
      (continuousOn_one_div_log_Icc hm2 hmx).intervalIntegrable).symm
  have hpart1 : (∫ u in (2 : ℝ)..m, 1 / Real.log u) ≤ m / Real.log 2 := by
    have hconst : ∫ _u in (2 : ℝ)..m, (1 / Real.log 2) = (m - 2) * (1 / Real.log 2) := by
      simp [intervalIntegral.integral_const, smul_eq_mul]
    have hmono : (∫ u in (2 : ℝ)..m, 1 / Real.log u) ≤ (m - 2) * (1 / Real.log 2) := by
      rw [← hconst]
      refine intervalIntegral.integral_mono_on hm2
        (continuousOn_one_div_log_Icc le_rfl hm2).intervalIntegrable intervalIntegrable_const
        fun u hu ↦ ?_
      exact one_div_le_one_div_of_le hlog2_pos (Real.log_le_log (by norm_num) hu.1)
    have h2pos : 0 ≤ 2 / Real.log 2 := by positivity
    have hrew : (m - 2) * (1 / Real.log 2) = m / Real.log 2 - 2 / Real.log 2 := by ring
    linarith
  have hm_small : m / Real.log 2 ≤ (c / 2) * (x / Real.log x) := by
    have hxδ_pos : 0 < x ^ δ := Real.rpow_pos_of_pos hxpos δ
    have hlog_bd : Real.log x ≤ ((c / 2) * Real.log 2) * x ^ δ := hX₁ x hxX₁
    have hm_eq : m = x / x ^ δ := by
      dsimp only [m]
      rw [Real.rpow_sub hxpos, Real.rpow_one]
    rw [hm_eq, div_div, div_le_iff₀ (mul_pos hxδ_pos hlog2_pos)]
    have hmul : x * Real.log x ≤ (c / 2) * x * (x ^ δ * Real.log 2) := by
      calc
        x * Real.log x ≤ x * (((c / 2) * Real.log 2) * x ^ δ) :=
          mul_le_mul_of_nonneg_left hlog_bd hxpos.le
        _ = (c / 2) * x * (x ^ δ * Real.log 2) := by ring
    exact (mul_le_mul_iff_of_pos_right hlogx_pos).mp (by
      calc
        x * Real.log x ≤ (c / 2) * x * (x ^ δ * Real.log 2) := hmul
        _ = (c / 2) * (x / Real.log x) * (x ^ δ * Real.log 2) * Real.log x := by
          field_simp [hlogx_pos.ne'])
  have hpart2 : (∫ u in m..x, 1 / Real.log u) ≤ (1 + c / 2) * (x / Real.log x) := by
    have hlogm : Real.log m = (1 - δ) * Real.log x := Real.log_rpow hxpos (1 - δ)
    have hlogm_pos : 0 < Real.log m := by
      rw [hlogm]
      exact mul_pos h1δ_pos hlogx_pos
    have hconst : ∫ _u in m..x, (1 / Real.log m) = (x - m) * (1 / Real.log m) := by
      simp [intervalIntegral.integral_const, smul_eq_mul]
    have hmono : (∫ u in m..x, 1 / Real.log u) ≤ (x - m) * (1 / Real.log m) := by
      rw [← hconst]
      refine intervalIntegral.integral_mono_on hmx
        (continuousOn_one_div_log_Icc hm2 hmx).intervalIntegrable intervalIntegrable_const
        fun u hu ↦ ?_
      exact one_div_le_one_div_of_le hlogm_pos (Real.log_le_log (by linarith) hu.1)
    have hxm_le : (x - m) * (1 / Real.log m) ≤ x * (1 / Real.log m) :=
      mul_le_mul_of_nonneg_right (by linarith) (by positivity)
    have hx_eq : x * (1 / Real.log m) = (1 / (1 - δ)) * (x / Real.log x) := by
      rw [hlogm]
      field_simp [h1δ_pos.ne', hlogx_pos.ne']
    have h1δ_mul : (1 / (1 - δ)) * (x / Real.log x) ≤ (1 + c / 2) * (x / Real.log x) :=
      mul_le_mul_of_nonneg_right h1δ_inv hxdiv_pos.le
    linarith
  have hupper : logarithmicIntegral x - x / Real.log x ≤ c * (x / Real.log x) := by linarith
  change ‖logarithmicIntegral x - x / Real.log x‖ ≤ c * ‖x / Real.log x‖
  rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos hxdiv_pos, abs_le]
  exact ⟨by linarith, hupper⟩

/-- Equivalence `π(x) ~ x / log x ↔ π(x) ~ li(x)` (blueprint Theorem `pnt-thm`). -/
theorem primeCountingReal_isEquivalent_iff_li :
    (primeCountingReal ~[atTop] fun x : ℝ ↦ x / Real.log x) ↔
      (primeCountingReal ~[atTop] logarithmicIntegral) :=
  ⟨fun h ↦ h.trans isEquivalent_logarithmicIntegral.symm,
    fun h ↦ h.trans isEquivalent_logarithmicIntegral⟩

/-! ## Zero-free-to-PNT optimization `ω(x)` (Lemma `zero_free_to_pnt`) -/

/-- Ingham's optimization functional `ω_η(x) = inf_{t ≥ 1} (η(t) log x + log t)` governing the
error term `ψ(x) - x ≪ x exp(-A ω_η(x))` (blueprint Lemma `zero_free_to_pnt`). -/
def zeroFreeOmega (η : ℝ → ℝ) (x : ℝ) : ℝ :=
  sInf ((fun t : ℝ ↦ η t * Real.log x + Real.log t) '' Set.Ici (1 : ℝ))

/-- For positive `η` and `x ≥ 1`, `0 ≤ ω_η(x)`. -/
theorem zeroFreeOmega_nonneg {η : ℝ → ℝ} (hη : ∀ t : ℝ, 1 ≤ t → 0 ≤ η t)
    {x : ℝ} (hx : 1 ≤ x) : 0 ≤ zeroFreeOmega η x := by
  unfold zeroFreeOmega
  refine le_csInf ⟨η 1 * Real.log x + Real.log 1, 1, Set.mem_Ici.mpr le_rfl, rfl⟩ ?_
  rintro _ ⟨t, ht, rfl⟩
  exact add_nonneg (mul_nonneg (hη t ht) (Real.log_nonneg hx)) (Real.log_nonneg ht)

/-- Classical zero-free width `η_c(t) = c / max (log t) 1` yields the AM–GM lower bound
`√(c log x) ≤ ω_{η_c}(x)` whenever `c log x ≥ 1` (Row 1 of Table `zero-free-pnt-table`). -/
theorem sqrt_mul_log_le_zeroFreeOmega_classical {c x : ℝ} (_hc : 0 < c) (_hx : 1 ≤ x)
    (hclog : 1 ≤ c * Real.log x) :
    Real.sqrt (c * Real.log x) ≤ zeroFreeOmega (fun t ↦ c / max (Real.log t) 1) x := by
  unfold zeroFreeOmega
  refine le_csInf
    ⟨(c / max (Real.log 1) 1) * Real.log x + Real.log 1, 1, Set.mem_Ici.mpr le_rfl, rfl⟩ ?_
  rintro _ ⟨t, ht, rfl⟩
  dsimp only
  by_cases hlog1 : Real.log t ≤ 1
  · rw [max_eq_right hlog1, div_one]
    have hlogt_nn : 0 ≤ Real.log t := Real.log_nonneg ht
    have hsq_le : Real.sqrt (c * Real.log x) ≤ c * Real.log x := by
      have h1 : 1 ≤ Real.sqrt (c * Real.log x) := by
        rw [← Real.sqrt_one]
        exact Real.sqrt_le_sqrt hclog
      have h2 := mul_le_mul_of_nonneg_right h1 (Real.sqrt_nonneg (c * Real.log x))
      rwa [one_mul, Real.mul_self_sqrt (by linarith)] at h2
    linarith
  · have hlog1' : 1 < Real.log t := lt_of_not_ge hlog1
    rw [max_eq_left hlog1'.le]
    have hlogt_pos : 0 < Real.log t := lt_trans zero_lt_one hlog1'
    have hclog_nn : 0 ≤ c * Real.log x := by linarith
    have hdiv_nn : 0 ≤ c * Real.log x / Real.log t := div_nonneg hclog_nn hlogt_pos.le
    have hsq : 0 ≤ (Real.sqrt (c * Real.log x / Real.log t) - Real.sqrt (Real.log t)) ^ 2 :=
      sq_nonneg _
    have hexpand :
        (Real.sqrt (c * Real.log x / Real.log t) - Real.sqrt (Real.log t)) ^ 2 =
          c * Real.log x / Real.log t + Real.log t -
            2 * (Real.sqrt (c * Real.log x / Real.log t) * Real.sqrt (Real.log t)) := by
      have h1 := Real.sq_sqrt hdiv_nn
      have h2 := Real.sq_sqrt hlogt_pos.le
      nlinarith
    have hprod :
        Real.sqrt (c * Real.log x / Real.log t) * Real.sqrt (Real.log t) =
          Real.sqrt (c * Real.log x) := by
      rw [← Real.sqrt_mul hdiv_nn, div_mul_cancel₀ _ hlogt_pos.ne']
    rw [hprod] at hexpand
    have hmul_div : c / Real.log t * Real.log x = c * Real.log x / Real.log t :=
      div_mul_eq_mul_div c (Real.log t) (Real.log x)
    rw [hmul_div]
    have hs_nn : 0 ≤ Real.sqrt (c * Real.log x) := Real.sqrt_nonneg _
    linarith

/-- Vinogradov–Korobov zero-free width
`η(t) = c / (max (log t) e ^ (2/3) * max (log (log t)) 1 ^ (1/3))` yields the lower bound
`min c 1 * ((log x)^{3/5} / (log log x)^{1/5}) ≤ ω_η(x)` whenever `log x ≥ e` and
`e ≤ (log x)^{3/5} / (log log x)^{1/5}` (Row 4 of Table `zero-free-pnt-table`). -/
theorem vk_scale_le_zeroFreeOmega {c x : ℝ} (hc : 0 < c)
    (hlogx : Real.exp 1 ≤ Real.log x)
    (hLe : Real.exp 1 ≤ Real.log x ^ (3 / 5 : ℝ) / Real.log (Real.log x) ^ (1 / 5 : ℝ)) :
    min c 1 * (Real.log x ^ (3 / 5 : ℝ) / Real.log (Real.log x) ^ (1 / 5 : ℝ)) ≤
      zeroFreeOmega
        (fun t ↦ c / (max (Real.log t) (Real.exp 1) ^ (2 / 3 : ℝ) *
          max (Real.log (Real.log t)) 1 ^ (1 / 3 : ℝ))) x := by
  have he_gt1 : (1 : ℝ) < Real.exp 1 := Real.one_lt_exp_iff.mpr zero_lt_one
  have hlogx_pos : 0 < Real.log x := lt_of_lt_of_le (lt_trans zero_lt_one he_gt1) hlogx
  have hllx_ge1 : 1 ≤ Real.log (Real.log x) := by
    rw [← Real.log_exp 1]
    exact Real.log_le_log (Real.exp_pos 1) hlogx
  have hllx_pos : 0 < Real.log (Real.log x) := lt_of_lt_of_le zero_lt_one hllx_ge1
  let L : ℝ := Real.log x ^ (3 / 5 : ℝ) / Real.log (Real.log x) ^ (1 / 5 : ℝ)
  have hL_pos : 0 < L := div_pos (Real.rpow_pos_of_pos hlogx_pos _)
    (Real.rpow_pos_of_pos hllx_pos _)
  let η : ℝ → ℝ := fun t ↦ c / (max (Real.log t) (Real.exp 1) ^ (2 / 3 : ℝ) *
    max (Real.log (Real.log t)) 1 ^ (1 / 3 : ℝ))
  unfold zeroFreeOmega
  refine le_csInf ⟨η 1 * Real.log x + Real.log 1, 1, Set.mem_Ici.mpr le_rfl, rfl⟩ ?_
  rintro _ ⟨t, ht, rfl⟩
  have hη_nn : 0 ≤ η t := by
    dsimp only [η]
    have hm1 : 0 < max (Real.log t) (Real.exp 1) :=
      lt_of_lt_of_le (Real.exp_pos 1) (le_max_right _ _)
    have hm2 : 0 < max (Real.log (Real.log t)) 1 :=
      lt_of_lt_of_le zero_lt_one (le_max_right _ _)
    positivity
  by_cases hlarge_t : L ≤ Real.log t
  · have hmin1 : min c 1 * L ≤ 1 * L :=
      mul_le_mul_of_nonneg_right (min_le_right c 1) hL_pos.le
    have hηx_nn : 0 ≤ η t * Real.log x := mul_nonneg hη_nn hlogx_pos.le
    linarith
  · have hsmall_t : Real.log t < L := lt_of_not_ge hlarge_t
    have hL_le_logx : L ≤ Real.log x := by
      dsimp only [L]
      have h1 : 1 ≤ Real.log (Real.log x) ^ (1 / 5 : ℝ) := Real.one_le_rpow hllx_ge1 (by norm_num)
      have h2 : Real.log x ^ (3 / 5 : ℝ) / Real.log (Real.log x) ^ (1 / 5 : ℝ) ≤
          Real.log x ^ (3 / 5 : ℝ) := div_le_self (Real.rpow_nonneg hlogx_pos.le _) h1
      have h3 : Real.log x ^ (3 / 5 : ℝ) ≤ Real.log x ^ (1 : ℝ) :=
        Real.rpow_le_rpow_of_exponent_le (he_gt1.le.trans hlogx) (by norm_num)
      rw [Real.rpow_one] at h3
      exact h2.trans h3
    have hm1_le : max (Real.log t) (Real.exp 1) ≤ L := max_le hsmall_t.le hLe
    have hm2_le : max (Real.log (Real.log t)) 1 ≤ Real.log (Real.log x) := by
      refine max_le ?_ hllx_ge1
      by_cases hlt_pos : 0 < Real.log t
      · exact Real.log_le_log hlt_pos (hsmall_t.le.trans hL_le_logx)
      · have hlt0 : Real.log t = 0 :=
          le_antisymm (le_of_not_gt hlt_pos) (Real.log_nonneg ht)
        rw [hlt0, Real.log_zero]
        exact hllx_pos.le
    have hden_le :
        max (Real.log t) (Real.exp 1) ^ (2 / 3 : ℝ) *
            max (Real.log (Real.log t)) 1 ^ (1 / 3 : ℝ) ≤
          L ^ (2 / 3 : ℝ) * Real.log (Real.log x) ^ (1 / 3 : ℝ) := by
      have hp1 : 0 ≤ max (Real.log t) (Real.exp 1) :=
        le_trans (Real.exp_pos 1).le (le_max_right _ _)
      have hp2 : 0 ≤ max (Real.log (Real.log t)) 1 :=
        le_trans zero_le_one (le_max_right _ _)
      exact mul_le_mul
        (Real.rpow_le_rpow hp1 hm1_le (by norm_num))
        (Real.rpow_le_rpow hp2 hm2_le (by norm_num))
        (Real.rpow_nonneg hp2 _)
        (Real.rpow_nonneg hL_pos.le _)
    have hden_eq : L ^ (2 / 3 : ℝ) * Real.log (Real.log x) ^ (1 / 3 : ℝ) = Real.log x / L := by
      have hpow5 : L ^ (5 / 3 : ℝ) * Real.log (Real.log x) ^ (1 / 3 : ℝ) = Real.log x := by
        dsimp only [L]
        rw [Real.div_rpow (Real.rpow_nonneg hlogx_pos.le _) (Real.rpow_nonneg hllx_pos.le _),
          ← Real.rpow_mul hlogx_pos.le, ← Real.rpow_mul hllx_pos.le]
        have he1 : (3 / 5 : ℝ) * (5 / 3) = 1 := by norm_num
        have he2 : (1 / 5 : ℝ) * (5 / 3) = 1 / 3 := by norm_num
        rw [he1, he2, Real.rpow_one,
          div_mul_cancel₀ _ (Real.rpow_pos_of_pos hllx_pos _).ne']
      have hsplitL : L ^ (5 / 3 : ℝ) = L ^ (2 / 3 : ℝ) * L := by
        calc
          L ^ (5 / 3 : ℝ) = L ^ ((2 / 3 : ℝ) + 1) := by congr 1; norm_num
          _ = L ^ (2 / 3 : ℝ) * L ^ (1 : ℝ) := Real.rpow_add hL_pos _ _
          _ = L ^ (2 / 3 : ℝ) * L := by rw [Real.rpow_one]
      rw [hsplitL] at hpow5
      rw [eq_div_iff hL_pos.ne']
      linarith
    rw [hden_eq] at hden_le
    have hden_pos :
        0 < max (Real.log t) (Real.exp 1) ^ (2 / 3 : ℝ) *
          max (Real.log (Real.log t)) 1 ^ (1 / 3 : ℝ) := by
      have hp1 : 0 < max (Real.log t) (Real.exp 1) :=
        lt_of_lt_of_le (Real.exp_pos 1) (le_max_right _ _)
      have hp2 : 0 < max (Real.log (Real.log t)) 1 :=
        lt_of_lt_of_le zero_lt_one (le_max_right _ _)
      positivity
    have hη_ge : c * L ≤ η t * Real.log x := by
      dsimp only [η]
      rw [div_mul_eq_mul_div, le_div_iff₀ hden_pos]
      have := mul_le_mul_of_nonneg_left hden_le (mul_nonneg hc.le hL_pos.le)
      have hrhs : c * L * (Real.log x / L) = c * Real.log x := by
        field_simp [hL_pos.ne']
      linarith
    have hlogt_nn : 0 ≤ Real.log t := Real.log_nonneg ht
    have hmin_c : min c 1 * L ≤ c * L :=
      mul_le_mul_of_nonneg_right (min_le_left c 1) hL_pos.le
    linarith

end Expdb

end
