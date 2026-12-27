/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.LargeValues.LargeValueExponentProperties
import Mathlib.NumberTheory.ArithmeticFunction.Misc

/-!
# Raising large value patterns to a power

This module formalizes Lemma `power-lemma` from the blueprint's Large value estimates chapter
(`largevalue-chapter`): for `σ ≤ 1`, `τ ≥ 0`, and `k : ℕ`,
`LV(σ, k * τ) ≤ k * LV(σ, τ)`.

The proof expands `(∑_{n ∈ [N, 2N]} a_n n^{-it})^k` via `k`-fold Dirichlet convolution, bounds the
resulting coefficients using the divisor estimate `#m.divisors ≤ C_ε m^ε`, splits `[N^k, (2N)^k]`
into `k` dyadic blocks, and applies upper semicontinuity of `LV(·, τ)` with change of asymptotic
base.
-/

@[expose] public section

open Filter Topology
open scoped Expdb FourierTransform

noncomputable section

namespace Expdb

/-! ## Elementary `O(m ^ ε)` divisor bound -/

/-- For every `ε > 0`, there exists `C ≥ 1` such that `#m.divisors ≤ C * m ^ ε` for all `m ≥ 1`. -/
theorem exists_card_divisors_le_rpow {ε : ℝ} (hε : 0 < ε) :
    ∃ C : ℝ, 1 ≤ C ∧ ∀ m : ℕ, 1 ≤ m → (m.divisors.card : ℝ) ≤ C * (m : ℝ) ^ ε := by
  have hlog2 : 0 < Real.log 2 := Real.log_pos one_lt_two
  have hεlog2 : 0 < ε * Real.log 2 := mul_pos hε hlog2
  let A : ℝ := max 1 (1 / (ε * Real.log 2))
  have hA1 : 1 ≤ A := le_max_left _ _
  have hAinv : 1 / (ε * Real.log 2) ≤ A := le_max_right _ _
  have hApos : 0 < A := zero_lt_one.trans_le hA1
  let B : ℕ := ⌈(2 : ℝ) ^ (1 / ε)⌉₊ + 1
  refine ⟨A ^ B, one_le_pow₀ hA1, ?_⟩
  intro m hm
  have hm0 : m ≠ 0 := by omega
  have hdiv : (m.divisors.card : ℝ) =
      ∏ p ∈ m.primeFactors, ((m.factorization p : ℝ) + 1) := by
    rw [Nat.card_divisors hm0]
    push_cast
    rfl
  have hfacNat : ∏ p ∈ m.primeFactors, p ^ m.factorization p = m := by
    have hf := Nat.prod_factorization_pow_eq_self hm0
    rwa [Finsupp.prod, Nat.support_factorization] at hf
  have hmrpow : (m : ℝ) ^ ε =
      ∏ p ∈ m.primeFactors, ((p : ℝ) ^ ε) ^ m.factorization p := by
    have hmcast : (m : ℝ) = ∏ p ∈ m.primeFactors, ((p : ℝ) ^ m.factorization p) := by
      simpa using (congrArg (Nat.cast : ℕ → ℝ) hfacNat).symm
    rw [hmcast, ← Real.finsetProd_rpow _ _ (fun p _ ↦ pow_nonneg (Nat.cast_nonneg p) _)]
    refine Finset.prod_congr rfl fun p _ ↦ ?_
    rw [← Real.rpow_natCast, ← Real.rpow_mul (Nat.cast_nonneg p), mul_comm,
      Real.rpow_mul (Nat.cast_nonneg p), Real.rpow_natCast]
  have hfactor : ∀ p ∈ m.primeFactors,
      ((m.factorization p : ℝ) + 1) ≤
        (if p ∈ Finset.range B then A else 1) * ((p : ℝ) ^ ε) ^ m.factorization p := by
    intro p hp
    have hprime : p.Prime := Nat.prime_of_mem_primeFactors hp
    have hp2 : (2 : ℝ) ≤ (p : ℝ) := by exact_mod_cast hprime.two_le
    have hp_pos : 0 < (p : ℝ) := zero_lt_two.trans_le hp2
    let e := m.factorization p
    by_cases hpB : p ∈ Finset.range B
    · rw [ite_eq_left hpB]
      have hlogp : Real.log 2 ≤ Real.log (p : ℝ) := Real.log_le_log zero_lt_two hp2
      have hexp_eq : ((p : ℝ) ^ ε) ^ e = Real.exp ((e : ℝ) * (ε * Real.log (p : ℝ))) := by
        rw [Real.rpow_def_of_pos hp_pos ε, ← Real.exp_nat_mul]
        congr 1
        ring
      have hexp_ge : 1 + (e : ℝ) * (ε * Real.log 2) ≤ ((p : ℝ) ^ ε) ^ e := by
        rw [hexp_eq]
        have h1 : 1 + (e : ℝ) * (ε * Real.log 2) ≤
            1 + (e : ℝ) * (ε * Real.log (p : ℝ)) := by
          gcongr
        have h2 : 1 + (e : ℝ) * (ε * Real.log (p : ℝ)) ≤
            Real.exp ((e : ℝ) * (ε * Real.log (p : ℝ))) := by
          linarith [Real.add_one_le_exp ((e : ℝ) * (ε * Real.log (p : ℝ)))]
        exact h1.trans h2
      have hA_mul : 1 ≤ A * (ε * Real.log 2) := (div_le_iff₀ hεlog2).mp hAinv
      have he_le : (e : ℝ) ≤ (e : ℝ) * (A * (ε * Real.log 2)) :=
        le_mul_of_one_le_right (Nat.cast_nonneg e) hA_mul
      calc
        (e : ℝ) + 1 ≤ A + (e : ℝ) * (A * (ε * Real.log 2)) := by linarith
        _ = A * (1 + (e : ℝ) * (ε * Real.log 2)) := by ring
        _ ≤ A * ((p : ℝ) ^ ε) ^ e := mul_le_mul_of_nonneg_left hexp_ge hApos.le
    · rw [ite_eq_right hpB, one_mul]
      have hBp : B ≤ p := le_of_not_gt (fun hlt ↦ hpB (Finset.mem_range.mpr hlt))
      have h2pow_le : (2 : ℝ) ^ (1 / ε) ≤ (p : ℝ) := by
        calc
          (2 : ℝ) ^ (1 / ε) ≤ (⌈(2 : ℝ) ^ (1 / ε)⌉₊ : ℝ) := Nat.le_ceil _
          _ ≤ (B : ℝ) := by simp [B]
          _ ≤ (p : ℝ) := by exact_mod_cast hBp
      have h2_le_pε : (2 : ℝ) ≤ (p : ℝ) ^ ε := by
        calc
          (2 : ℝ) = ((2 : ℝ) ^ (1 / ε)) ^ ε := by
            rw [← Real.rpow_mul zero_le_two, one_div_mul_cancel hε.ne', Real.rpow_one]
          _ ≤ (p : ℝ) ^ ε :=
            Real.rpow_le_rpow (Real.rpow_nonneg zero_le_two _) h2pow_le hε.le
      have he2 : e + 1 ≤ 2 ^ e := Nat.succ_le_of_lt e.lt_two_pow_self
      calc
        (e : ℝ) + 1 ≤ ((2 ^ e : ℕ) : ℝ) := by exact_mod_cast he2
        _ = (2 : ℝ) ^ e := by push_cast; rfl
        _ ≤ ((p : ℝ) ^ ε) ^ e := pow_le_pow_left₀ zero_le_two h2_le_pε e
  have hprod_bound :
      ∏ p ∈ m.primeFactors, ((m.factorization p : ℝ) + 1) ≤
        (∏ p ∈ m.primeFactors, if p ∈ Finset.range B then A else 1) * (m : ℝ) ^ ε := by
    rw [hmrpow, ← Finset.prod_mul_distrib]
    gcongr with p hp
    exact hfactor p hp
  have hprod_A :
      (∏ p ∈ m.primeFactors, if p ∈ Finset.range B then A else 1) ≤ A ^ B := by
    rw [Finset.prod_ite, Finset.prod_const, Finset.prod_const_one, mul_one]
    have hcard : (m.primeFactors.filter (· ∈ Finset.range B)).card ≤ B := by
      calc
        (m.primeFactors.filter (· ∈ Finset.range B)).card ≤ (Finset.range B).card :=
          Finset.card_le_card (fun p hp ↦ (Finset.mem_filter.mp hp).2)
        _ = B := Finset.card_range B
    exact pow_le_pow_right₀ hA1 hcard
  rw [hdiv]
  exact hprod_bound.trans
    (mul_le_mul_of_nonneg_right hprod_A (Real.rpow_nonneg (Nat.cast_nonneg m) ε))

/-! ## `k`-fold Dirichlet convolution via `ArithmeticFunction ℂ` -/

/-- Restrict `a : ℕ → ℂ` to `S ∖ {0}` as an `ArithmeticFunction ℂ`. -/
private def supportedArithmeticFunction (S : Finset ℕ) (a : ℕ → ℂ) : ArithmeticFunction ℂ :=
  ⟨fun n ↦ if n ≠ 0 ∧ n ∈ S then a n else 0, by simp⟩

/-- The `k`-fold Dirichlet convolution power of `a` restricted to `S`, expressed via the monoid
power on `ArithmeticFunction ℂ`. -/
private abbrev dirichletConvPow (S : Finset ℕ) (a : ℕ → ℂ) (k : ℕ) : ArithmeticFunction ℂ :=
  supportedArithmeticFunction S a ^ k

private theorem dirichletConvPow_zero_apply (S : Finset ℕ) (a : ℕ → ℂ) (m : ℕ) :
    dirichletConvPow S a 0 m = if m = 1 then 1 else 0 := by
  rw [dirichletConvPow, pow_zero, ArithmeticFunction.one_apply]

private theorem dirichletConvPow_succ_apply (S : Finset ℕ) (a : ℕ → ℂ) (k m : ℕ) :
    dirichletConvPow S a (k + 1) m =
      if m = 0 then 0
      else ∑ n ∈ S, if n ∣ m then a n * dirichletConvPow S a k (m / n) else 0 := by
  by_cases hm : m = 0
  · subst hm
    simp
  rw [ite_eq_right hm, dirichletConvPow, pow_succ', ArithmeticFunction.mul_apply,
    Nat.sum_divisorsAntidiagonal (f := fun x y ↦
    supportedArithmeticFunction S a x * (supportedArithmeticFunction S a ^ k) y)]
  have h1 :
      ∑ n ∈ m.divisors,
          supportedArithmeticFunction S a n * (supportedArithmeticFunction S a ^ k) (m / n) =
        ∑ n ∈ m.divisors,
          if n ∈ S then a n * (supportedArithmeticFunction S a ^ k) (m / n) else 0 := by
    refine Finset.sum_congr rfl fun n hn ↦ ?_
    have hn0 : n ≠ 0 := fun h0 ↦ hm (zero_dvd_iff.mp (h0 ▸ Nat.dvd_of_mem_divisors hn))
    simp [supportedArithmeticFunction, hn0]
  rw [h1, ← Finset.sum_filter]
  symm
  rw [← Finset.sum_filter]
  refine Finset.sum_congr ?_ fun _ _ ↦ rfl
  ext n
  simp [Nat.mem_divisors, hm, and_comm]

private theorem dirichletConvPow_support_nat {A B : ℕ} (a : ℕ → ℂ) :
    ∀ {k m : ℕ}, dirichletConvPow (Finset.Icc A B) a k m ≠ 0 →
      A ^ k ≤ m ∧ m ≤ B ^ k
  | 0, m, h => by
    rw [dirichletConvPow_zero_apply] at h
    split_ifs at h with hm
    · subst hm; simp
    · exact (h rfl).elim
  | k + 1, m, h => by
    have hm0 : m ≠ 0 := fun hm ↦ h (by simp [hm])
    rw [dirichletConvPow_succ_apply, ite_eq_right hm0] at h
    obtain ⟨n, hnS, hterm⟩ := Finset.exists_ne_zero_of_sum_ne_zero h
    split_ifs at hterm with hdvd
    · have hbk : dirichletConvPow (Finset.Icc A B) a k (m / n) ≠ 0 :=
        right_ne_zero_of_mul hterm
      obtain ⟨hlow, hhigh⟩ := dirichletConvPow_support_nat a hbk
      obtain ⟨hnA, hnB⟩ := Finset.mem_Icc.mp hnS
      have hm_eq : (m / n) * n = m := Nat.div_mul_cancel hdvd
      refine ⟨?_, ?_⟩
      · calc
          A ^ (k + 1) = A ^ k * A := pow_succ A k
          _ ≤ (m / n) * n := Nat.mul_le_mul hlow hnA
          _ = m := hm_eq
      · calc
          m = (m / n) * n := hm_eq.symm
          _ ≤ B ^ k * B := Nat.mul_le_mul hhigh hnB
          _ = B ^ (k + 1) := (pow_succ B k).symm
    · exact (hterm rfl).elim

private theorem dirichletConvPow_support_real {N : ℝ} (hN : 0 < N) (a : ℕ → ℂ) {k m : ℕ}
    (h : dirichletConvPow (Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) a k m ≠ 0) :
    N ^ k ≤ (m : ℝ) ∧ (m : ℝ) ≤ (2 * N) ^ k := by
  obtain ⟨hlow, hhigh⟩ := dirichletConvPow_support_nat a h
  refine ⟨?_, ?_⟩
  · calc
      N ^ k ≤ (⌈N⌉₊ : ℝ) ^ k := pow_le_pow_left₀ hN.le (Nat.le_ceil N) k
      _ = ((⌈N⌉₊ ^ k : ℕ) : ℝ) := by push_cast; rfl
      _ ≤ (m : ℝ) := by exact_mod_cast hlow
  · calc
      (m : ℝ) ≤ ((⌊2 * N⌋₊ ^ k : ℕ) : ℝ) := by exact_mod_cast hhigh
      _ = (⌊2 * N⌋₊ : ℝ) ^ k := by push_cast; rfl
      _ ≤ (2 * N) ^ k :=
        pow_le_pow_left₀ (Nat.cast_nonneg _) (Nat.floor_le (by positivity)) k

private theorem mul_natCast_cpow_neg_mul_I {q n : ℕ} (_hq : 0 < q) (_hn : 0 < n) (t : ℝ) :
    ((q * n : ℕ) : ℂ) ^ (-((t : ℂ) * Complex.I)) =
      (q : ℂ) ^ (-((t : ℂ) * Complex.I)) * (n : ℂ) ^ (-((t : ℂ) * Complex.I)) := by
  simpa only [Nat.cast_mul] using
    Complex.natCast_mul_natCast_cpow q n (-((t : ℂ) * Complex.I))

private theorem dirichletConvPow_sum_eq_pow {N : ℝ} (hN : 1 < N) (a : ℕ → ℂ) (k : ℕ) (t : ℝ) :
    ∑ m ∈ Finset.Icc 1 (⌊2 * N⌋₊ ^ k),
        dirichletConvPow (Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) a k m *
          (m : ℂ) ^ (-((t : ℂ) * Complex.I)) =
      (dirichletPolySum N a t) ^ k := by
  have hA1 : 1 ≤ ⌈N⌉₊ := by
    have : (1 : ℝ) < (⌈N⌉₊ : ℝ) := hN.trans_le (Nat.le_ceil N)
    exact_mod_cast this.le
  induction k with
  | zero =>
    simp
  | succ k ih =>
    let A := ⌈N⌉₊
    let B := ⌊2 * N⌋₊
    rw [pow_succ (dirichletPolySum N a t) k, ← ih, dirichletPolySum]
    have hlhs :
        ∑ m ∈ Finset.Icc 1 (B ^ (k + 1)),
            dirichletConvPow (Finset.Icc A B) a (k + 1) m *
              (m : ℂ) ^ (-((t : ℂ) * Complex.I)) =
          ∑ m ∈ Finset.Icc 1 (B ^ (k + 1)),
            (∑ n ∈ Finset.Icc A B,
              if n ∣ m then a n * dirichletConvPow (Finset.Icc A B) a k (m / n) else 0) *
              (m : ℂ) ^ (-((t : ℂ) * Complex.I)) := by
      refine Finset.sum_congr rfl fun m hm ↦ ?_
      have hm0 : m ≠ 0 := by have := (Finset.mem_Icc.mp hm).1; omega
      rw [dirichletConvPow_succ_apply, ite_eq_right hm0]
    rw [hlhs]
    change ∑ m ∈ Finset.Icc 1 (B ^ (k + 1)),
        (∑ n ∈ Finset.Icc A B,
          if n ∣ m then a n * dirichletConvPow (Finset.Icc A B) a k (m / n) else 0) *
          (m : ℂ) ^ (-((t : ℂ) * Complex.I)) =
      (∑ q ∈ Finset.Icc 1 (B ^ k),
        dirichletConvPow (Finset.Icc A B) a k q * (q : ℂ) ^ (-((t : ℂ) * Complex.I))) *
        (∑ n ∈ Finset.Icc A B, a n * (n : ℂ) ^ (-((t : ℂ) * Complex.I)))
    rw [Finset.mul_sum]
    simp_rw [Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun n hn ↦ ?_
    obtain ⟨hnA, hnB⟩ := Finset.mem_Icc.mp hn
    have hn_pos : 0 < n := lt_of_lt_of_le zero_lt_one (hA1.trans hnA)
    have hsub : (Finset.Icc 1 (B ^ k)).image (· * n) ⊆ Finset.Icc 1 (B ^ (k + 1)) := by
      intro m hm
      obtain ⟨q, hq, rfl⟩ := Finset.mem_image.mp hm
      obtain ⟨hq1, hqB⟩ := Finset.mem_Icc.mp hq
      refine Finset.mem_Icc.mpr ⟨?_, ?_⟩
      · exact Nat.one_le_iff_ne_zero.mpr (Nat.mul_ne_zero (by omega) hn_pos.ne')
      · calc
          q * n ≤ B ^ k * B := Nat.mul_le_mul hqB hnB
          _ = B ^ (k + 1) := (pow_succ B k).symm
    rw [← Finset.sum_subset hsub]
    · rw [Finset.sum_image (fun q₁ _ q₂ _ h ↦ Nat.eq_of_mul_eq_mul_right hn_pos h)]
      refine Finset.sum_congr rfl fun q hq ↦ ?_
      have hq_pos : 0 < q := (Finset.mem_Icc.mp hq).1
      rw [ite_eq_left (dvd_mul_left n q), Nat.mul_div_cancel q hn_pos,
        mul_natCast_cpow_neg_mul_I hq_pos hn_pos t]
      ring
    · intro m hm hnotmem
      split_ifs with hdvd
      · have hzero : dirichletConvPow (Finset.Icc A B) a k (m / n) = 0 := by
          by_contra hne
          obtain ⟨_, hhigh⟩ := dirichletConvPow_support_nat a hne
          have hm1 : 1 ≤ m := (Finset.mem_Icc.mp hm).1
          have hqm : (m / n) * n = m := Nat.div_mul_cancel hdvd
          have hq1 : 1 ≤ m / n :=
            Nat.pos_of_ne_zero fun hq0 ↦ by rw [hq0, zero_mul] at hqm; omega
          exact hnotmem (Finset.mem_image.mpr ⟨m / n, Finset.mem_Icc.mpr ⟨hq1, hhigh⟩, hqm⟩)
        simp [hzero]
      · simp

private theorem norm_dirichletConvPow_le {S : Finset ℕ} {a : ℕ → ℂ}
    (ha : ∀ n ∈ S, ‖a n‖ ≤ 1) {C η : ℝ} (hC : 1 ≤ C) (hη : 0 ≤ η)
    (hdiv : ∀ m : ℕ, 1 ≤ m → (m.divisors.card : ℝ) ≤ C * (m : ℝ) ^ η) :
    ∀ (k : ℕ) {m : ℕ}, 1 ≤ m → ‖dirichletConvPow S a k m‖ ≤ (C * (m : ℝ) ^ η) ^ k
  | 0, m, _ => by
    rw [dirichletConvPow_zero_apply, pow_zero]
    split_ifs <;> norm_num
  | k + 1, m, hm => by
    have hm0 : m ≠ 0 := by omega
    have hCpos : 0 ≤ C := zero_le_one.trans hC
    have hMnonneg : 0 ≤ (C * (m : ℝ) ^ η) ^ k :=
      pow_nonneg (mul_nonneg hCpos (Real.rpow_nonneg (Nat.cast_nonneg m) η)) k
    calc
      ‖dirichletConvPow S a (k + 1) m‖ ≤
          ∑ n ∈ S, ‖if n ∣ m then a n * dirichletConvPow S a k (m / n) else 0‖ := by
        rw [dirichletConvPow_succ_apply, ite_eq_right hm0]
        exact norm_sum_le _ _
      _ ≤ ∑ n ∈ S, if n ∣ m then (C * (m : ℝ) ^ η) ^ k else 0 := by
        refine Finset.sum_le_sum fun n hn ↦ ?_
        split_ifs with hdvd
        · have hqm : (m / n) * n = m := Nat.div_mul_cancel hdvd
          have hq1 : 1 ≤ m / n :=
            Nat.pos_of_ne_zero fun hq0 ↦ by rw [hq0, zero_mul] at hqm; omega
          have hqle : ((m / n : ℕ) : ℝ) ≤ (m : ℝ) := by exact_mod_cast Nat.div_le_self m n
          have hih := (norm_dirichletConvPow_le ha hC hη hdiv k hq1).trans
            (pow_le_pow_left₀
              (mul_nonneg hCpos (Real.rpow_nonneg (Nat.cast_nonneg _) η))
              (mul_le_mul_of_nonneg_left
                (Real.rpow_le_rpow (Nat.cast_nonneg _) hqle hη) hCpos) k)
          rw [norm_mul]
          calc
            ‖a n‖ * ‖dirichletConvPow S a k (m / n)‖ ≤ 1 * (C * (m : ℝ) ^ η) ^ k :=
              mul_le_mul (ha n hn) hih (norm_nonneg _) zero_le_one
            _ = (C * (m : ℝ) ^ η) ^ k := one_mul _
        · simp
      _ = ((S.filter (· ∣ m)).card : ℝ) * (C * (m : ℝ) ^ η) ^ k := by
        rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul]
      _ ≤ (m.divisors.card : ℝ) * (C * (m : ℝ) ^ η) ^ k := by
        have hsub : S.filter (· ∣ m) ⊆ m.divisors := fun n hn ↦
          Nat.mem_divisors.mpr ⟨(Finset.mem_filter.mp hn).2, by omega⟩
        have hcard : ((S.filter (· ∣ m)).card : ℝ) ≤ (m.divisors.card : ℝ) := by
          exact_mod_cast Finset.card_le_card hsub
        exact mul_le_mul_of_nonneg_right hcard hMnonneg
      _ ≤ (C * (m : ℝ) ^ η) * (C * (m : ℝ) ^ η) ^ k :=
        mul_le_mul_of_nonneg_right (hdiv m hm) hMnonneg
      _ = (C * (m : ℝ) ^ η) ^ (k + 1) := (pow_succ' _ k).symm

/-! ## Dyadic block decomposition -/

private def inDyadicBlock (N : ℝ) (k j : ℕ) (x : ℝ) : Prop :=
  if j = 0 then N ^ k ≤ x ∧ x ≤ 2 * N ^ k
  else (2 : ℝ) ^ j * N ^ k < x ∧ x ≤ 2 * ((2 : ℝ) ^ j * N ^ k)

private theorem inDyadicBlock_bounds {N : ℝ} {k j : ℕ} {x : ℝ}
    (h : inDyadicBlock N k j x) :
    (2 : ℝ) ^ j * N ^ k ≤ x ∧ x ≤ 2 * ((2 : ℝ) ^ j * N ^ k) := by
  unfold inDyadicBlock at h
  split_ifs at h with hj
  · subst hj
    simpa using h
  · exact ⟨h.1.le, h.2⟩

open Classical in
private theorem sum_inDyadicBlock {N : ℝ} (hN : 0 < N) (k : ℕ) :
    ∀ {r : ℕ}, 1 ≤ r → ∀ {x : ℝ},
      N ^ k ≤ x ∧ x ≤ (2 : ℝ) ^ r * N ^ k →
      ∀ v : ℂ, (∑ j ∈ Finset.range r, if inDyadicBlock N k j x then v else 0) = v
  | 0, hr, _, _, _ => by omega
  | r + 1, _, x, hx, v => by
    rcases eq_or_ne r 0 with rfl | hr0
    · simp only [Nat.zero_add, Finset.range_one, Finset.sum_singleton, pow_one] at hx ⊢
      have h0 : inDyadicBlock N k 0 x := hx
      exact ite_eq_left h0
    · have hr1 : 1 ≤ r := Nat.one_le_iff_ne_zero.mpr hr0
      rw [Finset.sum_range_succ]
      by_cases hle : x ≤ (2 : ℝ) ^ r * N ^ k
      · rw [sum_inDyadicBlock hN k hr1 ⟨hx.1, hle⟩ v]
        have hnot : ¬ inDyadicBlock N k r x := by
          simp only [inDyadicBlock, hr0, ↓reduceIte, not_and_or]
          exact Or.inl (not_lt.mpr hle)
        rw [ite_eq_right hnot, add_zero]
      · have hgt : (2 : ℝ) ^ r * N ^ k < x := lt_of_not_ge hle
        have hzero : (∑ j ∈ Finset.range r, if inDyadicBlock N k j x then v else 0) = 0 := by
          refine Finset.sum_eq_zero fun j hj ↦ ?_
          have hjlt : j + 1 ≤ r := Finset.mem_range.mp hj
          have hnot : ¬ inDyadicBlock N k j x := by
            intro hmem
            have hup := (inDyadicBlock_bounds hmem).2
            have hpow_le : 2 * ((2 : ℝ) ^ j * N ^ k) ≤ (2 : ℝ) ^ r * N ^ k := by
              rw [show 2 * ((2 : ℝ) ^ j * N ^ k) = (2 : ℝ) ^ (j + 1) * N ^ k by
                rw [pow_succ']; ring]
              exact mul_le_mul_of_nonneg_right
                (pow_le_pow_right₀ one_le_two hjlt) (pow_nonneg hN.le k)
            linarith
          exact ite_eq_right hnot
        have hyes : inDyadicBlock N k r x := by
          simp only [inDyadicBlock, hr0, ↓reduceIte]
          refine ⟨hgt, ?_⟩
          calc
            x ≤ (2 : ℝ) ^ (r + 1) * N ^ k := hx.2
            _ = 2 * ((2 : ℝ) ^ r * N ^ k) := by rw [pow_succ']; ring
        rw [hzero, zero_add, ite_eq_left hyes]

open Classical in
private noncomputable def dyadicBlockCoeff (N : ℝ) (a : ℕ → ℂ) (k j m : ℕ) : ℂ :=
  if inDyadicBlock N k j (m : ℝ) then
    dirichletConvPow (Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) a k m
  else 0

private theorem sum_dyadicBlock_dirichletPolySum {N : ℝ} (hN : 1 < N) (a : ℕ → ℂ)
    {k : ℕ} (hk : 1 ≤ k) (t : ℝ) :
    ∑ j ∈ Finset.range k,
        dirichletPolySum ((2 : ℝ) ^ j * N ^ k) (dyadicBlockCoeff N a k j) t =
      (dirichletPolySum N a t) ^ k := by
  classical
  have hNpos : 0 < N := zero_lt_one.trans hN
  let B := ⌊2 * N⌋₊
  let U := max (B ^ k) ⌊(2 : ℝ) ^ k * N ^ k⌋₊
  have hblock_eq (j : ℕ) (hj : j ∈ Finset.range k) :
      dirichletPolySum ((2 : ℝ) ^ j * N ^ k) (dyadicBlockCoeff N a k j) t =
        ∑ m ∈ Finset.Icc 1 U,
          (if inDyadicBlock N k j (m : ℝ) then
            dirichletConvPow (Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) a k m *
              (m : ℂ) ^ (-((t : ℂ) * Complex.I))
          else 0) := by
    rw [dirichletPolySum]
    let Nj := (2 : ℝ) ^ j * N ^ k
    have hNj1 : 1 < Nj := by
      dsimp [Nj]
      have h1 : (1 : ℝ) ≤ (2 : ℝ) ^ j := one_le_pow₀ one_le_two
      have h2 : (1 : ℝ) < N ^ k := one_lt_pow₀ hN (by omega)
      nlinarith
    have hsub : Finset.Icc ⌈Nj⌉₊ ⌊2 * Nj⌋₊ ⊆ Finset.Icc 1 U := by
      intro m hm
      obtain ⟨hm1, hm2⟩ := Finset.mem_Icc.mp hm
      refine Finset.mem_Icc.mpr ⟨?_, ?_⟩
      · have hceil1 : 1 ≤ ⌈Nj⌉₊ := by
          have : (1 : ℝ) < (⌈Nj⌉₊ : ℝ) := hNj1.trans_le (Nat.le_ceil Nj)
          exact_mod_cast this.le
        exact hceil1.trans hm1
      · have hjlt : j + 1 ≤ k := Finset.mem_range.mp hj
        have h2Nj : 2 * Nj ≤ (2 : ℝ) ^ k * N ^ k := by
          dsimp [Nj]
          rw [show 2 * ((2 : ℝ) ^ j * N ^ k) = (2 : ℝ) ^ (j + 1) * N ^ k by
            rw [pow_succ']; ring]
          exact mul_le_mul_of_nonneg_right
            (pow_le_pow_right₀ one_le_two hjlt) (pow_nonneg hNpos.le k)
        exact (hm2.trans (Nat.floor_mono h2Nj)).trans (le_max_right _ _)
    rw [← Finset.sum_subset hsub]
    · refine Finset.sum_congr rfl fun m _ ↦ ?_
      simp only [dyadicBlockCoeff]
      split_ifs <;> simp
    · intro m _ hnotmem
      have hnot : ¬ inDyadicBlock N k j (m : ℝ) := by
        intro hmem
        obtain ⟨hlow, hhigh⟩ := inDyadicBlock_bounds hmem
        exact hnotmem (Finset.mem_Icc.mpr
          ⟨Nat.ceil_le.mpr hlow, Nat.le_floor hhigh⟩)
      exact ite_eq_right hnot
  rw [Finset.sum_congr rfl hblock_eq, Finset.sum_comm, ← dirichletConvPow_sum_eq_pow hN a k t]
  have hsubB : Finset.Icc 1 (B ^ k) ⊆ Finset.Icc 1 U :=
    Finset.Icc_subset_Icc_right (le_max_left _ _)
  rw [← Finset.sum_subset hsubB]
  · refine Finset.sum_congr rfl fun m _ ↦ ?_
    by_cases hbm : dirichletConvPow (Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) a k m = 0
    · simp [hbm]
    · obtain ⟨hlow, hhigh⟩ := dirichletConvPow_support_real hNpos a hbm
      have hhigh' : (m : ℝ) ≤ (2 : ℝ) ^ k * N ^ k := by
        simpa [mul_pow] using hhigh
      exact sum_inDyadicBlock hNpos k hk ⟨hlow, hhigh'⟩
        (dirichletConvPow (Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) a k m *
          (m : ℂ) ^ (-((t : ℂ) * Complex.I)))
  · intro m hm hnotmem
    have hbm : dirichletConvPow (Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊) a k m = 0 := by
      by_contra hne
      obtain ⟨_, hhigh⟩ := dirichletConvPow_support_nat a hne
      exact hnotmem (Finset.mem_Icc.mpr ⟨(Finset.mem_Icc.mp hm).1, hhigh⟩)
    simp [hbm]

/-! ## Power-asymptotic helpers and the main power lemma -/

/-- **Raising to a power** (blueprint Lemma `power-lemma`): for `σ ≤ 1` and `k : ℕ`,
`LV(σ, k * τ) ≤ k * LV(σ, τ)`. -/
theorem largeValueExponent_mul_nat_le {σ τ : ℝ} (hσ : σ ≤ 1) (k : ℕ) :
    largeValueExponent σ ((k : ℝ) * τ) ≤ (k : ℝ) * largeValueExponent σ τ := by
  by_cases hk0 : k = 0
  · subst hk0
    simp [largeValueExponent_zero_right hσ]
  have hk1 : 1 ≤ k := Nat.one_le_iff_ne_zero.mpr hk0
  have hkR : 0 < (k : ℝ) := by exact_mod_cast hk1
  rw [largeValueExponent_le_iff hσ]
  apply isLargeValueBound_of_forall_gt
  intro γ hγ
  have hγdiv : largeValueExponent σ τ < γ / (k : ℝ) := (lt_div_iff₀ hkR).mpr (by linarith)
  have husc := upperSemicontinuousOn_largeValueExponent_Iic τ σ hσ (γ / (k : ℝ)) hγdiv
  rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff] at husc
  obtain ⟨δ, hδpos, hδusc⟩ := husc
  let η : ℝ := δ / (2 * (k : ℝ))
  have hηpos : 0 < η := by dsimp [η]; positivity
  let σ' : ℝ := σ - (k : ℝ) * η
  have hσ'le : σ' ≤ 1 := by
    have : 0 ≤ (k : ℝ) * η := by positivity
    dsimp [σ']
    linarith
  have hdist : dist σ' σ < δ := by
    rw [Real.dist_eq]
    have hdiff : σ' - σ = -(δ / 2) := by
      dsimp [σ', η]
      field_simp [hkR.ne']
      ring
    rw [hdiff, abs_neg, abs_of_pos (half_pos hδpos)]
    linarith
  have hLVσ' : (k : ℝ) * largeValueExponent σ' τ ≤ γ := by
    have hlt := hδusc hdist hσ'le
    have := (lt_div_iff₀ hkR).mp hlt
    linarith
  obtain ⟨C_div, hC_div, hdiv_le⟩ := exists_card_divisors_le_rpow hηpos
  intro P hNunb hTasym hVasym
  let N : VariableObject ℝ := fun i ↦ (P i).N
  have hN1 : ∀ i, 1 ≤ N i := fun i ↦ (P i).one_le_N
  have hNpos : ∀ i, 0 < N i := fun i ↦ (P i).N_pos
  let M : VariableObject ℝ := fun i ↦ (C_div * ((2 * N i) ^ k) ^ η) ^ k
  have hM1 : ∀ i, 1 ≤ M i := fun i ↦ by
    dsimp [M]
    have h2N : 1 ≤ 2 * N i := by linarith [hN1 i]
    exact one_le_pow₀ (one_le_mul_of_one_le_of_one_le hC_div
      (Real.one_le_rpow (one_le_pow₀ h2N) hηpos.le))
  have hMpos : ∀ i, 0 < M i := fun i ↦ zero_lt_one.trans_le (hM1 i)
  let KM : ℝ := (C_div * ((2 : ℝ) ^ k) ^ η) ^ k
  have hKMpos : 0 < KM := by
    dsimp [KM]
    exact pow_pos (mul_pos (zero_lt_one.trans_le hC_div)
      (Real.rpow_pos_of_pos (by positivity) η)) k
  have hMeq : ∀ i, M i = KM * N i ^ ((k : ℝ) * ((k : ℝ) * η)) := fun i ↦ by
    dsimp [M, KM]
    rw [mul_pow (2 : ℝ) (N i) k,
      Real.mul_rpow (by positivity) (pow_nonneg (hNpos i).le k),
      ← Real.rpow_natCast (N i) k, ← Real.rpow_mul (hNpos i).le,
      mul_comm (k : ℝ) η, ← mul_assoc, mul_pow,
      ← Real.rpow_natCast (N i ^ (η * (k : ℝ))) k, ← Real.rpow_mul (hNpos i).le]
    congr 2
    ring
  have hMasym : IsPowerAsymptotic (fun i ↦ (k : ℝ) * M i) N ((k : ℝ) * ((k : ℝ) * η)) := by
    have hconst : IsPowerAsymptotic (fun _ : ℕ ↦ (k : ℝ) * KM) N 0 :=
      isPowerAsymptotic_zero_of_tendsto_pos (mul_pos hkR hKMpos) tendsto_const_nhds hN1 hNunb
    have hrpow : IsPowerAsymptotic (fun i ↦ N i ^ ((k : ℝ) * ((k : ℝ) * η))) N
        ((k : ℝ) * ((k : ℝ) * η)) :=
      ⟨VariableObject.fixed _, IsEqUpToInfinitesimal.refl _, Eventually.of_forall fun _ ↦ rfl⟩
    have hmul := hconst.mul hrpow hN1
    rw [zero_add] at hmul
    convert hmul using 1
    ext i
    rw [Pi.mul_apply, hMeq i, mul_assoc]
  let V' : VariableObject ℝ := fun i ↦ (P i).V ^ k / ((k : ℝ) * M i)
  have hV'asym : IsPowerAsymptotic V' N ((k : ℝ) * σ') := by
    have hdiv := (hVasym.pow hN1 k).div hMasym hN1
    convert hdiv using 1
    dsimp [σ']
    ring
  let Wblock : ℕ → ℕ → Finset ℝ := fun j i ↦
    (P i).W.filter (fun t ↦
      (P i).V ^ k / (k : ℝ) ≤
        ‖dirichletPolySum ((2 : ℝ) ^ j * N i ^ k) (dyadicBlockCoeff (N i) (P i).a k j) t‖)
  have hcover (i : ℕ) : (P i).W ⊆ (Finset.range k).biUnion (fun j ↦ Wblock j i) := by
    intro t ht
    by_contra hnot
    have hall : ∀ j ∈ Finset.range k,
        ‖dirichletPolySum ((2 : ℝ) ^ j * N i ^ k) (dyadicBlockCoeff (N i) (P i).a k j) t‖ <
          (P i).V ^ k / (k : ℝ) := by
      intro j hj
      by_contra hge
      exact hnot (Finset.mem_biUnion.mpr
        ⟨j, hj, Finset.mem_filter.mpr ⟨ht, le_of_not_gt hge⟩⟩)
    have hsum_lt :
        ∑ j ∈ Finset.range k,
            ‖dirichletPolySum ((2 : ℝ) ^ j * N i ^ k)
              (dyadicBlockCoeff (N i) (P i).a k j) t‖ <
          (P i).V ^ k := by
      calc
        ∑ j ∈ Finset.range k,
            ‖dirichletPolySum ((2 : ℝ) ^ j * N i ^ k)
              (dyadicBlockCoeff (N i) (P i).a k j) t‖ <
          ∑ _j ∈ Finset.range k, (P i).V ^ k / (k : ℝ) :=
          Finset.sum_lt_sum_of_nonempty ⟨0, Finset.mem_range.mpr (by omega)⟩ hall
        _ = (P i).V ^ k := by
          rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul, mul_div_cancel₀ _ hkR.ne']
    have hVpow : (P i).V ^ k ≤
        ∑ j ∈ Finset.range k,
          ‖dirichletPolySum ((2 : ℝ) ^ j * N i ^ k)
            (dyadicBlockCoeff (N i) (P i).a k j) t‖ := by
      calc
        (P i).V ^ k ≤ ‖dirichletPolySum (N i) (P i).a t‖ ^ k :=
          pow_le_pow_left₀ (P i).V_pos.le ((P i).large_values t ht) k
        _ = ‖(dirichletPolySum (N i) (P i).a t) ^ k‖ := (norm_pow _ k).symm
        _ = ‖∑ j ∈ Finset.range k,
              dirichletPolySum ((2 : ℝ) ^ j * N i ^ k)
                (dyadicBlockCoeff (N i) (P i).a k j) t‖ := by
          rw [sum_dyadicBlock_dirichletPolySum (P i).one_lt_N (P i).a hk1 t]
        _ ≤ _ := norm_sum_le _ _
    exact (not_lt_of_ge hVpow) hsum_lt
  have hblock_pb : ∀ j ∈ Finset.range k,
      IsPowerBounded (fun i ↦ ((Wblock j i).card : ℝ)) N γ := by
    intro j _
    let Nj : VariableObject ℝ := fun i ↦ (2 : ℝ) ^ j * N i ^ k
    have hNj_gt : ∀ i, 1 < Nj i := fun i ↦ by
      dsimp [Nj]
      have h1 : (1 : ℝ) ≤ (2 : ℝ) ^ j := one_le_pow₀ one_le_two
      have h2 : (1 : ℝ) < N i ^ k := one_lt_pow₀ (P i).one_lt_N hk0
      nlinarith
    have hNj_ge_N : ∀ i, N i ≤ Nj i := fun i ↦ by
      dsimp [Nj]
      have h1 : (1 : ℝ) ≤ (2 : ℝ) ^ j := one_le_pow₀ one_le_two
      have h2 : N i ^ 1 ≤ N i ^ k := pow_le_pow_right₀ (hN1 i) hk1
      rw [pow_one] at h2
      calc
        N i ≤ N i ^ k := h2
        _ = 1 * N i ^ k := (one_mul _).symm
        _ ≤ (2 : ℝ) ^ j * N i ^ k :=
          mul_le_mul_of_nonneg_right h1 (pow_nonneg (hNpos i).le k)
    have hNj_unb : Nj.IsUnbounded := by
      have hNtop : Tendsto N atTop atTop :=
        (VariableObject.isUnbounded_iff_tendsto_atTop fun i ↦ (hNpos i).le).mp hNunb
      exact (VariableObject.isUnbounded_iff_tendsto_atTop
        fun i ↦ (zero_lt_one.trans (hNj_gt i)).le).mpr
        (tendsto_atTop_mono hNj_ge_N hNtop)
    have hNjasym : IsPowerAsymptotic Nj N (k : ℝ) := by
      have hconst : IsPowerAsymptotic (fun _ : ℕ ↦ (2 : ℝ) ^ j) N 0 :=
        isPowerAsymptotic_zero_of_tendsto_pos (by positivity) tendsto_const_nhds hN1 hNunb
      have hpow : IsPowerAsymptotic (fun i ↦ N i ^ k) N (k : ℝ) := by
        convert (isPowerAsymptotic_self N).pow hN1 k using 1
        ring
      have hmul := hconst.mul hpow hN1
      rw [zero_add] at hmul
      exact hmul
    have hT_Nj : IsPowerAsymptotic (fun i ↦ (P i).T) Nj τ := by
      have hcb := hTasym.change_base hNjasym hkR hN1
      rwa [mul_div_cancel_left₀ _ hkR.ne'] at hcb
    have hV'_Nj : IsPowerAsymptotic V' Nj σ' := by
      have hcb := hV'asym.change_base hNjasym hkR hN1
      rwa [mul_div_cancel_left₀ _ hkR.ne'] at hcb
    let Q : VariableObject LargeValuePattern := fun i ↦
      { N := Nj i
        T := (P i).T
        V := V' i
        a := fun m ↦ ((M i : ℂ))⁻¹ * dyadicBlockCoeff (N i) (P i).a k j m
        t₀ := (P i).t₀
        W := Wblock j i
        one_lt_N := hNj_gt i
        T_pos := (P i).T_pos
        V_pos := div_pos (pow_pos (P i).V_pos k) (mul_pos hkR (hMpos i))
        oneBounded_a := by
          intro m
          rw [norm_mul, norm_inv, Complex.norm_real, Real.norm_of_nonneg (hMpos i).le]
          apply (inv_mul_le_iff₀ (hMpos i)).mpr
          rw [mul_one]
          classical
          simp only [dyadicBlockCoeff]
          split_ifs with hmem
          · by_cases hbm :
              dirichletConvPow (Finset.Icc ⌈N i⌉₊ ⌊2 * N i⌋₊) (P i).a k (m : ℕ) = 0
            · rw [hbm, norm_zero]; exact (hMpos i).le
            · obtain ⟨hlow, hhigh⟩ := dirichletConvPow_support_real (hNpos i) (P i).a hbm
              have hm1 : 1 ≤ (m : ℕ) := by
                have : (1 : ℝ) < ((m : ℕ) : ℝ) :=
                  (one_lt_pow₀ (P i).one_lt_N hk0).trans_le hlow
                exact_mod_cast this.le
              have hnorm := norm_dirichletConvPow_le
                (fun n hn ↦ (P i).norm_a_le_one hn) hC_div hηpos.le hdiv_le k hm1
              exact hnorm.trans (pow_le_pow_left₀
                (mul_nonneg (zero_le_one.trans hC_div)
                  (Real.rpow_nonneg (Nat.cast_nonneg _) η))
                (mul_le_mul_of_nonneg_left
                  (Real.rpow_le_rpow (Nat.cast_nonneg _) hhigh hηpos.le)
                  (zero_le_one.trans hC_div)) k)
          · rw [norm_zero]; exact (hMpos i).le
        W_subset := fun t ht ↦ (P i).W_subset t (Finset.mem_filter.mp ht).1
        oneSeparated_W := by
          intro x y hxy
          exact @(P i).oneSeparated_W
            ⟨x.1, (Finset.mem_filter.mp x.2).1⟩
            ⟨y.1, (Finset.mem_filter.mp y.2).1⟩
            (fun h ↦ hxy (Subtype.ext (Subtype.mk.inj h)))
        large_values := by
          intro t ht
          have hlarge := (Finset.mem_filter.mp ht).2
          have hpull : dirichletPolySum (Nj i)
              (fun m ↦ ((M i : ℂ))⁻¹ * dyadicBlockCoeff (N i) (P i).a k j m) t =
              ((M i : ℂ))⁻¹ *
                dirichletPolySum (Nj i) (dyadicBlockCoeff (N i) (P i).a k j) t := by
            simp only [dirichletPolySum, Finset.mul_sum, mul_assoc]
          rw [hpull, norm_mul, norm_inv, Complex.norm_real, Real.norm_of_nonneg (hMpos i).le]
          dsimp [V']
          rw [div_mul_eq_div_div, div_eq_inv_mul ((P i).V ^ k / (k : ℝ)) (M i)]
          exact mul_le_mul_of_nonneg_left hlarge (inv_nonneg.mpr (hMpos i).le) }
    have hQpb := isLargeValueBound_largeValueExponent σ' τ Q hNj_unb hT_Nj hV'_Nj
    exact (hQpb.change_base hNjasym hN1).mono (Eventually.of_forall hN1) hLVσ'
  have hsum_pb := isPowerBounded_finset_sum (Finset.range k) hN1 hblock_pb
  refine hsum_pb.of_norm_le (Eventually.of_forall fun i ↦ ?_)
  rw [Real.norm_of_nonneg (Nat.cast_nonneg _)]
  exact_mod_cast (Finset.card_le_card (hcover i)).trans Finset.card_biUnion_le

end Expdb

end
