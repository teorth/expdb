/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.LargeValues.MeanValue
public import Expdb.ExponentialSums.ExponentPairs
import Expdb.ExponentialSums.ExponentSumGrowthNonAsymptotic
import Mathlib.Analysis.Real.Pi.Bounds

/-!
# Halász's method, Montgomery's large values theorem, and exponent-pair consequences

This module formalizes Theorem `montgomery-lv`, Corollary `exp-lv`, and Theorem `huxley-lv` from
the blueprint's Large value estimates chapter (`largevalue-chapter`):

- `Expdb.largeValueExponent_le_two_sub_two_mul_of_sSup_beta_lt` (Theorem `montgomery-lv`):
  if `sup_{1 ≤ τ' ≤ τ} β(1 / τ') * τ' < 2σ - 1` (vacuous for `τ < 1`), then `LV(σ, τ) ≤ 2 - 2σ`;
- `Expdb.IsExponentPair.largeValueExponent_le` (Corollary `exp-lv`): converting any exponent pair
  `(k, ℓ)` into a large values estimate;
- `Expdb.largeValueExponent_le_huxley` (Theorem `huxley-lv`): Huxley's large values theorem
  `LV(σ, τ) ≤ max (2 - 2σ) (4 + τ - 6σ)`.
-/

@[expose] public section

open Filter Topology
open scoped Expdb FourierTransform NNReal

noncomputable section

namespace Expdb

/-! ## Elementary Cauchy–Schwarz and Halász duality -/

private theorem sq_finset_sum_le_card_mul_sum_sq {ι : Type*} (s : Finset ι) (f : ι → ℝ) :
    (∑ i ∈ s, f i) ^ 2 ≤ (s.card : ℝ) * ∑ i ∈ s, f i ^ 2 := by
  have hnonneg : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, (f i - f j) ^ 2 :=
    Finset.sum_nonneg fun i _ ↦ Finset.sum_nonneg fun j _ ↦ sq_nonneg _
  have hexpand :
      ∑ i ∈ s, ∑ j ∈ s, (f i - f j) ^ 2 =
        2 * (s.card : ℝ) * (∑ i ∈ s, f i ^ 2) - 2 * (∑ i ∈ s, f i) ^ 2 := by
    have hinner (i : ι) :
        ∑ j ∈ s, (f i - f j) ^ 2 =
          (s.card : ℝ) * f i ^ 2 - 2 * f i * (∑ j ∈ s, f j) + ∑ j ∈ s, f j ^ 2 := by
      have hfun : (fun j ↦ (f i - f j) ^ 2) =
          fun j ↦ (f i ^ 2 - 2 * f i * f j) + f j ^ 2 := by
        funext j; ring
      simp_rw [hfun]
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul,
        ← Finset.mul_sum]
    simp_rw [hinner]
    rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_const,
      nsmul_eq_mul]
    have hmid : ∑ x ∈ s, 2 * f x * ∑ j ∈ s, f j = 2 * (∑ i ∈ s, f i) ^ 2 := by
      rw [← Finset.sum_mul]
      have h2 : ∑ x ∈ s, 2 * f x = 2 * ∑ x ∈ s, f x := by rw [← Finset.mul_sum]
      rw [h2]
      ring
    rw [hmid]
    ring
  linarith

private theorem cpow_sub_eq_mul_conj {n : ℕ} (hn : 0 < n) (t t' : ℝ) :
    (n : ℂ) ^ (-((t : ℂ) * Complex.I)) *
        starRingEnd ℂ ((n : ℂ) ^ (-((t' : ℂ) * Complex.I))) =
      (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * Complex.I)) := by
  rw [natCast_cpow_neg_mul_I hn t, natCast_cpow_neg_mul_I hn t',
    natCast_cpow_neg_mul_I hn (t - t')]
  rw [← Circle.coe_inv_eq_conj, ← Circle.coe_mul, ← AddChar.map_neg_eq_inv,
    ← AddChar.map_add_eq_mul]
  congr 2
  ring

/-- **Halász duality inequality** for a large value pattern:
`(|W| * V)^2 ≤ 3 * N * ∑_{t, t' ∈ W} ‖∑_{n ∈ [N, 2N]} n^{-i(t - t')}‖`. -/
theorem halasz_card_sq_mul_sq_le (P : LargeValuePattern) :
    (P.W.card : ℝ) ^ 2 * P.V ^ 2 ≤
      3 * P.N * ∑ t ∈ P.W, ∑ t' ∈ P.W,
        ‖∑ n ∈ Finset.Icc ⌈P.N⌉₊ ⌊2 * P.N⌋₊,
          (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * Complex.I))‖ := by
  let S := Finset.Icc ⌈P.N⌉₊ ⌊2 * P.N⌋₊
  let D : ℝ → ℂ := dirichletPolySum P.N P.a
  let c : ℝ → ℂ := fun t ↦ starRingEnd ℂ (D t) / (‖D t‖ : ℂ)
  have hc_norm (t : ℝ) (ht : t ∈ P.W) : ‖c t‖ = 1 := by
    have hDpos : 0 < ‖D t‖ := P.V_pos.trans_le (P.large_values t ht)
    dsimp [c]
    rw [norm_div, RCLike.norm_conj, Complex.norm_real, Real.norm_of_nonneg hDpos.le,
      div_self hDpos.ne']
  have hcD (t : ℝ) (ht : t ∈ P.W) : c t * D t = (‖D t‖ : ℂ) := by
    have hDpos : 0 < ‖D t‖ := P.V_pos.trans_le (P.large_values t ht)
    have hDne : (‖D t‖ : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hDpos.ne'
    dsimp [c]
    rw [div_mul_eq_mul_div, Complex.conj_mul', ← Complex.ofReal_pow, sq,
      Complex.ofReal_mul, mul_div_cancel_right₀ _ hDne]
  have hWV_le : (P.W.card : ℝ) * P.V ≤ ‖∑ t ∈ P.W, c t * D t‖ := by
    have hsum_eq : ∑ t ∈ P.W, c t * D t = ((∑ t ∈ P.W, ‖D t‖ : ℝ) : ℂ) := by
      rw [Complex.ofReal_sum]
      exact Finset.sum_congr rfl hcD
    rw [hsum_eq, Complex.norm_real,
      Real.norm_of_nonneg (Finset.sum_nonneg fun _ _ ↦ norm_nonneg _)]
    calc
      (P.W.card : ℝ) * P.V = ∑ _t ∈ P.W, P.V := by simp [Finset.sum_const, nsmul_eq_mul]
      _ ≤ ∑ t ∈ P.W, ‖D t‖ := Finset.sum_le_sum P.large_values
  let B : ℕ → ℂ := fun n ↦ ∑ t ∈ P.W, c t * (n : ℂ) ^ (-((t : ℂ) * Complex.I))
  have hswap : ∑ t ∈ P.W, c t * D t = ∑ n ∈ S, P.a n * B n := by
    dsimp [D, dirichletPolySum, S, B]
    simp_rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun n _ ↦ Finset.sum_congr rfl fun t _ ↦ by ring
  have hcardS : (S.card : ℝ) ≤ 3 * P.N := by
    have h1 : (S.card : ℝ) ≤ (⌊2 * P.N⌋₊ : ℝ) + 1 := by
      dsimp [S]
      rw [Nat.card_Icc]
      exact_mod_cast Nat.sub_le _ _
    have h2 : (⌊2 * P.N⌋₊ : ℝ) ≤ 2 * P.N := Nat.floor_le (by linarith [P.one_le_N])
    linarith [P.one_le_N]
  have hCS : ‖∑ t ∈ P.W, c t * D t‖ ^ 2 ≤ (3 * P.N) * ∑ n ∈ S, ‖B n‖ ^ 2 := by
    have h1 : ‖∑ t ∈ P.W, c t * D t‖ ≤ ∑ n ∈ S, ‖B n‖ := by
      rw [hswap]
      refine (norm_sum_le S _).trans (Finset.sum_le_sum fun n hn ↦ ?_)
      rw [norm_mul]
      have ha1 : ‖P.a n‖ ≤ 1 := P.norm_a_le_one hn
      nlinarith [norm_nonneg (B n)]
    have h2 : ‖∑ t ∈ P.W, c t * D t‖ ^ 2 ≤ (∑ n ∈ S, ‖B n‖) ^ 2 :=
      pow_le_pow_left₀ (norm_nonneg _) h1 2
    exact h2.trans ((sq_finset_sum_le_card_mul_sum_sq S (fun n ↦ ‖B n‖)).trans
      (mul_le_mul_of_nonneg_right hcardS (Finset.sum_nonneg fun _ _ ↦ sq_nonneg _)))
  have hexpand_B :
      ∑ n ∈ S, ‖B n‖ ^ 2 ≤
        ∑ t ∈ P.W, ∑ t' ∈ P.W,
          ‖∑ n ∈ S, (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * Complex.I))‖ := by
    have hident :
        ((∑ n ∈ S, ‖B n‖ ^ 2 : ℝ) : ℂ) =
          ∑ t ∈ P.W, ∑ t' ∈ P.W,
            c t * starRingEnd ℂ (c t') *
              ∑ n ∈ S, (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * Complex.I)) := by
      rw [Complex.ofReal_sum]
      have hBn (n : ℕ) (hn : n ∈ S) :
          ((‖B n‖ ^ 2 : ℝ) : ℂ) =
            ∑ t ∈ P.W, ∑ t' ∈ P.W,
              c t * starRingEnd ℂ (c t') *
                (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * Complex.I)) := by
        have hnpos_real : 0 < (n : ℝ) :=
          P.N_pos.trans_le ((Nat.le_ceil P.N).trans
            (by exact_mod_cast (Finset.mem_Icc.mp hn).1))
        have hnpos : 0 < n := by exact_mod_cast hnpos_real
        rw [Complex.ofReal_pow, ← Complex.mul_conj']
        dsimp [B]
        rw [map_sum, Finset.sum_mul]
        refine Finset.sum_congr rfl fun t _ ↦ ?_
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun t' _ ↦ ?_
        rw [map_mul, ← cpow_sub_eq_mul_conj hnpos t t']
        ring
      rw [Finset.sum_congr rfl hBn, Finset.sum_comm]
      refine Finset.sum_congr rfl fun t _ ↦ ?_
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun t' _ ↦ ?_
      rw [Finset.mul_sum]
    have hnorm_eq :
        ∑ n ∈ S, ‖B n‖ ^ 2 =
          ‖((∑ n ∈ S, ‖B n‖ ^ 2 : ℝ) : ℂ)‖ := by
      rw [Complex.norm_real,
        Real.norm_of_nonneg (Finset.sum_nonneg fun _ _ ↦ sq_nonneg _)]
    rw [hnorm_eq, hident]
    refine (norm_sum_le P.W _).trans (Finset.sum_le_sum fun t ht ↦ ?_)
    refine (norm_sum_le P.W _).trans (Finset.sum_le_sum fun t' ht' ↦ ?_)
    rw [norm_mul, norm_mul, hc_norm t ht, RCLike.norm_conj, hc_norm t' ht', mul_one, one_mul]
  calc
    (P.W.card : ℝ) ^ 2 * P.V ^ 2 = ((P.W.card : ℝ) * P.V) ^ 2 := by ring
    _ ≤ ‖∑ t ∈ P.W, c t * D t‖ ^ 2 :=
      pow_le_pow_left₀ (mul_nonneg (Nat.cast_nonneg _) P.V_pos.le) hWV_le 2
    _ ≤ (3 * P.N) * ∑ n ∈ S, ‖B n‖ ^ 2 := hCS
    _ ≤ 3 * P.N * ∑ t ∈ P.W, ∑ t' ∈ P.W,
          ‖∑ n ∈ S, (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * Complex.I))‖ :=
      mul_le_mul_of_nonneg_left hexpand_B (by linarith [P.N_pos])

/-! ## Rewriting pure Dirichlet sums as `Real.log` oscillatory sums -/

private theorem norm_sum_cpow_eq_norm_exponentialSumAt_log {N : ℝ} (hN : 0 < N) (u : ℝ) :
    ‖∑ n ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊, (n : ℂ) ^ (-((u : ℂ) * Complex.I))‖ =
      ‖exponentialSumAt Real.log (|u| / (2 * Real.pi)) N ⌈N⌉₊ ⌊2 * N⌋₊‖ := by
  let S := Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊
  have hn_pos_of_mem {n : ℕ} (hn : n ∈ S) : 0 < (n : ℝ) :=
    hN.trans_le ((Nat.le_ceil N).trans (by exact_mod_cast (Finset.mem_Icc.mp hn).1))
  have hfactor :
      ∑ n ∈ S, (n : ℂ) ^ (-((u : ℂ) * Complex.I)) =
        (𝐞 (-(u / (2 * Real.pi)) * Real.log N) : ℂ) *
          ∑ n ∈ S, (𝐞 (-(u / (2 * Real.pi)) * Real.log ((n : ℝ) / N)) : ℂ) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun n hn ↦ ?_
    have hnr : 0 < (n : ℝ) := hn_pos_of_mem hn
    have hn_nat : 0 < n := by exact_mod_cast hnr
    rw [natCast_cpow_neg_mul_I hn_nat u, ← Circle.coe_mul, ← AddChar.map_add_eq_mul]
    congr 2
    rw [Real.log_div hnr.ne' hN.ne']
    ring
  rw [hfactor, norm_mul, Circle.norm_coe, one_mul]
  rcases le_or_gt u 0 with hu | hu
  · have habs : |u| = -u := abs_of_nonpos hu
    rw [habs, neg_div]
    rfl
  · have habs : |u| = u := abs_of_pos hu
    rw [habs, ← RCLike.norm_conj]
    congr 1
    rw [map_sum]
    refine Finset.sum_congr rfl fun n _ ↦ ?_
    rw [← Circle.coe_inv_eq_conj, ← AddChar.map_neg_eq_inv]
    congr 2
    ring

/-! ## Small-shift and harmonic sum estimates -/

private theorem sum_inv_add_one_le_two_log (L : ℕ) :
    ∑ k ∈ Finset.range L, (1 : ℝ) / ((k : ℝ) + 1) ≤ 2 * Real.log ((L : ℝ) + 1) := by
  have hterm (k : ℕ) :
      (1 : ℝ) / ((k : ℝ) + 1) ≤ 2 * (Real.log ((k : ℝ) + 2) - Real.log ((k : ℝ) + 1)) := by
    have hk1 : 0 < (k : ℝ) + 1 := by positivity
    have hk2 : 0 < (k : ℝ) + 2 := by positivity
    have h1 : (1 : ℝ) / ((k : ℝ) + 1) ≤ 2 * (1 - ((k : ℝ) + 1) / ((k : ℝ) + 2)) := by
      rw [one_sub_div hk2.ne']
      have : ((k : ℝ) + 2) - ((k : ℝ) + 1) = 1 := by ring
      rw [this, mul_div_assoc', mul_one, div_le_div_iff₀ hk1 hk2]
      linarith
    have h2 : 1 - ((k : ℝ) + 1) / ((k : ℝ) + 2) ≤
        Real.log (((k : ℝ) + 2) / ((k : ℝ) + 1)) := by
      simpa [inv_div] using Real.one_sub_inv_le_log_of_pos (div_pos hk2 hk1)
    rw [Real.log_div hk2.ne' hk1.ne'] at h2
    linarith
  calc
    ∑ k ∈ Finset.range L, (1 : ℝ) / ((k : ℝ) + 1) ≤
        ∑ k ∈ Finset.range L, 2 * (Real.log ((k : ℝ) + 2) - Real.log ((k : ℝ) + 1)) :=
      Finset.sum_le_sum fun k _ ↦ hterm k
    _ = 2 * ∑ k ∈ Finset.range L,
          (Real.log (((k + 1 : ℕ) : ℝ) + 1) - Real.log ((k : ℝ) + 1)) := by
      rw [← Finset.mul_sum]
      refine congrArg (2 * ·) (Finset.sum_congr rfl fun k _ ↦ ?_)
      push_cast
      ring_nf
    _ = 2 * Real.log ((L : ℝ) + 1) := by
      rw [Finset.sum_range_sub (fun k : ℕ ↦ Real.log ((k : ℝ) + 1))]
      simp

private theorem sum_oneSeparated_inv_one_add_abs_le {W : Finset ℝ} (hsep : IsOneSeparated W)
    {B : ℝ} (hB : 0 ≤ B) (t : ℝ) :
    ∑ t' ∈ W.filter (fun t' ↦ |t - t'| ≤ B), (1 : ℝ) / (1 + |t - t'|) ≤
      8 * (1 + Real.log (B + 2)) := by
  let Wf := W.filter (fun t' ↦ |t - t'| ≤ B)
  let L : ℕ := ⌊B⌋₊ + 1
  let fiber : ℕ → Finset ℝ := fun k ↦ Wf.filter (fun t' ↦ ⌊|t - t'|⌋₊ = k)
  have hmaps : ∀ t' ∈ Wf, ⌊|t - t'|⌋₊ ∈ Finset.range L := by
    intro t' ht'
    have hle := (Finset.mem_filter.mp ht').2
    simp only [Finset.mem_range, L]
    exact Nat.lt_succ_of_le (Nat.floor_mono hle)
  have hpart :
      ∑ t' ∈ Wf, (1 : ℝ) / (1 + |t - t'|) =
        ∑ k ∈ Finset.range L, ∑ t' ∈ fiber k, (1 : ℝ) / (1 + |t - t'|) :=
    (Finset.sum_fiberwise_of_maps_to hmaps _).symm
  have hfiber_card (k : ℕ) : ((fiber k).card : ℝ) ≤ 4 := by
    let fpos := (fiber k).filter (fun t' ↦ t ≤ t')
    let fneg := (fiber k).filter (fun t' ↦ t' < t)
    have hcov : fiber k ⊆ fpos ∪ fneg := by
      intro t' ht'
      rcases le_or_gt t t' with h | h
      · exact Finset.mem_union_left _ (Finset.mem_filter.mpr ⟨ht', h⟩)
      · exact Finset.mem_union_right _ (Finset.mem_filter.mpr ⟨ht', h⟩)
    have hsep_sub {U : Finset ℝ} (hU : U ⊆ W) : IsOneSeparated U := by
      intro x y hxy
      exact @hsep ⟨x.1, hU x.2⟩ ⟨y.1, hU y.2⟩ (fun h ↦ hxy (Subtype.ext (Subtype.mk.inj h)))
    have hpos_card : fpos.card ≤ 2 := by
      have hsub : ∀ t' ∈ fpos, t' ∈ Set.Icc (t + (k : ℝ)) ((t + (k : ℝ)) + 1) := by
        intro t' ht'
        obtain ⟨hfk, htt'⟩ := Finset.mem_filter.mp ht'
        have hfl := (Finset.mem_filter.mp hfk).2
        have habs : |t - t'| = t' - t := by
          rw [abs_sub_comm, abs_of_nonneg (by linarith)]
        have h1 : (k : ℝ) ≤ |t - t'| := by
          rw [← hfl]; exact Nat.floor_le (abs_nonneg _)
        have h2 : |t - t'| < (k : ℝ) + 1 := by
          rw [← hfl]; exact Nat.lt_floor_add_one _
        rw [habs] at h1 h2
        exact ⟨by linarith, by linarith⟩
      have hc := card_le_of_isOneSeparated_of_subset_Icc
        (hsep_sub ((Finset.filter_subset _ _).trans
          ((Finset.filter_subset _ _).trans (Finset.filter_subset _ _)))) hsub
      simpa using hc
    have hneg_card : fneg.card ≤ 2 := by
      have hsub : ∀ t' ∈ fneg, t' ∈ Set.Icc (t - (k : ℝ) - 1) ((t - (k : ℝ) - 1) + 1) := by
        intro t' ht'
        obtain ⟨hfk, htt'⟩ := Finset.mem_filter.mp ht'
        have hfl := (Finset.mem_filter.mp hfk).2
        have habs : |t - t'| = t - t' := abs_of_nonneg (by linarith)
        have h1 : (k : ℝ) ≤ |t - t'| := by
          rw [← hfl]; exact Nat.floor_le (abs_nonneg _)
        have h2 : |t - t'| < (k : ℝ) + 1 := by
          rw [← hfl]; exact Nat.lt_floor_add_one _
        rw [habs] at h1 h2
        exact ⟨by linarith, by linarith⟩
      have hc := card_le_of_isOneSeparated_of_subset_Icc
        (hsep_sub ((Finset.filter_subset _ _).trans
          ((Finset.filter_subset _ _).trans (Finset.filter_subset _ _)))) hsub
      simpa using hc
    have hnat : (fiber k).card ≤ 4 := by
      have hu := (Finset.card_le_card hcov).trans (Finset.card_union_le fpos fneg)
      omega
    exact_mod_cast hnat
  rw [hpart]
  calc
    ∑ k ∈ Finset.range L, ∑ t' ∈ fiber k, (1 : ℝ) / (1 + |t - t'|) ≤
        ∑ k ∈ Finset.range L, ∑ _t' ∈ fiber k, (1 : ℝ) / ((k : ℝ) + 1) := by
      refine Finset.sum_le_sum fun k _ ↦ Finset.sum_le_sum fun t' ht' ↦ ?_
      have hfl := (Finset.mem_filter.mp ht').2
      have hk_le : (k : ℝ) ≤ |t - t'| := by
        rw [← hfl]; exact Nat.floor_le (abs_nonneg _)
      exact one_div_le_one_div_of_le (by positivity) (by linarith)
    _ = ∑ k ∈ Finset.range L, ((fiber k).card : ℝ) * ((1 : ℝ) / ((k : ℝ) + 1)) := by
      refine Finset.sum_congr rfl fun k _ ↦ by simp [Finset.sum_const, nsmul_eq_mul]
    _ ≤ ∑ k ∈ Finset.range L, 4 * ((1 : ℝ) / ((k : ℝ) + 1)) := by
      refine Finset.sum_le_sum fun k _ ↦
        mul_le_mul_of_nonneg_right (hfiber_card k) (by positivity)
    _ = 4 * ∑ k ∈ Finset.range L, (1 : ℝ) / ((k : ℝ) + 1) := by rw [← Finset.mul_sum]
    _ ≤ 4 * (2 * Real.log ((L : ℝ) + 1)) :=
      mul_le_mul_of_nonneg_left (sum_inv_add_one_le_two_log L) (by norm_num)
    _ ≤ 8 * (1 + Real.log (B + 2)) := by
      have hL_le : (L : ℝ) + 1 ≤ B + 2 := by
        have : (⌊B⌋₊ : ℝ) ≤ B := Nat.floor_le hB
        have hLc : (L : ℝ) = (⌊B⌋₊ : ℝ) + 1 := by simp [L]
        linarith
      have hlog_le : Real.log ((L : ℝ) + 1) ≤ Real.log (B + 2) :=
        Real.log_le_log (by positivity) hL_le
      have hlog_nn : 0 ≤ Real.log (B + 2) := Real.log_nonneg (by linarith)
      linarith

private theorem exists_small_shift_log_sum_bound {η : ℝ} (hη : 0 < η) :
    ∃ C : ℝ, 1 ≤ C ∧ ∀ {N u : ℝ},
      C ≤ N → |u| ≤ 2 * Real.pi * N ^ (1 - η) →
      ‖∑ n ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊, (n : ℂ) ^ (-((u : ℂ) * Complex.I))‖ ≤
        C * N / (1 + |u|) := by
  let s : ℕ := ⌈2 / η⌉₊ + 1
  have hs1 : 1 ≤ s := by dsimp [s]; omega
  obtain ⟨K, hK, hphase⟩ := approximate_model_phase_deriv_bounds zero_lt_one s
  obtain ⟨hfirst, hderiv⟩ := hphase (δ := 0) (F := Real.log) (by positivity)
    (isApproximateModelPhaseFunction_log s)
  have hc_pos : (0 : ℝ) < (2 : ℝ) ^ (-(1 : ℝ)) / 2 := by positivity
  obtain ⟨M, hM1, hosc⟩ := exists_norm_oscillatory_sum_le s hs1 hK hc_pos
  let N₀ : ℝ := max 2 (K ^ (2 / η))
  let C : ℝ := max N₀ (max (3 * (1 + 2 * Real.pi)) (8 * Real.pi * M))
  have hC1 : 1 ≤ C := by
    have : (1 : ℝ) ≤ N₀ := (by norm_num : (1 : ℝ) ≤ 2).trans (le_max_left _ _)
    exact this.trans (le_max_left _ _)
  refine ⟨C, hC1, ?_⟩
  intro N u hCN hu
  have hN₀ : N₀ ≤ N := (le_max_left _ _).trans hCN
  have hN1 : 1 ≤ N := ((by norm_num : (1 : ℝ) ≤ 2).trans (le_max_left _ _)).trans hN₀
  have hNpos : 0 < N := zero_lt_one.trans_le hN1
  rw [norm_sum_cpow_eq_norm_exponentialSumAt_log hNpos u]
  let R : ℝ := |u| / (2 * Real.pi)
  rcases lt_or_ge R 1 with hR1 | hR1
  · have hu_lt : |u| < 2 * Real.pi := by
      dsimp [R] at hR1
      simpa using (div_lt_iff₀ Real.two_pi_pos).mp hR1
    have htriv :
        ‖exponentialSumAt Real.log R N ⌈N⌉₊ ⌊2 * N⌋₊‖ ≤ 3 * N := by
      have h1 := norm_exponentialSumAt_le_add_one Real.log R N ⌈N⌉₊ ⌊2 * N⌋₊
      have h2 : (⌊2 * N⌋₊ : ℝ) ≤ 2 * N := Nat.floor_le (by positivity)
      linarith
    have hC3 : 3 * (1 + 2 * Real.pi) ≤ C :=
      (le_max_left _ _).trans (le_max_right _ _)
    have hpos_den : 0 < 1 + |u| := by positivity
    rw [le_div_iff₀ hpos_den]
    calc
      ‖exponentialSumAt Real.log R N ⌈N⌉₊ ⌊2 * N⌋₊‖ * (1 + |u|) ≤
          (3 * N) * (1 + 2 * Real.pi) :=
        mul_le_mul htriv (by linarith) hpos_den.le (by positivity)
      _ = (3 * (1 + 2 * Real.pi)) * N := by ring
      _ ≤ C * N := mul_le_mul_of_nonneg_right hC3 hNpos.le
  · have hRupper : R ≤ N ^ (1 - η) := by
      dsimp [R]
      exact (div_le_iff₀ Real.two_pi_pos).mpr (by linarith)
    have hKpow : K ≤ N ^ (η / 2) := by
      have hKN : K ^ (2 / η) ≤ N := (le_max_right _ _).trans hN₀
      calc
        K = (K ^ (2 / η)) ^ (η / 2) := by
          rw [← Real.rpow_mul (zero_le_one.trans hK),
            show (2 / η) * (η / 2) = 1 by field_simp [hη.ne'], Real.rpow_one]
        _ ≤ N ^ (η / 2) :=
          Real.rpow_le_rpow (Real.rpow_nonneg (zero_le_one.trans hK) _) hKN (half_pos hη).le
    have hKRN : K * R / N ≤ N ^ (-(η / 2)) := by
      calc
        K * R / N ≤ (N ^ (η / 2) * N ^ (1 - η)) / N :=
          div_le_div_of_nonneg_right
            (mul_le_mul hKpow hRupper (by positivity) (Real.rpow_nonneg hNpos.le _)) hNpos.le
        _ = N ^ (η / 2 + (1 - η) - 1) := by
          rw [← Real.rpow_add hNpos]
          simpa only [Real.rpow_one] using (Real.rpow_sub hNpos (η / 2 + (1 - η)) 1).symm
        _ = N ^ (-(η / 2)) := by ring_nf
    have hrem : HasSmallEulerMaclaurinRemainder s R N K := by
      have hs_ge : 2 / η ≤ (s : ℝ) :=
        (Nat.le_ceil (2 / η)).trans (by simp [s])
      have hmul_ge : 1 ≤ (η / 2) * ((s + 1 : ℕ) : ℝ) := by
        calc
          1 = (η / 2) * (2 / η) := by field_simp [hη.ne']
          _ ≤ (η / 2) * ((s + 1 : ℕ) : ℝ) :=
            mul_le_mul_of_nonneg_left (by push_cast; linarith) (half_pos hη).le
      refine ⟨hKRN.trans (Real.rpow_le_one_of_one_le_of_nonpos hN1 (by linarith)), ?_⟩
      have hKR_nn : 0 ≤ K * R / N := by positivity
      calc
        N * (K * R / N) ^ (s + 1) ≤ N * (N ^ (-(η / 2))) ^ (s + 1) :=
          mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hKR_nn hKRN (s + 1)) hNpos.le
        _ = N ^ (1 : ℝ) * N ^ (-(η / 2) * ((s + 1 : ℕ) : ℝ)) := by
          rw [Real.rpow_one, ← Real.rpow_natCast, ← Real.rpow_mul hNpos.le]
        _ = N ^ ((1 : ℝ) + (-(η / 2) * ((s + 1 : ℕ) : ℝ))) := (Real.rpow_add hNpos _ _).symm
        _ ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos hN1 (by linarith)
    have hab_le : ⌈N⌉₊ ≤ ⌊2 * N⌋₊ := by
      have : (⌈N⌉₊ : ℝ) < (⌊2 * N⌋₊ : ℝ) + 1 := by
        have h1 : (⌈N⌉₊ : ℝ) < N + 1 := Nat.ceil_lt_add_one hNpos.le
        have h2 : 2 * N - 1 < (⌊2 * N⌋₊ : ℝ) := by linarith [Nat.lt_floor_add_one (2 * N)]
        linarith
      exact Nat.le_of_lt_succ (by exact_mod_cast this)
    have hsum_bd := hosc hab_le hN1 hR1 (isModelPhaseFunction_log.1 0) hfirst hderiv
      (Nat.le_ceil N) (Nat.floor_le (by positivity)) hrem
    have hRN : R ≤ N :=
      hRupper.trans (by simpa using Real.rpow_le_rpow_of_exponent_le hN1 (by linarith : 1 - η ≤ 1))
    have h1_le_NR : 1 ≤ N / R := (one_le_div (zero_lt_one.trans_le hR1)).mpr hRN
    have hu_ge : 1 ≤ |u| := by
      have : 2 * Real.pi ≤ |u| := by simpa using (le_div_iff₀ Real.two_pi_pos).mp hR1
      linarith [Real.pi_gt_three]
    have hCM : 8 * Real.pi * M ≤ C := (le_max_right _ _).trans (le_max_right _ _)
    calc
      ‖exponentialSumAt Real.log R N ⌈N⌉₊ ⌊2 * N⌋₊‖ ≤ M * (1 + N / R) := hsum_bd
      _ ≤ M * (2 * (N / R)) := by gcongr; linarith
      _ = (4 * Real.pi * M) * N / |u| := by
        dsimp [R]
        field_simp [Real.pi_ne_zero, (zero_lt_one.trans_le hu_ge).ne']
        ring
      _ ≤ (8 * Real.pi * M) * N / (1 + |u|) := by
        rw [div_le_div_iff₀ (zero_lt_one.trans_le hu_ge) (by positivity)]
        have hMnn : 0 ≤ M := zero_le_one.trans hM1
        have h4MN : 0 ≤ 4 * Real.pi * M * N := by positivity
        nlinarith
      _ ≤ C * N / (1 + |u|) := by gcongr

/-! ## Uniform large-shift bound via compactness -/

private theorem exists_large_shift_log_sum_bound {τ B : ℝ}
    (hB : ∀ τ' ∈ Set.Icc 1 τ, exponentSumGrowthExponentReal (1 / τ') * τ' < B) :
    ∃ η : ℝ, 0 < η ∧ η ≤ 1 / 2 ∧ ∃ δ : ℝ, 0 < δ ∧ ∃ C : ℝ, 1 ≤ C ∧
      ∀ {N u : ℝ},
        C ≤ N →
        2 * Real.pi * N ^ (1 - η) ≤ |u| →
        |u| ≤ 2 * Real.pi * N ^ (τ + δ) →
        ‖∑ n ∈ Finset.Icc ⌈N⌉₊ ⌊2 * N⌋₊, (n : ℂ) ^ (-((u : ℂ) * Complex.I))‖ ≤
          C * N ^ B := by
  by_contra hfail
  push Not at hfail
  let η : VariableObject ℝ := fun k ↦ 1 / ((k : ℝ) + 4)
  let δ : VariableObject ℝ := fun k ↦ 1 / ((k : ℝ) + 4)
  let C : VariableObject ℝ := fun k ↦ (k : ℝ) + 2
  have hηpos : ∀ k, 0 < η k := fun k ↦ by dsimp [η]; positivity
  have hηhalf : ∀ k, η k ≤ 1 / 2 := fun k ↦ by
    dsimp [η]
    exact one_div_le_one_div_of_le (by norm_num) (by linarith [Nat.cast_nonneg (α := ℝ) k])
  have hC1 : ∀ k, 1 ≤ C k := fun k ↦ by
    dsimp [C]
    have hk : (0 : ℝ) ≤ k := Nat.cast_nonneg k
    linarith
  choose N u hCN hulow huhigh hviolate using fun k ↦
    hfail (η k) (hηpos k) (hηhalf k) (δ k) (hηpos k) (C k) (hC1 k)
  let R : VariableObject ℝ := fun k ↦ |u k| / (2 * Real.pi)
  have hNgt1 : ∀ k, 1 < N k := fun k ↦ by
    have : 2 ≤ C k := by dsimp [C]; linarith [Nat.cast_nonneg (α := ℝ) k]
    linarith [hCN k]
  have hN1 : ∀ k, 1 ≤ N k := fun k ↦ (hNgt1 k).le
  have hNpos : ∀ k, 0 < N k := fun k ↦ zero_lt_one.trans (hNgt1 k)
  have hRbounds (k : ℕ) : N k ^ (1 - η k) ≤ R k ∧ R k ≤ N k ^ (τ + δ k) := by
    dsimp [R]
    exact ⟨(le_div_iff₀ Real.two_pi_pos).mpr (by linarith [hulow k]),
      (div_le_iff₀ Real.two_pi_pos).mpr (by linarith [huhigh k])⟩
  have hR1 : ∀ k, 1 ≤ R k := fun k ↦
    (Real.one_le_rpow (hN1 k) (by linarith [hηhalf k])).trans (hRbounds k).1
  let e : VariableObject ℝ := fun k ↦ Real.logb (N k) (R k)
  have he_bounds (k : ℕ) : 1 - η k ≤ e k ∧ e k ≤ τ + δ k := by
    have hRpos : 0 < R k := zero_lt_one.trans_le (hR1 k)
    exact ⟨(Real.le_logb_iff_rpow_le (hNgt1 k) hRpos).mpr (hRbounds k).1,
      (Real.logb_le_iff_le_rpow (hNgt1 k) hRpos).mpr (hRbounds k).2⟩
  have he_mem : ∀ k, e k ∈ Set.Icc (1 / 2 : ℝ) (τ + 1) := fun k ↦ by
    have hδhalf : δ k ≤ 1 / 2 := hηhalf k
    exact ⟨by linarith [(he_bounds k).1, hηhalf k], by linarith [(he_bounds k).2]⟩
  obtain ⟨τ₀, _, φ, hφ, he_lim⟩ := isCompact_Icc.tendsto_subseq he_mem
  have hη_lim : Tendsto (η ∘ φ) atTop (𝓝 0) := by
    have hbase : Tendsto (fun k : ℕ ↦ 1 / ((k : ℝ) + 4)) atTop (𝓝 0) := by
      have h1 := tendsto_atTop_add_const_right atTop (4 : ℝ) tendsto_natCast_atTop_atTop
      convert tendsto_inv_atTop_zero.comp h1 using 1
      ext k
      simp [one_div]
    exact hbase.comp hφ.tendsto_atTop
  have hτ₀_mem : τ₀ ∈ Set.Icc 1 τ := by
    have hlow_lim : Tendsto (fun j ↦ 1 - η (φ j)) atTop (𝓝 1) := by
      simpa using tendsto_const_nhds.sub hη_lim
    have hhigh_lim : Tendsto (fun j ↦ τ + δ (φ j)) atTop (𝓝 τ) := by
      simpa using tendsto_const_nhds.add hη_lim
    exact ⟨le_of_tendsto_of_tendsto hlow_lim he_lim
        (Eventually.of_forall fun j ↦ (he_bounds (φ j)).1),
      le_of_tendsto_of_tendsto he_lim hhigh_lim
        (Eventually.of_forall fun j ↦ (he_bounds (φ j)).2)⟩
  have hτ₀_pos : 0 < τ₀ := zero_lt_one.trans_le hτ₀_mem.1
  let Nφ : VariableObject ℝ := N ∘ φ
  let Rφ : VariableObject ℝ := R ∘ φ
  have hNφ1 : ∀ j, 1 ≤ Nφ j := fun j ↦ hN1 (φ j)
  have hRφ1 : ∀ j, 1 ≤ Rφ j := fun j ↦ hR1 (φ j)
  have hNφ_top : Tendsto Nφ atTop atTop := by
    refine tendsto_atTop_mono (fun j ↦ (le_add_of_nonneg_right (by norm_num : (0 : ℝ) ≤ 2)).trans
      (hCN (φ j))) (tendsto_natCast_atTop_atTop.comp hφ.tendsto_atTop)
  have hNφ_unb : Nφ.IsUnbounded :=
    (VariableObject.isUnbounded_iff_tendsto_atTop fun j ↦ zero_le_one.trans (hNφ1 j)).mpr hNφ_top
  have hRN_asym : IsPowerAsymptotic Rφ Nφ τ₀ :=
    isPowerAsymptotic_of_logb_tendsto (Eventually.of_forall fun j ↦ hNgt1 (φ j))
      (Eventually.of_forall fun j ↦ zero_lt_one.trans_le (hRφ1 j)) he_lim
  have hRφ_top : Tendsto Rφ atTop atTop :=
    hRN_asym.tendsto_atTop_of_pos hτ₀_pos hNφ1 hNφ_unb
  have hRφ_unb : Rφ.IsUnbounded :=
    (VariableObject.isUnbounded_iff_tendsto_atTop fun j ↦ zero_le_one.trans (hRφ1 j)).mpr hRφ_top
  have hNR_asym : IsPowerAsymptotic Nφ Rφ (1 / τ₀) := by
    have hcb := (isPowerAsymptotic_self Nφ).change_base hRN_asym hτ₀_pos hNφ1
    simpa [one_div] using hcb
  let α₀ : ℝ≥0 := ⟨1 / τ₀, by positivity⟩
  have hdyadic : ∀ j, IsDyadicSubinterval (Nφ j) ⌈Nφ j⌉₊ ⌊2 * Nφ j⌋₊ := fun j ↦
    ⟨Nat.le_ceil _, Nat.floor_le (by linarith [hNφ1 j])⟩
  have hpb_R := isPowerBounded_logPhase α₀ hNφ1 hRφ1 hRφ_unb hNR_asym hdyadic
  have hpb_N := (hpb_R.norm).change_base hRN_asym hNφ1
  have hexp_lt : τ₀ * exponentSumGrowthExponent α₀ < B := by
    have hlt := hB τ₀ hτ₀_mem
    rwa [exponentSumGrowthExponentReal_of_nonneg (by positivity : 0 ≤ 1 / τ₀), mul_comm] at hlt
  let ε : ℝ := (B - τ₀ * exponentSumGrowthExponent α₀) / 2
  have hε : 0 < ε := by dsimp [ε]; linarith
  have hO := (isPowerBounded_iff_forall_pos _ Nφ _ hNφ1 hNφ_unb).mp hpb_N ε hε
  obtain ⟨K, _, hK⟩ := hO.exists_pos
  have hCK : ∀ᶠ j in atTop, K ≤ C (φ j) := by
    refine (tendsto_natCast_atTop_atTop.comp hφ.tendsto_atTop |>.eventually
      (eventually_ge_atTop K)).mono fun j hj ↦ ?_
    dsimp [C, Function.comp_def] at hj ⊢
    linarith
  obtain ⟨j, hjK, hjCK⟩ := (hK.bound.and hCK).exists
  have hnorm_le :
      ‖exponentialSumAt Real.log (Rφ j) (Nφ j) ⌈Nφ j⌉₊ ⌊2 * Nφ j⌋₊‖ ≤
        K * (Nφ j) ^ (τ₀ * exponentSumGrowthExponent α₀ + ε) := by
    simpa only [exponentialSum_apply, logPhase, norm_norm,
      Real.norm_of_nonneg (Real.rpow_nonneg (zero_le_one.trans (hNφ1 j)) _)] using hjK
  have hdom :
      ‖∑ n ∈ Finset.Icc ⌈Nφ j⌉₊ ⌊2 * Nφ j⌋₊, (n : ℂ) ^ (-((u (φ j) : ℂ) * Complex.I))‖ ≤
        C (φ j) * (Nφ j) ^ B := by
    dsimp [Nφ, Rφ] at hnorm_le ⊢
    rw [norm_sum_cpow_eq_norm_exponentialSumAt_log (hNpos (φ j)) (u (φ j))]
    calc
      ‖exponentialSumAt Real.log (R (φ j)) (N (φ j)) ⌈N (φ j)⌉₊ ⌊2 * N (φ j)⌋₊‖ ≤
          K * (N (φ j)) ^ (τ₀ * exponentSumGrowthExponent α₀ + ε) := hnorm_le
      _ ≤ C (φ j) * (N (φ j)) ^ (τ₀ * exponentSumGrowthExponent α₀ + ε) :=
        mul_le_mul_of_nonneg_right hjCK (Real.rpow_nonneg (zero_le_one.trans (hN1 (φ j))) _)
      _ ≤ C (φ j) * (N (φ j)) ^ B :=
        mul_le_mul_of_nonneg_left
          (Real.rpow_le_rpow_of_exponent_le (hN1 (φ j)) (by dsimp [ε]; linarith))
          (zero_le_one.trans (hC1 (φ j)))
  exact (not_lt_of_ge hdom) (hviolate (φ j))

/-! ## Montgomery's large values theorem -/

/-- **Montgomery large values theorem**, pointwise-hypothesis form (blueprint Theorem
`montgomery-lv`): if `β(1 / τ') * τ' < 2σ - 1` for all `1 ≤ τ' ≤ τ`, then
`LV(σ, τ) ≤ 2 - 2σ`. -/
theorem largeValueExponent_le_two_sub_two_mul_of_forall_beta_lt {σ τ : ℝ} (hσ : σ ≤ 1)
    (hbeta : ∀ τ' ∈ Set.Icc 1 τ, exponentSumGrowthExponentReal (1 / τ') * τ' < 2 * σ - 1) :
    largeValueExponent σ τ ≤ 2 - 2 * σ := by
  rcases le_or_gt τ 1 with hτ1 | hτ1
  · exact largeValueExponent_le_two_sub_two_mul_of_le_one hσ hτ1
  have hcont : ContinuousOn
      (fun τ' : ℝ ↦ exponentSumGrowthExponentReal (1 / τ') * τ') (Set.Icc 1 τ) := by
    let mkNN : ℝ → ℝ≥0 := fun x ↦ ⟨max 0 x, le_max_left _ _⟩
    have hmk_cont : Continuous mkNN :=
      Continuous.subtype_mk (continuous_const.max continuous_id) (fun _ ↦ le_max_left _ _)
    let g : ℝ → ℝ≥0 := fun τ' ↦ mkNN (1 / τ')
    have hg_cont : ContinuousOn g (Set.Icc 1 τ) :=
      hmk_cont.comp_continuousOn
        (continuousOn_const.div continuousOn_id fun τ' hτ' ↦ (zero_lt_one.trans_le hτ'.1).ne')
    have hg_maps : Set.MapsTo g (Set.Icc 1 τ) (Set.Icc 0 1) := fun τ' hτ' ↦ by
      refine ⟨zero_le, ?_⟩
      have hpos : 0 < τ' := zero_lt_one.trans_le hτ'.1
      exact Subtype.mk_le_mk.mpr (max_le zero_le_one ((div_le_one hpos).mpr hτ'.1))
    have hcomp : ContinuousOn (fun τ' : ℝ ↦ exponentSumGrowthExponent (g τ') * τ')
        (Set.Icc 1 τ) :=
      (continuousOn_exponentSumGrowthExponent.comp hg_cont hg_maps).mul continuousOn_id
    refine hcomp.congr fun τ' hτ' ↦ ?_
    have hnn : 0 ≤ 1 / τ' := div_nonneg zero_le_one (zero_le_one.trans hτ'.1)
    rw [exponentSumGrowthExponentReal_of_nonneg hnn]
    congr 2
    ext
    exact (max_eq_right hnn).symm
  obtain ⟨τ_max, hτ_max_mem, hτ_max⟩ :=
    isCompact_Icc.exists_isMaxOn ⟨1, le_rfl, hτ1.le⟩ hcont
  let M : ℝ := exponentSumGrowthExponentReal (1 / τ_max) * τ_max
  have hMlt : M < 2 * σ - 1 := hbeta τ_max hτ_max_mem
  let B : ℝ := (M + (2 * σ - 1)) / 2
  have hMB : M < B := by dsimp [B]; linarith
  have hB1 : 1 + B < 2 * σ := by dsimp [B]; linarith
  obtain ⟨η, hηpos, hηhalf, δ, hδpos, C_big, hC_big1, hlarge_shift⟩ :=
    exists_large_shift_log_sum_bound (τ := τ) (B := B)
      (fun τ' hτ' ↦ (hτ_max hτ').trans_lt hMB)
  obtain ⟨C_small, hC_small1, hsmall_shift⟩ := exists_small_shift_log_sum_bound hηpos
  rw [largeValueExponent_le_iff hσ]
  intro P hNunb hTasym hVasym
  let N : VariableObject ℝ := fun i ↦ (P i).N
  have hN1 : ∀ i, 1 ≤ N i := fun i ↦ (P i).one_le_N
  have hNpos : ∀ i, 0 < N i := fun i ↦ (P i).N_pos
  have hNtop : Tendsto N atTop atTop :=
    (VariableObject.isUnbounded_iff_tendsto_atTop fun i ↦ (hNpos i).le).mp hNunb
  have hNC : ∀ᶠ i in atTop, max C_small C_big ≤ N i :=
    hNtop.eventually (eventually_ge_atTop (max C_small C_big))
  have hT_ev := hTasym.eventually_between (Eventually.of_forall hN1) hδpos
  let εV : ℝ := (2 * σ - (1 + B)) / 4
  have hεV : 0 < εV := by dsimp [εV]; linarith
  have hV_ev := hVasym.eventually_between (Eventually.of_forall hN1) hεV
  have habsorb_ev : ∀ᶠ i in atTop, 6 * C_big ≤ N i ^ εV :=
    ((tendsto_rpow_atTop hεV).comp hNtop).eventually (eventually_ge_atTop (6 * C_big))
  have hlog_pb : IsPowerBounded (fun i ↦ Real.log (10 * N i)) N 0 :=
    isPowerBounded_log_of_le_const_rpow (C := 10) (p := 1) (by norm_num) zero_le_one hN1 hNunb
      (Eventually.of_forall fun i ↦ by linarith [hN1 i])
      (Eventually.of_forall fun i ↦ by rw [Real.rpow_one])
  have hlog1_pb : IsPowerBounded (fun i ↦ 1 + Real.log (10 * N i)) N 0 := by
    have hadd := (isPowerBounded_const N 1).add hlog_pb hN1
    rwa [max_self] at hadd
  have hNsq_asym : IsPowerAsymptotic (fun i ↦ N i * N i) N 2 := by
    convert (isPowerAsymptotic_self N).mul (isPowerAsymptotic_self N) hN1 using 1
    norm_num
  have hVinv_asym : IsPowerAsymptotic (fun i ↦ ((P i).V ^ 2)⁻¹) N (-2 * σ) := by
    obtain ⟨e, he, hVeq⟩ := hVasym
    refine ⟨fun i ↦ -2 * e i, ?_, ?_⟩
    · convert he.const_smul (-2 : ℝ) using 1
    · filter_upwards [hVeq] with i hi
      rw [hi, ← Real.rpow_natCast, ← Real.rpow_mul (hNpos i).le, ← Real.rpow_neg (hNpos i).le]
      congr 1
      push_cast
      ring
  have hrhs_pb :
      IsPowerBounded
        (fun i ↦ (48 * C_small) * ((N i * N i) * (1 + Real.log (10 * N i)) * ((P i).V ^ 2)⁻¹))
        N (2 - 2 * σ) := by
    have h0 :=
      ((hNsq_asym.isPowerBounded.mul hlog1_pb hN1).mul hVinv_asym.isPowerBounded hN1).const_mul
        (48 * C_small)
    convert h0 using 1
    ring
  refine hrhs_pb.of_norm_le ?_
  filter_upwards [hNC, hT_ev, hV_ev, habsorb_ev] with i hiC hiT hiV hiAbsorb
  rw [Real.norm_of_nonneg (Nat.cast_nonneg _)]
  have hCsN : C_small ≤ N i := (le_max_left _ _).trans hiC
  have hCbN : C_big ≤ N i := (le_max_right _ _).trans hiC
  have hhal := halasz_card_sq_mul_sq_le (P i)
  let Bshift : ℝ := 2 * Real.pi * N i ^ (1 - η)
  have hBshift_nn : 0 ≤ Bshift :=
    mul_nonneg Real.two_pi_pos.le (Real.rpow_nonneg (hNpos i).le _)
  have hBshift_le : Bshift + 2 ≤ 10 * N i := by
    have hpow_le : N i ^ (1 - η) ≤ N i := by
      simpa using Real.rpow_le_rpow_of_exponent_le (hN1 i) (by linarith : 1 - η ≤ 1)
    have hpow_nn : 0 ≤ N i ^ (1 - η) := Real.rpow_nonneg (hNpos i).le _
    have hpi : Real.pi < 4 := Real.pi_lt_four
    have hpi_nn : 0 < Real.pi := Real.pi_pos
    dsimp [Bshift]
    nlinarith [hN1 i]
  have hinner_bound (t : ℝ) (ht : t ∈ (P i).W) :
      ∑ t' ∈ (P i).W,
          ‖∑ n ∈ Finset.Icc ⌈N i⌉₊ ⌊2 * N i⌋₊,
            (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * Complex.I))‖ ≤
        8 * C_small * N i * (1 + Real.log (10 * N i)) +
          ((P i).W.card : ℝ) * (C_big * N i ^ B) := by
    rw [← Finset.sum_filter_add_sum_filter_not (P i).W (fun t' ↦ |t - t'| ≤ Bshift)]
    refine add_le_add ?_ ?_
    · calc
        ∑ t' ∈ (P i).W.filter (fun t' ↦ |t - t'| ≤ Bshift),
            ‖∑ n ∈ Finset.Icc ⌈N i⌉₊ ⌊2 * N i⌋₊,
              (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * Complex.I))‖ ≤
          ∑ t' ∈ (P i).W.filter (fun t' ↦ |t - t'| ≤ Bshift),
            (C_small * N i) * ((1 : ℝ) / (1 + |t - t'|)) := by
          refine Finset.sum_le_sum fun t' ht' ↦ ?_
          have hsmall := hsmall_shift hCsN (Finset.mem_filter.mp ht').2
          rw [mul_one_div]
          exact hsmall
        _ = (C_small * N i) *
              ∑ t' ∈ (P i).W.filter (fun t' ↦ |t - t'| ≤ Bshift),
                (1 : ℝ) / (1 + |t - t'|) := by
          rw [← Finset.mul_sum]
        _ ≤ (C_small * N i) * (8 * (1 + Real.log (Bshift + 2))) :=
          mul_le_mul_of_nonneg_left
            (sum_oneSeparated_inv_one_add_abs_le (P i).oneSeparated_W hBshift_nn t)
            (mul_nonneg (zero_le_one.trans hC_small1) (hNpos i).le)
        _ ≤ 8 * C_small * N i * (1 + Real.log (10 * N i)) := by
          have hlog_le : Real.log (Bshift + 2) ≤ Real.log (10 * N i) :=
            Real.log_le_log (by positivity) hBshift_le
          have hCN_nn : 0 ≤ C_small * N i :=
            mul_nonneg (zero_le_one.trans hC_small1) (hNpos i).le
          nlinarith
    · calc
        ∑ t' ∈ (P i).W.filter (fun t' ↦ ¬ |t - t'| ≤ Bshift),
            ‖∑ n ∈ Finset.Icc ⌈N i⌉₊ ⌊2 * N i⌋₊,
              (n : ℂ) ^ (-(((t - t' : ℝ) : ℂ) * Complex.I))‖ ≤
          ∑ _t' ∈ (P i).W.filter (fun t' ↦ ¬ |t - t'| ≤ Bshift),
            C_big * N i ^ B := by
          refine Finset.sum_le_sum fun t' ht' ↦ ?_
          have hgt : Bshift < |t - t'| := lt_of_not_ge (Finset.mem_filter.mp ht').2
          have ht_mem := (P i).W_subset t ht
          have ht'_mem := (P i).W_subset t' (Finset.mem_filter.mp ht').1
          have hdiff_le : |t - t'| ≤ (P i).T :=
            abs_le.mpr ⟨by linarith [ht_mem.1, ht'_mem.2], by linarith [ht_mem.2, ht'_mem.1]⟩
          have hdiff_high : |t - t'| ≤ 2 * Real.pi * N i ^ (τ + δ) := by
            have h1 : (P i).T ≤ N i ^ (τ + δ) := hiT.2
            have h2 : (1 : ℝ) ≤ 2 * Real.pi := by linarith [Real.pi_gt_three]
            have hpow_nn : 0 ≤ N i ^ (τ + δ) := Real.rpow_nonneg (hNpos i).le _
            nlinarith
          exact hlarge_shift hCbN hgt.le hdiff_high
        _ = (((P i).W.filter (fun t' ↦ ¬ |t - t'| ≤ Bshift)).card : ℝ) *
              (C_big * N i ^ B) := by
          simp [Finset.sum_const, nsmul_eq_mul]
        _ ≤ ((P i).W.card : ℝ) * (C_big * N i ^ B) := by
          have hcard : (((P i).W.filter (fun t' ↦ ¬ |t - t'| ≤ Bshift)).card : ℝ) ≤
              ((P i).W.card : ℝ) := by
            exact_mod_cast Finset.card_le_card (Finset.filter_subset _ _)
          exact mul_le_mul_of_nonneg_right hcard
            (mul_nonneg (zero_le_one.trans hC_big1) (Real.rpow_nonneg (hNpos i).le B))
  let Ri : ℝ := ((P i).W.card : ℝ)
  have hRi_nn : 0 ≤ Ri := Nat.cast_nonneg _
  have hdouble :
      Ri ^ 2 * (P i).V ^ 2 ≤
        24 * C_small * Ri * (N i * N i) * (1 + Real.log (10 * N i)) +
          3 * C_big * Ri ^ 2 * N i ^ (1 + B) := by
    calc
      Ri ^ 2 * (P i).V ^ 2 ≤
          3 * N i * ∑ _t ∈ (P i).W,
            (8 * C_small * N i * (1 + Real.log (10 * N i)) + Ri * (C_big * N i ^ B)) :=
        hhal.trans (mul_le_mul_of_nonneg_left (Finset.sum_le_sum hinner_bound)
          (by linarith [hNpos i]))
      _ = 3 * N i * (Ri * (8 * C_small * N i * (1 + Real.log (10 * N i)) +
            Ri * (C_big * N i ^ B))) := by
        rw [Finset.sum_const, nsmul_eq_mul]
      _ = 24 * C_small * Ri * (N i * N i) * (1 + Real.log (10 * N i)) +
            3 * C_big * Ri ^ 2 * (N i * N i ^ B) := by ring
      _ = 24 * C_small * Ri * (N i * N i) * (1 + Real.log (10 * N i)) +
            3 * C_big * Ri ^ 2 * N i ^ (1 + B) := by
        rw [← Real.rpow_one_add' (hNpos i).le]
        have h0B : 0 ≤ B := by
          have h0M : 0 ≤ M :=
            mul_nonneg
              (by unfold exponentSumGrowthExponentReal; exact exponentSumGrowthExponent_nonneg _)
              (zero_le_one.trans hτ_max_mem.1)
          dsimp [B]; linarith
        linarith
  have hVsq_absorb : 3 * C_big * N i ^ (1 + B) ≤ (1 / 2 : ℝ) * (P i).V ^ 2 := by
    have hVsq_low : N i ^ (2 * σ - 2 * εV) ≤ (P i).V ^ 2 := by
      calc
        N i ^ (2 * σ - 2 * εV) = (N i ^ (σ - εV)) ^ 2 := by
          rw [← Real.rpow_natCast, ← Real.rpow_mul (hNpos i).le]
          congr 1; push_cast; ring
        _ ≤ (P i).V ^ 2 :=
          pow_le_pow_left₀ (Real.rpow_nonneg (hNpos i).le _) hiV.1 2
    calc
      3 * C_big * N i ^ (1 + B) = (1 / 2 : ℝ) * ((6 * C_big) * N i ^ (1 + B)) := by ring
      _ ≤ (1 / 2 : ℝ) * (N i ^ εV * N i ^ (1 + B)) :=
        mul_le_mul_of_nonneg_left
          (mul_le_mul_of_nonneg_right hiAbsorb (Real.rpow_nonneg (hNpos i).le _)) (by norm_num)
      _ = (1 / 2 : ℝ) * N i ^ (εV + (1 + B)) := by rw [← Real.rpow_add (hNpos i)]
      _ ≤ (1 / 2 : ℝ) * N i ^ (2 * σ - 2 * εV) :=
        mul_le_mul_of_nonneg_left
          (Real.rpow_le_rpow_of_exponent_le (hN1 i) (by dsimp [εV]; linarith)) (by norm_num)
      _ ≤ (1 / 2 : ℝ) * (P i).V ^ 2 :=
        mul_le_mul_of_nonneg_left hVsq_low (by norm_num)
  have hhalf_le :
      (1 / 2 : ℝ) * Ri ^ 2 * (P i).V ^ 2 ≤
        24 * C_small * Ri * (N i * N i) * (1 + Real.log (10 * N i)) := by
    have hmul_R : 3 * C_big * Ri ^ 2 * N i ^ (1 + B) ≤ (1 / 2 : ℝ) * Ri ^ 2 * (P i).V ^ 2 := by
      have h := mul_le_mul_of_nonneg_left hVsq_absorb (sq_nonneg Ri)
      linarith
    linarith
  change Ri ≤ _
  by_cases hRi0 : Ri = 0
  · rw [hRi0]
    have hlog_nn : 0 ≤ Real.log (10 * N i) := Real.log_nonneg (by linarith [hN1 i])
    have hCs_nn : 0 ≤ C_small := zero_le_one.trans hC_small1
    have hNi_nn : 0 ≤ N i := (hNpos i).le
    exact mul_nonneg (by positivity)
      (mul_nonneg (mul_nonneg (mul_nonneg hNi_nn hNi_nn) (by linarith))
        (inv_nonneg.mpr (sq_nonneg _)))
  · have hRi_pos : 0 < Ri := lt_of_le_of_ne hRi_nn (Ne.symm hRi0)
    have hVi_sq_pos : 0 < (P i).V ^ 2 := pow_pos (P i).V_pos 2
    have hcancel :
        Ri * (P i).V ^ 2 ≤ 48 * C_small * (N i * N i) * (1 + Real.log (10 * N i)) := by
      nlinarith
    have hdiv := (le_div_iff₀ hVi_sq_pos).mpr hcancel
    calc
      Ri ≤ (48 * C_small * (N i * N i) * (1 + Real.log (10 * N i))) / (P i).V ^ 2 := hdiv
      _ = (48 * C_small) * ((N i * N i) * (1 + Real.log (10 * N i)) * ((P i).V ^ 2)⁻¹) := by
        rw [div_eq_mul_inv]
        ring

/-- **Montgomery large values theorem** (blueprint Theorem `montgomery-lv`):
if `sup_{1 ≤ τ' ≤ τ} β(1 / τ') * τ' < 2σ - 1` (vacuous when `τ < 1`), then
`LV(σ, τ) ≤ 2 - 2σ`. -/
theorem largeValueExponent_le_two_sub_two_mul_of_sSup_beta_lt {σ τ : ℝ} (hσ : σ ≤ 1)
    (hbeta : 1 ≤ τ →
      sSup ((fun τ' : ℝ ↦ exponentSumGrowthExponentReal (1 / τ') * τ') '' Set.Icc 1 τ) <
        2 * σ - 1) :
    largeValueExponent σ τ ≤ 2 - 2 * σ := by
  apply largeValueExponent_le_two_sub_two_mul_of_forall_beta_lt hσ
  intro τ' hτ'
  have h1τ : 1 ≤ τ := hτ'.1.trans hτ'.2
  have hbdd : BddAbove
      ((fun u : ℝ ↦ exponentSumGrowthExponentReal (1 / u) * u) '' Set.Icc 1 τ) := by
    refine ⟨1, ?_⟩
    rintro _ ⟨u, hu, rfl⟩
    dsimp only
    have hu_pos : 0 < u := zero_lt_one.trans_le hu.1
    have hu_inv_nn : 0 ≤ 1 / u := div_nonneg zero_le_one hu_pos.le
    rw [exponentSumGrowthExponentReal_of_nonneg hu_inv_nn]
    have hle : exponentSumGrowthExponent ⟨1 / u, hu_inv_nn⟩ ≤ 1 / u :=
      exponentSumGrowthExponent_le_self ⟨1 / u, hu_inv_nn⟩
    calc
      exponentSumGrowthExponent ⟨1 / u, hu_inv_nn⟩ * u ≤ (1 / u) * u :=
        mul_le_mul_of_nonneg_right hle hu_pos.le
      _ = 1 := one_div_mul_cancel hu_pos.ne'
  exact (le_csSup hbdd (Set.mem_image_of_mem _ hτ')).trans_lt (hbeta h1τ)

/-! ## Converting exponent pairs to large value theorems -/

/-- **Converting an exponent pair to a large values theorem** (blueprint Corollary `exp-lv`):
for any exponent pair `(k, ℓ)`, `σ ≤ 1`, and `τ ≥ 0`,
`LV(σ, τ) ≤ max (2 - 2σ) (2 - 2σ + τ - (2σ + k - ℓ - 1) / k)`. -/
theorem IsExponentPair.largeValueExponent_le {k l : ℝ} (hp : IsExponentPair k l)
    {σ τ : ℝ} (hσ : σ ≤ 1) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤
      max (2 - 2 * σ) (2 - 2 * σ + τ - (2 * σ + k - l - 1) / k) := by
  rcases eq_or_lt_of_le hp.k_nonneg with hk0 | hkpos
  · subst hk0
    simp only [div_zero, sub_zero]
    refine (largeValueExponent_le_tau hσ hτ).trans ?_
    refine le_trans ?_ (le_max_right _ _)
    linarith
  · let τ₀ : ℝ := (2 * σ + k - l - 1) / k
    have hsub := largeValueExponent_le_max_of_lt (τ₀ := τ₀) hσ hτ (fun τ' _ hτ'lt ↦ ?_)
    · convert hsub using 2
      dsimp [τ₀]
      ring
    · apply largeValueExponent_le_two_sub_two_mul_of_forall_beta_lt hσ
      intro u hu
      have hu_pos : 0 < u := zero_lt_one.trans_le hu.1
      have hu_inv_nn : 0 ≤ 1 / u := div_nonneg zero_le_one hu_pos.le
      rw [exponentSumGrowthExponentReal_of_nonneg hu_inv_nn]
      have hα_le : (⟨1 / u, hu_inv_nn⟩ : ℝ≥0) ≤ 1 :=
        Subtype.mk_le_mk.mpr ((div_le_one hu_pos).mpr hu.1)
      have hduality := hp.exponentSumGrowthExponent_le hα_le
      change exponentSumGrowthExponent ⟨1 / u, hu_inv_nn⟩ ≤ k + (l - k) * (1 / u) at hduality
      have hmul :
          exponentSumGrowthExponent ⟨1 / u, hu_inv_nn⟩ * u ≤ k * u + (l - k) := by
        calc
          exponentSumGrowthExponent ⟨1 / u, hu_inv_nn⟩ * u ≤
              (k + (l - k) * (1 / u)) * u :=
            mul_le_mul_of_nonneg_right hduality hu_pos.le
          _ = k * u + (l - k) := by
            rw [add_mul, mul_assoc, one_div_mul_cancel hu_pos.ne', mul_one, mul_comm k u]
      have hku_lt : k * u < 2 * σ + k - l - 1 := by
        have hu_lt : u < τ₀ := hu.2.trans_lt hτ'lt
        have := mul_lt_mul_of_pos_left hu_lt hkpos
        rwa [show k * τ₀ = 2 * σ + k - l - 1 from mul_div_cancel₀ _ hkpos.ne'] at this
      linarith

/-- Second part of blueprint Corollary `exp-lv`: for any exponent pair `(k, ℓ)`, `σ ≤ 1`, and
`0 ≤ τ ≤ (2σ + k - ℓ - 1) / k`, the Montgomery bound `LV(σ, τ) ≤ 2 - 2σ` holds. -/
theorem IsExponentPair.largeValueExponent_le_two_sub_two_mul {k l : ℝ} (hp : IsExponentPair k l)
    {σ τ : ℝ} (hσ : σ ≤ 1) (hτ0 : 0 ≤ τ) (hτ : τ ≤ (2 * σ + k - l - 1) / k) :
    largeValueExponent σ τ ≤ 2 - 2 * σ :=
  (hp.largeValueExponent_le hσ hτ0).trans (max_le le_rfl (by linarith))

/-- **Huxley large values theorem** (blueprint Theorem `huxley-lv`):
for `σ ≤ 1` and `τ ≥ 0`, `LV(σ, τ) ≤ max (2 - 2σ) (4 + τ - 6σ)`. -/
theorem largeValueExponent_le_huxley {σ τ : ℝ} (hσ : σ ≤ 1) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤ max (2 - 2 * σ) (4 + τ - 6 * σ) := by
  have h := isExponentPair_half_half.largeValueExponent_le hσ hτ
  convert h using 2
  ring

/-- Second part of blueprint Theorem `huxley-lv`: for `σ ≤ 1` and `0 ≤ τ ≤ 4σ - 2`,
`LV(σ, τ) ≤ 2 - 2σ`. -/
theorem largeValueExponent_le_two_sub_two_mul_of_huxley {σ τ : ℝ} (hσ : σ ≤ 1) (hτ0 : 0 ≤ τ)
    (hτ : τ ≤ 4 * σ - 2) :
    largeValueExponent σ τ ≤ 2 - 2 * σ :=
  (largeValueExponent_le_huxley hσ hτ0).trans (max_le le_rfl (by linarith))

end Expdb

end
