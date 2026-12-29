/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.ExponentialSums.ExponentPairsDerived
public import Expdb.ZetaGrowth.ZetaGrowthLiterature

/-!
# Derived bounds on `μ(σ)`

This module proves all database-derived upper bounds on the Lindelöf growth exponent `μ(σ)` from
the blueprint's Growth exponents for the Riemann zeta function chapter (`zeta-growth-chapter`):
- unconditional derivations from the classical van der Corput exponent pairs (`μ(1 / 2) ≤ 1 / 6` of
  Hardy–Littlewood 1923 and `μ(1 - k / (2^k - 2)) ≤ 1 / (2^k - 2)` for `k ≥ 3`);
- all rows of Table `mu-derived-table` (Bombieri–Iwaniec through Bourgain on `σ = 1 / 2`,
  Walfisz–Kolesnik convex interpolation on `[13 / 84, 1 / 4]`, Huxley 1996, both Sargos 2003 rows,
  Lelechenko 2014, Heath-Brown 2017, and Heath-Brown 2020);
- Heath-Brown's 2017 infinite sequence of near-`1` bounds (Theorem `hb_mu_bounds`);
- all ten affine pieces and the infinite near-`1` secant family of Table `best-mu-table`.
-/

@[expose] public section

noncomputable section

namespace Expdb

/-! ## Secant convexity helper -/

/-- If `μ` is convex and bounded at the endpoints `a < b` by an affine function `m * σ + c`, then
it is bounded by `m * σ + c` throughout `[a, b]`. -/
theorem zetaGrowthExponent_le_affine_of_endpoints
    (hconv : ZetaConvexityStatement) {a b m c σ : ℝ} (hab : a < b)
    (ha : zetaGrowthExponent a ≤ m * a + c)
    (hb : zetaGrowthExponent b ≤ m * b + c)
    (hσa : a ≤ σ) (hσb : σ ≤ b) :
    zetaGrowthExponent σ ≤ m * σ + c := by
  have hden : 0 < b - a := sub_pos.mpr hab
  let t : ℝ := (b - σ) / (b - a)
  let u : ℝ := (σ - a) / (b - a)
  have ht0 : 0 ≤ t := div_nonneg (sub_nonneg.mpr hσb) hden.le
  have hu0 : 0 ≤ u := div_nonneg (sub_nonneg.mpr hσa) hden.le
  have htu1 : t + u = 1 := by
    dsimp [t, u]
    rw [← add_div]
    exact (div_eq_one_iff_eq hden.ne').mpr (by ring)
  have hcomb : t * a + u * b = σ := by
    dsimp [t, u]
    rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div]
    exact (div_eq_iff hden.ne').mpr (by ring)
  have hle := hconv.2 trivial trivial ht0 hu0 htu1 (x := a) (y := b)
  simp only [smul_eq_mul, hcomb] at hle
  have haff : t * (m * a + c) + u * (m * b + c) = m * σ + c := by
    dsimp [t, u]
    rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div]
    exact (div_eq_iff hden.ne').mpr (by ring)
  calc
    zetaGrowthExponent σ ≤ t * zetaGrowthExponent a + u * zetaGrowthExponent b := hle
    _ ≤ t * (m * a + c) + u * (m * b + c) :=
        add_le_add (mul_le_mul_of_nonneg_left ha ht0) (mul_le_mul_of_nonneg_left hb hu0)
    _ = m * σ + c := haff

/-! ## Derivations from unconditional van der Corput exponent pairs -/

/-- Van der Corput's exponent pairs `A^{k-2} B(0, 1)` give
`μ(1 - k / (2^k - 2)) ≤ 1 / (2^k - 2)` for every integer `k ≥ 3`
(used in the blueprint proof of Littlewood's zero-free region `zfr-littlewood`). -/
theorem zetaGrowthExponent_le_vanDerCorput
    (hbeta : ZetaBetaConnectionStatement) (k : ℕ) (hk : 3 ≤ k) :
    zetaGrowthExponent (1 - (k : ℝ) / ((2 : ℝ) ^ k - 2)) ≤ 1 / ((2 : ℝ) ^ k - 2) := by
  have hk_le_half_den : 2 * (k : ℝ) ≤ (2 : ℝ) ^ k - 2 := by
    induction k, hk using Nat.le_induction with
    | base => norm_num
    | succ m hm ih =>
      have hm_pow : (8 : ℝ) ≤ (2 : ℝ) ^ m := by
        calc
          (8 : ℝ) = (2 : ℝ) ^ (3 : ℕ) := by norm_num
          _ ≤ (2 : ℝ) ^ m := by gcongr; norm_num
      rw [pow_succ, Nat.cast_add, Nat.cast_one]
      linarith
  have hp := isExponentPair_vanDerCorput k (by omega)
  have hpow : (8 : ℝ) ≤ (2 : ℝ) ^ k := by
    calc
      (8 : ℝ) = (2 : ℝ) ^ (3 : ℕ) := by norm_num
      _ ≤ (2 : ℝ) ^ k := by gcongr; norm_num
  have hden_pos : (0 : ℝ) < (2 : ℝ) ^ k - 2 := by linarith
  have hhalf_le :
      (1 / 2 : ℝ) ≤
        (1 - ((k : ℝ) - 1) / ((2 : ℝ) ^ k - 2)) - (1 / ((2 : ℝ) ^ k - 2)) := by
    have hdiff :
        (1 - ((k : ℝ) - 1) / ((2 : ℝ) ^ k - 2)) - (1 / ((2 : ℝ) ^ k - 2)) =
          1 - (k : ℝ) / ((2 : ℝ) ^ k - 2) := by
      rw [sub_sub, ← add_div]
      congr 1
      ring
    rw [hdiff]
    have hk_div : (k : ℝ) / ((2 : ℝ) ^ k - 2) ≤ 1 / 2 := by
      rw [div_le_iff₀ hden_pos]
      linarith
    linarith
  have hmu := zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta hp hhalf_le
  have hdiff :
      (1 - ((k : ℝ) - 1) / ((2 : ℝ) ^ k - 2)) - (1 / ((2 : ℝ) ^ k - 2)) =
        1 - (k : ℝ) / ((2 : ℝ) ^ k - 2) := by
    rw [sub_sub, ← add_div]
    congr 1
    ring
  rwa [hdiff] at hmu

/-- Hardy and Littlewood's 1923 bound `μ(1 / 2) ≤ 1 / 6`, derived from the exponent pair
`(1 / 6, 2 / 3)` (first row of Table `mu-derived-table`). -/
theorem zetaGrowthExponent_half_le_hardyLittlewood_1923
    (hbeta : ZetaBetaConnectionStatement) :
    zetaGrowthExponent (1 / 2) ≤ 1 / 6 := by
  have h := zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta
    isExponentPair_vanDerCorput_three (by norm_num)
  norm_num at h
  exact h

/-! ## Derivations of Table `mu-derived-table` and Theorem `hb_mu_bounds` -/

/-- The six critical-line `μ(1 / 2)` bounds from Bombieri–Iwaniec (1985) through Bourgain (2017)
in Table `mu-derived-table`, deduced from `exp-pair-mu` and Theorem `line-sym`. -/
theorem zetaGrowthExponent_half_le_lineSymmetry
    (hbeta : ZetaBetaConnectionStatement)
    (hline : LineSymmetryExponentPairsStatement) :
    zetaGrowthExponent (1 / 2) ≤ 9 / 56 ∧
    zetaGrowthExponent (1 / 2) ≤ 89 / 560 ∧
    zetaGrowthExponent (1 / 2) ≤ 17 / 108 ∧
    zetaGrowthExponent (1 / 2) ≤ 89 / 570 ∧
    zetaGrowthExponent (1 / 2) ≤ 32 / 205 ∧
    zetaGrowthExponent (1 / 2) ≤ 13 / 84 := by
  obtain ⟨h1, h2, h3, h4, h5, h6⟩ := hline
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · simpa using zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta h1 (by norm_num)
  · simpa using zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta h2 (by norm_num)
  · simpa using zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta h3 (by norm_num)
  · simpa using zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta h4 (by norm_num)
  · simpa using zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta h5 (by norm_num)
  · simpa using zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta h6 (by norm_num)

/-- `(1 / 4, 3 / 4)` is unconditionally an exponent pair, as the midpoint of `(0, 1)` and
`(1 / 2, 1 / 2)`. -/
theorem isExponentPair_quarter_threeQuarters :
    IsExponentPair (1 / 4) (3 / 4) := by
  have hmem :
      (1 / 2 : ℝ) • ((0 : ℝ), (1 : ℝ)) + (1 / 2 : ℝ) • ((1 / 2 : ℝ), (1 / 2 : ℝ)) ∈
        exponentPairs :=
    convex_exponentPairs isExponentPair_zero_one isExponentPair_half_half
      (by norm_num : (0 : ℝ) ≤ 1 / 2) (by norm_num : (0 : ℝ) ≤ 1 / 2) (by norm_num)
  have heq : (1 / 2 : ℝ) • ((0 : ℝ), (1 : ℝ)) + (1 / 2 : ℝ) • ((1 / 2 : ℝ), (1 / 2 : ℝ)) =
      ((1 / 4 : ℝ), (3 / 4 : ℝ)) := by
    ext <;> simp [smul_eq_mul] <;> norm_num
  rw [heq] at hmem
  exact hmem

/-- For every `13 / 84 ≤ k ≤ 1 / 4`, `(k, k + 1 / 2)` is an exponent pair and `μ(1 / 2) ≤ k`,
covering the Walfisz (1924) through Kolesnik (1985) entries of Table `mu-derived-table`. -/
theorem zetaGrowthExponent_half_le_walfisz_to_kolesnik
    (hbeta : ZetaBetaConnectionStatement)
    (hbourgain : IsExponentPair (13 / 84) (13 / 84 + 1 / 2))
    {k : ℝ} (hk1 : 13 / 84 ≤ k) (hk2 : k ≤ 1 / 4) :
    IsExponentPair k (k + 1 / 2) ∧ zetaGrowthExponent (1 / 2) ≤ k := by
  let t : ℝ := ((1 / 4 : ℝ) - k) / ((1 / 4 : ℝ) - 13 / 84)
  let u : ℝ := (k - 13 / 84) / ((1 / 4 : ℝ) - 13 / 84)
  have ht0 : 0 ≤ t := div_nonneg (by linarith) (by norm_num)
  have hu0 : 0 ≤ u := div_nonneg (by linarith) (by norm_num)
  have htu1 : t + u = 1 := by dsimp [t, u]; ring
  have hmem :
      t • ((13 / 84 : ℝ), (13 / 84 + 1 / 2 : ℝ)) + u • ((1 / 4 : ℝ), (3 / 4 : ℝ)) ∈
        exponentPairs :=
    convex_exponentPairs hbourgain isExponentPair_quarter_threeQuarters ht0 hu0 htu1
  have heq :
      t • ((13 / 84 : ℝ), (13 / 84 + 1 / 2 : ℝ)) + u • ((1 / 4 : ℝ), (3 / 4 : ℝ)) =
        (k, k + 1 / 2) := by
    ext <;> simp [smul_eq_mul, t, u] <;> ring
  rw [heq] at hmem
  have hp : IsExponentPair k (k + 1 / 2) := hmem
  refine ⟨hp, ?_⟩
  simpa using zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta hp (by norm_num)

/-- Huxley's 1996 off-line bound `μ(1934 / 3655) ≤ 6299 / 43860`
(Table `mu-derived-table`). -/
theorem zetaGrowthExponent_le_huxley_1996_derived
    (hbeta : ZetaBetaConnectionStatement)
    (hhux : Huxley1996BombieriIwaniecPairStatement) :
    zetaGrowthExponent (1934 / 3655) ≤ 6299 / 43860 := by
  have h := zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta hhux (by norm_num)
  convert h using 2
  norm_num

/-- Sargos's first 2003 bound `μ(49 / 51) ≤ 1 / 204`
(Table `mu-derived-table`). -/
theorem zetaGrowthExponent_le_sargos_2003_first_derived
    (hbeta : ZetaBetaConnectionStatement)
    (hsarg : Sargos2003DerivTestPairStatement) :
    zetaGrowthExponent (49 / 51) ≤ 1 / 204 := by
  have h := zetaGrowthExponent_le_of_isExponentPair_of_half_le hbeta hsarg (by norm_num)
  convert h using 2
  norm_num

/-- The abscissa `σ_k = 1 - (3 k^2 - 3 k + 2) / (k (k - 1)^2 (k + 2))` of Heath-Brown's 2017
`μ` sequence. -/
def heathBrownMuAbscissa (k : ℕ) : ℝ :=
  1 - (3 * (k : ℝ) ^ 2 - 3 * (k : ℝ) + 2) /
    ((k : ℝ) * ((k : ℝ) - 1) ^ 2 * ((k : ℝ) + 2))

/-- The upper bound `μ_k = 2 / ((k - 1)^2 (k + 2))` of Heath-Brown's 2017 `μ` sequence. -/
def heathBrownMuValue (k : ℕ) : ℝ :=
  2 / (((k : ℝ) - 1) ^ 2 * ((k : ℝ) + 2))

/-- Heath-Brown's 2017 infinite family of near-`1` bounds on `μ(σ)`
(blueprint Theorem `hb_mu_bounds`). -/
theorem zetaGrowthExponent_le_heathBrown_2017_seq
    (hfunc : ZetaFunctionalEquationStatement)
    (hbeta : ZetaBetaConnectionStatement)
    (hhb : HeathBrown2017ExponentPairsStatement)
    (k : ℕ) (hk : 3 ≤ k) :
    zetaGrowthExponent (heathBrownMuAbscissa k) ≤ heathBrownMuValue k := by
  have hp := hhb k hk
  have hmu := zetaGrowthExponent_le_of_isExponentPair hfunc hbeta hp
  have hk_gt1 : (1 : ℝ) < (k : ℝ) := by
    have : (3 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
    linarith
  have hk_ne : (k : ℝ) ≠ 0 := by linarith
  have hk1_ne : (k : ℝ) - 1 ≠ 0 := by linarith
  have hk2_ne : (k : ℝ) + 2 ≠ 0 := by linarith
  have habs :
      (1 - (3 * (k : ℝ) - 2) / ((k : ℝ) * ((k : ℝ) - 1) * ((k : ℝ) + 2))) -
          (2 / (((k : ℝ) - 1) ^ 2 * ((k : ℝ) + 2))) =
        heathBrownMuAbscissa k := by
    unfold heathBrownMuAbscissa
    rw [sub_sub]
    congr 1
    have hd1 : (k : ℝ) * ((k : ℝ) - 1) * ((k : ℝ) + 2) ≠ 0 :=
      mul_ne_zero (mul_ne_zero hk_ne hk1_ne) hk2_ne
    have hd2 : ((k : ℝ) - 1) ^ 2 * ((k : ℝ) + 2) ≠ 0 :=
      mul_ne_zero (pow_ne_zero 2 hk1_ne) hk2_ne
    have hd3 : (k : ℝ) * ((k : ℝ) - 1) ^ 2 * ((k : ℝ) + 2) ≠ 0 :=
      mul_ne_zero (mul_ne_zero hk_ne (pow_ne_zero 2 hk1_ne)) hk2_ne
    rw [div_add_div _ _ hd1 hd2, div_eq_div_iff (mul_ne_zero hd1 hd2) hd3]
    ring
  rw [habs] at hmu
  exact hmu

/-- Sargos's second 2003 derived bound `μ(361 / 370) ≤ 0.0017 = 17 / 10000`, proved via convex
interpolation between `k = 10` (`σ₁₀ = 1181 / 1215`, `μ₁₀ = 1 / 486`) and `k = 11`
(`σ₁₁ = 3492 / 3575`, `μ₁₁ = 1 / 650`) of `hb_mu_bounds` (Table `mu-derived-table`). -/
theorem zetaGrowthExponent_le_sargos_2003_second_derived
    (hconv : ZetaConvexityStatement)
    (hfunc : ZetaFunctionalEquationStatement)
    (hbeta : ZetaBetaConnectionStatement)
    (hhb : HeathBrown2017ExponentPairsStatement) :
    zetaGrowthExponent (361 / 370) ≤ 17 / 10000 := by
  have h10 := zetaGrowthExponent_le_heathBrown_2017_seq hfunc hbeta hhb 10 (by decide)
  have h11 := zetaGrowthExponent_le_heathBrown_2017_seq hfunc hbeta hhb 11 (by decide)
  have hs10 : heathBrownMuAbscissa 10 = 1181 / 1215 := by unfold heathBrownMuAbscissa; norm_num
  have hm10 : heathBrownMuValue 10 = 1 / 486 := by unfold heathBrownMuValue; norm_num
  have hs11 : heathBrownMuAbscissa 11 = 3492 / 3575 := by unfold heathBrownMuAbscissa; norm_num
  have hm11 : heathBrownMuValue 11 = 1 / 650 := by unfold heathBrownMuValue; norm_num
  rw [hs10, hm10] at h10
  rw [hs11, hm11] at h11
  let lam : ℝ := 71199 / 306434
  have hcomb :
      lam * (1181 / 1215 : ℝ) + (1 - lam) * (3492 / 3575 : ℝ) = (361 / 370 : ℝ) := by
    dsimp [lam]
    norm_num
  have hle := hconv.2 trivial trivial (by dsimp [lam]; norm_num)
    (by dsimp [lam]; norm_num) (add_sub_cancel lam 1)
    (x := (1181 / 1215 : ℝ)) (y := (3492 / 3575 : ℝ))
  simp only [smul_eq_mul, hcomb] at hle
  calc
    zetaGrowthExponent (361 / 370)
      ≤ lam * zetaGrowthExponent (1181 / 1215) +
          (1 - lam) * zetaGrowthExponent (3492 / 3575) := hle
    _ ≤ lam * (1 / 486 : ℝ) + (1 - lam) * (1 / 650 : ℝ) :=
        add_le_add (mul_le_mul_of_nonneg_left h10 (by dsimp [lam]; norm_num))
          (mul_le_mul_of_nonneg_left h11 (by dsimp [lam]; norm_num))
    _ ≤ 17 / 10000 := by dsimp [lam]; norm_num

/-- Lelechenko's 2014 derived bounds `μ(3 / 5) ≤ 0.1126` and `μ(4 / 5) ≤ 0.0416`, deduced from
the second and sixth lines of Theorem `mu_est_thm` (Table `mu-derived-table`). -/
theorem zetaGrowthExponent_le_lelechenko_2014_derived
    (hty : TrudgianYangMuEstimateStatement) :
    zetaGrowthExponent (3 / 5) ≤ 1126 / 10000 ∧
    zetaGrowthExponent (4 / 5) ≤ 416 / 10000 := by
  have hb2 : AffineMuBound.IsValid
      ⟨-251324 / 620612, 220633 / 620612, 88225 / 153852, 521 / 796⟩ :=
    hty.1 _ (by simp [trudgianYangMuTable])
  have hb6 : AffineMuBound.IsValid
      ⟨-502648 / 1682490, 471957 / 1682490, 52209 / 69128, 1389 / 1736⟩ :=
    hty.1 _ (by simp [trudgianYangMuTable])
  refine ⟨?_, ?_⟩
  · have h := hb2 (3 / 5) (by norm_num) (by norm_num)
    dsimp [AffineMuBound.eval] at h
    norm_num at h
    linarith
  · have h := hb6 (4 / 5) (by norm_num) (by norm_num)
    dsimp [AffineMuBound.eval] at h
    norm_num at h
    linarith

/-- Heath-Brown's 2017 bound `μ(σ) ≤ (8 / 63) √15 (1 - σ)^{3/2}` on `1 / 2 ≤ σ ≤ 1`, deduced
from Theorem `mu_est_thm` via `(2 / 13) √10 < (8 / 63) √15` (Table `mu-derived-table`). -/
theorem zetaGrowthExponent_le_heathBrown_2017_derived
    (hty : TrudgianYangMuEstimateStatement) {σ : ℝ}
    (hσhalf : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1) :
    zetaGrowthExponent σ ≤ (8 / 63 : ℝ) * Real.sqrt 15 * (1 - σ) ^ ((3 : ℝ) / 2) := by
  refine le_trans (hty.2.1 σ hσhalf hσ1) ?_
  have hconst : (2 / 13 : ℝ) * Real.sqrt 10 ≤ (8 / 63 : ℝ) * Real.sqrt 15 := by
    have hsq :
        ((2 / 13 : ℝ) * Real.sqrt 10) ^ (2 : ℕ) ≤ ((8 / 63 : ℝ) * Real.sqrt 15) ^ (2 : ℕ) := by
      rw [mul_pow, mul_pow, Real.sq_sqrt (by norm_num), Real.sq_sqrt (by norm_num)]
      norm_num
    have hb_nonneg : 0 ≤ (8 / 63 : ℝ) * Real.sqrt 15 := by positivity
    by_contra hgt
    have hdiff : 0 < (2 / 13 : ℝ) * Real.sqrt 10 - (8 / 63 : ℝ) * Real.sqrt 15 :=
      sub_pos.mpr (lt_of_not_ge hgt)
    nlinarith
  exact mul_le_mul_of_nonneg_right hconst (Real.rpow_nonneg (sub_nonneg.mpr hσ1) _)

/-- Heath-Brown's 2020 derived bound `μ(11 / 15) ≤ 0.0618`, deduced from the fifth line of
Theorem `mu_est_thm` (Table `mu-derived-table`). -/
theorem zetaGrowthExponent_le_heathBrown_2020_derived
    (hty : TrudgianYangMuEstimateStatement) :
    zetaGrowthExponent (11 / 15) ≤ 618 / 10000 := by
  have hb5 : AffineMuBound.IsValid
      ⟨-52938216 / 170145110, 49318855 / 170145110, 3620 / 5119, 52209 / 69128⟩ :=
    hty.1 _ (by simp [trudgianYangMuTable])
  have h := hb5 (11 / 15) (by norm_num) (by norm_num)
  dsimp [AffineMuBound.eval] at h
  norm_num at h
  linarith

/-! ## Current sharpest piecewise envelope (`best-mu-table`) -/

private theorem isValid_of_endpoints
    (hconv : ZetaConvexityStatement) (b : AffineMuBound)
    (hlt : (b.lower : ℝ) < (b.upper : ℝ))
    (hlow : zetaGrowthExponent (b.lower : ℝ) ≤ b.eval (b.lower : ℝ))
    (hupp : zetaGrowthExponent (b.upper : ℝ) ≤ b.eval (b.upper : ℝ)) :
    b.IsValid := by
  intro σ h1 h2
  exact zetaGrowthExponent_le_affine_of_endpoints hconv hlt hlow hupp h1 h2

/-- The ten explicit affine pieces of Table `best-mu-table` covering `[1 / 2, 277 / 300]`. -/
def bestMuTable : List AffineMuBound :=
  [⟨-3 / 7, 31 / 84, 1 / 2, 88225 / 153852⟩,
   ⟨-62831 / 155153, 220633 / 620612, 88225 / 153852, 521 / 796⟩,
   ⟨-1508 / 3825, 1333 / 3825, 521 / 796, 53141 / 76066⟩,
   ⟨-227 / 601, 405 / 1202, 53141 / 76066, 454 / 641⟩,
   ⟨-423 / 1295, 779 / 2590, 454 / 641, 1744 / 2411⟩,
   ⟨-96 / 311, 179 / 622, 1744 / 2411, 951057 / 1298878⟩,
   ⟨-251324 / 841245, 157319 / 560830, 951057 / 1298878, 1389 / 1736⟩,
   ⟨-754 / 2579, 2841 / 10316, 1389 / 1736, 587779 / 702192⟩,
   ⟨-890 / 3277, 1691 / 6554, 587779 / 702192, 7441 / 8695⟩,
   ⟨-3 / 13, 29 / 130, 7441 / 8695, 277 / 300⟩]

/-- Full verification of all ten affine pieces of Table `best-mu-table` from convexity,
`exp-pair-mu`, `mu_est_thm`, `new-exp-pair`, `new-exp-pairs-2`, and `hb_mu_bounds`. -/
theorem bestMuTable_allValid
    (hconv : ZetaConvexityStatement)
    (hfunc : ZetaFunctionalEquationStatement)
    (hbeta : ZetaBetaConnectionStatement)
    (hty : TrudgianYangMuEstimateStatement)
    (hnew : NewExponentPairsStatement)
    (hcush : Cushing2025ExponentPairsStatement)
    (hhb : HeathBrown2017ExponentPairsStatement) :
    AffineMuBound.AllValid bestMuTable := by
  obtain ⟨hnep1, _, hnep3, hnep4⟩ := hnew
  obtain ⟨hcush1, hcush2⟩ := hcush
  have hv_nep1 : zetaGrowthExponent (454 / 641) ≤ 89 / 1282 := by
    have h := zetaGrowthExponent_le_of_isExponentPair hfunc hbeta hnep1
    convert h using 2; norm_num
  have hv_cush1 : zetaGrowthExponent (1744 / 2411) ≤ 311 / 4822 := by
    have h := zetaGrowthExponent_le_of_isExponentPair hfunc hbeta hcush1
    convert h using 2; norm_num
  have hv_cush2 : zetaGrowthExponent (951057 / 1298878) ≤ 80219 / 1298878 := by
    have h := zetaGrowthExponent_le_of_isExponentPair hfunc hbeta hcush2
    convert h using 2; norm_num
  have hv_nep3 : zetaGrowthExponent (587779 / 702192) ≤ 10769 / 351096 := by
    have h := zetaGrowthExponent_le_of_isExponentPair hfunc hbeta hnep3
    convert h using 2; norm_num
  have hv_nep4 : zetaGrowthExponent (7441 / 8695) ≤ 89 / 3478 := by
    have h := zetaGrowthExponent_le_of_isExponentPair hfunc hbeta hnep4
    convert h using 2; norm_num
  have hv_hb6 : zetaGrowthExponent (277 / 300) ≤ 1 / 100 := by
    have h := zetaGrowthExponent_le_heathBrown_2017_seq hfunc hbeta hhb 6 (by decide)
    have hs6 : heathBrownMuAbscissa 6 = 277 / 300 := by unfold heathBrownMuAbscissa; norm_num
    have hm6 : heathBrownMuValue 6 = 1 / 100 := by unfold heathBrownMuValue; norm_num
    rwa [hs6, hm6] at h
  have hty1 := hty.1 ⟨-36 / 84, 31 / 84, 1 / 2, 88225 / 153852⟩
    (by simp [trudgianYangMuTable])
  have hty2 := hty.1 ⟨-251324 / 620612, 220633 / 620612, 88225 / 153852, 521 / 796⟩
    (by simp [trudgianYangMuTable])
  have hty3 := hty.1 ⟨-1508 / 3825, 1333 / 3825, 521 / 796, 53141 / 76066⟩
    (by simp [trudgianYangMuTable])
  have hty4 := hty.1 ⟨-454 / 1202, 405 / 1202, 53141 / 76066, 3620 / 5119⟩
    (by simp [trudgianYangMuTable])
  have hty7 := hty.1 ⟨-3016 / 10316, 2841 / 10316, 1389 / 1736, 134765 / 163248⟩
    (by simp [trudgianYangMuTable])
  have hv_53141 : zetaGrowthExponent (53141 / 76066) ≤ 2779 / 38033 := by
    have h := hty4 (53141 / 76066) (by norm_num) (by norm_num)
    dsimp [AffineMuBound.eval] at h
    norm_num at h
    linarith
  have hv_1389 : zetaGrowthExponent (1389 / 1736) ≤ 9 / 217 := by
    have h := hty7 (1389 / 1736) (by norm_num) (by norm_num)
    dsimp [AffineMuBound.eval] at h
    norm_num at h
    linarith
  intro b hb
  simp only [bestMuTable, List.mem_cons] at hb
  rcases hb with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | hnil
  · intro σ h1 h2
    have h := hty1 σ (by norm_num at h1 ⊢; exact h1) (by norm_num at h2 ⊢; exact h2)
    dsimp [AffineMuBound.eval] at h ⊢
    norm_num at h ⊢
    linarith
  · intro σ h1 h2
    have h := hty2 σ (by norm_num at h1 ⊢; exact h1) (by norm_num at h2 ⊢; exact h2)
    dsimp [AffineMuBound.eval] at h ⊢
    norm_num at h ⊢
    linarith
  · intro σ h1 h2
    have h := hty3 σ (by norm_num at h1 ⊢; exact h1) (by norm_num at h2 ⊢; exact h2)
    dsimp [AffineMuBound.eval] at h ⊢
    norm_num at h ⊢
    linarith
  · exact isValid_of_endpoints hconv _ (by norm_num)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
  · exact isValid_of_endpoints hconv _ (by norm_num)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
  · exact isValid_of_endpoints hconv _ (by norm_num)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
  · exact isValid_of_endpoints hconv _ (by norm_num)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
  · exact isValid_of_endpoints hconv _ (by norm_num)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
  · exact isValid_of_endpoints hconv _ (by norm_num)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
  · exact isValid_of_endpoints hconv _ (by norm_num)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
      (by dsimp [AffineMuBound.eval]; norm_num; linarith)
  · cases hnil

/-- Strict monotonicity `σ_n < σ_{n + 1}` of Heath-Brown's abscissas `heathBrownMuAbscissa n`
for `n ≥ 3`. -/
theorem heathBrownMuAbscissa_lt_succ (n : ℕ) (hn : 3 ≤ n) :
    heathBrownMuAbscissa n < heathBrownMuAbscissa (n + 1) := by
  unfold heathBrownMuAbscissa
  have hn3 : (3 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn
  have d1_pos : (0 : ℝ) < (n : ℝ) * ((n : ℝ) - 1) ^ 2 * ((n : ℝ) + 2) := by
    have : (0 : ℝ) < (n : ℝ) - 1 := by linarith
    positivity
  have d2_pos : (0 : ℝ) < ((n : ℝ) + 1) * (n : ℝ) ^ 2 * ((n : ℝ) + 3) := by positivity
  push_cast
  have hsub : ((n : ℝ) + 1) - 1 = (n : ℝ) := by ring
  have hadd : ((n : ℝ) + 1) + 2 = (n : ℝ) + 3 := by ring
  rw [hsub, hadd, sub_lt_sub_iff_left, div_lt_div_iff₀ d2_pos d1_pos]
  let m : ℝ := (n : ℝ) - 3
  have hm : 0 ≤ m := by dsimp [m]; linarith
  have hn_eq : (n : ℝ) = m + 3 := by dsimp [m]; ring
  rw [hn_eq]
  have hdiff_pos :
      0 <
        (3 * (m + 3) ^ 2 - 3 * (m + 3) + 2) * ((m + 3 + 1) * (m + 3) ^ 2 * (m + 3 + 3)) -
          (3 * (m + 3 + 1) ^ 2 - 3 * (m + 3 + 1) + 2) *
            ((m + 3) * (m + 3 - 1) ^ 2 * (m + 3 + 2)) := by
    have hpoly :
        (3 * (m + 3) ^ 2 - 3 * (m + 3) + 2) * ((m + 3 + 1) * (m + 3) ^ 2 * (m + 3 + 3)) -
          (3 * (m + 3 + 1) ^ 2 - 3 * (m + 3 + 1) + 2) *
            ((m + 3) * (m + 3 - 1) ^ 2 * (m + 3 + 2)) =
          6 * m ^ 5 + 96 * m ^ 4 + 614 * m ^ 3 + 1968 * m ^ 2 + 3164 * m + 2040 := by
      ring
    rw [hpoly]
    positivity
  linarith

/-- The infinite near-`1` secant family of the final row of Table `best-mu-table`: for every
`n ≥ 3` (in particular `n ≥ 6` and `n ≥ 7`) and `σ_n ≤ σ ≤ σ_{n+1}`,
`μ(σ) ≤ λ μ_n + (1 - λ) μ_{n+1}` with `λ = (σ_{n+1} - σ) / (σ_{n+1} - σ_n)`. -/
theorem zetaGrowthExponent_le_bestMu_secant
    (hconv : ZetaConvexityStatement)
    (hfunc : ZetaFunctionalEquationStatement)
    (hbeta : ZetaBetaConnectionStatement)
    (hhb : HeathBrown2017ExponentPairsStatement)
    (n : ℕ) (hn : 3 ≤ n) {σ : ℝ}
    (hσ1 : heathBrownMuAbscissa n ≤ σ) (hσ2 : σ ≤ heathBrownMuAbscissa (n + 1)) :
    let lam := (heathBrownMuAbscissa (n + 1) - σ) /
      (heathBrownMuAbscissa (n + 1) - heathBrownMuAbscissa n)
    zetaGrowthExponent σ ≤
      lam * heathBrownMuValue n + (1 - lam) * heathBrownMuValue (n + 1) := by
  intro lam
  have hlt := heathBrownMuAbscissa_lt_succ n hn
  have hden : 0 < heathBrownMuAbscissa (n + 1) - heathBrownMuAbscissa n := sub_pos.mpr hlt
  have hlam0 : 0 ≤ lam := div_nonneg (sub_nonneg.mpr hσ2) hden.le
  have h1lam_eq : 1 - lam =
      (σ - heathBrownMuAbscissa n) /
        (heathBrownMuAbscissa (n + 1) - heathBrownMuAbscissa n) := by
    dsimp [lam]
    rw [one_sub_div hden.ne']
    congr 1
    ring
  have h1lam0 : 0 ≤ 1 - lam := by
    rw [h1lam_eq]
    exact div_nonneg (sub_nonneg.mpr hσ1) hden.le
  have hcomb :
      lam * heathBrownMuAbscissa n + (1 - lam) * heathBrownMuAbscissa (n + 1) = σ := by
    rw [h1lam_eq]
    dsimp [lam]
    rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div]
    exact (div_eq_iff hden.ne').mpr (by ring)
  have hle := hconv.2 trivial trivial hlam0 h1lam0 (add_sub_cancel lam 1)
    (x := heathBrownMuAbscissa n) (y := heathBrownMuAbscissa (n + 1))
  simp only [smul_eq_mul, hcomb] at hle
  have hbn := zetaGrowthExponent_le_heathBrown_2017_seq hfunc hbeta hhb n hn
  have hbn1 := zetaGrowthExponent_le_heathBrown_2017_seq hfunc hbeta hhb (n + 1) (by omega)
  exact le_trans hle
    (add_le_add (mul_le_mul_of_nonneg_left hbn hlam0)
      (mul_le_mul_of_nonneg_left hbn1 h1lam0))

end Expdb

end
