/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.DivisorSum.DivisorSum

/-!
# Literature bounds and conjectures for the generalized Dirichlet divisor problem

This module formalizes the conjecture, known values of `β_2` and `β_3`, Titchmarsh's lower bound,
the zeta-moment bridge (`mas`), and all pointwise upper bounds and historical tables on `α_k` in
Section 1 of the blueprint's generalized Dirichlet divisor problem chapter (`divisor-chapter`),
sharing the verified Li–Yang root `liYangAlpha` from `Expdb.GaussCircle.GaussCircle`.
-/

@[expose] public section

open Complex Filter Topology

noncomputable section

namespace Expdb

/-! ## Mean-square values, Titchmarsh lower bound, and conjecture -/

/-- Blueprint Theorem `avg-divisor-2` (Hardy 1917): `β_2 = 1 / 4`. -/
def DivisorBetaTwoStatement : Prop :=
  divisorBeta 2 = 1 / 4

/-- Blueprint Theorem `avg-divisor-3` (Cramér 1922): `β_3 = 1 / 3`. -/
def DivisorBetaThreeStatement : Prop :=
  divisorBeta 3 = 1 / 3

/-- Blueprint Lemma `divisor-lower` (Titchmarsh 1938 / Hardy 1916): for all `k ≥ 1`,
`α_k ≥ β_k ≥ 1 / 2 - 1 / (2 k)`. -/
def DivisorLowerBoundStatement : Prop :=
  ∀ k : ℕ, 1 ≤ k →
    (1 / 2 : ℝ) - 1 / (2 * (k : ℝ)) ≤ divisorBeta k ∧ divisorBeta k ≤ divisorAlpha k

/-- Unconditional verification of the `k = 1` case of Lemma `divisor-lower`. -/
theorem divisorLowerBound_one :
    (1 / 2 : ℝ) - 1 / (2 * ((1 : ℕ) : ℝ)) ≤ divisorBeta 1 ∧ divisorBeta 1 ≤ divisorAlpha 1 := by
  rw [divisorAlpha_one, divisorBeta_one]
  norm_num

/-- Generalized Dirichlet divisor problem conjecture: `α_k = β_k = 1 / 2 - 1 / (2 k)` for all
`k ≥ 1`. -/
def DivisorProblemConjecture : Prop :=
  ∀ k : ℕ, 1 ≤ k →
    divisorAlpha k = (1 / 2 : ℝ) - 1 / (2 * (k : ℝ)) ∧
      divisorBeta k = (1 / 2 : ℝ) - 1 / (2 * (k : ℝ))

/-! ## Bounds on `α_2` and `α_3` and historical tables -/

/-- Blueprint Theorem `divisor-2-bound` (Li–Yang 2023): `α_2 ≤ α* = 0.314483…`, where `α*` is the
root `liYangAlpha ∈ [0.3, 0.35]`. -/
def DivisorAlpha2LiYangStatement : Prop :=
  divisorAlpha 2 ≤ liYangAlpha

/-- Exact rational entries in Table `div-alpha2-table` (Dirichlet/Piltz through Huxley 2003). -/
def divisorAlpha2TableRationalBounds : List ℚ :=
  [1 / 2, 1 / 3, 33 / 100, 27 / 82, 15 / 46, 12 / 37,
   346 / 1067, 35 / 108, 139 / 429, 7 / 22, 23 / 73, 131 / 416]

/-- Complete statement of Table `div-alpha2-table` for `α_2`. -/
def DivisorAlpha2HistoricalTableStatement : Prop :=
  (∀ q ∈ divisorAlpha2TableRationalBounds, divisorAlpha 2 ≤ (q : ℝ)) ∧
    divisorAlpha 2 ≤ liYangAlpha

/-- Li–Yang's bound `α_2 ≤ liYangAlpha` unconditionally implies every historical rational entry in
Table `div-alpha2-table` (using the verified tight enclosure `liYangAlpha ≤ 1573 / 5000`). -/
theorem divisorAlpha2HistoricalTable_of_liYang
    (hly : DivisorAlpha2LiYangStatement) :
    DivisorAlpha2HistoricalTableStatement := by
  have hα_hi : liYangAlpha ≤ 1573 / 5000 := liYangAlpha_mem_tight_Icc.2
  refine ⟨fun q hq ↦ ?_, hly⟩
  simp only [divisorAlpha2TableRationalBounds, List.mem_cons] at hq
  unfold DivisorAlpha2LiYangStatement at hly
  rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | hnil
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · exact hly.trans (by linarith)
  · cases hnil

/-- Blueprint Theorem `divisor-kolesnik` (Kolesnik 1981): `α_3 ≤ 43 / 96`. -/
def DivisorAlpha3KolesnikStatement : Prop :=
  divisorAlpha 3 ≤ 43 / 96

/-- Historical bounds in Table `div-alpha3-table` (Walfisz 1926 through Kolesnik 1981, with
Rankin's `0.4931466…` recorded via its strict upper rational `4931467 / 10000000`). -/
def divisorAlpha3TableBounds : List ℚ :=
  [43 / 87, 37 / 75, 4931467 / 10000000, 14 / 29, 25 / 52, 10 / 21,
   8 / 17, 5 / 11, 34 / 75, 127 / 282, 43 / 96]

/-- Complete statement of Table `div-alpha3-table` for `α_3`. -/
def DivisorAlpha3HistoricalTableStatement : Prop :=
  ∀ q ∈ divisorAlpha3TableBounds, divisorAlpha 3 ≤ (q : ℝ)

/-- Kolesnik's bound `α_3 ≤ 43 / 96` unconditionally implies every historical entry in Table
`div-alpha3-table`. -/
theorem divisorAlpha3HistoricalTable_of_kolesnik
    (hk : DivisorAlpha3KolesnikStatement) :
    DivisorAlpha3HistoricalTableStatement := by
  intro q hq
  simp only [divisorAlpha3TableBounds, List.mem_cons] at hq
  unfold DivisorAlpha3KolesnikStatement at hk
  rcases hq with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | hnil
  · exact hk.trans (by norm_num)
  · exact hk.trans (by norm_num)
  · exact hk.trans (by norm_num)
  · exact hk.trans (by norm_num)
  · exact hk.trans (by norm_num)
  · exact hk.trans (by norm_num)
  · exact hk.trans (by norm_num)
  · exact hk.trans (by norm_num)
  · exact hk.trans (by norm_num)
  · exact hk.trans (by norm_num)
  · exact hk.trans (by norm_num)
  · cases hnil

/-! ## Zeta-moment bridge and general-`k` bounds -/

/-- Blueprint Lemma `mas`: for integer `k ≥ 2`, if the dyadic `k`-th zeta moment exponent
`M(σ, k)` equals `1`, then `α_k ≤ σ`. -/
def DivisorFromZetaMomentStatement : Prop :=
  ∀ k : ℕ, 2 ≤ k → ∀ σ : ℝ,
    sInf {M : ℝ |
      ∀ T : VariableObject ℝ, (∀ i, 1 ≤ T i) → T.IsUnbounded →
        IsPowerBounded
          (fun i ↦ ∫ t in T i..(2 * T i), ‖riemannZeta ((σ : ℂ) + (t : ℂ) * I)‖ ^ (k : ℝ))
          T M} = 1 →
    divisorAlpha k ≤ σ

/-- Blueprint Lemma `piltz-alpha` (Piltz 1881): for `k ≥ 2`, `α_k ≤ 1 - 1 / k`. -/
def DivisorPiltzBoundStatement : Prop :=
  ∀ k : ℕ, 2 ≤ k → divisorAlpha k ≤ 1 - 1 / (k : ℝ)

/-- Blueprint Lemma `voronoi-alpha` (Voronoi 1903, Landau 1912): for `k ≥ 2`,
`α_k ≤ 1 - 2 / (k + 1)`. -/
def DivisorVoronoiLandauBoundStatement : Prop :=
  ∀ k : ℕ, 2 ≤ k → divisorAlpha k ≤ 1 - 2 / ((k : ℝ) + 1)

/-- Voronoi–Landau `1 - 2 / (k + 1)` unconditionally implies Piltz `1 - 1 / k` for all `k ≥ 2`. -/
theorem divisorPiltzBound_of_voronoiLandau
    (hvl : DivisorVoronoiLandauBoundStatement) :
    DivisorPiltzBoundStatement := by
  intro k hk
  refine (hvl k hk).trans ?_
  have hk0 : (2 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
  have hden : 0 < (k : ℝ) * ((k : ℝ) + 1) := by positivity
  have hdiff : (1 - 1 / (k : ℝ)) - (1 - 2 / ((k : ℝ) + 1)) =
      ((k : ℝ) - 1) / ((k : ℝ) * ((k : ℝ) + 1)) := by
    field_simp [(by positivity : (k : ℝ) ≠ 0), (by positivity : (k : ℝ) + 1 ≠ 0)]
    ring
  have hnn : 0 ≤ ((k : ℝ) - 1) / ((k : ℝ) * ((k : ℝ) + 1)) :=
    div_nonneg (by linarith) hden.le
  linarith

/-- Blueprint Lemma `hl-alpha` (Hardy–Littlewood 1923): for `k ≥ 4`, `α_k ≤ 1 - 3 / (k + 2)`. -/
def DivisorHardyLittlewoodBoundStatement : Prop :=
  ∀ k : ℕ, 4 ≤ k → divisorAlpha k ≤ 1 - 3 / ((k : ℝ) + 2)

/-- Tong's rational table for `4 ≤ k ≤ 11` (blueprint Lemma `tong-alpha`). -/
def divisorTongBounds : List (ℕ × ℚ) :=
  [(4, 1 / 2), (5, 4 / 7), (6, 5 / 8), (7, 71 / 107),
   (8, 41 / 59), (9, 31 / 43), (10, 26 / 35), (11, 19 / 25)]

/-- Statement of Tong's bounds on `α_k` for `4 ≤ k ≤ 11`. -/
def DivisorTongBoundStatement : Prop :=
  ∀ p ∈ divisorTongBounds, divisorAlpha p.1 ≤ (p.2 : ℝ)

/-- Heath-Brown's 1981 bound `α_k ≤ (3 k - 4) / (4 k)` for `4 ≤ k ≤ 8`
(blueprint Theorem `hb-alpha-4-8`). -/
def DivisorHeathBrown1981BoundStatement : Prop :=
  ∀ k : ℕ, 4 ≤ k → k ≤ 8 → divisorAlpha k ≤ (3 * (k : ℝ) - 4) / (4 * (k : ℝ))

/-- Ivić–Ouellet's 1989 table of bounds on `α_k` for `10 ≤ k ≤ 20`. -/
def divisorIvicOuelletBounds : List (ℕ × ℚ) :=
  [(10, 27 / 40), (11, 6957 / 10000), (12, 7130 / 10000), (13, 7306 / 10000),
   (14, 7461 / 10000), (15, 75851 / 100000), (16, 7691 / 10000), (17, 7785 / 10000),
   (18, 7868 / 10000), (19, 7942 / 10000), (20, 8009 / 10000)]

/-- Statement of the Ivić–Ouellet bounds on `α_k` (`10 ≤ k ≤ 20`). -/
def DivisorIvicOuelletBoundStatement : Prop :=
  ∀ p ∈ divisorIvicOuelletBounds, divisorAlpha p.1 ≤ (p.2 : ℝ)

/-- Piecewise formula of Ivić Theorem 13.12 for `k ≥ 4`. -/
def divisorIvicPiecewiseBound (k : ℕ) : ℝ :=
  if k ≤ 8 then (3 * (k : ℝ) - 4) / (4 * (k : ℝ))
  else if k = 9 then 35 / 54
  else if k = 10 then 41 / 60
  else if k = 11 then 7 / 10
  else if k ≤ 25 then ((k : ℝ) - 2) / ((k : ℝ) + 2)
  else if k ≤ 50 then ((k : ℝ) - 1) / ((k : ℝ) + 4)
  else if k ≤ 57 then (31 * (k : ℝ) - 98) / (32 * (k : ℝ))
  else (7 * (k : ℝ) - 34) / (7 * (k : ℝ))

/-- Statement of Ivić Theorem 13.12 (`α_k ≤ divisorIvicPiecewiseBound k` for `k ≥ 4`). -/
def DivisorIvicTheorem1312Statement : Prop :=
  ∀ k : ℕ, 4 ≤ k → divisorAlpha k ≤ divisorIvicPiecewiseBound k

/-- Blueprint Lemma `hb-alpha-large` (Heath-Brown 2017): for `k ≥ 2`,
`α_k ≤ 1 - 0.849 k^{-2/3}`. -/
def DivisorHeathBrownLargeKStatement : Prop :=
  ∀ k : ℕ, 2 ≤ k → divisorAlpha k ≤ 1 - (849 / 1000 : ℝ) * (k : ℝ) ^ (-(2 / 3 : ℝ))

/-- Bellotti's 2023 bounds for `k ≥ 30` and asymptotically large `k`
(blueprint Theorem `bellotti-alpha-large`). -/
def DivisorBellotti2023Statement : Prop :=
  (∀ k : ℕ, 30 ≤ k →
    divisorAlpha k ≤ 1 - (1421 / 1000 : ℝ) * ((k : ℝ) - 118 / 100) ^ (-(2 / 3 : ℝ))) ∧
  (∃ K₀ : ℕ, ∀ k : ℕ, K₀ ≤ k →
    divisorAlpha k ≤ 1 - (1889 / 1000 : ℝ) * (k : ℝ) ^ (-(2 / 3 : ℝ)))

/-- Trudgian–Yang's table of bounds on `α_k` for `9 ≤ k ≤ 21` (Theorem 2.9). -/
def divisorTrudgianYangBounds : List (ℕ × ℚ) :=
  [(9, 64720 / 100000), (10, 67173 / 100000), (11, 69156 / 100000), (12, 70818 / 100000),
   (13, 72350 / 100000), (14, 73696 / 100000), (15, 74886 / 100000), (16, 75952 / 100000),
   (17, 76920 / 100000), (18, 77792 / 100000), (19, 78581 / 100000), (20, 79297 / 100000),
   (21, 79951 / 100000)]

/-- Statement of Trudgian–Yang Theorem 2.9 for `9 ≤ k ≤ 21`. -/
def DivisorTrudgianYangBoundStatement : Prop :=
  ∀ p ∈ divisorTrudgianYangBounds, divisorAlpha p.1 ≤ (p.2 : ℝ)

/-- Li's 2025 table of bounds on `α_k` for `9 ≤ k ≤ 20` (Theorem 2). -/
def divisorLi2025Bounds : List (ℕ × ℚ) :=
  [(9, 638889 / 1000000), (10, 663329 / 1000000), (11, 684349 / 1000000),
   (12, 701768 / 1000000), (13, 717523 / 1000000), (14, 731898 / 1000000),
   (15, 744898 / 1000000), (16, 75638 / 100000), (17, 766588 / 1000000),
   (18, 775721 / 1000000), (19, 783939 / 1000000), (20, 791374 / 1000000)]

/-- Statement of Li's 2025 Theorem 2 for `9 ≤ k ≤ 20`. -/
def DivisorLi2025BoundStatement : Prop :=
  ∀ p ∈ divisorLi2025Bounds, divisorAlpha p.1 ≤ (p.2 : ℝ)

/-- Li's 2025 bounds (`9 ≤ k ≤ 20`) unconditionally improve every corresponding bound of
Ivić–Ouellet (`10 ≤ k ≤ 20`). -/
theorem divisorIvicOuellet_of_li2025
    (hli : DivisorLi2025BoundStatement) :
    DivisorIvicOuelletBoundStatement := by
  intro p hp
  simp only [divisorIvicOuelletBounds, List.mem_cons] at hp
  rcases hp with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | hnil
  · exact (hli (10, 663329 / 1000000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · exact (hli (11, 684349 / 1000000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · exact (hli (12, 701768 / 1000000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · exact (hli (13, 717523 / 1000000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · exact (hli (14, 731898 / 1000000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · exact (hli (15, 744898 / 1000000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · exact (hli (16, 75638 / 100000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · exact (hli (17, 766588 / 1000000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · exact (hli (18, 775721 / 1000000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · exact (hli (19, 783939 / 1000000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · exact (hli (20, 791374 / 1000000) (by simp [divisorLi2025Bounds])).trans (by norm_num)
  · cases hnil

end Expdb

end
