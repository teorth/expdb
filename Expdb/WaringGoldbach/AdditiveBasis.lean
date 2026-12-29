/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.NumberTheory.SumFourSquares
public import Mathlib.Order.Filter.AtTopBot.Basic
public import Mathlib.Topology.Instances.Real.Lemmas

/-!
# Additive bases and Waring's problem

This module formalizes Section 1 (`Waring Problem`) of the blueprint's Waring and Goldbach type
problems, and Schnirelman's constant chapter (`waring-goldbach-schnirelman-chapter`):
- sumsets, iterated sumsets, additive bases, and basis order;
- `k`-th power sets `A_k`, `g(k)`, `G(k)`, natural density, and `G₁(k)`;
- unconditional proof of Lagrange's four-square theorem `g(2) = 4` (and `G(2) = 4`), combining
  `Nat.sum_four_squares` with the modulo-`8` obstruction `7 ∉ 3 A₂`;
- unconditional modulo-`9` proof of `G(3) ≥ 4`;
- the ideal `g(k)` formula and generalized Waring problem definitions.
-/

@[expose] public section

open Filter Topology

noncomputable section

namespace Expdb

/-! ## Sumsets, iterated sumsets, and additive bases -/

/-- The pointwise sumset `A + B = {a + b | a ∈ A, b ∈ B}` of two subsets of `ℕ`. -/
def sumset (A B : Set ℕ) : Set ℕ :=
  {n : ℕ | ∃ a ∈ A, ∃ b ∈ B, a + b = n}

/-- The `m`-fold iterated sumset `A + ⋯ + A` (`m` times), with `0`-fold sumset `{0}`. -/
def iteratedSumset (A : Set ℕ) : ℕ → Set ℕ
  | 0 => {0}
  | m + 1 => sumset (iteratedSumset A m) A

/-- The `1`-fold sumset of `A` equals `A`. -/
@[simp] theorem iteratedSumset_one (A : Set ℕ) :
    iteratedSumset A 1 = A := by
  ext n
  simp [iteratedSumset, sumset]

/-- If `0 ∈ A`, then `0` belongs to `iteratedSumset A m` for every `m`. -/
theorem zero_mem_iteratedSumset {A : Set ℕ} (h0 : 0 ∈ A) :
    ∀ m : ℕ, 0 ∈ iteratedSumset A m
  | 0 => rfl
  | m + 1 => ⟨0, zero_mem_iteratedSumset h0 m, 0, h0, rfl⟩

/-- If `0 ∈ A`, then `iteratedSumset A` is monotone under set inclusion. -/
theorem iteratedSumset_mono_of_zero_mem {A : Set ℕ} (h0 : 0 ∈ A) {m₁ m₂ : ℕ} (hle : m₁ ≤ m₂) :
    iteratedSumset A m₁ ⊆ iteratedSumset A m₂ := by
  induction m₂, hle using Nat.le_induction with
  | base => exact Set.Subset.rfl
  | succ m _ ih =>
    intro n hn
    exact ⟨n, ih hn, 0, h0, Nat.add_zero n⟩

/-- Addition law for iterated sumsets:
`iteratedSumset A (m₁ + m₂) = sumset (iteratedSumset A m₁) (iteratedSumset A m₂)`. -/
theorem iteratedSumset_add (A : Set ℕ) (m₁ : ℕ) :
    ∀ m₂ : ℕ, iteratedSumset A (m₁ + m₂) = sumset (iteratedSumset A m₁) (iteratedSumset A m₂)
  | 0 => by
    ext n
    simp [iteratedSumset, sumset]
  | m₂ + 1 => by
    rw [← Nat.add_assoc, iteratedSumset, iteratedSumset_add A m₁ m₂]
    ext n
    simp only [iteratedSumset, sumset, Set.mem_ofPred_eq]
    constructor
    · rintro ⟨s, ⟨u, hu, v, hv, rfl⟩, a, ha, rfl⟩
      exact ⟨u, hu, v + a, ⟨v, hv, a, ha, rfl⟩, (Nat.add_assoc u v a).symm⟩
    · rintro ⟨u, hu, w, ⟨v, hv, a, ha, rfl⟩, rfl⟩
      exact ⟨u + v, ⟨u, hu, v, hv, rfl⟩, a, ha, Nat.add_assoc u v a⟩

/-- Characterization of `iteratedSumset A m` via `m`-tuples `Fin m → ℕ`. -/
theorem mem_iteratedSumset_iff_exists_fin_sum (A : Set ℕ) :
    ∀ (m n : ℕ), n ∈ iteratedSumset A m ↔ ∃ f : Fin m → ℕ, (∀ i, f i ∈ A) ∧ ∑ i, f i = n
  | 0, n => by
    simp only [iteratedSumset, Set.mem_singleton_iff, Finset.univ_eq_empty, Finset.sum_empty]
    exact ⟨fun h ↦ ⟨Fin.elim0, fun i ↦ Fin.elim0 i, h.symm⟩, fun ⟨_, _, h⟩ ↦ h.symm⟩
  | m + 1, n => by
    simp only [iteratedSumset, sumset, Set.mem_ofPred_eq]
    constructor
    · rintro ⟨s, hs, a, ha, rfl⟩
      obtain ⟨g, hg, rfl⟩ := (mem_iteratedSumset_iff_exists_fin_sum A m s).mp hs
      refine ⟨Fin.snoc g a, ?_, ?_⟩
      · intro i
        induction i using Fin.lastCases with
        | last => simpa using ha
        | cast j => simpa using hg j
      · rw [Fin.sum_univ_castSucc]
        simp
    · rintro ⟨f, hf, rfl⟩
      refine ⟨∑ i : Fin m, f i.castSucc, ?_, f (Fin.last m), hf (Fin.last m),
        (Fin.sum_univ_castSucc f).symm⟩
      exact (mem_iteratedSumset_iff_exists_fin_sum A m _).mpr
        ⟨fun i ↦ f i.castSucc, fun i ↦ hf i.castSucc, rfl⟩

/-- `A ⊆ ℕ` is an additive basis of `ℕ_{≥ 1}` of order at most `k` if `k ≥ 1` and every positive
integer belongs to `iteratedSumset A k` (blueprint Definition `addbasis-def`). When `0 ∈ A`, this is
equivalent to `iteratedSumset A k = Set.univ` on `ℕ`. -/
def IsAdditiveBasisOfOrder (A : Set ℕ) (k : ℕ) : Prop :=
  1 ≤ k ∧ ∀ n : ℕ, 1 ≤ n → n ∈ iteratedSumset A k

/-- When `0 ∈ A` and `1 ≤ k`, `IsAdditiveBasisOfOrder A k` is equivalent to
`iteratedSumset A k = Set.univ`. -/
theorem isAdditiveBasisOfOrder_iff_eq_univ {A : Set ℕ} (h0 : 0 ∈ A) {k : ℕ} (hk : 1 ≤ k) :
    IsAdditiveBasisOfOrder A k ↔ iteratedSumset A k = Set.univ := by
  refine ⟨fun h ↦ Set.eq_univ_iff_forall.mpr fun n ↦ ?_,
    fun h ↦ ⟨hk, fun n _ ↦ h.symm ▸ Set.mem_univ n⟩⟩
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · exact zero_mem_iteratedSumset h0 k
  · exact h.2 n hn

/-- `A ⊆ ℕ` is an additive basis if it has some finite basis order `k ≥ 1`
(blueprint Definition `addbasis-def`). -/
def IsAdditiveBasis (A : Set ℕ) : Prop :=
  ∃ k : ℕ, IsAdditiveBasisOfOrder A k

/-- The order of an additive basis `A` (blueprint Definition `addbasis-def`). -/
def additiveBasisOrder (A : Set ℕ) : ℕ :=
  sInf {k : ℕ | IsAdditiveBasisOfOrder A k}

/-! ## Waring's problem quantities `A_k`, `g(k)`, `G(k)`, and `G₁(k)` -/

/-- The set `A_k = {n^k | n ∈ ℕ}` of `k`-th powers of natural numbers including `0`
(blueprint Definition `g(k)`). -/
def kthPowers (k : ℕ) : Set ℕ :=
  {m : ℕ | ∃ n : ℕ, n ^ k = m}

/-- Zero belongs to `A_k` for every `k ≥ 1`. -/
theorem zero_mem_kthPowers {k : ℕ} (hk : 1 ≤ k) :
    0 ∈ kthPowers k :=
  ⟨0, Nat.zero_pow hk⟩

/-- Waring's `g(k)`, the additive basis order of `A_k` (blueprint Definition `g(k)`). -/
def waringSmallG (k : ℕ) : ℕ :=
  additiveBasisOrder (kthPowers k)

/-- `A ⊆ ℕ` is an asymptotic additive basis of order at most `m` if `m ≥ 1` and every sufficiently
large natural number (`n > N`) belongs to `iteratedSumset A m` (blueprint Definition `G(k)`). -/
def IsAsymptoticBasisOfOrder (A : Set ℕ) (m : ℕ) : Prop :=
  1 ≤ m ∧ ∃ N : ℕ, ∀ n : ℕ, N < n → n ∈ iteratedSumset A m

/-- Waring's `G(k)`, the minimum `m ≥ 1` such that every sufficiently large integer is a sum of
`m` `k`-th powers (blueprint Definition `G(k)`). -/
def waringBigG (k : ℕ) : ℕ :=
  sInf {m : ℕ | IsAsymptoticBasisOfOrder (kthPowers k) m}

/-- Every `IsAdditiveBasisOfOrder A m` implies `IsAsymptoticBasisOfOrder A m`. -/
theorem IsAdditiveBasisOfOrder.isAsymptoticBasisOfOrder {A : Set ℕ} {m : ℕ}
    (h : IsAdditiveBasisOfOrder A m) :
    IsAsymptoticBasisOfOrder A m :=
  ⟨h.1, 0, fun n hn ↦ h.2 n hn⟩

/-- For `k = 1`, `g(1) = 1`. -/
theorem waringSmallG_one : waringSmallG 1 = 1 := by
  have h1 : IsAdditiveBasisOfOrder (kthPowers 1) 1 :=
    ⟨le_rfl, fun n _ ↦ by simp [kthPowers]⟩
  apply le_antisymm (Nat.sInf_le h1)
  exact le_csInf ⟨1, h1⟩ fun m hm ↦ hm.1

/-- Natural asymptotic density `d(A) = lim_{N → ∞} #(A ∩ {1, ..., N}) / N`
(blueprint Definition `G1-def`). -/
def HasNaturalDensity (A : Set ℕ) (d : ℝ) : Prop :=
  open Classical in
  Tendsto
    (fun N : ℕ ↦ (((Finset.Icc 1 N).filter (· ∈ A)).card : ℝ) / (N : ℝ))
    atTop (𝓝 d)

/-- Davenport–Hardy–Littlewood density order `G₁(k)`, the smallest `m ≥ 1` such that the `m`-fold
sumset of `A_k` has natural density `1` (blueprint Definition `G1-def`). -/
def waringDensityG1 (k : ℕ) : ℕ :=
  sInf {m : ℕ | 1 ≤ m ∧ HasNaturalDensity (iteratedSumset (kthPowers k) m) 1}

/-! ## Unconditional proof of Lagrange's four-square theorem `g(2) = 4` and `G(2) = 4` -/

private lemma sq_mod_eight_mem (a : ℕ) :
    (a ^ 2) % 8 = 0 ∨ (a ^ 2) % 8 = 1 ∨ (a ^ 2) % 8 = 4 := by
  rw [Nat.pow_mod]
  have hlt : a % 8 < 8 := Nat.mod_lt a (by decide)
  interval_cases (a % 8) <;> decide

/-- No natural number congruent to `7` modulo `8` is a sum of three squares. -/
theorem not_mem_iteratedSumset_squares_three_of_mod_eight {n : ℕ} (hmod : n % 8 = 7) :
    n ∉ iteratedSumset (kthPowers 2) 3 := by
  rintro ⟨s2, ⟨s1, ⟨s0, hs0, _, ⟨a, rfl⟩, rfl⟩, _, ⟨b, rfl⟩, rfl⟩, _, ⟨c, rfl⟩, rfl⟩
  have hs0' : s0 = 0 := hs0
  rw [hs0', zero_add] at hmod
  have ha := sq_mod_eight_mem a
  have hb := sq_mod_eight_mem b
  have hc := sq_mod_eight_mem c
  omega

/-- Every natural number is a sum of four squares (`IsAdditiveBasisOfOrder (kthPowers 2) 4`). -/
theorem isAdditiveBasisOfOrder_squares_four :
    IsAdditiveBasisOfOrder (kthPowers 2) 4 := by
  refine ⟨by decide, fun n _ ↦ ?_⟩
  obtain ⟨a, b, c, d, rfl⟩ := Nat.sum_four_squares n
  refine ⟨a ^ 2 + b ^ 2 + c ^ 2, ?_, d ^ 2, ⟨d, rfl⟩, rfl⟩
  refine ⟨a ^ 2 + b ^ 2, ?_, c ^ 2, ⟨c, rfl⟩, rfl⟩
  refine ⟨a ^ 2, ?_, b ^ 2, ⟨b, rfl⟩, rfl⟩
  exact ⟨0, rfl, a ^ 2, ⟨a, rfl⟩, zero_add (a ^ 2)⟩

/-- Lagrange's four-square theorem in Waring form: `g(2) = 4`
(blueprint Theorem `lagrange-four-squares`). -/
theorem lagrange_four_squares_waring :
    waringSmallG 2 = 4 := by
  unfold waringSmallG additiveBasisOrder
  apply le_antisymm (Nat.sInf_le isAdditiveBasisOfOrder_squares_four)
  apply le_csInf ⟨4, isAdditiveBasisOfOrder_squares_four⟩
  intro k hk
  by_contra hlt_not
  have hlt : k < 4 := lt_of_not_ge hlt_not
  have hk1 : 1 ≤ k := hk.1
  have hk3 : k ≤ 3 := by omega
  have h7_mem : 7 ∈ iteratedSumset (kthPowers 2) 3 :=
    iteratedSumset_mono_of_zero_mem (zero_mem_kthPowers (by decide)) hk3 (hk.2 7 (by decide))
  exact not_mem_iteratedSumset_squares_three_of_mod_eight (by decide) h7_mem

/-- Asymptotic four-square theorem: `G(2) = 4` (since infinitely many `8 m + 7` require four
squares). -/
theorem waringBigG_two :
    waringBigG 2 = 4 := by
  have h4 : IsAsymptoticBasisOfOrder (kthPowers 2) 4 :=
    isAdditiveBasisOfOrder_squares_four.isAsymptoticBasisOfOrder
  unfold waringBigG
  apply le_antisymm (Nat.sInf_le h4)
  apply le_csInf ⟨4, h4⟩
  intro m ⟨hm1, N, hN⟩
  by_contra hlt_not
  have hm3 : m ≤ 3 := by omega
  let n : ℕ := 8 * (N + 1) + 7
  have hn_gt : N < n := by dsimp [n]; omega
  have hn_mem : n ∈ iteratedSumset (kthPowers 2) 3 :=
    iteratedSumset_mono_of_zero_mem (zero_mem_kthPowers (by decide)) hm3 (hN n hn_gt)
  exact not_mem_iteratedSumset_squares_three_of_mod_eight (by dsimp [n]; omega) hn_mem

/-! ## Unconditional modulo-`9` lower bound `G(3) ≥ 4` -/

private lemma cube_mod_nine_mem (a : ℕ) :
    (a ^ 3) % 9 = 0 ∨ (a ^ 3) % 9 = 1 ∨ (a ^ 3) % 9 = 8 := by
  rw [Nat.pow_mod]
  have hlt : a % 9 < 9 := Nat.mod_lt a (by decide)
  interval_cases (a % 9) <;> decide

/-- Numbers congruent to `4` or `5` modulo `9` cannot be written as the sum of three cubes
(blueprint proof of Lemma `waring-G3-lower`). -/
theorem not_mem_iteratedSumset_cubes_three_of_mod_nine {n : ℕ}
    (hmod : n % 9 = 4 ∨ n % 9 = 5) :
    n ∉ iteratedSumset (kthPowers 3) 3 := by
  rintro ⟨s2, ⟨s1, ⟨s0, hs0, _, ⟨a, rfl⟩, rfl⟩, _, ⟨b, rfl⟩, rfl⟩, _, ⟨c, rfl⟩, rfl⟩
  have hs0' : s0 = 0 := hs0
  rw [hs0', zero_add] at hmod
  have ha := cube_mod_nine_mem a
  have hb := cube_mod_nine_mem b
  have hc := cube_mod_nine_mem c
  omega

/-- Every asymptotic basis order for cubes satisfies `4 ≤ m`
(blueprint Lemma `waring-G3-lower`). -/
theorem four_le_of_isAsymptoticBasisOfOrder_cubes {m : ℕ}
    (hm : IsAsymptoticBasisOfOrder (kthPowers 3) m) :
    4 ≤ m := by
  obtain ⟨hm1, N, hN⟩ := hm
  by_contra hlt_not
  have hm3 : m ≤ 3 := by omega
  let n : ℕ := 9 * (N + 1) + 4
  have hn_gt : N < n := by dsimp [n]; omega
  have hn_mem : n ∈ iteratedSumset (kthPowers 3) 3 :=
    iteratedSumset_mono_of_zero_mem (zero_mem_kthPowers (by decide)) hm3 (hN n hn_gt)
  exact not_mem_iteratedSumset_cubes_three_of_mod_nine (Or.inl (by dsimp [n]; omega)) hn_mem

/-- Lower bound `4 ≤ G(3)` whenever cubes form an asymptotic basis (for instance under Linnik's
`G(3) ≤ 7`; blueprint Lemma `waring-G3-lower`). -/
theorem four_le_waringBigG_three
    (hex : ∃ m : ℕ, IsAsymptoticBasisOfOrder (kthPowers 3) m) :
    4 ≤ waringBigG 3 :=
  le_csInf hex fun _ hm ↦ four_le_of_isAsymptoticBasisOfOrder_cubes hm

/-! ## Ideal formula for `g(k)` and generalized Waring problem -/

/-- The classical Mahler–Dickson–Pillai formula for `g(k)` (blueprint `Known values of g(k)`).
Here `⌊(3 / 2)^k⌋ = 3^k / 2^k` and `⌊(4 / 3)^k⌋ = 4^k / 3^k` in integer division, while the
condition `2^k {(3 / 2)^k} + ⌊(3 / 2)^k⌋ ≤ 2^k` is equivalent over `ℤ` to
`(3^k % 2^k) + (3^k / 2^k) ≤ 2^k`. -/
def waringIdealSmallG (k : ℕ) : ℕ :=
  let a := 3 ^ k / 2 ^ k
  let r := 3 ^ k % 2 ^ k
  let b := 4 ^ k / 3 ^ k
  if r + a ≤ 2 ^ k then
    2 ^ k + a - 2
  else
    let ξ := if a + b + a * b ≥ 2 ^ k then 2 else 3
    2 ^ k + a + b - ξ

/-- Solvability of the generalized Waring equation `x₁^{k₁} + ⋯ + x_n^{k_n} = m` for a mixed
exponent tuple `kVec : Fin n → ℕ` (blueprint equation `WaringGeneral`). -/
def IsGeneralizedWaringSolvable {n : ℕ} (kVec : Fin n → ℕ) (m : ℕ) : Prop :=
  ∃ x : Fin n → ℕ, ∑ i, (x i) ^ (kVec i) = m

end Expdb

end
