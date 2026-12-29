/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.WaringGoldbach.AdditiveBasis
public import Mathlib.Analysis.SpecificLimits.Basic
public import Mathlib.Data.Finset.Max
public import Mathlib.Data.Nat.Prime.Basic

/-!
# Schnirelmann density, Schnirelmann's constant, and essential components

This module formalizes Section 3 (`Schnirelmann Density`) of the blueprint's Waring and Goldbach
type problems, and Schnirelman's constant chapter (`waring-goldbach-schnirelman-chapter`),
including full proofs of:
- Schnirelmann's sumset inequality `σ(A + B) ≥ σ(A) + σ(B) - σ(A) σ(B)` for `0 ∈ A ∩ B`;
- Schnirelmann's additive basis theorem (`addbasisthm`): if `0 ∈ A` and `σ(A) > 0`, then `A` is an
  additive basis of `ℕ`;
- properties of Schnirelmann's constant `C` for the primes (`3 ≤ C`, `C ≤ 4` under ternary
  Goldbach, and `C = 3` under binary Goldbach);
- Erdős's 1936 theorem that every additive basis containing `0` is an essential component.
-/

@[expose] public section

open Filter Topology

noncomputable section

namespace Expdb

/-! ## Schnirelmann density and lower asymptotic density -/

/-- The counting function `#(A ∩ J_n) = #(A ∩ {1, ..., n})`. -/
def posCount (A : Set ℕ) (n : ℕ) : ℕ :=
  open Classical in
  ((Finset.Icc 1 n).filter (· ∈ A)).card

/-- `posCount A 0 = 0`. -/
@[simp] theorem posCount_zero (A : Set ℕ) : posCount A 0 = 0 := by
  simp [posCount]

/-- `posCount A n ≤ n`. -/
theorem posCount_le (A : Set ℕ) (n : ℕ) : posCount A n ≤ n := by
  classical
  unfold posCount
  calc
    ((Finset.Icc 1 n).filter (· ∈ A)).card ≤ (Finset.Icc 1 n).card :=
      Finset.card_filter_le _ _
    _ = n := by simp

/-- Monotonicity of `posCount` in the set `A`. -/
theorem posCount_mono_set {A B : Set ℕ} (hAB : A ⊆ B) (n : ℕ) :
    posCount A n ≤ posCount B n := by
  classical
  unfold posCount
  exact Finset.card_le_card fun x hx ↦
    Finset.mem_filter.mpr ⟨(Finset.mem_filter.mp hx).1, hAB (Finset.mem_filter.mp hx).2⟩

/-- Step recursion for `posCount A (n + 1)`. -/
theorem posCount_succ (A : Set ℕ) (n : ℕ) :
    posCount A (n + 1) = posCount A n + (open Classical in if n + 1 ∈ A then 1 else 0) := by
  classical
  unfold posCount
  have hIcc : Finset.Icc 1 (n + 1) = insert (n + 1) (Finset.Icc 1 n) := by
    ext x
    simp only [Finset.mem_Icc, Finset.mem_insert]
    omega
  have hnotmem : n + 1 ∉ Finset.Icc 1 n := by simp
  rw [hIcc, Finset.filter_insert]
  by_cases h : n + 1 ∈ A
  · simp [h, hnotmem]
  · simp [h]

/-- Schnirelmann density `σ(A) = inf_{n ≥ 1} #(A ∩ {1, ..., n}) / n`
(blueprint Definition `schnirelmann-density-def`). -/
def schnirelmannDensity (A : Set ℕ) : ℝ :=
  sInf ((fun n : ℕ ↦ (posCount A n : ℝ) / (n : ℝ)) '' Set.Ici 1)

/-- Lower asymptotic density `δ(A) = liminf_{n → ∞} #(A ∩ {1, ..., n}) / n`
(blueprint Definition `lower-asymp-density-def`). -/
def lowerAsymptoticDensity (A : Set ℕ) : ℝ :=
  Filter.liminf (fun n : ℕ ↦ (posCount A n : ℝ) / (n : ℝ)) atTop

private lemma bddBelow_schnirelmannRatios (A : Set ℕ) :
    BddBelow ((fun n : ℕ ↦ (posCount A n : ℝ) / (n : ℝ)) '' Set.Ici 1) := by
  refine ⟨0, ?_⟩
  rintro _ ⟨n, _, rfl⟩
  positivity

private lemma nonempty_schnirelmannRatios (A : Set ℕ) :
    ((fun n : ℕ ↦ (posCount A n : ℝ) / (n : ℝ)) '' Set.Ici 1).Nonempty :=
  ⟨(posCount A 1 : ℝ) / ((1 : ℕ) : ℝ), ⟨1, Set.mem_Ici.mpr le_rfl, rfl⟩⟩

/-- For every `n ≥ 1`, `σ(A) ≤ #(A ∩ {1, ..., n}) / n`. -/
theorem schnirelmannDensity_le_div (A : Set ℕ) {n : ℕ} (hn : 1 ≤ n) :
    schnirelmannDensity A ≤ (posCount A n : ℝ) / (n : ℝ) :=
  csInf_le (bddBelow_schnirelmannRatios A) ⟨n, hn, rfl⟩

/-- For every `n : ℕ`, `σ(A) * n ≤ #(A ∩ {1, ..., n})`. -/
theorem schnirelmannDensity_mul_le_posCount (A : Set ℕ) (n : ℕ) :
    schnirelmannDensity A * (n : ℝ) ≤ (posCount A n : ℝ) := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp
  · have hpos : (0 : ℝ) < (n : ℝ) := Nat.cast_pos.mpr hn
    exact (le_div_iff₀ hpos).mp (schnirelmannDensity_le_div A hn)

/-- Lower bound criterion for `schnirelmannDensity A`. -/
theorem le_schnirelmannDensity_of_forall {A : Set ℕ} {c : ℝ}
    (h : ∀ n : ℕ, 1 ≤ n → c * (n : ℝ) ≤ (posCount A n : ℝ)) :
    c ≤ schnirelmannDensity A := by
  apply le_csInf (nonempty_schnirelmannRatios A)
  rintro _ ⟨n, hn, rfl⟩
  have hpos : (0 : ℝ) < (n : ℝ) := Nat.cast_pos.mpr hn
  exact (le_div_iff₀ hpos).mpr (h n hn)

/-- `0 ≤ σ(A)`. -/
theorem schnirelmannDensity_nonneg (A : Set ℕ) :
    0 ≤ schnirelmannDensity A :=
  le_schnirelmannDensity_of_forall fun n _ ↦ by simp

/-- `σ(A) ≤ 1`. -/
theorem schnirelmannDensity_le_one (A : Set ℕ) :
    schnirelmannDensity A ≤ 1 := by
  refine le_trans (schnirelmannDensity_le_div A (n := 1) le_rfl) ?_
  have h1 : (posCount A 1 : ℝ) ≤ 1 := by exact_mod_cast posCount_le A 1
  simpa using h1

/-- If `σ(A) > 0`, then `1 ∈ A`. -/
theorem one_mem_of_schnirelmannDensity_pos {A : Set ℕ} (hpos : 0 < schnirelmannDensity A) :
    1 ∈ A := by
  have h1 := schnirelmannDensity_mul_le_posCount A 1
  simp only [Nat.cast_one, mul_one] at h1
  have hpos_cnt : 0 < posCount A 1 := by
    have : (0 : ℝ) < (posCount A 1 : ℝ) := lt_of_lt_of_le hpos h1
    exact_mod_cast this
  have hsucc := posCount_succ A 0
  simp only [posCount_zero, zero_add] at hsucc
  by_contra hnot
  simp [hnot] at hsucc
  omega

/-- Schnirelmann density does not exceed lower asymptotic density: `σ(A) ≤ δ(A)`. -/
theorem schnirelmannDensity_le_lowerAsymptoticDensity (A : Set ℕ) :
    schnirelmannDensity A ≤ lowerAsymptoticDensity A := by
  unfold lowerAsymptoticDensity Filter.liminf Filter.limsInf
  apply le_csSup
  · refine ⟨1, ?_⟩
    rintro a (ha : ∀ᶠ n : ℕ in atTop, a ≤ (posCount A n : ℝ) / (n : ℝ))
    obtain ⟨n, hn1, hle⟩ := (eventually_ge_atTop 1 |>.and ha).exists
    have hpos : (0 : ℝ) < (n : ℝ) := Nat.cast_pos.mpr hn1
    have hcnt : (posCount A n : ℝ) ≤ (n : ℝ) := by exact_mod_cast posCount_le A n
    exact le_trans hle ((div_le_one hpos).mpr hcnt)
  · change ∀ᶠ n : ℕ in atTop, schnirelmannDensity A ≤ (posCount A n : ℝ) / (n : ℝ)
    filter_upwards [eventually_ge_atTop 1] with n hn
    exact schnirelmannDensity_le_div A hn

/-! ## Schnirelmann's sumset inequality and additive basis theorem -/

/-- Exact finite Schnirelmann counting inequality: if `0 ∈ A` and `0 ∈ B`, then for every `N : ℕ`,
`(1 - σ(B)) * #(A ∩ {1, ..., N}) + σ(B) * N ≤ #((A + B) ∩ {1, ..., N})`. -/
theorem schnirelmann_posCount_sumset_ge {A B : Set ℕ} (h0A : 0 ∈ A) (h0B : 0 ∈ B) (N : ℕ) :
    (1 - schnirelmannDensity B) * (posCount A N : ℝ) + schnirelmannDensity B * (N : ℝ) ≤
      (posCount (sumset A B) N : ℝ) := by
  classical
  let β : ℝ := schnirelmannDensity B
  have hβ0 : 0 ≤ β := schnirelmannDensity_nonneg B
  have hβ1 : β ≤ 1 := schnirelmannDensity_le_one B
  change (1 - β) * (posCount A N : ℝ) + β * (N : ℝ) ≤ (posCount (sumset A B) N : ℝ)
  refine Nat.strong_induction_on N fun n ih ↦ ?_
  rcases Nat.eq_zero_or_pos n with rfl | hn_pos
  · simp
  by_cases hlast : n ∈ A
  · obtain ⟨m, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hn_pos.ne'
    have hm_lt : m < m + 1 := Nat.lt_succ_self m
    have hih := ih m hm_lt
    have hn_AB : m + 1 ∈ sumset A B := ⟨m + 1, hlast, 0, h0B, Nat.add_zero (m + 1)⟩
    have hcntA : posCount A (m + 1) = posCount A m + 1 := by
      rw [posCount_succ]
      simp [hlast]
    have hcntAB : posCount (sumset A B) (m + 1) = posCount (sumset A B) m + 1 := by
      rw [posCount_succ]
      simp [hn_AB]
    rw [hcntA, hcntAB]
    push_cast
    linarith
  · let SA : Finset ℕ := (Finset.Icc 1 n).filter (· ∈ A)
    by_cases hSA : SA.Nonempty
    · let a : ℕ := SA.max' hSA
      have ha_mem : a ∈ SA := Finset.max'_mem SA hSA
      have ha_Icc : 1 ≤ a ∧ a ≤ n := Finset.mem_Icc.mp (Finset.mem_filter.mp ha_mem).1
      have ha_in_A : a ∈ A := (Finset.mem_filter.mp ha_mem).2
      have ha_ne_n : a ≠ n := fun heq ↦ hlast (heq ▸ ha_in_A)
      have ha_lt_n : a < n := lt_of_le_of_ne ha_Icc.2 ha_ne_n
      have hcntA_eq : posCount A n = posCount A a := by
        unfold posCount
        congr 1
        ext x
        simp only [Finset.mem_filter, Finset.mem_Icc]
        refine ⟨fun ⟨⟨hx1, hxn⟩, hxA⟩ ↦ ⟨⟨hx1, ?_⟩, hxA⟩,
          fun ⟨⟨hx1, hxa⟩, hxA⟩ ↦ ⟨⟨hx1, le_trans hxa ha_Icc.2⟩, hxA⟩⟩
        exact Finset.le_max' SA x (Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨hx1, hxn⟩, hxA⟩)
      let F1 : Finset ℕ := (Finset.Icc 1 a).filter (· ∈ sumset A B)
      let F2 : Finset ℕ := (Finset.Icc (a + 1) n).filter (· ∈ sumset A B)
      have hdisj : Disjoint F1 F2 := by
        rw [Finset.disjoint_left]
        intro x hx1 hx2
        have h1 := (Finset.mem_Icc.mp (Finset.mem_filter.mp hx1).1).2
        have h2 := (Finset.mem_Icc.mp (Finset.mem_filter.mp hx2).1).1
        omega
      have hsub : F1 ∪ F2 ⊆ (Finset.Icc 1 n).filter (· ∈ sumset A B) := by
        intro x hx
        rcases Finset.mem_union.mp hx with hx1 | hx2
        · obtain ⟨hI, hAB⟩ := Finset.mem_filter.mp hx1
          exact Finset.mem_filter.mpr
            ⟨Finset.mem_Icc.mpr ⟨(Finset.mem_Icc.mp hI).1,
              le_trans (Finset.mem_Icc.mp hI).2 ha_Icc.2⟩, hAB⟩
        · obtain ⟨hI, hAB⟩ := Finset.mem_filter.mp hx2
          obtain ⟨hax, hxn⟩ := Finset.mem_Icc.mp hI
          exact Finset.mem_filter.mpr
            ⟨Finset.mem_Icc.mpr ⟨le_trans (Nat.le_add_left 1 a) hax, hxn⟩, hAB⟩
      have hcard_split : F1.card + F2.card ≤ posCount (sumset A B) n := by
        unfold posCount
        rw [← Finset.card_union_of_disjoint hdisj]
        exact Finset.card_le_card hsub
      let SB : Finset ℕ := (Finset.Icc 1 (n - a)).filter (· ∈ B)
      have hF2_ge : posCount B (n - a) ≤ F2.card := by
        change SB.card ≤ F2.card
        refine Finset.card_le_card_of_injOn (fun b ↦ a + b) ?_ ?_
        · intro b hb
          dsimp only
          obtain ⟨hbI, hbB⟩ := Finset.mem_filter.mp hb
          obtain ⟨hb1, hb2⟩ := Finset.mem_Icc.mp hbI
          exact Finset.mem_filter.mpr
            ⟨Finset.mem_Icc.mpr ⟨Nat.add_le_add_left hb1 a,
              le_trans (Nat.add_le_add_left hb2 a) (le_of_eq (Nat.add_sub_of_le ha_Icc.2))⟩,
              ⟨a, ha_in_A, b, hbB, rfl⟩⟩
        · intro b₁ _ b₂ _ heq
          exact Nat.add_left_cancel heq
      have hih_a : (1 - β) * (posCount A a : ℝ) + β * (a : ℝ) ≤ (F1.card : ℝ) := ih a ha_lt_n
      have hB_tail : β * ((n - a : ℕ) : ℝ) ≤ (posCount B (n - a) : ℝ) :=
        schnirelmannDensity_mul_le_posCount B (n - a)
      have hF2_real : (posCount B (n - a) : ℝ) ≤ (F2.card : ℝ) := by exact_mod_cast hF2_ge
      have hsplit_real : (F1.card : ℝ) + (F2.card : ℝ) ≤ (posCount (sumset A B) n : ℝ) := by
        exact_mod_cast hcard_split
      have hna_cast : ((n - a : ℕ) : ℝ) = (n : ℝ) - (a : ℝ) := Nat.cast_sub ha_Icc.2
      rw [hcntA_eq]
      rw [hna_cast] at hB_tail
      linarith
    · have hSA_empty : SA = ∅ := Finset.not_nonempty_iff_eq_empty.mp hSA
      have hcntA0 : posCount A n = 0 := by
        unfold posCount
        change SA.card = 0
        rw [hSA_empty, Finset.card_empty]
      have hB_sub : B ⊆ sumset A B := fun b hb ↦ ⟨0, h0A, b, hb, zero_add b⟩
      have hB_le : (posCount B n : ℝ) ≤ (posCount (sumset A B) n : ℝ) := by
        exact_mod_cast posCount_mono_set hB_sub n
      have hβn : β * (n : ℝ) ≤ (posCount B n : ℝ) := schnirelmannDensity_mul_le_posCount B n
      rw [hcntA0]
      simp only [Nat.cast_zero, mul_zero, zero_add]
      exact le_trans hβn hB_le

/-- Schnirelmann's 1930 sumset density inequality: if `0 ∈ A` and `0 ∈ B`, then
`σ(A) + σ(B) - σ(A) σ(B) ≤ σ(A + B)`. -/
theorem schnirelmannDensity_sumset_ge {A B : Set ℕ} (h0A : 0 ∈ A) (h0B : 0 ∈ B) :
    schnirelmannDensity A + schnirelmannDensity B -
        schnirelmannDensity A * schnirelmannDensity B ≤
      schnirelmannDensity (sumset A B) := by
  apply le_schnirelmannDensity_of_forall
  intro n hn
  have h1 := schnirelmann_posCount_sumset_ge h0A h0B n
  have h2 := schnirelmannDensity_mul_le_posCount A n
  have h1mβ : 0 ≤ 1 - schnirelmannDensity B := sub_nonneg.mpr (schnirelmannDensity_le_one B)
  have h3 := mul_le_mul_of_nonneg_left h2 h1mβ
  linarith

/-- Iterated Schnirelmann bound: if `0 ∈ A`, then `1 - σ(k A) ≤ (1 - σ(A))^k` for all `k ≥ 1`. -/
theorem one_sub_schnirelmannDensity_iteratedSumset_le {A : Set ℕ} (h0A : 0 ∈ A) :
    ∀ k : ℕ, 1 ≤ k →
      1 - schnirelmannDensity (iteratedSumset A k) ≤ (1 - schnirelmannDensity A) ^ k := by
  intro k hk
  induction k, hk using Nat.le_induction with
  | base =>
    rw [iteratedSumset_one, pow_one]
  | succ m hm ih =>
    have hsum := schnirelmannDensity_sumset_ge (zero_mem_iteratedSumset h0A m) h0A
    have h1 :
        1 - schnirelmannDensity (iteratedSumset A (m + 1)) ≤
          (1 - schnirelmannDensity (iteratedSumset A m)) * (1 - schnirelmannDensity A) := by
      change 1 - schnirelmannDensity (sumset (iteratedSumset A m) A) ≤ _
      linarith
    have hnonneg : 0 ≤ 1 - schnirelmannDensity A :=
      sub_nonneg.mpr (schnirelmannDensity_le_one A)
    calc
      1 - schnirelmannDensity (iteratedSumset A (m + 1))
        ≤ (1 - schnirelmannDensity (iteratedSumset A m)) * (1 - schnirelmannDensity A) := h1
      _ ≤ (1 - schnirelmannDensity A) ^ m * (1 - schnirelmannDensity A) :=
          mul_le_mul_of_nonneg_right ih hnonneg
      _ = (1 - schnirelmannDensity A) ^ (m + 1) := (pow_succ _ m).symm

/-- Pigeonhole lemma: if `0 ∈ S` and `σ(S) > 1 / 2`, then `S + S = ℕ`. -/
theorem iteratedSumset_two_eq_univ_of_half_lt_schnirelmannDensity {S : Set ℕ}
    (h0S : 0 ∈ S) (hhalf : 1 / 2 < schnirelmannDensity S) :
    iteratedSumset S 2 = Set.univ := by
  classical
  ext m
  simp only [Set.mem_univ, iff_true]
  rcases Nat.eq_zero_or_pos m with rfl | hm_pos
  · exact zero_mem_iteratedSumset h0S 2
  let U : Finset ℕ := Finset.Icc 0 m
  let X : Finset ℕ := U.filter (· ∈ S)
  let Y : Finset ℕ := U.filter (fun x ↦ m - x ∈ S)
  have hX_eq : X = insert 0 ((Finset.Icc 1 m).filter (· ∈ S)) := by
    ext x
    simp only [X, U, Finset.mem_filter, Finset.mem_Icc, Finset.mem_insert]
    constructor
    · rintro ⟨⟨_, hxm⟩, hxS⟩
      rcases Nat.eq_zero_or_pos x with rfl | hxp
      · exact Or.inl rfl
      · exact Or.inr ⟨⟨hxp, hxm⟩, hxS⟩
    · rintro (rfl | ⟨⟨hx1, hxm⟩, hxS⟩)
      · exact ⟨⟨le_rfl, Nat.zero_le m⟩, h0S⟩
      · exact ⟨⟨Nat.zero_le x, hxm⟩, hxS⟩
  have hX_card : X.card = posCount S m + 1 := by
    rw [hX_eq, Finset.card_insert_of_notMem]
    · rfl
    · simp
  have hY_card : Y.card = X.card := by
    apply le_antisymm
    · refine Finset.card_le_card_of_injOn (fun x ↦ m - x) ?_ ?_
      · intro x hx
        obtain ⟨hxU, hxS⟩ := Finset.mem_filter.mp hx
        exact Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨Nat.zero_le _, Nat.sub_le m x⟩, hxS⟩
      · intro x₁ hx₁ x₂ hx₂ heq
        dsimp only at heq
        have h1 : x₁ ≤ m := (Finset.mem_Icc.mp (Finset.mem_filter.mp hx₁).1).2
        have h2 : x₂ ≤ m := (Finset.mem_Icc.mp (Finset.mem_filter.mp hx₂).1).2
        omega
    · refine Finset.card_le_card_of_injOn (fun x ↦ m - x) ?_ ?_
      · intro x hx
        obtain ⟨hxU, hxS⟩ := Finset.mem_filter.mp hx
        have hxm : x ≤ m := (Finset.mem_Icc.mp hxU).2
        have hsub : m - (m - x) = x := Nat.sub_sub_self hxm
        exact Finset.mem_filter.mpr
          ⟨Finset.mem_Icc.mpr ⟨Nat.zero_le _, Nat.sub_le m x⟩, by rwa [hsub]⟩
      · intro x₁ hx₁ x₂ hx₂ heq
        dsimp only at heq
        have h1 : x₁ ≤ m := (Finset.mem_Icc.mp (Finset.mem_filter.mp hx₁).1).2
        have h2 : x₂ ≤ m := (Finset.mem_Icc.mp (Finset.mem_filter.mp hx₂).1).2
        omega
  have hm_lt_two_cnt : m < 2 * posCount S m := by
    have hm_real : (0 : ℝ) < (m : ℝ) := Nat.cast_pos.mpr hm_pos
    have h1 : (1 / 2 : ℝ) * (m : ℝ) < schnirelmannDensity S * (m : ℝ) :=
      mul_lt_mul_of_pos_right hhalf hm_real
    have h2 := schnirelmannDensity_mul_le_posCount S m
    have h3 : (m : ℝ) < (2 * posCount S m : ℕ) := by push_cast; linarith
    exact_mod_cast h3
  have hU_card : U.card = m + 1 := by simp [U]
  have hunion_le : (X ∪ Y).card ≤ m + 1 := by
    rw [← hU_card]
    exact Finset.card_le_card (Finset.union_subset (Finset.filter_subset _ U)
      (Finset.filter_subset _ U))
  have hinter_pos : 0 < (X ∩ Y).card := by
    have hsum := Finset.card_union_add_card_inter X Y
    omega
  obtain ⟨x, hx⟩ := Finset.card_pos.mp hinter_pos
  obtain ⟨hxX, hxY⟩ := Finset.mem_inter.mp hx
  have hxm : x ≤ m := (Finset.mem_Icc.mp (Finset.mem_filter.mp hxX).1).2
  have hxS : x ∈ S := (Finset.mem_filter.mp hxX).2
  have hmxS : m - x ∈ S := (Finset.mem_filter.mp hxY).2
  change m ∈ sumset (sumset {0} S) S
  exact ⟨x, ⟨0, rfl, x, hxS, zero_add x⟩, m - x, hmxS, Nat.add_sub_of_le hxm⟩

/-- Schnirelmann's fundamental additive basis theorem (1930/1933): if `0 ∈ A` and `σ(A) > 0`, then
`A` is an additive basis for `ℕ` (blueprint Theorem `addbasisthm`). -/
theorem schnirelmann_additive_basis {A : Set ℕ}
    (h0A : 0 ∈ A) (hpos : 0 < schnirelmannDensity A) :
    IsAdditiveBasis A ∧ ∃ k : ℕ, 1 ≤ k ∧ iteratedSumset A k = Set.univ := by
  have hlt1 : 1 - schnirelmannDensity A < 1 := by linarith
  have hnonneg : 0 ≤ 1 - schnirelmannDensity A :=
    sub_nonneg.mpr (schnirelmannDensity_le_one A)
  have hpow_lim : Tendsto (fun k : ℕ ↦ (1 - schnirelmannDensity A) ^ k) atTop (𝓝 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one hnonneg hlt1
  have hev : ∀ᶠ k : ℕ in atTop, (1 - schnirelmannDensity A) ^ k < 1 / 2 :=
    hpow_lim.eventually (gt_mem_nhds (by norm_num))
  obtain ⟨K, hK⟩ := eventually_atTop.mp hev
  let m : ℕ := max K 1
  have hm1 : 1 ≤ m := le_max_right K 1
  have hpow_lt : (1 - schnirelmannDensity A) ^ m < 1 / 2 := hK m (le_max_left K 1)
  have hdens_le := one_sub_schnirelmannDensity_iteratedSumset_le h0A m hm1
  have hhalf_lt : 1 / 2 < schnirelmannDensity (iteratedSumset A m) := by linarith
  have htwo := iteratedSumset_two_eq_univ_of_half_lt_schnirelmannDensity
    (zero_mem_iteratedSumset h0A m) hhalf_lt
  have h2m_eq : iteratedSumset A (m + m) = iteratedSumset (iteratedSumset A m) 2 := by
    rw [iteratedSumset_add]
    change sumset (iteratedSumset A m) (iteratedSumset A m) =
      sumset (iteratedSumset (iteratedSumset A m) 1) (iteratedSumset A m)
    rw [iteratedSumset_one]
  have huniv : iteratedSumset A (m + m) = Set.univ := by rwa [h2m_eq]
  have h2m_ge1 : 1 ≤ m + m := by omega
  exact ⟨⟨m + m, (isAdditiveBasisOfOrder_iff_eq_univ h0A h2m_ge1).mpr huniv⟩,
    ⟨m + m, h2m_ge1, huniv⟩⟩

/-! ## Primes and Schnirelmann's constant `C` -/

/-- The set `ℙ` of prime numbers. -/
def primeSet : Set ℕ :=
  {p : ℕ | p.Prime}

/-- `n` can be expressed as a sum of at most `k` primes (`1 ≤ j ≤ k`). -/
def IsPrimeSumAtMost (k n : ℕ) : Prop :=
  ∃ j : ℕ, 1 ≤ j ∧ j ≤ k ∧ n ∈ iteratedSumset primeSet j

/-- Schnirelmann's constant `C`: the smallest `k ≥ 1` such that every integer `n ≥ 2` is a sum of
at most `k` primes (blueprint Section `Existence of Additive Basis`). -/
def schnirelmannConstant : ℕ :=
  sInf {k : ℕ | 1 ≤ k ∧ ∀ n : ℕ, 2 ≤ n → IsPrimeSumAtMost k n}

/-- `27` is neither prime nor a sum of two primes (`27 - 2 = 25 = 5^2` and two odd primes sum to
an even integer). -/
theorem not_isPrimeSumAtMost_two_twentySeven :
    ¬ IsPrimeSumAtMost 2 27 := by
  rintro ⟨j, hj1, hj2, hmem⟩
  have hj_cases : j = 1 ∨ j = 2 := by omega
  rcases hj_cases with rfl | rfl
  · rw [iteratedSumset_one] at hmem
    exact (by decide : ¬ Nat.Prime 27) hmem
  · obtain ⟨s1, ⟨s0, hs0, p, hp, rfl⟩, q, hq, hsum⟩ := hmem
    have hs0' : s0 = 0 := hs0
    rw [hs0', zero_add] at hsum
    rcases hp.eq_two_or_odd with rfl | hp_odd
    · have hq25 : q = 25 := by omega
      subst hq25
      exact (by decide : ¬ Nat.Prime 25) hq
    · rcases hq.eq_two_or_odd with rfl | hq_odd
      · have hp25 : p = 25 := by omega
        subst hp25
        exact (by decide : ¬ Nat.Prime 25) hp
      · omega

/-- Unconditional lower bound `3 ≤ C` on Schnirelmann's constant whenever primes form an at-most-`k`
basis of `ℕ_{≥ 2}`. -/
theorem three_le_schnirelmannConstant
    (hex : ∃ k : ℕ, 1 ≤ k ∧ ∀ n : ℕ, 2 ≤ n → IsPrimeSumAtMost k n) :
    3 ≤ schnirelmannConstant := by
  unfold schnirelmannConstant
  obtain ⟨k₀, hk₀⟩ := hex
  apply le_csInf ⟨k₀, hk₀⟩
  rintro k ⟨hk1, hk⟩
  by_contra hlt_not
  have hk2 : k ≤ 2 := by omega
  obtain ⟨j, hj1, hjk, hmem⟩ := hk 27 (by decide)
  exact not_isPrimeSumAtMost_two_twentySeven ⟨j, hj1, le_trans hjk hk2, hmem⟩

private lemma two_mem_primeSet : 2 ∈ primeSet := (by decide : Nat.Prime 2)

private lemma three_mem_primeSet : 3 ∈ primeSet := (by decide : Nat.Prime 3)

private lemma five_mem_primeSet : 5 ∈ primeSet := (by decide : Nat.Prime 5)

private lemma seven_mem_primeSet : 7 ∈ primeSet := (by decide : Nat.Prime 7)

/-- Helfgott's ternary Goldbach theorem (`every odd n ≥ 7 is a sum of 3 primes`) implies
`C ≤ 4` for Schnirelmann's constant (blueprint paragraph after Theorem `schnirelmann-primes`). -/
theorem schnirelmannConstant_le_four_of_ternaryGoldbach
    (htern : ∀ n : ℕ, 7 ≤ n → n % 2 = 1 → n ∈ iteratedSumset primeSet 3) :
    schnirelmannConstant ≤ 4 := by
  have h4 : 1 ≤ 4 ∧ ∀ n : ℕ, 2 ≤ n → IsPrimeSumAtMost 4 n := by
    refine ⟨by decide, fun n hn ↦ ?_⟩
    by_cases hsmall : n ≤ 9
    · interval_cases n
      · exact ⟨1, by decide, by decide, by rw [iteratedSumset_one]; exact two_mem_primeSet⟩
      · exact ⟨1, by decide, by decide, by rw [iteratedSumset_one]; exact three_mem_primeSet⟩
      · exact ⟨2, by decide, by decide,
          ⟨2, ⟨0, rfl, 2, two_mem_primeSet, rfl⟩, 2, two_mem_primeSet, rfl⟩⟩
      · exact ⟨1, by decide, by decide, by rw [iteratedSumset_one]; exact five_mem_primeSet⟩
      · exact ⟨2, by decide, by decide,
          ⟨3, ⟨0, rfl, 3, three_mem_primeSet, rfl⟩, 3, three_mem_primeSet, rfl⟩⟩
      · exact ⟨1, by decide, by decide, by rw [iteratedSumset_one]; exact seven_mem_primeSet⟩
      · exact ⟨2, by decide, by decide,
          ⟨3, ⟨0, rfl, 3, three_mem_primeSet, rfl⟩, 5, five_mem_primeSet, rfl⟩⟩
      · exact ⟨3, by decide, by decide, htern 9 (by decide) (by decide)⟩
    · by_cases hodd : n % 2 = 1
      · exact ⟨3, by decide, by decide, htern n (by omega) hodd⟩
      · have hn3_ge7 : 7 ≤ n - 3 := by omega
        have hn3_odd : (n - 3) % 2 = 1 := by omega
        exact ⟨4, by decide, by decide,
          ⟨n - 3, htern (n - 3) hn3_ge7 hn3_odd, 3, three_mem_primeSet, by omega⟩⟩
  exact Nat.sInf_le h4

/-- Binary Goldbach's conjecture (`every even n ≥ 4 is a sum of 2 primes`) implies `C = 3` for
Schnirelmann's constant (blueprint paragraph after Theorem `schnirelmann-primes`). -/
theorem schnirelmannConstant_eq_three_of_binaryGoldbach
    (hbin : ∀ n : ℕ, 4 ≤ n → n % 2 = 0 → n ∈ iteratedSumset primeSet 2) :
    schnirelmannConstant = 3 := by
  have h3 : 1 ≤ 3 ∧ ∀ n : ℕ, 2 ≤ n → IsPrimeSumAtMost 3 n := by
    refine ⟨by decide, fun n hn ↦ ?_⟩
    by_cases hn5 : n ≤ 5
    · interval_cases n
      · exact ⟨1, by decide, by decide, by rw [iteratedSumset_one]; exact two_mem_primeSet⟩
      · exact ⟨1, by decide, by decide, by rw [iteratedSumset_one]; exact three_mem_primeSet⟩
      · exact ⟨2, by decide, by decide, hbin 4 (by decide) (by decide)⟩
      · exact ⟨1, by decide, by decide, by rw [iteratedSumset_one]; exact five_mem_primeSet⟩
    · by_cases heven : n % 2 = 0
      · exact ⟨2, by decide, by decide, hbin n (by omega) heven⟩
      · have hn3_ge4 : 4 ≤ n - 3 := by omega
        have hn3_even : (n - 3) % 2 = 0 := by omega
        exact ⟨3, by decide, by decide,
          ⟨n - 3, hbin (n - 3) hn3_ge4 hn3_even, 3, three_mem_primeSet, by omega⟩⟩
  exact le_antisymm (Nat.sInf_le h3) (three_le_schnirelmannConstant ⟨3, h3⟩)

/-! ## Essential components and Erdős's 1936 theorem -/

/-- A subset `B ⊆ ℕ` is an essential component (in Schnirelmann's `0 ∈ A` normalization) if
`σ(A + B) > σ(A)` for every `A ⊆ ℕ` with `0 ∈ A` and `0 < σ(A) < 1`
(blueprint Definition `essential-component-def`). -/
def IsEssentialComponent (B : Set ℕ) : Prop :=
  ∀ A : Set ℕ, 0 ∈ A → 0 < schnirelmannDensity A → schnirelmannDensity A < 1 →
    schnirelmannDensity A < schnirelmannDensity (sumset A B)

private lemma card_mul_succ_le_two_mul_sum_aux :
    ∀ n : ℕ, ∀ S : Finset ℕ, S.card = n → (∀ y ∈ S, 1 ≤ y) →
      n * (n + 1) ≤ 2 * ∑ y ∈ S, y := by
  intro n
  induction n with
  | zero =>
    intro _ _ _
    simp
  | succ k ih =>
    intro S hcard hpos
    have hne : S.Nonempty := Finset.card_pos.mp (by omega)
    let M : ℕ := S.max' hne
    have hM_mem : M ∈ S := Finset.max'_mem S hne
    let T : Finset ℕ := S.erase M
    have hT_card : T.card = k := by
      dsimp [T]
      rw [Finset.card_erase_of_mem hM_mem, hcard]
      omega
    have hT_pos : ∀ y ∈ T, 1 ≤ y :=
      fun y hy ↦ hpos y (Finset.mem_of_mem_erase hy)
    have hih := ih T hT_card hT_pos
    have hS_sub : S ⊆ Finset.Icc 1 M := fun y hy ↦
      Finset.mem_Icc.mpr ⟨hpos y hy, Finset.le_max' S y hy⟩
    have hk_le_M : k + 1 ≤ M := by
      have hc := Finset.card_le_card hS_sub
      simpa [hcard] using hc
    have hsum_eq : M + ∑ y ∈ T, y = ∑ y ∈ S, y :=
      Finset.add_sum_erase S id hM_mem
    have hexp : (k + 1) * (k + 1 + 1) = k * (k + 1) + 2 * (k + 1) := by ring
    linarith

private lemma card_mul_succ_le_two_mul_sum (S : Finset ℕ) (hpos : ∀ y ∈ S, 1 ≤ y) :
    S.card * (S.card + 1) ≤ 2 * ∑ y ∈ S, y :=
  card_mul_succ_le_two_mul_sum_aux S.card S rfl hpos

private lemma exists_transition_step {P : ℕ → Prop} {h : ℕ}
    (h0 : P 0) (hh : ¬ P h) :
    ∃ r : ℕ, r < h ∧ P r ∧ ¬ P (r + 1) := by
  induction h with
  | zero => exact False.elim (hh h0)
  | succ k ih =>
    by_cases hk : P k
    · exact ⟨k, Nat.lt_succ_self k, hk, hh⟩
    · obtain ⟨r, hr, hPr, hPr1⟩ := ih hk
      exact ⟨r, Nat.lt_succ_of_lt hr, hPr, hPr1⟩

/-- Erdős's 1936 theorem: every additive basis `B` containing `0` is an essential component, with
the quantitative improvement `σ(A + B) ≥ σ(A) + σ(A) (1 - σ(A))^2 / (8 h)` when `B` has order `h`
(blueprint Section `Essential Components`). -/
theorem erdos_1936_basis_isEssentialComponent {B : Set ℕ}
    (h0B : 0 ∈ B) (hbasis : IsAdditiveBasis B) :
    IsEssentialComponent B := by
  classical
  obtain ⟨h, hh1, hhB⟩ := hbasis
  intro A h0A hα_pos hα_lt1
  let α : ℝ := schnirelmannDensity A
  have hgain_pos : 0 < α * (1 - α) ^ 2 / (8 * (h : ℝ)) := by
    have : 0 < 1 - α := sub_pos.mpr hα_lt1
    have : (0 : ℝ) < (h : ℝ) := Nat.cast_pos.mpr hh1
    positivity
  suffices hquant : α + α * (1 - α) ^ 2 / (8 * (h : ℝ)) ≤ schnirelmannDensity (sumset A B) by
    linarith
  have hrep : ∀ x : ℕ, 1 ≤ x → ∃ f : Fin h → ℕ, (∀ i, f i ∈ B) ∧ ∑ i, f i = x :=
    fun x hx ↦ (mem_iteratedSumset_iff_exists_fin_sum B h x).mp (hhB x hx)
  let bSeq (x : ℕ) (r : ℕ) : ℕ :=
    if hx : 1 ≤ x then
      if hr : r < h then Classical.choose (hrep x hx) ⟨r, hr⟩ else 0
    else 0
  have hbSeq_mem : ∀ x r : ℕ, 1 ≤ x → r < h → bSeq x r ∈ B := by
    intro x r hx hr
    dsimp only [bSeq]
    rw [dite_eq_left hx, dite_eq_left hr]
    exact (Classical.choose_spec (hrep x hx)).1 ⟨r, hr⟩
  let partSum (x r : ℕ) : ℕ := ∑ i ∈ Finset.range r, bSeq x i
  have hpartSum_mono : ∀ x : ℕ, Monotone (partSum x) :=
    fun _ _ _ hab ↦ Finset.sum_le_sum_of_subset (Finset.range_mono hab)
  have hpartSum_full : ∀ x : ℕ, 1 ≤ x → partSum x h = x := by
    intro x hx
    dsimp only [partSum]
    have hfin : ∑ i ∈ Finset.range h, bSeq x i = ∑ i : Fin h, Classical.choose (hrep x hx) i := by
      rw [← Fin.sum_univ_eq_sum_range (fun r ↦ bSeq x r) h]
      refine Finset.sum_congr rfl fun i _ ↦ ?_
      dsimp only [bSeq]
      rw [dite_eq_left hx, dite_eq_left i.isLt]
    rw [hfin]
    exact (Classical.choose_spec (hrep x hx)).2
  apply le_schnirelmannDensity_of_forall
  intro N hN1
  let K : ℕ := posCount A N
  let DSet : Finset ℕ := (Finset.Icc 1 N).filter (fun v ↦ v ∈ sumset A B ∧ v ∉ A)
  let D : ℕ := DSet.card
  have hAB_eq : posCount (sumset A B) N = K + D := by
    dsimp only [K, D, DSet]
    unfold posCount
    have hA_sub : A ⊆ sumset A B := fun a ha ↦ ⟨a, ha, 0, h0B, Nat.add_zero a⟩
    have hunion :
        (Finset.Icc 1 N).filter (· ∈ sumset A B) =
          ((Finset.Icc 1 N).filter (· ∈ A)) ∪
            ((Finset.Icc 1 N).filter (fun v ↦ v ∈ sumset A B ∧ v ∉ A)) := by
      ext v
      simp only [Finset.mem_filter, Finset.mem_union]
      constructor
      · intro ⟨hvI, hvAB⟩
        by_cases hvA : v ∈ A
        · exact Or.inl ⟨hvI, hvA⟩
        · exact Or.inr ⟨hvI, hvAB, hvA⟩
      · rintro (⟨hvI, hvA⟩ | ⟨hvI, hvAB, _⟩)
        · exact ⟨hvI, hA_sub hvA⟩
        · exact ⟨hvI, hvAB⟩
    have hdisj :
        Disjoint ((Finset.Icc 1 N).filter (· ∈ A))
          ((Finset.Icc 1 N).filter (fun v ↦ v ∈ sumset A B ∧ v ∉ A)) := by
      rw [Finset.disjoint_left]
      intro v hv1 hv2
      exact (Finset.mem_filter.mp hv2).2.2 (Finset.mem_filter.mp hv1).2
    rw [hunion, Finset.card_union_of_disjoint hdisj]
  let Pairs : Finset (ℕ × ℕ) :=
    ((Finset.Icc 0 N) ×ˢ (Finset.Icc 1 N)).filter (fun p ↦ p.1 < p.2 ∧ p.1 ∈ A ∧ p.2 ∉ A)
  have hPairs_upper : Pairs.card ≤ N * h * D := by
    have htrans : ∀ p ∈ Pairs,
        ∃ r : ℕ, r < h ∧ p.1 + partSum (p.2 - p.1) r ∈ A ∧
          p.1 + partSum (p.2 - p.1) (r + 1) ∉ A := by
      intro p hp
      obtain ⟨_, hlt, hmA, hy_notA⟩ := Finset.mem_filter.mp hp
      have hx1 : 1 ≤ p.2 - p.1 := by omega
      apply exists_transition_step (P := fun r ↦ p.1 + partSum (p.2 - p.1) r ∈ A)
      · dsimp only [partSum]
        rw [Finset.sum_range_zero, Nat.add_zero]
        exact hmA
      · rw [hpartSum_full (p.2 - p.1) hx1, Nat.add_sub_of_le hlt.le]
        exact hy_notA
    let rOf (p : ℕ × ℕ) : ℕ :=
      if hp : p ∈ Pairs then Classical.choose (htrans p hp) else 0
    let phi (p : ℕ × ℕ) : (ℕ × ℕ) × ℕ :=
      ((p.2 - p.1, rOf p), p.1 + partSum (p.2 - p.1) (rOf p + 1))
    let Target : Finset ((ℕ × ℕ) × ℕ) :=
      ((Finset.Icc 1 N) ×ˢ (Finset.range h)) ×ˢ DSet
    have hTarget_card : Target.card = N * h * D := by
      simp [Target, D, Finset.card_product]
    rw [← hTarget_card]
    refine Finset.card_le_card_of_injOn phi ?_ ?_
    · intro p hp
      obtain ⟨hp_prod, hlt, hmA, hy_notA⟩ := Finset.mem_filter.mp hp
      obtain ⟨_, hyI⟩ := Finset.mem_product.mp hp_prod
      have hyN : p.2 ≤ N := (Finset.mem_Icc.mp hyI).2
      have hx1 : 1 ≤ p.2 - p.1 := by omega
      have hxN : p.2 - p.1 ≤ N := by omega
      have hr_spec := Classical.choose_spec (htrans p hp)
      have hr_eq : rOf p = Classical.choose (htrans p hp) := dite_eq_left hp
      have hr_lt : rOf p < h := hr_eq ▸ hr_spec.1
      have hcur_A : p.1 + partSum (p.2 - p.1) (rOf p) ∈ A := hr_eq ▸ hr_spec.2.1
      have hnxt_notA : p.1 + partSum (p.2 - p.1) (rOf p + 1) ∉ A := hr_eq ▸ hr_spec.2.2
      have hnxt_AB : p.1 + partSum (p.2 - p.1) (rOf p + 1) ∈ sumset A B := by
        refine ⟨p.1 + partSum (p.2 - p.1) (rOf p), hcur_A,
          bSeq (p.2 - p.1) (rOf p), hbSeq_mem (p.2 - p.1) (rOf p) hx1 hr_lt, ?_⟩
        dsimp only [partSum]
        rw [Finset.sum_range_succ]
        ring
      have hnxt_pos : 1 ≤ p.1 + partSum (p.2 - p.1) (rOf p + 1) := by
        rcases Nat.eq_zero_or_pos (p.1 + partSum (p.2 - p.1) (rOf p + 1)) with h0 | hpos
        · exact False.elim (hnxt_notA (h0 ▸ h0A))
        · exact hpos
      have hnxt_leN : p.1 + partSum (p.2 - p.1) (rOf p + 1) ≤ N := by
        have hle_h : partSum (p.2 - p.1) (rOf p + 1) ≤ partSum (p.2 - p.1) h :=
          hpartSum_mono (p.2 - p.1) hr_lt
        rw [hpartSum_full (p.2 - p.1) hx1] at hle_h
        omega
      refine Finset.mem_product.mpr ⟨Finset.mem_product.mpr
        ⟨Finset.mem_Icc.mpr ⟨hx1, hxN⟩, Finset.mem_range.mpr hr_lt⟩,
        Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨hnxt_pos, hnxt_leN⟩, hnxt_AB, hnxt_notA⟩⟩
    · intro p₁ hp₁ p₂ hp₂ heq
      have hlt₁ : p₁.1 < p₁.2 := (Finset.mem_filter.mp hp₁).2.1
      have hlt₂ : p₂.1 < p₂.2 := (Finset.mem_filter.mp hp₂).2.1
      have hx_eq : p₁.2 - p₁.1 = p₂.2 - p₂.1 := congr_arg (fun z ↦ z.1.1) heq
      have hr_eq : rOf p₁ = rOf p₂ := congr_arg (fun z ↦ z.1.2) heq
      have hv_eq : p₁.1 + partSum (p₁.2 - p₁.1) (rOf p₁ + 1) =
          p₂.1 + partSum (p₂.2 - p₂.1) (rOf p₂ + 1) := congr_arg Prod.snd heq
      rw [hx_eq, hr_eq] at hv_eq
      have hm_eq : p₁.1 = p₂.1 := Nat.add_right_cancel hv_eq
      have hy_eq : p₁.2 = p₂.2 := by omega
      exact Prod.ext hm_eq hy_eq
  let Comp : Finset ℕ := (Finset.Icc 1 N).filter (· ∉ A)
  have hComp_card : Comp.card + K = N := by
    unfold Comp K posCount
    have hdisj :
        Disjoint ((Finset.Icc 1 N).filter (· ∉ A)) ((Finset.Icc 1 N).filter (· ∈ A)) := by
      rw [Finset.disjoint_left]
      intro x hx1 hx2
      exact (Finset.mem_filter.mp hx1).2 (Finset.mem_filter.mp hx2).2
    have hunion :
        ((Finset.Icc 1 N).filter (· ∉ A)) ∪ ((Finset.Icc 1 N).filter (· ∈ A)) =
          Finset.Icc 1 N := by
      ext x
      simp only [Finset.mem_union, Finset.mem_filter]
      by_cases hx : x ∈ A <;> simp [hx]
    rw [← Finset.card_union_of_disjoint hdisj, hunion, Nat.card_Icc, Nat.add_sub_cancel]
  have hPairs_lower : ∑ y ∈ Comp, posCount A y ≤ Pairs.card := by
    let S_fib : Finset (ℕ × ℕ) :=
      Comp.biUnion fun y ↦ ((Finset.Icc 1 y).filter (· ∈ A)).image (fun m ↦ (m, y))
    have hsub : S_fib ⊆ Pairs := by
      intro p hp
      obtain ⟨y, hyComp, hmImg⟩ := Finset.mem_biUnion.mp hp
      obtain ⟨m, hmF, rfl⟩ := Finset.mem_image.mp hmImg
      obtain ⟨hyI, hy_notA⟩ := Finset.mem_filter.mp hyComp
      obtain ⟨hmI, hmA⟩ := Finset.mem_filter.mp hmF
      have hm_le_y : m ≤ y := (Finset.mem_Icc.mp hmI).2
      have hm_ne_y : m ≠ y := fun heq ↦ hy_notA (heq ▸ hmA)
      have hy_le_N : y ≤ N := (Finset.mem_Icc.mp hyI).2
      exact Finset.mem_filter.mpr
        ⟨Finset.mem_product.mpr
          ⟨Finset.mem_Icc.mpr ⟨Nat.zero_le m, le_trans hm_le_y hy_le_N⟩, hyI⟩,
         lt_of_le_of_ne hm_le_y hm_ne_y, hmA, hy_notA⟩
    calc
      ∑ y ∈ Comp, posCount A y
        = ∑ y ∈ Comp, (((Finset.Icc 1 y).filter (· ∈ A)).image (fun m ↦ (m, y))).card := by
            refine Finset.sum_congr rfl fun y _ ↦ ?_
            rw [Finset.card_image_of_injective _ (fun a b h ↦ congr_arg Prod.fst h)]
            rfl
      _ = S_fib.card := (Finset.card_biUnion fun y₁ _ y₂ _ hne ↦ by
            change Disjoint _ _
            rw [Finset.disjoint_left]
            intro p hp₁ hp₂
            obtain ⟨m₁, _, rfl⟩ := Finset.mem_image.mp hp₁
            obtain ⟨m₂, _, heq⟩ := Finset.mem_image.mp hp₂
            exact hne (congr_arg Prod.snd heq).symm).symm
      _ ≤ Pairs.card := Finset.card_le_card hsub
  let R : ℕ := Comp.card
  have hsum_y_ge : R * (R + 1) ≤ 2 * ∑ y ∈ Comp, y :=
    card_mul_succ_le_two_mul_sum Comp fun y hy ↦ (Finset.mem_Icc.mp (Finset.mem_filter.mp hy).1).1
  have hPairs_real : α * (R : ℝ) ^ 2 / 2 ≤ ((N * h * D : ℕ) : ℝ) := by
    have h1 : α * (∑ y ∈ Comp, (y : ℝ)) ≤ ∑ y ∈ Comp, (posCount A y : ℝ) := by
      rw [Finset.mul_sum]
      exact Finset.sum_le_sum fun y _ ↦ schnirelmannDensity_mul_le_posCount A y
    have h2 : (R : ℝ) ^ 2 ≤ 2 * ∑ y ∈ Comp, (y : ℝ) := by
      have hcast : ((R * (R + 1) : ℕ) : ℝ) ≤ ((2 * ∑ y ∈ Comp, y : ℕ) : ℝ) := by
        exact_mod_cast hsum_y_ge
      push_cast at hcast
      nlinarith
    have h3 : (∑ y ∈ Comp, (posCount A y : ℝ)) ≤ (Pairs.card : ℝ) := by
      exact_mod_cast hPairs_lower
    have h4 : (Pairs.card : ℝ) ≤ ((N * h * D : ℕ) : ℝ) := by
      exact_mod_cast hPairs_upper
    nlinarith [hα_pos.le]
  push_cast at hPairs_real
  have hN_pos_r : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN1
  have hh_pos_r : (0 : ℝ) < (h : ℝ) := Nat.cast_pos.mpr hh1
  have hh_ge1_r : (1 : ℝ) ≤ (h : ℝ) := by exact_mod_cast hh1
  have hRK : (R : ℝ) + (K : ℝ) = (N : ℝ) := by exact_mod_cast hComp_card
  rw [hAB_eq]
  push_cast
  by_cases hK_big : (α + (1 - α) / 2) * (N : ℝ) ≤ (K : ℝ)
  · have hstep :
        (α + α * (1 - α) ^ 2 / (8 * (h : ℝ))) * (N : ℝ) ≤
          (α + (1 - α) / 2) * (N : ℝ) := by
      apply mul_le_mul_of_nonneg_right _ hN_pos_r.le
      have hnum : α * (1 - α) ^ 2 ≤ (1 - α) / 2 * (8 * (h : ℝ)) := by
        have hα1 : 0 < 1 - α := sub_pos.mpr hα_lt1
        nlinarith
      have hden : 0 < 8 * (h : ℝ) := by positivity
      linarith [(div_le_iff₀ hden).mpr hnum]
    linarith [(Nat.cast_nonneg D : (0 : ℝ) ≤ (D : ℝ))]
  · have hK_lt : (K : ℝ) < (α + (1 - α) / 2) * (N : ℝ) := lt_of_not_ge hK_big
    have hR_ge : (1 - α) / 2 * (N : ℝ) ≤ (R : ℝ) := by linarith
    have hR_sq : ((1 - α) / 2 * (N : ℝ)) ^ 2 ≤ (R : ℝ) ^ 2 :=
      pow_le_pow_left₀ (by nlinarith [hα_lt1]) hR_ge 2
    have hD_ge : α * (1 - α) ^ 2 / (8 * (h : ℝ)) * (N : ℝ) ≤ (D : ℝ) := by
      have hden : 0 < 8 * (h : ℝ) := by positivity
      rw [div_mul_eq_mul_div, div_le_iff₀ hden]
      have hmulN :
          (α * (1 - α) ^ 2 * (N : ℝ)) * (N : ℝ) ≤ ((D : ℝ) * (8 * (h : ℝ))) * (N : ℝ) := by
        nlinarith [hα_pos]
      exact le_of_mul_le_mul_right hmulN hN_pos_r
    have hK_ge : α * (N : ℝ) ≤ (K : ℝ) := schnirelmannDensity_mul_le_posCount A N
    linarith

end Expdb

end
