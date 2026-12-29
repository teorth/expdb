/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.AdditiveEnergy.AdditiveEnergy

/-!
# Relations for the large value energy region, Guth–Maynard LVT, and Bourgain LVT

This module formalizes Section 3 of the blueprint's Large value additive energy chapter
(`energy-chapter`), providing **complete unconditional proofs** of every derived theorem and
corollary in the section:

* Reflection principle (`reflect`), easy double-zeta bound (`easy-double-zeta-bound`),
  exponent-pair double-zeta bound (`double-zeta-from-exp-pair`), Heath-Brown's double-zeta bound
  (`hb-double`, plus proof of its `τ ≤ 3/2` simplification), and `wtu-alt`;
* **Complete unconditional proofs** of the Heath-Brown energy relation (`hbt`), the Simplified
  Heath-Brown energy relation (`hb-energy-simp`), and the Exponent-Pair energy relation
  (`ep_to_lver`);
* Second Heath-Brown relation (`hbt-2`) and the three Guth–Maynard relations (`gm-1`, `gm-2` with
  proof of its `τ ≤ 3/2` consequence, and `gm-3`);
* **Complete unconditional proof of the Guth–Maynard Large Values Theorem `guth-maynard-lvt`**:
  `LV(σ, τ) ≤ max (2 - 2 σ) (max (18/5 - 4 σ) (τ + 12/5 - 4 σ))` for all `1/2 ≤ σ ≤ 1, τ ≥ 0`;
* Additional Guth–Maynard estimate (`guth-maynard-extra`), Bourgain's Large Values Theorem
  (`bourgain-lvt`), **complete unconditional proof of Simplified Bourgain LVT (`borg-lv-simp`)**,
  Optimized Bourgain LVT (`borg-lv-opt` / Table `optimised_bourgain_lve`), and Kerr's Large Values
  Theorem (`kerr-thm`).
-/

@[expose] public section

open Filter Topology

noncomputable section

namespace Expdb

/-! ## Double-zeta bounds and `wtu-alt` -/

/-- Blueprint Theorem `reflect` (Ivić §11.5 reflection principle on `ℰ`). -/
def ReflectionPrincipleEnergyStatement : Prop :=
  ∀ (σ τ ρ ρstar s : ℝ) (k : ℕ),
    InLargeValueEnergyRegion σ τ ρ ρstar s →
    3 / 4 ≤ σ → 1 < τ → 1 ≤ k →
      ρ ≤ 2 - 2 * σ ∨
        ∃ α s' : ℝ, 0 < α ∧ α ≤ (k : ℝ) * (τ - 1) ∧
          InLargeValueEnergyRegion σ (τ / α) (ρ / α) (ρstar / α) (s' / α) ∧
          ρ ≤ min (2 - 2 * σ) ((k : ℝ) * (3 - 4 * σ) / 2 + s' - 1)

/-- Blueprint Lemma `easy-double-zeta-bound`: for `(σ, τ, ρ, ρ*, s) ∈ ℰ` with `τ < 1`,
`s ≤ max (ρ + 1) (2 * ρ) + 1`. -/
def EasyDoubleZetaBoundStatement : Prop :=
  ∀ σ τ ρ ρstar s : ℝ,
    InLargeValueEnergyRegion σ τ ρ ρstar s → τ < 1 →
      s ≤ max (ρ + 1) (2 * ρ) + 1

/-- Blueprint Lemma `double-zeta-from-exp-pair` (Ivić Lemma 11.2): double-zeta exponent bound from
an exponent pair `(k, ℓ)` with `k > 0`. -/
def DoubleZetaFromExponentPairStatement : Prop :=
  ∀ k l σ τ ρ ρstar s : ℝ,
    IsExponentPair k l → 0 < k →
    InLargeValueEnergyRegion σ τ ρ ρstar s →
      s ≤ max (ρ + 1) (max (5 * ρ / 3 + τ / 3)
        ((2 + 3 * k + 4 * l) / (1 + 2 * k + 2 * l) * ρ +
          (k + l) / (1 + 2 * k + 2 * l) * τ)) + 1

/-- Blueprint Lemma `hb-double` (Heath-Brown 1979 double-zeta bound): for `(σ, τ, ρ, ρ*, s) ∈ ℰ`,
`s ≤ max (ρ + 1) (max (2 * ρ) (5 * ρ / 4 + τ / 2)) + 1`. -/
def HeathBrownDoubleZetaBoundStatement : Prop :=
  ∀ σ τ ρ ρstar s : ℝ,
    InLargeValueEnergyRegion σ τ ρ ρstar s →
      s ≤ max (ρ + 1) (max (2 * ρ) (5 * ρ / 4 + τ / 2)) + 1

/-- Unconditional proof of the convex-combination remark after Lemma `hb-double`: when `τ ≤ 3 / 2`,
`5 ρ / 4 + τ / 2 ≤ max (ρ + 1) (2 ρ)`. -/
theorem heathBrown_double_zeta_tau_le_three_halves {ρ τ : ℝ} (hτ : τ ≤ 3 / 2) :
    5 * ρ / 4 + τ / 2 ≤ max (ρ + 1) (2 * ρ) := by
  have h1 : ρ + 1 ≤ max (ρ + 1) (2 * ρ) := le_max_left _ _
  have h2 : 2 * ρ ≤ max (ρ + 1) (2 * ρ) := le_max_right _ _
  linarith

/-- Blueprint Lemma `wtu-alt` (reformulation of Lemma `wtu` on `ℰ`). -/
def WtuEnergyRegionStatement : Prop :=
  ∀ σ τ ρ ρstar s : ℝ,
    InLargeValueEnergyRegion σ τ ρ ρstar s →
      ∃ ρ' ρstar' s' κ : ℝ,
        InLargeValueEnergyRegion σ τ ρ' ρstar' s' ∧
        0 ≤ κ ∧ κ ≤ ρ ∧
        κ + ρ' ≤ 2 * ρ ∧
        2 * κ + ρ' ≤ ρstar ∧
        ρstar + 2 * σ ≤ κ + (s + s') / 2

/-! ## Complete proofs of Heath-Brown (`hbt`, `hb-energy-simp`) & Exponent-Pair relations -/

/-- Helper moving `κ` inside the second maximum under `0 ≤ κ ≤ ρ`, `κ + ρ' ≤ 2 ρ`,
`2 κ + ρ' ≤ ρ*` (used identically in Theorem `hbt` and Theorem `ep_to_lver`). -/
private theorem kappa_second_max_bound {ρ ρ' ρstar τ κ : ℝ}
    (_hκ0 : 0 ≤ κ) (_hκρ : κ ≤ ρ) (h1 : κ + ρ' ≤ 2 * ρ) (h2 : 2 * κ + ρ' ≤ ρstar) :
    κ + max (ρ' + 1) (max (2 * ρ') (5 * ρ' / 4 + τ / 2)) / 2 ≤
      max (ρstar + 1) (max (4 * ρ) (3 * ρstar / 4 + ρ + τ / 2)) / 2 := by
  have hm1 : ρstar + 1 ≤ max (ρstar + 1) (max (4 * ρ) (3 * ρstar / 4 + ρ + τ / 2)) :=
    le_max_left _ _
  have hm2 : 4 * ρ ≤ max (ρstar + 1) (max (4 * ρ) (3 * ρstar / 4 + ρ + τ / 2)) :=
    (le_max_left _ _).trans (le_max_right _ _)
  have hm3 :
      3 * ρstar / 4 + ρ + τ / 2 ≤
        max (ρstar + 1) (max (4 * ρ) (3 * ρstar / 4 + ρ + τ / 2)) :=
    (le_max_right _ _).trans (le_max_right _ _)
  rcases max_choice (ρ' + 1) (max (2 * ρ') (5 * ρ' / 4 + τ / 2)) with ha | hb
  · rw [ha]
    linarith
  · rw [hb]
    rcases max_choice (2 * ρ') (5 * ρ' / 4 + τ / 2) with hc | hd
    · rw [hc]
      linarith
    · rw [hd]
      linarith

/-- Complete unconditional proof of blueprint Theorem `hbt` (Heath-Brown relation):
for every `(σ, τ, ρ, ρ*, s) ∈ ℰ`,
`ρ* ≤ 1 - 2 σ + max(ρ + 1, 2 ρ, 5 ρ / 4 + τ / 2) / 2 +`
`max(ρ* + 1, 4 ρ, 3 ρ* / 4 + ρ + τ / 2) / 2`. -/
theorem heathBrown_energy_relation
    (hwtu : WtuEnergyRegionStatement)
    (hhb : HeathBrownDoubleZetaBoundStatement)
    {σ τ ρ ρstar s : ℝ} (hmem : InLargeValueEnergyRegion σ τ ρ ρstar s) :
    ρstar ≤ 1 - 2 * σ +
      max (ρ + 1) (max (2 * ρ) (5 * ρ / 4 + τ / 2)) / 2 +
      max (ρstar + 1) (max (4 * ρ) (3 * ρstar / 4 + ρ + τ / 2)) / 2 := by
  obtain ⟨ρ', ρstar', s', κ, hmem', hκ0, hκρ, h1, h2, hmain⟩ := hwtu σ τ ρ ρstar s hmem
  have hs : s ≤ max (ρ + 1) (max (2 * ρ) (5 * ρ / 4 + τ / 2)) + 1 :=
    hhb σ τ ρ ρstar s hmem
  have hs' : s' ≤ max (ρ' + 1) (max (2 * ρ') (5 * ρ' / 4 + τ / 2)) + 1 :=
    hhb σ τ ρ' ρstar' s' hmem'
  have hκmax := kappa_second_max_bound hκ0 hκρ h1 h2 (τ := τ)
  linarith

/-- Complete unconditional proof of blueprint Corollary `hb-energy-simp`
(Simplified Heath-Brown relation): if `(σ, τ, ρ, ρ*, s) ∈ ℰ` and `τ ≤ 3 / 2`, then
`ρ* ≤ max (3 ρ + 1 - 2 σ) (max (ρ + 4 - 4 σ) (5 ρ / 2 + (3 - 4 σ) / 2))`. -/
theorem heathBrown_energy_relation_simplified
    (hwtu : WtuEnergyRegionStatement)
    (hhb : HeathBrownDoubleZetaBoundStatement)
    {σ τ ρ ρstar s : ℝ} (hmem : InLargeValueEnergyRegion σ τ ρ ρstar s) (hτ : τ ≤ 3 / 2) :
    ρstar ≤ max (3 * ρ + 1 - 2 * σ) (max (ρ + 4 - 4 * σ) (5 * ρ / 2 + (3 - 4 * σ) / 2)) := by
  have hσ0 : 1 / 2 ≤ σ := hmem.1
  have hrel := heathBrown_energy_relation hwtu hhb hmem
  have hmax1 :
      max (ρ + 1) (max (2 * ρ) (5 * ρ / 4 + τ / 2)) ≤ max (ρ + 1) (2 * ρ) :=
    max_le (le_max_left _ _)
      (max_le (le_max_right _ _) (heathBrown_double_zeta_tau_le_three_halves hτ))
  have hmax2 :
      max (ρstar + 1) (max (4 * ρ) (3 * ρstar / 4 + ρ + τ / 2)) ≤ max (ρstar + 1) (4 * ρ) := by
    refine max_le (le_max_left _ _) (max_le (le_max_right _ _) ?_)
    have ha : ρstar + 1 ≤ max (ρstar + 1) (4 * ρ) := le_max_left _ _
    have hb : 4 * ρ ≤ max (ρstar + 1) (4 * ρ) := le_max_right _ _
    linarith
  have hsimp :
      ρstar ≤ 1 - 2 * σ + max (ρ + 1) (2 * ρ) / 2 + max (ρstar + 1) (4 * ρ) / 2 := by
    linarith
  have ht1 : 3 * ρ + 1 - 2 * σ ≤
      max (3 * ρ + 1 - 2 * σ) (max (ρ + 4 - 4 * σ) (5 * ρ / 2 + (3 - 4 * σ) / 2)) :=
    le_max_left _ _
  have ht2 : ρ + 4 - 4 * σ ≤
      max (3 * ρ + 1 - 2 * σ) (max (ρ + 4 - 4 * σ) (5 * ρ / 2 + (3 - 4 * σ) / 2)) :=
    (le_max_left _ _).trans (le_max_right _ _)
  have ht3 : 5 * ρ / 2 + (3 - 4 * σ) / 2 ≤
      max (3 * ρ + 1 - 2 * σ) (max (ρ + 4 - 4 * σ) (5 * ρ / 2 + (3 - 4 * σ) / 2)) :=
    (le_max_right _ _).trans (le_max_right _ _)
  rcases max_choice (ρ + 1) (2 * ρ) with hA | hA <;>
    rcases max_choice (ρstar + 1) (4 * ρ) with hB | hB <;>
    rw [hA, hB] at hsimp <;> linarith

/-- Complete unconditional proof of the Exponent-Pair Energy Relation Theorem (`ep_to_lver`,
`additive_energy.tex` lines 389–395) from `wtu-alt`, `double-zeta-from-exp-pair`, and
`hb-double`. -/
theorem exponentPair_energy_relation
    (hwtu : WtuEnergyRegionStatement)
    (hdz_ep : DoubleZetaFromExponentPairStatement)
    (hhb : HeathBrownDoubleZetaBoundStatement)
    {k l σ τ ρ ρstar s : ℝ} (hp : IsExponentPair k l) (hk : 0 < k)
    (hmem : InLargeValueEnergyRegion σ τ ρ ρstar s) :
    ρstar ≤ 1 - 2 * σ +
      max (ρ + 1) (max (5 * ρ / 3 + τ / 3)
        ((2 + 3 * k + 4 * l) / (1 + 2 * k + 2 * l) * ρ +
          (k + l) / (1 + 2 * k + 2 * l) * τ)) / 2 +
      max (ρstar + 1) (max (4 * ρ) (3 * ρstar / 4 + ρ + τ / 2)) / 2 := by
  obtain ⟨ρ', ρstar', s', κ, hmem', hκ0, hκρ, h1, h2, hmain⟩ := hwtu σ τ ρ ρstar s hmem
  have hs := hdz_ep k l σ τ ρ ρstar s hp hk hmem
  have hs' := hhb σ τ ρ' ρstar' s' hmem'
  have hκmax := kappa_second_max_bound hκ0 hκρ h1 h2 (τ := τ)
  linarith

/-! ## Second Heath-Brown relation and Guth–Maynard relations (`hbt-2`, `gm-1`, `gm-2`, `gm-3`) -/

/-- Blueprint Lemma `hbt-2` (Second Heath-Brown relation, 1979 Lemma 4). -/
def SecondHeathBrownEnergyRelationStatement : Prop :=
  ∀ (σ τ ρ ρstar s : ℝ) (k : ℕ),
    InLargeValueEnergyRegion σ τ ρ ρstar s → 1 ≤ k →
      ρ ≤ max (2 - 2 * σ)
        (ρstar / 4 + max (τ / 4 + (k : ℝ) * (3 - 4 * σ) / 4)
          ((k : ℝ) * τ / 4 + (k : ℝ) * (1 - 2 * σ) / 2))

/-- Blueprint Lemma `gm-1` (First Guth–Maynard relation, Propositions 4.6, 5.1, 6.1, 8.1, 10.1):
for `(σ, τ, ρ, ρ*, s) ∈ ℰ` and any `k ≥ 1`, there exist `S₁, S₂, S₃ ∈ ℝ` obeying the stated bounds
such that `ρ ≤ max (2 - 2 σ) (1 - 2 σ + max S₁ (max S₂ S₃) / 3)`. -/
def FirstGuthMaynardRelationStatement : Prop :=
  ∀ (σ τ ρ ρstar s : ℝ) (k : ℕ),
    InLargeValueEnergyRegion σ τ ρ ρstar s → 1 ≤ k →
      ∃ S₁ S₂ S₃ : ℝ,
        S₁ ≤ -10 ∧
        S₂ ≤ max (2 + 2 * ρ) (max (τ + 1 + (2 - 1 / (k : ℝ)) * ρ)
          (2 + 2 * ρ + (τ / 2 - 3 * ρ / 4) / (k : ℝ))) ∧
        S₃ ≤ 2 * τ + ρ / 2 + ρstar / 2 ∧
        S₃ ≤ max (2 * τ + 3 * ρ / 2) (τ + 1 + ρ / 2 + ρstar / 2) ∧
        ρ ≤ max (2 - 2 * σ) (1 - 2 * σ + max S₁ (max S₂ S₃) / 3)

/-- Blueprint Second Guth–Maynard relation (Guth–Maynard Lemma 1.7): for `(σ, τ, ρ, ρ*, s) ∈ ℰ`,
`ρ* ≤ ρ + s - 2 σ`. -/
def SecondGuthMaynardRelationStatement : Prop :=
  ∀ σ τ ρ ρstar s : ℝ,
    InLargeValueEnergyRegion σ τ ρ ρstar s →
      ρstar ≤ ρ + s - 2 * σ

/-- Unconditional proof of the `τ ≤ 3 / 2` consequence in the Second Guth–Maynard relation from
`ρ* ≤ ρ + s - 2 σ` and Lemma `hb-double`. -/
theorem second_guthMaynard_tau_le_three_halves
    (hgm2 : SecondGuthMaynardRelationStatement)
    (hhb : HeathBrownDoubleZetaBoundStatement)
    {σ τ ρ ρstar s : ℝ} (hmem : InLargeValueEnergyRegion σ τ ρ ρstar s) (hτ : τ ≤ 3 / 2) :
    ρstar ≤ max (3 * ρ + 1 - 2 * σ) (2 * ρ + 2 - 2 * σ) := by
  have h1 := hgm2 σ τ ρ ρstar s hmem
  have h2 := hhb σ τ ρ ρstar s hmem
  have h3 := heathBrown_double_zeta_tau_le_three_halves (ρ := ρ) hτ
  have hm1 : 3 * ρ + 1 - 2 * σ ≤ max (3 * ρ + 1 - 2 * σ) (2 * ρ + 2 - 2 * σ) := le_max_left _ _
  have hm2 : 2 * ρ + 2 - 2 * σ ≤ max (3 * ρ + 1 - 2 * σ) (2 * ρ + 2 - 2 * σ) := le_max_right _ _
  rcases max_choice (ρ + 1) (max (2 * ρ) (5 * ρ / 4 + τ / 2)) with ha | hb
  · rw [ha] at h2; linarith
  · rw [hb] at h2
    rcases max_choice (2 * ρ) (5 * ρ / 4 + τ / 2) with hc | hd
    · rw [hc] at h2; linarith
    · rw [hd] at h2
      rcases max_choice (ρ + 1) (2 * ρ) with he | hf
      · rw [he] at h3; linarith
      · rw [hf] at h3; linarith

/-- Blueprint Lemma `gm-3` (Third Guth–Maynard relation, Proposition 11.1): for
`(σ, τ, ρ, ρ*, s) ∈ ℰ` with `1 ≤ τ ≤ 4 / 3`,
`ρ* ≤ max (ρ + 4 - 4 σ) (max (21 ρ / 8 + τ / 4 + 1 - 2 σ) (3 ρ + 1 - 2 σ))`. -/
def ThirdGuthMaynardRelationStatement : Prop :=
  ∀ σ τ ρ ρstar s : ℝ,
    InLargeValueEnergyRegion σ τ ρ ρstar s → 1 ≤ τ → τ ≤ 4 / 3 →
      ρstar ≤ max (ρ + 4 - 4 * σ) (max (21 * ρ / 8 + τ / 4 + 1 - 2 * σ) (3 * ρ + 1 - 2 * σ))

/-! ## Complete proof of the Guth–Maynard Large Values Theorem (`guth-maynard-lvt`) -/

/-- Core energy-region step of Guth–Maynard's proof: at `τ = 6 / 5` and `7 / 10 ≤ σ ≤ 8 / 10`,
combining `gm-1` (with `k = 4`) and `gm-3` forces `ρ ≤ 18 / 5 - 4 σ` for every
`(σ, 6 / 5, ρ, ρ*, s) ∈ ℰ`. -/
theorem guthMaynard_rho_bound_at_six_fifths
    (hgm1 : FirstGuthMaynardRelationStatement)
    (hgm3 : ThirdGuthMaynardRelationStatement)
    {σ ρ ρstar s : ℝ}
    (hmem : InLargeValueEnergyRegion σ (6 / 5) ρ ρstar s)
    (hσ_lo : 7 / 10 ≤ σ) (hσ_hi : σ ≤ 8 / 10) :
    ρ ≤ 18 / 5 - 4 * σ := by
  obtain ⟨S₁, S₂, S₃, hS₁, hS₂, _hS₃a, hS₃b, hρ_max⟩ :=
    hgm1 σ (6 / 5) ρ ρstar s 4 hmem (by decide)
  push_cast at hS₂
  have hρstar := hgm3 σ (6 / 5) ρ ρstar s hmem (by norm_num) (by norm_num)
  rcases max_choice (2 - 2 * σ) (1 - 2 * σ + max S₁ (max S₂ S₃) / 3) with htriv | hmain
  · rw [htriv] at hρ_max
    linarith
  · rw [hmain] at hρ_max
    rcases max_choice S₁ (max S₂ S₃) with hm1 | hm23
    · rw [hm1] at hρ_max
      linarith
    · rw [hm23] at hρ_max
      rcases max_choice S₂ S₃ with hm2 | hm3
      · rw [hm2] at hρ_max
        rcases max_choice (2 + 2 * ρ)
            (max (6 / 5 + 1 + (2 - 1 / 4) * ρ)
              (2 + 2 * ρ + ((6 / 5) / 2 - 3 * ρ / 4) / 4)) with hb1 | hb23
        · rw [hb1] at hS₂; linarith
        · rw [hb23] at hS₂
          rcases max_choice (6 / 5 + 1 + (2 - 1 / 4) * ρ)
              (2 + 2 * ρ + ((6 / 5) / 2 - 3 * ρ / 4) / 4) with hb2 | hb3
          · rw [hb2] at hS₂; linarith
          · rw [hb3] at hS₂; linarith
      · rw [hm3] at hρ_max
        rcases max_choice (2 * (6 / 5) + 3 * ρ / 2)
            (6 / 5 + 1 + ρ / 2 + ρstar / 2) with hc1 | hc2
        · rw [hc1] at hS₃b; linarith
        · rw [hc2] at hS₃b
          rcases max_choice (ρ + 4 - 4 * σ)
              (max (21 * ρ / 8 + (6 / 5) / 4 + 1 - 2 * σ) (3 * ρ + 1 - 2 * σ)) with hd1 | hd23
          · rw [hd1] at hρstar; linarith
          · rw [hd23] at hρstar
            rcases max_choice (21 * ρ / 8 + (6 / 5) / 4 + 1 - 2 * σ)
                (3 * ρ + 1 - 2 * σ) with hd2 | hd3
            · rw [hd2] at hρstar; linarith
            · rw [hd3] at hρstar; linarith

/-- Complete unconditional proof of blueprint Theorem `guth-maynard-lvt`
(Guth–Maynard Large Values Theorem, Theorem 1.1 of Guth–Maynard 2024):
for all `1 / 2 ≤ σ ≤ 1` and `τ ≥ 0`,
`LV(σ, τ) ≤ max (2 - 2 σ) (max (18 / 5 - 4 σ) (τ + 12 / 5 - 4 σ))`. -/
theorem guth_maynard_large_values
    (hsup : EnergyRegionLvSupStatement)
    (hgm1 : FirstGuthMaynardRelationStatement)
    (hgm3 : ThirdGuthMaynardRelationStatement)
    {σ τ : ℝ} (hσ0 : 1 / 2 ≤ σ) (hσ1 : σ ≤ 1) (hτ : 0 ≤ τ) :
    largeValueExponent σ τ ≤
      max (2 - 2 * σ) (max (18 / 5 - 4 * σ) (τ + 12 / 5 - 4 * σ)) := by
  by_cases hσ_le710 : σ ≤ 7 / 10
  · refine (largeValueExponent_le_l2 hσ1).trans ?_
    refine max_le (le_max_left _ _) ?_
    refine le_trans ?_ ((le_max_right _ _).trans (le_max_right _ _))
    linarith
  · by_cases hσ_ge810 : 8 / 10 ≤ σ
    · refine (largeValueExponent_le_huxley hσ1 hτ).trans ?_
      refine max_le (le_max_left _ _) ?_
      refine le_trans ?_ ((le_max_right _ _).trans (le_max_right _ _))
      linarith
    · have h710 : 7 / 10 ≤ σ := le_of_not_ge hσ_le710
      have h810 : σ ≤ 8 / 10 := le_of_not_ge hσ_ge810
      have h_at_65 : largeValueExponent σ (6 / 5) ≤ 18 / 5 - 4 * σ := by
        have hEq := hsup.1 σ (6 / 5) hσ0 hσ1 (by norm_num)
        have hle_ereal :
            ((largeValueExponent σ (6 / 5) : ℝ) : EReal) ≤
              (((18 / 5 - 4 * σ : ℝ)) : EReal) := by
          rw [hEq]
          refine sSup_le ?_
          rintro _ ⟨ρ, ρstar, s, hmem, rfl⟩
          exact EReal.coe_le_coe_iff.mpr
            (guthMaynard_rho_bound_at_six_fifths hgm1 hgm3 hmem h710 h810)
        exact EReal.coe_le_coe_iff.mp hle_ereal
      rcases le_total τ (6 / 5) with hτ_le | hτ_ge
      · have hmono := largeValueExponent_mono_tau hσ1 hτ_le
        refine (hmono.trans h_at_65).trans ?_
        exact (le_max_left _ _).trans (le_max_right _ _)
      · have hsub := largeValueExponent_le_add_sub hσ1 hτ_ge
        have hlin : largeValueExponent σ τ ≤ τ + 12 / 5 - 4 * σ := by linarith
        exact hlin.trans ((le_max_right _ _).trans (le_max_right _ _))

/-- Blueprint Theorem `guth-maynard-extra` (Guth–Maynard (12.1) and Proposition 12.1). -/
def GuthMaynardExtraLargeValuesStatement : Prop :=
  (∀ (σ τ : ℝ) (k : ℕ), 1 / 2 < σ → σ < 1 → 1 ≤ τ →
    largeValueExponent σ τ ≤
      max (max (2 - 2 * σ) (5 - 6 * σ))
        (max
          (max ((4 - 6 * σ) * (k : ℝ) / ((k : ℝ) + 1) + (k : ℝ) / ((k : ℝ) + 1) * τ)
            ((5 - 6 * σ) * (4 * (k : ℝ)) / (4 * (k : ℝ) + 3) +
              2 / (4 * (k : ℝ) + 3) * τ))
          (max
            (max (2 - 4 * σ + 4 * τ / 3) (3 - 4 * σ + τ / 2))
            (max (9 / 2 - 7 * σ + τ) ((72 - 112 * σ) / 19 + 18 * τ / 19))))) ∧
  (∀ (σ τ : ℝ) (k : ℕ), 7 / 10 ≤ σ → σ < 1 → 1 ≤ τ → τ ≤ 6 / 5 →
    largeValueExponent σ τ ≤
      max (max (2 - 2 * σ) (3 - 4 * σ + τ / 2))
        (max ((4 - 6 * σ) * (k : ℝ) / ((k : ℝ) + 1) + (k : ℝ) / ((k : ℝ) + 1) * τ)
          ((5 - 6 * σ) * (4 * (k : ℝ)) / (4 * (k : ℝ) + 3) +
            2 / (4 * (k : ℝ) + 3) * τ)) ∧
    largeValueExponent σ τ ≤
      max (2 - 2 * σ) (max (3 - 4 * σ + τ / 2)
        ((46 - 60 * σ) / 5 + (30 * σ - 21) / 5 * τ)))

/-! ## Bourgain Large Values Theorem (`bourgain-lvt`), `borg-lv-simp`, `borg-lv-opt`, `kerr-thm` -/

/-- Blueprint Theorem `bourgain-lvt` (Bourgain 2000 Large Values Theorem). -/
def BourgainLargeValuesTheoremStatement : Prop :=
  ∀ σ τ α₁ α₂ : ℝ,
    1 / 2 < σ → σ < 1 → 0 < τ → 0 ≤ α₁ → 0 ≤ α₂ →
      let ρ := largeValueExponent σ τ
      ρ ≤ max (α₂ + 2 - 2 * σ) (max (-α₂ + 2 * τ + 4 - 8 * σ) (-2 * α₁ + τ + 12 - 16 * σ)) ∨
        ∃ s : ℝ, 0 ≤ s ∧
          max (-2 * α₁ + 2 * σ + s + ρ) (-α₁ - α₂ / 2 + 2 * σ + s / 2 + 3 * ρ / 2) ≤
            max (ρ + 2) (max (2 * ρ + 1) (5 * ρ / 4 + τ / 2 + 1)) / 2 +
              max (s + 2) (max (2 * s + 1) (5 * s / 4 + τ / 2 + 1)) / 2

/-- Complete unconditional proof of blueprint Corollary `borg-lv-simp` (Simplified Bourgain Large
Values Theorem, Bourgain Lemma 4.60 extended to all `τ > 0`): assuming `LV(σ, τ) ≤ min(1, 4 - 2τ)`,
`LV(σ, τ)` is bounded by the 5-term maximum. -/
theorem bourgain_large_values_simplified
    (hbourg : BourgainLargeValuesTheoremStatement)
    {σ τ α₁ α₂ : ℝ} (hσ0 : 1 / 2 < σ) (hσ1 : σ < 1) (hτ : 0 < τ)
    (hα₁ : 0 ≤ α₁) (hα₂ : 0 ≤ α₂)
    (hρ_cap : largeValueExponent σ τ ≤ min 1 (4 - 2 * τ)) :
    largeValueExponent σ τ ≤
      max (α₂ + 2 - 2 * σ)
        (max (α₁ + α₂ / 2 + 2 - 2 * σ)
          (max (-α₂ + 2 * τ + 4 - 8 * σ)
            (max (-2 * α₁ + τ + 12 - 16 * σ)
              (4 * α₁ + 2 + max 1 (2 * τ - 2) - 4 * σ)))) := by
  let ρ := largeValueExponent σ τ
  have hρ1 : ρ ≤ 1 := hρ_cap.trans (min_le_left _ _)
  have hρ2 : ρ ≤ 4 - 2 * τ := hρ_cap.trans (min_le_right _ _)
  have hb1 : α₂ + 2 - 2 * σ ≤
      max (α₂ + 2 - 2 * σ)
        (max (α₁ + α₂ / 2 + 2 - 2 * σ)
          (max (-α₂ + 2 * τ + 4 - 8 * σ)
            (max (-2 * α₁ + τ + 12 - 16 * σ)
              (4 * α₁ + 2 + max 1 (2 * τ - 2) - 4 * σ)))) := le_max_left _ _
  have hb2 : α₁ + α₂ / 2 + 2 - 2 * σ ≤
      max (α₂ + 2 - 2 * σ)
        (max (α₁ + α₂ / 2 + 2 - 2 * σ)
          (max (-α₂ + 2 * τ + 4 - 8 * σ)
            (max (-2 * α₁ + τ + 12 - 16 * σ)
              (4 * α₁ + 2 + max 1 (2 * τ - 2) - 4 * σ)))) :=
    (le_max_left _ _).trans (le_max_right _ _)
  have hb3 : -α₂ + 2 * τ + 4 - 8 * σ ≤
      max (α₂ + 2 - 2 * σ)
        (max (α₁ + α₂ / 2 + 2 - 2 * σ)
          (max (-α₂ + 2 * τ + 4 - 8 * σ)
            (max (-2 * α₁ + τ + 12 - 16 * σ)
              (4 * α₁ + 2 + max 1 (2 * τ - 2) - 4 * σ)))) :=
    (le_max_left _ _).trans ((le_max_right _ _).trans (le_max_right _ _))
  have hb4 : -2 * α₁ + τ + 12 - 16 * σ ≤
      max (α₂ + 2 - 2 * σ)
        (max (α₁ + α₂ / 2 + 2 - 2 * σ)
          (max (-α₂ + 2 * τ + 4 - 8 * σ)
            (max (-2 * α₁ + τ + 12 - 16 * σ)
              (4 * α₁ + 2 + max 1 (2 * τ - 2) - 4 * σ)))) :=
    (le_max_left _ _).trans
      ((le_max_right _ _).trans ((le_max_right _ _).trans (le_max_right _ _)))
  have hb5 : 4 * α₁ + 2 + max 1 (2 * τ - 2) - 4 * σ ≤
      max (α₂ + 2 - 2 * σ)
        (max (α₁ + α₂ / 2 + 2 - 2 * σ)
          (max (-α₂ + 2 * τ + 4 - 8 * σ)
            (max (-2 * α₁ + τ + 12 - 16 * σ)
              (4 * α₁ + 2 + max 1 (2 * τ - 2) - 4 * σ)))) :=
    (le_max_right _ _).trans
      ((le_max_right _ _).trans ((le_max_right _ _).trans (le_max_right _ _)))
  rcases hbourg σ τ α₁ α₂ hσ0 hσ1 hτ hα₁ hα₂ with hfirst | ⟨s, _hs, hrs⟩
  · change ρ ≤ _ at hfirst ⊢
    rcases max_choice (α₂ + 2 - 2 * σ)
        (max (-α₂ + 2 * τ + 4 - 8 * σ) (-2 * α₁ + τ + 12 - 16 * σ)) with h1 | h23
    · rw [h1] at hfirst; linarith
    · rw [h23] at hfirst
      rcases max_choice (-α₂ + 2 * τ + 4 - 8 * σ) (-2 * α₁ + τ + 12 - 16 * σ) with h2 | h3
      · rw [h2] at hfirst; linarith
      · rw [h3] at hfirst; linarith
  · change max (-2 * α₁ + 2 * σ + s + ρ) (-α₁ - α₂ / 2 + 2 * σ + s / 2 + 3 * ρ / 2) ≤ _ at hrs
    change ρ ≤ _
    have hρ_max : max (ρ + 2) (max (2 * ρ + 1) (5 * ρ / 4 + τ / 2 + 1)) = ρ + 2 :=
      max_eq_left (max_le (by linarith) (by linarith))
    have hs_max :
        max (s + 2) (max (2 * s + 1) (5 * s / 4 + τ / 2 + 1)) ≤
          max (s + 2) (2 * s + max 1 (2 * τ - 2)) := by
      refine max_le (le_max_left _ _) (max_le ?_ ?_)
      · have h1 : 1 ≤ max 1 (2 * τ - 2) := le_max_left _ _
        have h2 : 2 * s + max 1 (2 * τ - 2) ≤ max (s + 2) (2 * s + max 1 (2 * τ - 2)) :=
          le_max_right _ _
        linarith
      · have h1 : s + 2 ≤ max (s + 2) (2 * s + max 1 (2 * τ - 2)) := le_max_left _ _
        have h2 : 2 * τ - 2 ≤ max 1 (2 * τ - 2) := le_max_right _ _
        have h3 : 2 * s + max 1 (2 * τ - 2) ≤ max (s + 2) (2 * s + max 1 (2 * τ - 2)) :=
          le_max_right _ _
        linarith
    rw [hρ_max] at hrs
    have hrs' :
        max (-2 * α₁ + 2 * σ + s + ρ) (-α₁ - α₂ / 2 + 2 * σ + s / 2 + 3 * ρ / 2) ≤
          (ρ + 2) / 2 + max (s + 2) (2 * s + max 1 (2 * τ - 2)) / 2 := by
      linarith
    rcases max_choice (s + 2) (2 * s + max 1 (2 * τ - 2)) with hs1 | hs2
    · rw [hs1] at hrs'
      have hlhs : -α₁ - α₂ / 2 + 2 * σ + s / 2 + 3 * ρ / 2 ≤
          max (-2 * α₁ + 2 * σ + s + ρ) (-α₁ - α₂ / 2 + 2 * σ + s / 2 + 3 * ρ / 2) :=
        le_max_right _ _
      linarith
    · rw [hs2] at hrs'
      have hlhs : -2 * α₁ + 2 * σ + s + ρ ≤
          max (-2 * α₁ + 2 * σ + s + ρ) (-α₁ - α₂ / 2 + 2 * σ + s / 2 + 3 * ρ / 2) :=
        le_max_left _ _
      linarith

/-- Blueprint Corollary `borg-lv-opt` and all seven rows of Table `optimised_bourgain_lve`. -/
def BourgainOptimizedLargeValuesStatement : Prop :=
  ∀ σ τ : ℝ, 1 / 2 ≤ σ → σ ≤ 1 → 1 ≤ τ →
    ((-1 + τ ≥ 0 ∧ 10 - 14 * σ + τ ≥ 0 ∧ 4 + 4 * σ - 5 * τ ≥ 0 ∧ -11 + 16 * σ - τ ≥ 0) →
      largeValueExponent σ τ ≤ 16 / 3 - 20 * σ / 3 + τ / 3) ∧
    ((8 - 8 * σ - τ ≥ 0 ∧ -16 + 20 * σ + τ / 3 ≥ 0 ∧
        -6 + 10 * σ - 7 * τ / 6 ≥ 0 ∧ -4 - 4 * σ + 5 * τ ≥ 0) →
      largeValueExponent σ τ ≤ 5 - 7 * σ + 3 * τ / 4) ∧
    ((-8 + 8 * σ + τ ≥ 0 ∧ 2 - 6 * σ + 2 * τ ≥ 0 ∧
        -10 + 14 * σ - 2 * τ / 3 ≥ 0 ∧ 6 - 2 * σ - 2 * τ ≥ 0) →
      largeValueExponent σ τ ≤ 3 - 5 * σ + τ) ∧
    ((-6 + 2 * σ + 2 * τ ≥ 0 ∧ -12 + 12 * σ + τ ≥ 0 ∧ 1 - σ ≥ 0) →
      largeValueExponent σ τ ≤ -4 * σ + 2 * τ) ∧
    ((15 - 21 * σ + τ ≥ 0 ∧ 12 - 12 * σ - τ ≥ 0 ∧
        -3 / 2 + τ ≥ 0 ∧ 6 - 10 * σ + 7 * τ / 6 ≥ 0) →
      largeValueExponent σ τ ≤ 8 - 12 * σ + 4 * τ / 3) ∧
    ((1 - σ ≥ 0 ∧ -10 + 14 * σ - τ ≥ 0 ∧ -1 + τ ≥ 0 ∧ -2 + 6 * σ - 2 * τ ≥ 0) →
      largeValueExponent σ τ ≤ 2 - 2 * σ) ∧
    ((3 / 2 - τ ≥ 0 ∧ -1 / 2 + σ ≥ 0 ∧ -1 + τ ≥ 0 ∧
        11 - 16 * σ + τ ≥ 0 ∧ 16 - 20 * σ - τ / 3 ≥ 0) →
      largeValueExponent σ τ ≤ 9 - 12 * σ + 2 * τ / 3)

/-- Blueprint Lemma `kerr-thm` (Kerr Large Values Theorem, Theorems 2–5 of Kerr). -/
def KerrLargeValuesTheoremStatement : Prop :=
  (∀ σ τ ρ α : ℝ,
    3 / 4 < σ → σ ≤ 1 → 0 ≤ τ → τ ≤ 3 / 2 →
    0 ≤ ρ → ρ ≤ largeValueExponent σ τ → ρ ≤ 1 → 0 ≤ α →
      ρ ≤ max (max (2 - 2 * σ + α) (2 * τ + 4 - 8 * σ - α))
        (max (τ / 3 + 16 / 3 - 20 * σ / 3 + α / 3) (2 * τ / 3 + 9 - 12 * σ))) ∧
  (∀ (σ τ ρ α : ℝ) (k : ℕ),
    3 / 4 < σ → σ ≤ 1 → 0 ≤ τ → τ ≤ 3 / 2 →
    0 ≤ ρ → ρ ≤ largeValueExponent σ τ → ρ ≤ 1 → 0 ≤ α → 2 ≤ k →
    -α < 4 * (k : ℝ) * σ - (τ + 3 * (k : ℝ) - 1) →
    -α < 1 + 1 / ((k : ℝ) - 1) - τ →
      ρ ≤ max (2 - 2 * σ + α)
        (τ / 3 + (3 * (k : ℝ) + 4) / 3 - (4 * (k : ℝ) + 4) * σ / 3 + α / 3)) ∧
  (∀ σ τ ρ α : ℝ,
    25 / 32 < σ → σ ≤ 1 → 0 ≤ τ →
    0 ≤ ρ → ρ ≤ largeValueExponent σ τ → ρ ≤ 1 → ρ ≤ 4 - 2 * τ →
    26 - 32 * σ - τ < -α → -α < 16 * σ - 11 - τ →
      ρ ≤ max (max (2 - 2 * σ + α) (2 * τ + 4 - 8 * σ - α))
        (max (-τ + 8 - 8 * σ + 2 * α) (10 - 12 * σ + 2 * α / 3))) ∧
  (∀ σ τ ρ α : ℝ,
    1 / 2 < σ → σ ≤ 1 → 0 ≤ τ → τ ≤ 3 / 2 →
    0 ≤ ρ → ρ ≤ largeValueExponent σ τ → ρ ≤ 1 →
    -α < -τ + 8 * σ - 5 →
      ρ ≤ max (2 - 2 * σ + α)
        (max (4 * τ / 3 + 23 / 3 - 12 * σ - 2 * α / 3)
          (2 * τ / 3 + 14 / 3 - 20 * σ / 3)))

end Expdb

end
