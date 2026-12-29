/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.BrunTitchmarsh.Definitions
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.GCDMonoid.Nat
public import Mathlib.Algebra.Ring.GeomSum
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Data.Nat.Squarefree
public import Mathlib.Data.Nat.Totient
public import Mathlib.NumberTheory.Divisors

/-!
# Selberg's quadratic sieve and asymptotic Brun–Titchmarsh bounds

This module proves Selberg's upper-bound quadratic sieve on arithmetic progressions and derives:

- `Expdb.primeCountingAP_sub_le_selberg`: explicit finite Selberg sieve upper bound on
  `π(x + y; q, a) - π(x; q, a)` for `0 ≤ x`, `0 ≤ y`, `1 ≤ q`, `gcd(a, q) = 1`, and sieve level
  `1 ≤ z`.
- `Expdb.eventually_primeCountingAP_sub_le`: uniform `(2 + ε) y / (φ(q) log(y / q))` upper bound
  for `y / q` sufficiently large.
- `Expdb.brun_titchmarsh_1929`: Titchmarsh's 1929 Brun–Titchmarsh theorem
  (blueprint Theorem `brun-titchmarsh-1929`).
-/

@[expose] public section

open Asymptotics Filter Finset Topology
open scoped BigOperators

noncomputable section

namespace Expdb

/-! ## General quadratic sieve expansion -/

/-- Pointwise square expansion of a divisor-sum sieve weight over `D` along `f : ℕ → ℕ`. -/
private theorem sq_sum_divisors_apply_eq (D : Finset ℕ) (w : ℕ → ℝ) (f : ℕ → ℕ) (m : ℕ) :
    (∑ d ∈ D with d ∣ f m, w d) ^ 2 =
      ∑ d₁ ∈ D, ∑ d₂ ∈ D, if Nat.lcm d₁ d₂ ∣ f m then w d₁ * w d₂ else 0 := by
  rw [Finset.sum_filter, sq, Finset.sum_mul]
  refine Finset.sum_congr rfl fun d₁ _ ↦ ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun d₂ _ ↦ ?_
  by_cases h1 : d₁ ∣ f m <;> by_cases h2 : d₂ ∣ f m
  · have hlcm : Nat.lcm d₁ d₂ ∣ f m := Nat.lcm_dvd h1 h2
    simp [h1, h2, hlcm]
  · have hlcm : ¬ Nat.lcm d₁ d₂ ∣ f m := fun h ↦ h2 ((Nat.dvd_lcm_right d₁ d₂).trans h)
    simp [h1, h2, hlcm]
  · have hlcm : ¬ Nat.lcm d₁ d₂ ∣ f m := fun h ↦ h1 ((Nat.dvd_lcm_left d₁ d₂).trans h)
    simp [h1, h2, hlcm]
  · have hlcm : ¬ Nat.lcm d₁ d₂ ∣ f m := fun h ↦ h1 ((Nat.dvd_lcm_left d₁ d₂).trans h)
    simp [h1, h2, hlcm]

/-- Selberg's quadratic sieve upper bound for sifting a finite set `A` by divisors `d ∈ D`
of `f m`. -/
theorem sifted_card_le_selberg_quadratic_apply (A D : Finset ℕ) (w : ℕ → ℝ) (f : ℕ → ℕ)
    (h1D : 1 ∈ D) (hw1 : w 1 = 1) :
    ((A.filter fun m ↦ ∀ d ∈ D, d ∣ f m → d = 1).card : ℝ) ≤
      ∑ d₁ ∈ D, ∑ d₂ ∈ D,
        w d₁ * w d₂ * ((A.filter fun m ↦ Nat.lcm d₁ d₂ ∣ f m).card : ℝ) := by
  let S := A.filter fun m ↦ ∀ d ∈ D, d ∣ f m → d = 1
  have hSub : S ⊆ A := Finset.filter_subset _ A
  have hOnS : ∀ m ∈ S, (∑ d ∈ D with d ∣ f m, w d) ^ 2 = 1 := by
    intro m hm
    have hmS := (Finset.mem_filter.mp hm).2
    have hF : D.filter (fun d ↦ d ∣ f m) = {1} := by
      ext d
      simp only [Finset.mem_filter, Finset.mem_singleton]
      exact ⟨fun ⟨hdD, hdf⟩ ↦ hmS d hdD hdf, fun hd1 ↦ ⟨hd1 ▸ h1D, hd1 ▸ one_dvd (f m)⟩⟩
    rw [hF, Finset.sum_singleton, hw1, one_pow]
  calc
    (S.card : ℝ) = ∑ _m ∈ S, (1 : ℝ) := by rw [Finset.sum_const, nsmul_eq_mul, mul_one]
    _ = ∑ m ∈ S, (∑ d ∈ D with d ∣ f m, w d) ^ 2 :=
      Finset.sum_congr rfl fun m hm ↦ (hOnS m hm).symm
    _ ≤ ∑ m ∈ A, (∑ d ∈ D with d ∣ f m, w d) ^ 2 :=
      Finset.sum_le_sum_of_subset_of_nonneg hSub fun _ _ _ ↦ sq_nonneg _
    _ = ∑ m ∈ A, ∑ d₁ ∈ D, ∑ d₂ ∈ D, if Nat.lcm d₁ d₂ ∣ f m then w d₁ * w d₂ else 0 :=
      Finset.sum_congr rfl fun m _ ↦ sq_sum_divisors_apply_eq D w f m
    _ = ∑ d₁ ∈ D, ∑ m ∈ A, ∑ d₂ ∈ D, if Nat.lcm d₁ d₂ ∣ f m then w d₁ * w d₂ else 0 :=
      Finset.sum_comm
    _ = ∑ d₁ ∈ D, ∑ d₂ ∈ D, ∑ m ∈ A, if Nat.lcm d₁ d₂ ∣ f m then w d₁ * w d₂ else 0 :=
      Finset.sum_congr rfl fun _ _ ↦ Finset.sum_comm
    _ = ∑ d₁ ∈ D, ∑ d₂ ∈ D,
          w d₁ * w d₂ * ((A.filter fun m ↦ Nat.lcm d₁ d₂ ∣ f m).card : ℝ) := by
      refine Finset.sum_congr rfl fun d₁ _ ↦ Finset.sum_congr rfl fun d₂ _ ↦ ?_
      rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul, mul_comm]

/-! ## Congruence counts on consecutive intervals -/

private theorem card_Ico_filter_dvd_ap_le_one (S L q a₀ : ℕ) {l : ℕ}
    (hLl : L ≤ l) (hcop : Nat.Coprime l q) :
    ((Finset.Ico S (S + L)).filter fun m ↦ l ∣ m * q + a₀).card ≤ 1 := by
  have haux : ∀ {m₁ m₂ : ℕ}, m₁ ∈ (Finset.Ico S (S + L)).filter (fun m ↦ l ∣ m * q + a₀) →
      m₂ ∈ (Finset.Ico S (S + L)).filter (fun m ↦ l ∣ m * q + a₀) → m₁ ≤ m₂ → m₁ = m₂ := by
    intro m₁ m₂ hm₁ hm₂ hle
    simp only [Finset.mem_filter, Finset.mem_Ico] at hm₁ hm₂
    rcases hm₂.2 with ⟨c₂, hc₂⟩
    rcases hm₁.2 with ⟨c₁, hc₁⟩
    have hdvd_sub : l ∣ (m₂ * q + a₀) - (m₁ * q + a₀) :=
      ⟨c₂ - c₁, by rw [hc₂, hc₁, ← Nat.mul_sub_left_distrib]⟩
    have hsub_eq : (m₂ * q + a₀) - (m₁ * q + a₀) = (m₂ - m₁) * q := by
      rw [Nat.add_sub_add_right, ← Nat.sub_mul]
    rw [hsub_eq] at hdvd_sub
    have hdvd_diff : l ∣ m₂ - m₁ := hcop.dvd_of_dvd_mul_right hdvd_sub
    have hlt : m₂ - m₁ < l := by omega
    have hzero : m₂ - m₁ = 0 := Nat.eq_zero_of_dvd_of_lt hdvd_diff hlt
    omega
  refine Finset.card_le_one.mpr fun m₁ hm₁ m₂ hm₂ ↦ ?_
  rcases le_total m₁ m₂ with hle | hle
  · exact haux hm₁ hm₂ hle
  · exact (haux hm₂ hm₁ hle).symm

private theorem card_Ico_filter_dvd_ap_eq_one (S q a₀ : ℕ) {l : ℕ}
    (hl : 0 < l) (hcop : Nat.Coprime l q) :
    ((Finset.Ico S (S + l)).filter fun m ↦ l ∣ m * q + a₀).card = 1 := by
  have hle1 := card_Ico_filter_dvd_ap_le_one S l q a₀ le_rfl hcop
  let g : ℕ → ℕ := fun m ↦ (m * q + a₀) % l
  have hinj_le : ∀ {m₁ m₂ : ℕ}, m₁ ∈ Finset.Ico S (S + l) → m₂ ∈ Finset.Ico S (S + l) →
      g m₁ = g m₂ → m₁ ≤ m₂ → m₁ = m₂ := by
    intro m₁ m₂ hm₁ hm₂ hgm hle
    simp only [Finset.mem_Ico] at hm₁ hm₂
    have h1 := Nat.div_add_mod (m₁ * q + a₀) l
    have h2 := Nat.div_add_mod (m₂ * q + a₀) l
    have hdiv_le : (m₁ * q + a₀) / l ≤ (m₂ * q + a₀) / l :=
      Nat.div_le_div_right (Nat.add_le_add_right (Nat.mul_le_mul_right q hle) a₀)
    have hsub : (m₂ * q + a₀) - (m₁ * q + a₀) =
        l * ((m₂ * q + a₀) / l - (m₁ * q + a₀) / l) := by
      rw [Nat.mul_sub_left_distrib]
      dsimp [g] at hgm
      omega
    have hdvd : l ∣ (m₂ - m₁) * q := by
      rw [Nat.add_sub_add_right, ← Nat.sub_mul] at hsub
      exact ⟨(m₂ * q + a₀) / l - (m₁ * q + a₀) / l, hsub⟩
    have hzero : m₂ - m₁ = 0 :=
      Nat.eq_zero_of_dvd_of_lt (hcop.dvd_of_dvd_mul_right hdvd) (by omega)
    omega
  have hinj : ∀ m₁ ∈ Finset.Ico S (S + l), ∀ m₂ ∈ Finset.Ico S (S + l), g m₁ = g m₂ → m₁ = m₂ := by
    intro m₁ hm₁ m₂ hm₂ hgm
    rcases le_total m₁ m₂ with hle | hle
    · exact hinj_le hm₁ hm₂ hgm hle
    · exact (hinj_le hm₂ hm₁ hgm.symm hle).symm
  have himg_sub : (Finset.Ico S (S + l)).image g ⊆ Finset.range l := by
    intro r hr
    rcases Finset.mem_image.mp hr with ⟨m, -, rfl⟩
    exact Finset.mem_range.mpr (Nat.mod_lt _ hl)
  have himg_card : ((Finset.Ico S (S + l)).image g).card = l := by
    rw [Finset.card_image_of_injOn hinj, Nat.card_Ico]
    omega
  have himg_eq : (Finset.Ico S (S + l)).image g = Finset.range l :=
    Finset.eq_of_subset_of_card_le himg_sub (by rw [himg_card, Finset.card_range])
  have h0 : 0 ∈ (Finset.Ico S (S + l)).image g := by
    rw [himg_eq]
    exact Finset.mem_range.mpr hl
  rcases Finset.mem_image.mp h0 with ⟨m, hmIco, hm0⟩
  have hpos : 0 < ((Finset.Ico S (S + l)).filter fun m ↦ l ∣ m * q + a₀).card :=
    Finset.card_pos.mpr ⟨m, Finset.mem_filter.mpr ⟨hmIco, Nat.dvd_of_mod_eq_zero hm0⟩⟩
  omega

private theorem card_Ico_filter_dvd_ap_bounds_aux (M₀ q a₀ : ℕ) {l R : ℕ}
    (hl : 0 < l) (hRl : R ≤ l) (hcop : Nat.Coprime l q) :
    ∀ K : ℕ,
      K ≤ ((Finset.Ico M₀ (M₀ + (K * l + R))).filter fun m ↦ l ∣ m * q + a₀).card ∧
      ((Finset.Ico M₀ (M₀ + (K * l + R))).filter fun m ↦ l ∣ m * q + a₀).card ≤ K + 1
  | 0 => by
      simp only [zero_mul, zero_add, Nat.zero_le, true_and]
      exact card_Ico_filter_dvd_ap_le_one M₀ R q a₀ hRl hcop
  | K + 1 => by
      obtain ⟨hlo, hhi⟩ := card_Ico_filter_dvd_ap_bounds_aux M₀ q a₀ hl hRl hcop K
      let E : ℕ := M₀ + (K * l + R)
      change K ≤ ((Finset.Ico M₀ E).filter fun m ↦ l ∣ m * q + a₀).card at hlo
      change ((Finset.Ico M₀ E).filter fun m ↦ l ∣ m * q + a₀).card ≤ K + 1 at hhi
      have hend : M₀ + ((K + 1) * l + R) = E + l := by dsimp [E]; ring
      rw [hend]
      have hunion : Finset.Ico M₀ (E + l) = Finset.Ico M₀ E ∪ Finset.Ico E (E + l) := by
        ext m
        simp only [Finset.mem_union, Finset.mem_Ico]
        dsimp [E]
        omega
      have hdisj : Disjoint (Finset.Ico M₀ E) (Finset.Ico E (E + l)) := by
        rw [Finset.disjoint_left]
        intro m hm1 hm2
        simp only [Finset.mem_Ico] at hm1 hm2
        omega
      rw [hunion, Finset.filter_union,
        Finset.card_union_of_disjoint (Finset.disjoint_filter_filter hdisj),
        card_Ico_filter_dvd_ap_eq_one E q a₀ hl hcop]
      exact ⟨by omega, by omega⟩

private theorem abs_card_Ico_filter_dvd_ap_sub_le_one (M₀ N q a₀ : ℕ) {l : ℕ}
    (hl : 0 < l) (hcop : Nat.Coprime l q) :
    |(((Finset.Ico M₀ (M₀ + N)).filter fun m ↦ l ∣ m * q + a₀).card : ℝ) -
        (N : ℝ) / (l : ℝ)| ≤ 1 := by
  have hRl : N % l ≤ l := (Nat.mod_lt N hl).le
  obtain ⟨hlo, hhi⟩ := card_Ico_filter_dvd_ap_bounds_aux M₀ q a₀ hl hRl hcop (N / l)
  have hN_eq : (N / l) * l + N % l = N := by
    rw [mul_comm]
    exact Nat.div_add_mod N l
  rw [hN_eq] at hlo hhi
  have hl_pos_R : (0 : ℝ) < (l : ℝ) := Nat.cast_pos.mpr hl
  have hdiv_lo : ((N / l : ℕ) : ℝ) ≤ (N : ℝ) / (l : ℝ) := by
    rw [le_div_iff₀ hl_pos_R]
    exact_mod_cast Nat.div_mul_le_self N l
  have hdiv_hi : (N : ℝ) / (l : ℝ) ≤ ((N / l : ℕ) : ℝ) + 1 := by
    rw [div_le_iff₀ hl_pos_R]
    have hlt : N < (N / l + 1) * l := by
      rw [add_mul, one_mul, mul_comm (N / l) l]
      have hmod := Nat.mod_lt N hl
      have hdm := Nat.div_add_mod N l
      omega
    exact_mod_cast hlt.le
  have hcard_lo : ((N / l : ℕ) : ℝ) ≤
      (((Finset.Ico M₀ (M₀ + N)).filter fun m ↦ l ∣ m * q + a₀).card : ℝ) := by
    exact_mod_cast hlo
  have hcard_hi : (((Finset.Ico M₀ (M₀ + N)).filter fun m ↦ l ∣ m * q + a₀).card : ℝ) ≤
      ((N / l : ℕ) : ℝ) + 1 := by
    exact_mod_cast hhi
  rw [abs_le]
  exact ⟨by linarith, by linarith⟩

/-! ## Squarefree totient identities and harmonic lower bound -/

private theorem coprime_div_gcd_of_pos_right (a : ℕ) {b : ℕ} (hb : 0 < b) :
    Nat.Coprime (a / Nat.gcd a b) (b / Nat.gcd a b) := by
  let g := Nat.gcd a b
  have hg_pos : 0 < g := Nat.gcd_pos_of_pos_right a hb
  let d := Nat.gcd (a / g) (b / g)
  have hda : d * g ∣ a := by
    have h1 : d * g ∣ (a / g) * g := Nat.mul_dvd_mul_right (Nat.gcd_dvd_left _ _) g
    rwa [Nat.div_mul_cancel (Nat.gcd_dvd_left a b)] at h1
  have hdb : d * g ∣ b := by
    have h1 : d * g ∣ (b / g) * g := Nat.mul_dvd_mul_right (Nat.gcd_dvd_right _ _) g
    rwa [Nat.div_mul_cancel (Nat.gcd_dvd_right a b)] at h1
  have hdg : d * g ∣ 1 * g := by
    rw [one_mul]
    exact Nat.dvd_gcd hda hdb
  have hd_le1 : d ≤ 1 := Nat.le_of_dvd Nat.one_pos ((Nat.mul_dvd_mul_iff_right hg_pos).mp hdg)
  have hd_pos : 0 < d :=
    Nat.gcd_pos_of_pos_right _ (Nat.div_pos (Nat.le_of_dvd hb (Nat.gcd_dvd_right a b)) hg_pos)
  change d = 1
  omega

private def maxPrimePowExp (p n : ℕ) : ℕ :=
  if h : 1 < p ∧ 0 < n ∧ p ∣ n then 1 + maxPrimePowExp p (n / p) else 0
termination_by n
decreasing_by
  exact Nat.div_lt_self h.2.1 h.1

private theorem maxPrimePowExp_spec {p : ℕ} (hp : Nat.Prime p) :
    ∀ n : ℕ, 0 < n →
      p ^ maxPrimePowExp p n ∣ n ∧ ¬ p ∣ (n / p ^ maxPrimePowExp p n) := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn
    rw [maxPrimePowExp]
    by_cases hcond : 1 < p ∧ 0 < n ∧ p ∣ n
    · rw [dite_eq_left hcond]
      have hpn : p ∣ n := hcond.2.2
      have hlt : n / p < n := Nat.div_lt_self hn hp.one_lt
      have hn'_pos : 0 < n / p := Nat.div_pos (Nat.le_of_dvd hn hpn) hp.pos
      obtain ⟨hdvd', hndvd'⟩ := ih (n / p) hlt hn'_pos
      refine ⟨?_, ?_⟩
      · have hmul_dvd : p * p ^ maxPrimePowExp p (n / p) ∣ n := by
          have h1 : p * p ^ maxPrimePowExp p (n / p) ∣ p * (n / p) :=
            Nat.mul_dvd_mul_left p hdvd'
          rwa [Nat.mul_div_cancel' hpn] at h1
        rw [pow_add, pow_one]
        exact hmul_dvd
      · rw [pow_add, pow_one, ← Nat.div_div_eq_div_mul]
        exact hndvd'
    · rw [dite_eq_right hcond, pow_zero, Nat.div_one]
      refine ⟨one_dvd n, fun hpn ↦ hcond ⟨hp.one_lt, hn, hpn⟩⟩

private theorem sum_totient_prime_pow {p : ℕ} (hp : Nat.Prime p) :
    ∀ e : ℕ, (∑ k ∈ (p ^ e).divisors, Nat.totient k) = p ^ e
  | 0 => by simp
  | e + 1 => by
      have ih := sum_totient_prime_pow hp e
      rw [Nat.divisors_prime_pow hp, Finset.sum_map] at ih ⊢
      rw [Finset.sum_range_succ, ih, Function.Embedding.coeFn_mk,
        Nat.totient_prime_pow hp (Nat.succ_pos e)]
      simp only [Nat.succ_sub_one]
      have hp1 : 1 ≤ p := hp.one_lt.le
      calc
        p ^ e + p ^ e * (p - 1) = p ^ e * (1 + (p - 1)) := by ring
        _ = p ^ e * p := by rw [Nat.add_sub_of_le hp1]
        _ = p ^ (e + 1) := by rw [pow_succ]

private theorem sum_totient_divisors_eq :
    ∀ n : ℕ, 0 < n → (∑ d ∈ n.divisors, Nat.totient d) = n := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn
    by_cases hn1 : n = 1
    · subst hn1; simp
    · let p := n.minFac
      have hp : Nat.Prime p := Nat.minFac_prime hn1
      have hpn : p ∣ n := Nat.minFac_dvd n
      let e := maxPrimePowExp p n
      obtain ⟨hpe_dvd, hnot_p⟩ := maxPrimePowExp_spec hp n hn
      have he_pos : 1 ≤ e := by
        dsimp [e]
        rw [maxPrimePowExp, dite_eq_left ⟨hp.one_lt, hn, hpn⟩]
        omega
      let m := n / p ^ e
      have hn_eq : p ^ e * m = n := Nat.mul_div_cancel' hpe_dvd
      have hm_pos : 0 < m := Nat.div_pos (Nat.le_of_dvd hn hpe_dvd) (pow_pos hp.pos e)
      have hm_lt : m < n := by
        have hpe_gt1 : 1 < p ^ e := one_lt_pow₀ hp.one_lt (by omega)
        exact Nat.div_lt_self hn hpe_gt1
      have hcop : Nat.Coprime (p ^ e) m := (hp.coprime_iff_not_dvd.mpr hnot_p).pow_left e
      have hbij : (∑ d ∈ (p ^ e * m).divisors, Nat.totient d) =
          (∑ a ∈ (p ^ e).divisors, Nat.totient a) * (∑ b ∈ m.divisors, Nat.totient b) := by
        rw [Finset.sum_mul_sum, ← Finset.sum_product']
        refine Finset.sum_bij (fun d _ ↦ (Nat.gcd d (p ^ e), d / Nat.gcd d (p ^ e)))
          ?_ ?_ ?_ ?_
        · intro d hd
          have hdd : d ∣ p ^ e * m := Nat.dvd_of_mem_divisors hd
          have h1 : Nat.gcd d (p ^ e) ∈ (p ^ e).divisors :=
            Nat.mem_divisors.mpr ⟨Nat.gcd_dvd_right d (p ^ e), pow_ne_zero e hp.ne_zero⟩
          have ha_dvd : Nat.gcd d (p ^ e) ∣ d := Nat.gcd_dvd_left d (p ^ e)
          have hcop_rem : Nat.Coprime (d / Nat.gcd d (p ^ e)) (p ^ e / Nat.gcd d (p ^ e)) :=
            coprime_div_gcd_of_pos_right d (pow_pos hp.pos e)
          have hmul_dvd : (d / Nat.gcd d (p ^ e)) ∣ (p ^ e / Nat.gcd d (p ^ e)) * m := by
            have hrew : Nat.gcd d (p ^ e) * ((p ^ e / Nat.gcd d (p ^ e)) * m) = p ^ e * m := by
              rw [← mul_assoc, Nat.mul_div_cancel' (Nat.gcd_dvd_right d (p ^ e))]
            have hrew2 : Nat.gcd d (p ^ e) * (d / Nat.gcd d (p ^ e)) = d :=
              Nat.mul_div_cancel' ha_dvd
            rw [← hrew2, ← hrew] at hdd
            exact (Nat.mul_dvd_mul_iff_left
              (Nat.gcd_pos_of_pos_right d (pow_pos hp.pos e))).mp hdd
          have hb_dvd : d / Nat.gcd d (p ^ e) ∣ m := hcop_rem.dvd_of_dvd_mul_left hmul_dvd
          exact Finset.mem_product.mpr ⟨h1, Nat.mem_divisors.mpr ⟨hb_dvd, hm_pos.ne'⟩⟩
        · intro d₁ _ d₂ _ heq
          simp only [Prod.mk.injEq] at heq
          have h1 := Nat.mul_div_cancel' (Nat.gcd_dvd_left d₁ (p ^ e))
          have h2 := Nat.mul_div_cancel' (Nat.gcd_dvd_left d₂ (p ^ e))
          rw [← h1, heq.2, heq.1, h2]
        · rintro ⟨a, b⟩ hab
          rcases Finset.mem_product.mp hab with ⟨ha, hb⟩
          have had : a ∣ p ^ e := Nat.dvd_of_mem_divisors ha
          have hbd : b ∣ m := Nat.dvd_of_mem_divisors hb
          have ha_pos : 0 < a := Nat.pos_of_mem_divisors ha
          have hcop_bp : Nat.Coprime b (p ^ e) := (hcop.coprime_dvd_right hbd).symm
          have hgcd_ab : Nat.gcd (a * b) (p ^ e) = a := by
            obtain ⟨c, hc⟩ := had
            have hcop_bc : Nat.Coprime b c := hcop_bp.coprime_dvd_right ⟨a, by rw [mul_comm, hc]⟩
            calc
              Nat.gcd (a * b) (p ^ e) = Nat.gcd (a * b) (a * c) := by rw [hc]
              _ = a * Nat.gcd b c := Nat.gcd_mul_left a b c
              _ = a := by rw [hcop_bc.gcd_eq_one, mul_one]
          refine ⟨a * b, Nat.mem_divisors.mpr ⟨Nat.mul_dvd_mul had hbd,
            mul_ne_zero (pow_ne_zero e hp.ne_zero) hm_pos.ne'⟩, ?_⟩
          simp only [Prod.mk.injEq]
          exact ⟨hgcd_ab, by rw [hgcd_ab, Nat.mul_div_cancel_left b ha_pos]⟩
        · intro d hd
          have hdd : d ∣ p ^ e * m := Nat.dvd_of_mem_divisors hd
          have ha_dvd_d : Nat.gcd d (p ^ e) ∣ d := Nat.gcd_dvd_left d (p ^ e)
          have ha_dvd_pe : Nat.gcd d (p ^ e) ∣ p ^ e := Nat.gcd_dvd_right d (p ^ e)
          have hcop_rem : Nat.Coprime (d / Nat.gcd d (p ^ e)) (p ^ e / Nat.gcd d (p ^ e)) :=
            coprime_div_gcd_of_pos_right d (pow_pos hp.pos e)
          have hmul_dvd : (d / Nat.gcd d (p ^ e)) ∣ (p ^ e / Nat.gcd d (p ^ e)) * m := by
            have hrew : Nat.gcd d (p ^ e) * ((p ^ e / Nat.gcd d (p ^ e)) * m) = p ^ e * m := by
              rw [← mul_assoc, Nat.mul_div_cancel' ha_dvd_pe]
            have hrew2 : Nat.gcd d (p ^ e) * (d / Nat.gcd d (p ^ e)) = d :=
              Nat.mul_div_cancel' ha_dvd_d
            rw [← hrew2, ← hrew] at hdd
            exact (Nat.mul_dvd_mul_iff_left
              (Nat.gcd_pos_of_pos_right d (pow_pos hp.pos e))).mp hdd
          have hb_dvd_m : d / Nat.gcd d (p ^ e) ∣ m := hcop_rem.dvd_of_dvd_mul_left hmul_dvd
          have hcop_ab : Nat.Coprime (Nat.gcd d (p ^ e)) (d / Nat.gcd d (p ^ e)) :=
            (hcop.coprime_dvd_left ha_dvd_pe).coprime_dvd_right hb_dvd_m
          conv_lhs => rw [← Nat.mul_div_cancel' ha_dvd_d]
          exact Nat.totient_mul hcop_ab
      rw [← hn_eq, hbij, sum_totient_prime_pow hp e, ih m hm_lt hm_pos]

private theorem totient_mul_prime_of_dvd {p n : ℕ} (hp : Nat.Prime p) (hpn : p ∣ n) :
    Nat.totient (p * n) = p * Nat.totient n := by
  by_cases hn0 : n = 0
  · subst hn0; simp
  · have hn_pos : 0 < n := Nat.pos_of_ne_zero hn0
    let e := maxPrimePowExp p n
    obtain ⟨hpe_dvd, hnot_p⟩ := maxPrimePowExp_spec hp n hn_pos
    have he_pos : 1 ≤ e := by
      dsimp [e]
      rw [maxPrimePowExp, dite_eq_left ⟨hp.one_lt, hn_pos, hpn⟩]
      omega
    let m := n / p ^ e
    have hn_eq : p ^ e * m = n := Nat.mul_div_cancel' hpe_dvd
    have hcop : Nat.Coprime (p ^ e) m := (hp.coprime_iff_not_dvd.mpr hnot_p).pow_left e
    have hcop1 : Nat.Coprime (p ^ (e + 1)) m :=
      (hp.coprime_iff_not_dvd.mpr hnot_p).pow_left (e + 1)
    have hpn_eq : p * n = p ^ (e + 1) * m := by
      rw [← hn_eq, pow_succ', mul_assoc]
    rw [hpn_eq, Nat.totient_mul hcop1, ← hn_eq, Nat.totient_mul hcop,
      Nat.totient_prime_pow hp (Nat.succ_pos e), Nat.totient_prime_pow hp he_pos]
    simp only [Nat.succ_sub_one]
    have he1 : e = (e - 1) + 1 := (Nat.sub_add_cancel he_pos).symm
    conv_lhs => rw [he1, pow_succ']
    ring

private theorem log_le_mul_rpow_of_ge_sieve {α c x : ℝ} (hα : 0 < α) (hc : 0 < c)
    (hx1 : 1 ≤ x) (hx_big : (2 / (α * c)) ^ (2 / α) ≤ x) :
    Real.log x ≤ c * x ^ α := by
  have hx_pos : 0 < x := zero_lt_one.trans_le hx1
  have hhalf : 0 < α / 2 := half_pos hα
  have h1 : Real.log x * (α / 2) + 1 ≤ x ^ (α / 2) := by
    rw [Real.rpow_def_of_pos hx_pos]
    exact Real.add_one_le_exp (Real.log x * (α / 2))
  have hmul1 : α * Real.log x ≤ 2 * x ^ (α / 2) := by linarith
  have hpow_ge : 2 / (α * c) ≤ x ^ (α / 2) := by
    calc
      2 / (α * c) = ((2 / (α * c)) ^ (2 / α)) ^ (α / 2) := by
        rw [← Real.rpow_mul (by positivity),
          show (2 / α) * (α / 2) = 1 by field_simp [hα.ne'], Real.rpow_one]
      _ ≤ x ^ (α / 2) := Real.rpow_le_rpow (by positivity) hx_big hhalf.le
  have hmul2 : 2 ≤ (α * c) * x ^ (α / 2) := by
    linarith [(div_le_iff₀ (mul_pos hα hc)).mp hpow_ge]
  have hxα : x ^ (α / 2) * x ^ (α / 2) = x ^ α := by
    rw [← Real.rpow_add hx_pos]
    congr 1
    ring
  have hprod : α * Real.log x ≤ α * (c * x ^ α) := by
    calc
      α * Real.log x ≤ 2 * x ^ (α / 2) := hmul1
      _ ≤ ((α * c) * x ^ (α / 2)) * x ^ (α / 2) :=
        mul_le_mul_of_nonneg_right hmul2 (Real.rpow_nonneg hx_pos.le _)
      _ = (α * c) * (x ^ (α / 2) * x ^ (α / 2)) := by ring
      _ = α * (c * x ^ α) := by rw [hxα]; ring
  exact le_of_mul_le_mul_left hprod hα

private theorem coprime_div_of_squarefree {d e : ℕ} (hd : Squarefree d) (he : e ∣ d) :
    Nat.Coprime e (d / e) := by
  let g := Nat.gcd e (d / e)
  have hgg : g * g ∣ d := by
    have hmul : g * g ∣ e * (d / e) :=
      Nat.mul_dvd_mul (Nat.gcd_dvd_left e (d / e)) (Nat.gcd_dvd_right e (d / e))
    rwa [Nat.mul_div_cancel' he] at hmul
  exact Nat.isUnit_iff.mp (hd g hgg)

private theorem sum_inv_totient_divisors_of_squarefree {d : ℕ} (hd0 : 0 < d) (hd : Squarefree d) :
    (∑ e ∈ d.divisors, (1 : ℝ) / (Nat.totient e : ℝ)) = (d : ℝ) / (Nat.totient d : ℝ) := by
  have hφd_pos : (0 : ℝ) < (Nat.totient d : ℝ) := Nat.cast_pos.mpr (Nat.totient_pos.mpr hd0)
  rw [eq_div_iff hφd_pos.ne', Finset.sum_mul]
  have hterm : ∀ e ∈ d.divisors,
      (1 : ℝ) / (Nat.totient e : ℝ) * (Nat.totient d : ℝ) = (Nat.totient (d / e) : ℝ) := by
    intro e he
    have hed : e ∣ d := Nat.dvd_of_mem_divisors he
    have he0 : 0 < e := Nat.pos_of_mem_divisors he
    have hφe_pos : (0 : ℝ) < (Nat.totient e : ℝ) := Nat.cast_pos.mpr (Nat.totient_pos.mpr he0)
    have hmul : Nat.totient d = Nat.totient e * Nat.totient (d / e) := by
      conv_lhs => rw [← Nat.mul_div_cancel' hed]
      exact Nat.totient_mul (coprime_div_of_squarefree hd hed)
    rw [hmul, Nat.cast_mul]
    field_simp [hφe_pos.ne']
  rw [Finset.sum_congr rfl hterm]
  have hbij : (∑ e ∈ d.divisors, (Nat.totient (d / e) : ℝ)) =
      ∑ c ∈ d.divisors, (Nat.totient c : ℝ) := by
    refine Finset.sum_bij (fun e _ ↦ d / e) ?_ ?_ ?_ ?_
    · intro e he
      exact Nat.mem_divisors.mpr ⟨Nat.div_dvd_of_dvd (Nat.dvd_of_mem_divisors he), hd0.ne'⟩
    · intro e₁ he₁ e₂ he₂ heq
      have h1 := Nat.div_div_self (Nat.dvd_of_mem_divisors he₁) hd0.ne'
      have h2 := Nat.div_div_self (Nat.dvd_of_mem_divisors he₂) hd0.ne'
      rw [← h1, heq, h2]
    · intro c hc
      refine ⟨d / c,
        Nat.mem_divisors.mpr ⟨Nat.div_dvd_of_dvd (Nat.dvd_of_mem_divisors hc), hd0.ne'⟩, ?_⟩
      exact Nat.div_div_self (Nat.dvd_of_mem_divisors hc) hd0.ne'
    · intro _ _; rfl
  rw [hbij]
  exact_mod_cast sum_totient_divisors_eq d hd0

/-- Recursive squarefree radical of a positive natural number. -/
private def natRad (m : ℕ) : ℕ :=
  if m ≤ 1 then 1
  else
    let p := m.minFac
    let r := natRad (m / p)
    if p ∣ r then r else p * r
termination_by m
decreasing_by
  exact Nat.div_lt_self (by omega) (Nat.minFac_prime (by omega)).one_lt

private theorem squarefree_mul_prime {p r : ℕ} (hp : Nat.Prime p) (hr : Squarefree r)
    (hpr : ¬ p ∣ r) : Squarefree (p * r) := by
  intro d hd
  by_contra hnu
  have hd_ne1 : d ≠ 1 := fun h1 ↦ hnu (h1 ▸ isUnit_one)
  have hq : Nat.Prime d.minFac := Nat.minFac_prime hd_ne1
  have hqd : d.minFac ∣ d := Nat.minFac_dvd d
  have hqq : d.minFac * d.minFac ∣ p * r := (Nat.mul_dvd_mul hqd hqd).trans hd
  rcases hq.dvd_mul.mp ((dvd_mul_right d.minFac d.minFac).trans hqq) with hqp | hqr
  · have heq : d.minFac = p := ((hp.dvd_iff_eq hq.ne_one).mp hqp).symm
    rw [heq] at hqq
    have : p ∣ r := (Nat.mul_dvd_mul_iff_left hp.pos).mp hqq
    exact hpr this
  · have hcop : Nat.Coprime (d.minFac * d.minFac) p := by
      have hcp : Nat.Coprime d.minFac p :=
        hq.coprime_iff_not_dvd.mpr fun hdiv ↦ by
          have heq : d.minFac = p := ((hp.dvd_iff_eq hq.ne_one).mp hdiv).symm
          exact hpr (heq ▸ hqr)
      exact hcp.mul_left hcp
    exact hq.ne_one (Nat.isUnit_iff.mp (hr d.minFac (hcop.dvd_of_dvd_mul_left hqq)))

private theorem natRad_spec :
    ∀ m : ℕ, 1 ≤ m →
      1 ≤ natRad m ∧ natRad m ∣ m ∧ Squarefree (natRad m) ∧
      ∀ q : ℕ, Nat.Prime q → (q ∣ natRad m ↔ q ∣ m) := by
  intro m
  induction m using Nat.strong_induction_on with
  | ind m ih =>
    intro hm1
    by_cases hm_le : m ≤ 1
    · have hm_eq : m = 1 := by omega
      subst hm_eq
      rw [natRad]
      simp
    · let p := m.minFac
      have hp : Nat.Prime p := Nat.minFac_prime (by omega)
      have hpm : p ∣ m := Nat.minFac_dvd m
      have hlt : m / p < m := Nat.div_lt_self (by omega) hp.one_lt
      have hm'_pos : 1 ≤ m / p := Nat.div_pos (Nat.le_of_dvd (by omega) hpm) hp.pos
      obtain ⟨hr1, hr_dvd, hr_sq, hr_primes⟩ := ih (m / p) hlt hm'_pos
      have hm_eq : p * (m / p) = m := Nat.mul_div_cancel' hpm
      have hqm_iff : ∀ q : ℕ, Nat.Prime q → (q ∣ m ↔ q ∣ p ∨ q ∣ m / p) := by
        intro q hq
        conv_lhs => rw [← hm_eq]
        exact hq.dvd_mul
      rw [natRad, ite_eq_right hm_le]
      dsimp only
      by_cases hpr : p ∣ natRad (m / p)
      · rw [ite_eq_left hpr]
        refine ⟨hr1, hr_dvd.trans ⟨p, by rw [mul_comm, hm_eq]⟩, hr_sq, fun q hq ↦ ?_⟩
        rw [hqm_iff q hq, ← hr_primes q hq]
        constructor
        · exact Or.inr
        · rintro (hqp | hqr)
          · have heq : q = p := ((hp.dvd_iff_eq hq.ne_one).mp hqp).symm
            exact heq ▸ hpr
          · exact hqr
      · rw [ite_eq_right hpr]
        have hp_pos : 1 ≤ p := hp.one_lt.le
        have hmul_dvd_m : p * natRad (m / p) ∣ m := by
          have h1 : p * natRad (m / p) ∣ p * (m / p) := Nat.mul_dvd_mul_left p hr_dvd
          rwa [hm_eq] at h1
        refine ⟨Nat.mul_pos hp_pos hr1, hmul_dvd_m, squarefree_mul_prime hp hr_sq hpr,
          fun q hq ↦ ?_⟩
        rw [hqm_iff q hq, hq.dvd_mul, hr_primes q hq]

private theorem dvd_pow_of_prime_dvd {n : ℕ} :
    ∀ j k : ℕ, 1 ≤ k → k ≤ j + 1 → (∀ q : ℕ, Nat.Prime q → q ∣ k → q ∣ n) → k ∣ n ^ j
  | 0, k, hk1, hkj, _ => by
      have hk_eq : k = 1 := by omega
      rw [hk_eq, pow_zero]
  | j + 1, k, hk1, hkj, hprimes => by
      by_cases hk_eq1 : k = 1
      · rw [hk_eq1]
        exact one_dvd _
      · let p := k.minFac
        have hp : Nat.Prime p := Nat.minFac_prime hk_eq1
        have hpk : p ∣ k := Nat.minFac_dvd k
        have hpn : p ∣ n := hprimes p hp hpk
        have hk'_pos : 1 ≤ k / p := Nat.div_pos (Nat.le_of_dvd (by omega) hpk) hp.pos
        have _hk'_lt : k / p < k := Nat.div_lt_self (by omega) hp.one_lt
        have hk'_primes : ∀ q : ℕ, Nat.Prime q → q ∣ k / p → q ∣ n := fun q hq hqkp ↦
          hprimes q hq (hqkp.trans ⟨p, by rw [mul_comm, Nat.mul_div_cancel' hpk]⟩)
        have ih := dvd_pow_of_prime_dvd j (k / p) hk'_pos (by omega) hk'_primes
        rw [← Nat.mul_div_cancel' hpk, pow_succ']
        exact Nat.mul_dvd_mul hpn ih

private theorem sum_inv_divisors_pow_le_of_squarefree (z : ℕ) :
    ∀ n : ℕ, 1 ≤ n → Squarefree n →
      (∑ k ∈ (n ^ z).divisors, (1 : ℝ) / (k : ℝ)) ≤ (n : ℝ) / (Nat.totient n : ℝ) := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn1 hsq
    by_cases hn_eq1 : n = 1
    · subst hn_eq1
      simp
    · let p := n.minFac
      have hp : Nat.Prime p := Nat.minFac_prime hn_eq1
      have hpn : p ∣ n := Nat.minFac_dvd n
      let n' := n / p
      have hn_eq : p * n' = n := Nat.mul_div_cancel' hpn
      have hn'_lt : n' < n := Nat.div_lt_self (by omega) hp.one_lt
      have hn'_pos : 1 ≤ n' := Nat.div_pos (Nat.le_of_dvd (by omega) hpn) hp.pos
      have hn'_sq : Squarefree n' := hsq.squarefree_of_dvd ⟨p, by rw [mul_comm, hn_eq]⟩
      have hnot_pn' : ¬ p ∣ n' := fun hdiv ↦ by
        have hpp : p * p ∣ n := by
          rw [← hn_eq]
          exact Nat.mul_dvd_mul_left p hdiv
        exact hp.ne_one (Nat.isUnit_iff.mp (hsq p hpp))
      have hcop : Nat.Coprime p n' := hp.coprime_iff_not_dvd.mpr hnot_pn'
      have hcop_pow : Nat.Coprime (p ^ z) (n' ^ z) := hcop.pow z z
      have hpow_eq : n ^ z = p ^ z * n' ^ z := by rw [← hn_eq, mul_pow]
      -- Every divisor of (p^z * n'^z) factors uniquely as a * b with a ∣ p^z and b ∣ n'^z
      have hprod_sum :
          (∑ k ∈ (p ^ z * n' ^ z).divisors, (1 : ℝ) / (k : ℝ)) =
            (∑ a ∈ (p ^ z).divisors, (1 : ℝ) / (a : ℝ)) *
              (∑ b ∈ (n' ^ z).divisors, (1 : ℝ) / (b : ℝ)) := by
        rw [Finset.sum_mul_sum, ← Finset.sum_product']
        refine Finset.sum_bij (fun k _ ↦ (Nat.gcd k (p ^ z), k / Nat.gcd k (p ^ z)))
          ?_ ?_ ?_ ?_
        · intro k hk
          have hkd : k ∣ p ^ z * n' ^ z := Nat.dvd_of_mem_divisors hk
          have h1 : Nat.gcd k (p ^ z) ∈ (p ^ z).divisors :=
            Nat.mem_divisors.mpr ⟨Nat.gcd_dvd_right k (p ^ z), pow_ne_zero z hp.ne_zero⟩
          have ha_dvd_k : Nat.gcd k (p ^ z) ∣ k := Nat.gcd_dvd_left k (p ^ z)
          have hcop_rem : Nat.Coprime (k / Nat.gcd k (p ^ z)) (p ^ z / Nat.gcd k (p ^ z)) :=
            coprime_div_gcd_of_pos_right k (pow_pos hp.pos z)
          -- Show k / gcd(k, p^z) ∣ n'^z:
          have hmul_dvd : (k / Nat.gcd k (p ^ z)) ∣
              (p ^ z / Nat.gcd k (p ^ z)) * n' ^ z := by
            have hrew : Nat.gcd k (p ^ z) * ((p ^ z / Nat.gcd k (p ^ z)) * n' ^ z) =
                p ^ z * n' ^ z := by
              rw [← mul_assoc, Nat.mul_div_cancel' (Nat.gcd_dvd_right k (p ^ z))]
            have hrew2 : Nat.gcd k (p ^ z) * (k / Nat.gcd k (p ^ z)) = k :=
              Nat.mul_div_cancel' ha_dvd_k
            rw [← hrew2, ← hrew] at hkd
            exact (Nat.mul_dvd_mul_iff_left
              (Nat.gcd_pos_of_pos_right k (pow_pos hp.pos z))).mp hkd
          have hb_dvd : k / Nat.gcd k (p ^ z) ∣ n' ^ z :=
            hcop_rem.dvd_of_dvd_mul_left hmul_dvd
          have h2 : k / Nat.gcd k (p ^ z) ∈ (n' ^ z).divisors :=
            Nat.mem_divisors.mpr ⟨hb_dvd, pow_ne_zero z (by omega)⟩
          exact Finset.mem_product.mpr ⟨h1, h2⟩
        · intro k₁ _ k₂ _ heq
          simp only [Prod.mk.injEq] at heq
          have h1 := Nat.mul_div_cancel' (Nat.gcd_dvd_left k₁ (p ^ z))
          have h2 := Nat.mul_div_cancel' (Nat.gcd_dvd_left k₂ (p ^ z))
          rw [← h1, heq.2, heq.1, h2]
        · rintro ⟨a, b⟩ hab
          rcases Finset.mem_product.mp hab with ⟨ha, hb⟩
          have had : a ∣ p ^ z := Nat.dvd_of_mem_divisors ha
          have hbd : b ∣ n' ^ z := Nat.dvd_of_mem_divisors hb
          have ha_pos : 0 < a := Nat.pos_of_mem_divisors ha
          have hcop_bp : Nat.Coprime b (p ^ z) := (hcop_pow.coprime_dvd_right hbd).symm
          have hgcd_ab : Nat.gcd (a * b) (p ^ z) = a := by
            obtain ⟨c, hc⟩ := had
            have hcop_bc : Nat.Coprime b c := hcop_bp.coprime_dvd_right ⟨a, by rw [mul_comm, hc]⟩
            calc
              Nat.gcd (a * b) (p ^ z) = Nat.gcd (a * b) (a * c) := by rw [hc]
              _ = a * Nat.gcd b c := Nat.gcd_mul_left a b c
              _ = a * 1 := by rw [hcop_bc.gcd_eq_one]
              _ = a := mul_one a
          refine ⟨a * b, Nat.mem_divisors.mpr ⟨Nat.mul_dvd_mul had hbd,
            mul_ne_zero (pow_ne_zero z hp.ne_zero) (pow_ne_zero z (by omega))⟩, ?_⟩
          simp only [Prod.mk.injEq]
          exact ⟨hgcd_ab, by rw [hgcd_ab, Nat.mul_div_cancel_left b ha_pos]⟩
        · intro k _
          have hmul : Nat.gcd k (p ^ z) * (k / Nat.gcd k (p ^ z)) = k :=
            Nat.mul_div_cancel' (Nat.gcd_dvd_left k (p ^ z))
          conv_lhs => rw [← hmul]
          push_cast
          ring
      have hp_div_bound :
          (∑ a ∈ (p ^ z).divisors, (1 : ℝ) / (a : ℝ)) ≤ (p : ℝ) / (Nat.totient p : ℝ) := by
        rw [Nat.divisors_prime_pow hp, Finset.sum_map]
        have hterm_p : ∀ e ∈ Finset.range (z + 1),
            (1 : ℝ) /
              ((Function.Embedding.mk (p ^ ·) (Nat.pow_right_injective hp.two_le) e : ℕ) : ℝ) =
              ((1 : ℝ) / (p : ℝ)) ^ e := by
          intro e _
          change (1 : ℝ) / ((p ^ e : ℕ) : ℝ) = ((1 : ℝ) / (p : ℝ)) ^ e
          push_cast
          rw [one_div_pow, one_div]
        rw [Finset.sum_congr rfl hterm_p]
        have hp_gt1 : (1 : ℝ) < (p : ℝ) := by exact_mod_cast hp.one_lt
        have hp_pos : (0 : ℝ) < (p : ℝ) := by linarith
        have hr_lt1 : (1 : ℝ) / (p : ℝ) < 1 := (div_lt_one hp_pos).mpr hp_gt1
        have hgeom := geom_sum_eq (ne_of_lt hr_lt1) (z + 1)
        have hpow_nonneg : (0 : ℝ) ≤ ((1 : ℝ) / (p : ℝ)) ^ (z + 1) := by positivity
        have hdenom_neg : (1 : ℝ) / (p : ℝ) - 1 < 0 := by linarith
        have hgeom_le : (∑ e ∈ Finset.range (z + 1), ((1 : ℝ) / (p : ℝ)) ^ e) ≤
            1 / (1 - 1 / (p : ℝ)) := by
          rw [hgeom]
          have hrew : (((1 : ℝ) / (p : ℝ)) ^ (z + 1) - 1) / (1 / (p : ℝ) - 1) =
              (1 - ((1 : ℝ) / (p : ℝ)) ^ (z + 1)) / (1 - 1 / (p : ℝ)) := by
            have hne1 : (1 : ℝ) / (p : ℝ) - 1 ≠ 0 := ne_of_lt hdenom_neg
            have hne2 : 1 - (1 : ℝ) / (p : ℝ) ≠ 0 := by linarith
            rw [div_eq_div_iff hne1 hne2]
            ring
          rw [hrew]
          exact div_le_div_of_nonneg_right (by linarith) (by linarith)
        have hφp : Nat.totient p = p - 1 := Nat.totient_prime hp
        have hφp_cast : (Nat.totient p : ℝ) = (p : ℝ) - 1 := by
          rw [hφp, Nat.cast_sub hp.one_lt.le, Nat.cast_one]
        have hrhs : 1 / (1 - 1 / (p : ℝ)) = (p : ℝ) / (Nat.totient p : ℝ) := by
          rw [hφp_cast]
          have hp1 : (p : ℝ) - 1 ≠ 0 := by linarith
          field_simp [hp_pos.ne', hp1]
        exact hgeom_le.trans_eq hrhs
      have hn'_bound := ih n' hn'_lt hn'_pos hn'_sq
      rw [hpow_eq, hprod_sum]
      have htot_mul : Nat.totient n = Nat.totient p * Nat.totient n' := by
        rw [← hn_eq]
        exact Nat.totient_mul hcop
      calc
        (∑ a ∈ (p ^ z).divisors, (1 : ℝ) / (a : ℝ)) *
            (∑ b ∈ (n' ^ z).divisors, (1 : ℝ) / (b : ℝ))
          ≤ ((p : ℝ) / (Nat.totient p : ℝ)) * ((n' : ℝ) / (Nat.totient n' : ℝ)) :=
            mul_le_mul hp_div_bound hn'_bound
              (Finset.sum_nonneg fun _ _ ↦ by positivity) (by positivity)
        _ = (n : ℝ) / (Nat.totient n : ℝ) := by
            have hn_cast : (n : ℝ) = (p : ℝ) * (n' : ℝ) := by exact_mod_cast hn_eq.symm
            rw [htot_mul, hn_cast]
            push_cast
            ring

private theorem log_add_one_le_harmonic :
    ∀ z : ℕ, Real.log ((z : ℝ) + 1) ≤ ∑ m ∈ Finset.Icc 1 z, (1 : ℝ) / (m : ℝ)
  | 0 => by simp
  | z + 1 => by
      have ih := log_add_one_le_harmonic z
      have hIcc : Finset.Icc 1 (z + 1) = insert (z + 1) (Finset.Icc 1 z) := by
        ext m
        simp only [Finset.mem_Icc, Finset.mem_insert]
        omega
      have hnotmem : z + 1 ∉ Finset.Icc 1 z := by simp
      rw [hIcc, Finset.sum_insert hnotmem]
      have hz1_pos : (0 : ℝ) < (z : ℝ) + 1 := by positivity
      have hstep : Real.log ((z : ℝ) + 2) - Real.log ((z : ℝ) + 1) ≤ 1 / ((z : ℝ) + 1) := by
        rw [← Real.log_div (by positivity) hz1_pos.ne']
        have hdiv : ((z : ℝ) + 2) / ((z : ℝ) + 1) = 1 / ((z : ℝ) + 1) + 1 := by
          field_simp [hz1_pos.ne']
          ring
        rw [hdiv]
        have hexp := Real.add_one_le_exp (1 / ((z : ℝ) + 1))
        calc
          Real.log (1 / ((z : ℝ) + 1) + 1)
            ≤ Real.log (Real.exp (1 / ((z : ℝ) + 1))) :=
              Real.log_le_log (by positivity) hexp
          _ = 1 / ((z : ℝ) + 1) := Real.log_exp _
      push_cast at ih ⊢
      rw [show (z : ℝ) + 1 + 1 = (z : ℝ) + 2 by ring]
      linarith

/-- Ward's harmonic lower bound on the squarefree reciprocal totient sum, localized to moduli
coprime to `q`: `∑_{1 ≤ r ≤ z, Squarefree r, gcd(r, q) = 1} 1 / φ(r) ≥ (φ(q) / q) log(z + 1)`. -/
theorem log_mul_totient_div_le_sum_inv_totient_coprime {z q : ℕ} (hq : 0 < q) :
    ((Nat.totient q : ℝ) / (q : ℝ)) * Real.log ((z : ℝ) + 1) ≤
      ∑ r ∈ (Finset.Icc 1 z).filter (fun r ↦ Squarefree r ∧ Nat.Coprime r q),
        (1 : ℝ) / (Nat.totient r : ℝ) := by
  let Sq := (Finset.Icc 1 z).filter Squarefree
  let D := (Finset.Icc 1 z).filter fun r ↦ Squarefree r ∧ Nat.Coprime r q
  -- Step 1: log(z + 1) ≤ ∑_{1 ≤ m ≤ z} 1 / m ≤ ∑_{n ∈ Sq} 1 / φ(n)
  have hharm : Real.log ((z : ℝ) + 1) ≤ ∑ n ∈ Sq, (1 : ℝ) / (Nat.totient n : ℝ) := by
    refine (log_add_one_le_harmonic z).trans ?_
    let Pairs := Sq.biUnion fun n ↦ ((n ^ z).divisors).image fun k ↦ (n, k)
    have hsub_m : (∑ m ∈ Finset.Icc 1 z, (1 : ℝ) / (m : ℝ)) ≤
        ∑ p ∈ Pairs, (1 : ℝ) / ((p.1 * p.2 : ℕ) : ℝ) := by
      -- Map m ∈ Icc 1 z injectively to (natRad m, m / natRad m) ∈ Pairs
      let φ : ℕ → ℕ × ℕ := fun m ↦ (natRad m, m / natRad m)
      have hmaps : (Finset.Icc 1 z).image φ ⊆ Pairs := by
        intro pk hpk
        rcases Finset.mem_image.mp hpk with ⟨m, hmIcc, rfl⟩
        rcases Finset.mem_Icc.mp hmIcc with ⟨hm1, hmz⟩
        obtain ⟨hr1, hr_dvd, hr_sq, hr_primes⟩ := natRad_spec m hm1
        have hrz : natRad m ≤ z := (Nat.le_of_dvd (by omega) hr_dvd).trans hmz
        have hn_mem : natRad m ∈ Sq :=
          Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨hr1, hrz⟩, hr_sq⟩
        have hk1 : 1 ≤ m / natRad m := Nat.div_pos (Nat.le_of_dvd (by omega) hr_dvd) hr1
        have hkz : m / natRad m ≤ z + 1 := (Nat.div_le_self m (natRad m)).trans (by omega)
        have hk_dvd : m / natRad m ∣ (natRad m) ^ z := by
          refine dvd_pow_of_prime_dvd z (m / natRad m) hk1 hkz fun p hp hpk' ↦ ?_
          exact (hr_primes p hp).mpr (hpk'.trans (Nat.div_dvd_of_dvd hr_dvd))
        have hk_mem : m / natRad m ∈ ((natRad m) ^ z).divisors :=
          Nat.mem_divisors.mpr ⟨hk_dvd, pow_ne_zero z (by omega)⟩
        exact Finset.mem_biUnion.mpr ⟨natRad m, hn_mem,
          Finset.mem_image.mpr ⟨m / natRad m, hk_mem, rfl⟩⟩
      have hinj : ∀ m₁ ∈ Finset.Icc 1 z, ∀ m₂ ∈ Finset.Icc 1 z, φ m₁ = φ m₂ → m₁ = m₂ := by
        intro m₁ hm₁ m₂ hm₂ heq
        simp only [φ, Prod.mk.injEq] at heq
        have hd1 := (natRad_spec m₁ (Finset.mem_Icc.mp hm₁).1).2.1
        have hd2 := (natRad_spec m₂ (Finset.mem_Icc.mp hm₂).1).2.1
        rw [← Nat.mul_div_cancel' hd1, heq.2, heq.1, Nat.mul_div_cancel' hd2]
      calc
        (∑ m ∈ Finset.Icc 1 z, (1 : ℝ) / (m : ℝ))
          = ∑ m ∈ Finset.Icc 1 z, (1 : ℝ) / (((φ m).1 * (φ m).2 : ℕ) : ℝ) := by
              refine Finset.sum_congr rfl fun m hm ↦ ?_
              have hd := (natRad_spec m (Finset.mem_Icc.mp hm).1).2.1
              dsimp [φ]
              rw [Nat.mul_div_cancel' hd]
        _ = ∑ p ∈ (Finset.Icc 1 z).image φ, (1 : ℝ) / ((p.1 * p.2 : ℕ) : ℝ) := by
              rw [Finset.sum_image hinj]
        _ ≤ ∑ p ∈ Pairs, (1 : ℝ) / ((p.1 * p.2 : ℕ) : ℝ) :=
              Finset.sum_le_sum_of_subset_of_nonneg hmaps fun _ _ _ ↦ by positivity
    refine hsub_m.trans ?_
    have hbi : (∑ p ∈ Pairs, (1 : ℝ) / ((p.1 * p.2 : ℕ) : ℝ)) =
        ∑ n ∈ Sq, (1 / (n : ℝ)) * ∑ k ∈ (n ^ z).divisors, (1 : ℝ) / (k : ℝ) := by
      dsimp [Pairs]
      rw [Finset.sum_biUnion]
      · refine Finset.sum_congr rfl fun n _ ↦ ?_
        rw [Finset.sum_image (fun k₁ _ k₂ _ h ↦ (Prod.mk.injEq n k₁ n k₂ ▸ h).2), Finset.mul_sum]
        refine Finset.sum_congr rfl fun k _ ↦ ?_
        push_cast
        ring
      · intro n₁ _ n₂ _ hne
        change Disjoint _ _
        rw [Finset.disjoint_left]
        intro p hp1 hp2
        rcases Finset.mem_image.mp hp1 with ⟨k₁, -, rfl⟩
        rcases Finset.mem_image.mp hp2 with ⟨k₂, -, h2⟩
        exact hne (Prod.mk.inj h2).1.symm
    rw [hbi]
    refine Finset.sum_le_sum fun n hn ↦ ?_
    obtain ⟨hnIcc, hnsq⟩ := Finset.mem_filter.mp hn
    have hn1 : 1 ≤ n := (Finset.mem_Icc.mp hnIcc).1
    have hn_pos : (0 : ℝ) < (n : ℝ) := by exact_mod_cast hn1
    calc
      (1 / (n : ℝ)) * (∑ k ∈ (n ^ z).divisors, (1 : ℝ) / (k : ℝ))
        ≤ (1 / (n : ℝ)) * ((n : ℝ) / (Nat.totient n : ℝ)) :=
          mul_le_mul_of_nonneg_left (sum_inv_divisors_pow_le_of_squarefree z n hn1 hnsq)
            (by positivity)
      _ = (1 : ℝ) / (Nat.totient n : ℝ) := by field_simp [hn_pos.ne']
  -- Step 2: Factor every n ∈ Sq uniquely as d * r with d = gcd(n, q) (squarefree divisor of q)
  -- and r = n / d ∈ D
  let Qd := q.divisors.filter Squarefree
  have hfactor : (∑ n ∈ Sq, (1 : ℝ) / (Nat.totient n : ℝ)) ≤
      (∑ d ∈ Qd, (1 : ℝ) / (Nat.totient d : ℝ)) *
        (∑ r ∈ D, (1 : ℝ) / (Nat.totient r : ℝ)) := by
    rw [Finset.sum_mul_sum, ← Finset.sum_product']
    let ψ : ℕ → ℕ × ℕ := fun n ↦ (Nat.gcd n q, n / Nat.gcd n q)
    have hmaps : Sq.image ψ ⊆ Qd ×ˢ D := by
      intro dr hdr
      rcases Finset.mem_image.mp hdr with ⟨n, hnSq, rfl⟩
      obtain ⟨hnIcc, hnsq⟩ := Finset.mem_filter.mp hnSq
      rcases Finset.mem_Icc.mp hnIcc with ⟨hn1, hnz⟩
      let d := Nat.gcd n q
      have hd_dvd_n : d ∣ n := Nat.gcd_dvd_left n q
      have hd_dvd_q : d ∣ q := Nat.gcd_dvd_right n q
      have hd_sq : Squarefree d := hnsq.squarefree_of_dvd hd_dvd_n
      have hd_mem : d ∈ Qd := Finset.mem_filter.mpr ⟨Nat.mem_divisors.mpr ⟨hd_dvd_q, hq.ne'⟩, hd_sq⟩
      let r := n / d
      have hr1 : 1 ≤ r :=
        Nat.div_pos (Nat.le_of_dvd (by omega) hd_dvd_n) (Nat.gcd_pos_of_pos_right n hq)
      have hrz : r ≤ z := (Nat.div_le_self n d).trans hnz
      have hr_sq : Squarefree r := hnsq.squarefree_of_dvd (Nat.div_dvd_of_dvd hd_dvd_n)
      have hcop_dr : Nat.Coprime d r := coprime_div_of_squarefree hnsq hd_dvd_n
      have hcop_rq : Nat.Coprime r q := by
        refine Nat.coprime_of_dvd fun p hp hpr hpq ↦ ?_
        have hpn : p ∣ n := hpr.trans (Nat.div_dvd_of_dvd hd_dvd_n)
        have hpd : p ∣ d := Nat.dvd_gcd hpn hpq
        have hp1 : p ∣ 1 := hcop_dr.gcd_eq_one ▸ Nat.dvd_gcd hpd hpr
        exact absurd (Nat.le_of_dvd Nat.one_pos hp1) (not_le.mpr hp.one_lt)
      have hr_mem : r ∈ D :=
        Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨hr1, hrz⟩, hr_sq, hcop_rq⟩
      exact Finset.mem_product.mpr ⟨hd_mem, hr_mem⟩
    have hinj : ∀ n₁ ∈ Sq, ∀ n₂ ∈ Sq, ψ n₁ = ψ n₂ → n₁ = n₂ := by
      intro n₁ _ n₂ _ heq
      simp only [ψ, Prod.mk.injEq] at heq
      have h1 := Nat.mul_div_cancel' (Nat.gcd_dvd_left n₁ q)
      have h2 := Nat.mul_div_cancel' (Nat.gcd_dvd_left n₂ q)
      rw [← h1, heq.2, heq.1, h2]
    calc
      (∑ n ∈ Sq, (1 : ℝ) / (Nat.totient n : ℝ))
        = ∑ n ∈ Sq, ((1 : ℝ) / (Nat.totient (ψ n).1 : ℝ)) *
            ((1 : ℝ) / (Nat.totient (ψ n).2 : ℝ)) := by
            refine Finset.sum_congr rfl fun n hn ↦ ?_
            have hnsq := (Finset.mem_filter.mp hn).2
            have hd_dvd : Nat.gcd n q ∣ n := Nat.gcd_dvd_left n q
            have htot : Nat.totient n =
                Nat.totient (Nat.gcd n q) * Nat.totient (n / Nat.gcd n q) := by
              conv_lhs => rw [← Nat.mul_div_cancel' hd_dvd]
              exact Nat.totient_mul (coprime_div_of_squarefree hnsq hd_dvd)
            dsimp [ψ]
            rw [htot, Nat.cast_mul]
            ring
      _ = ∑ p ∈ Sq.image ψ, ((1 : ℝ) / (Nat.totient p.1 : ℝ)) *
            ((1 : ℝ) / (Nat.totient p.2 : ℝ)) := by
            rw [Finset.sum_image hinj]
      _ ≤ ∑ p ∈ Qd ×ˢ D, ((1 : ℝ) / (Nat.totient p.1 : ℝ)) *
            ((1 : ℝ) / (Nat.totient p.2 : ℝ)) :=
            Finset.sum_le_sum_of_subset_of_nonneg hmaps fun _ _ _ ↦ by positivity
  -- Step 3: ∑_{d ∈ Qd} 1 / φ(d) = natRad(q) / φ(natRad(q)) = q / φ(q)
  have hQd_sum : (∑ d ∈ Qd, (1 : ℝ) / (Nat.totient d : ℝ)) = (q : ℝ) / (Nat.totient q : ℝ) := by
    obtain ⟨hrq1, hrq_dvd, hrq_sq, hrq_primes⟩ := natRad_spec q hq
    have hQd_eq : Qd = (natRad q).divisors := by
      ext d
      simp only [Qd, Finset.mem_filter, Nat.mem_divisors]
      constructor
      · rintro ⟨⟨hdq, _⟩, hdsq⟩
        refine ⟨?_, (by omega : natRad q ≠ 0)⟩
        have hgcd_eq : Nat.gcd d (natRad q) = d := by
          let g := Nat.gcd d (natRad q)
          have hg_dvd_d : g ∣ d := Nat.gcd_dvd_left d (natRad q)
          by_contra hne
          have hrem_ne1 : d / g ≠ 1 := fun h1 ↦ by
            have := Nat.mul_div_cancel' hg_dvd_d
            rw [h1, mul_one] at this
            exact hne this
          let p := (d / g).minFac
          have hp : Nat.Prime p := Nat.minFac_prime hrem_ne1
          have hp_rem : p ∣ d / g := Nat.minFac_dvd (d / g)
          have hpd : p ∣ d := hp_rem.trans (Nat.div_dvd_of_dvd hg_dvd_d)
          have hpr : p ∣ natRad q := (hrq_primes p hp).mpr (hpd.trans hdq)
          have hpg : p ∣ g := Nat.dvd_gcd hpd hpr
          have hcop_g : Nat.Coprime g (d / g) := coprime_div_of_squarefree hdsq hg_dvd_d
          have hp1 : p ∣ 1 := hcop_g.gcd_eq_one ▸ Nat.dvd_gcd hpg hp_rem
          exact absurd (Nat.le_of_dvd Nat.one_pos hp1) (not_le.mpr hp.one_lt)
        rw [← hgcd_eq]
        exact Nat.gcd_dvd_right d (natRad q)
      · rintro ⟨hdr, _⟩
        exact ⟨⟨hdr.trans hrq_dvd, hq.ne'⟩, hrq_sq.squarefree_of_dvd hdr⟩
    rw [hQd_eq, sum_inv_totient_divisors_of_squarefree hrq1 hrq_sq]
    have hratio : ∀ k : ℕ, 1 ≤ k → (∀ p : ℕ, Nat.Prime p → p ∣ k → p ∣ natRad q) →
        Nat.totient (natRad q * k) = Nat.totient (natRad q) * k := by
      intro k
      induction k using Nat.strong_induction_on with
      | ind k ih =>
        intro hk1 hkprimes
        by_cases hk_eq1 : k = 1
        · rw [hk_eq1, mul_one, mul_one]
        · let p := k.minFac
          have hp : Nat.Prime p := Nat.minFac_prime hk_eq1
          have hpk : p ∣ k := Nat.minFac_dvd k
          have hpr : p ∣ natRad q := hkprimes p hp hpk
          have hk'_lt : k / p < k := Nat.div_lt_self (by omega) hp.one_lt
          have hk'_pos : 1 ≤ k / p := Nat.div_pos (Nat.le_of_dvd (by omega) hpk) hp.pos
          have hk'_primes : ∀ l : ℕ, Nat.Prime l → l ∣ k / p → l ∣ natRad q := fun l hl hlk' ↦
            hkprimes l hl (hlk'.trans (Nat.div_dvd_of_dvd hpk))
          have hmul_k : p * (k / p) = k := Nat.mul_div_cancel' hpk
          have hrew : natRad q * k = p * (natRad q * (k / p)) := by
            calc
              natRad q * k = natRad q * (p * (k / p)) := by congr 1; exact hmul_k.symm
              _ = p * (natRad q * (k / p)) := by ring
          rw [hrew, totient_mul_prime_of_dvd hp (hpr.trans (dvd_mul_right _ _)),
            ih (k / p) hk'_lt hk'_pos hk'_primes]
          calc
            p * (Nat.totient (natRad q) * (k / p)) =
              Nat.totient (natRad q) * (p * (k / p)) := by ring
            _ = Nat.totient (natRad q) * k := by rw [hmul_k]
    have hkq_pos : 1 ≤ q / natRad q := Nat.div_pos (Nat.le_of_dvd hq hrq_dvd) hrq1
    have hkq_primes : ∀ p : ℕ, Nat.Prime p → p ∣ q / natRad q → p ∣ natRad q := fun p hp hpdiv ↦
      (hrq_primes p hp).mpr (hpdiv.trans (Nat.div_dvd_of_dvd hrq_dvd))
    have hq_split : natRad q * (q / natRad q) = q := Nat.mul_div_cancel' hrq_dvd
    have htot_q : Nat.totient q = Nat.totient (natRad q) * (q / natRad q) := by
      conv_lhs => rw [← hq_split]
      exact hratio (q / natRad q) hkq_pos hkq_primes
    have hφrq_pos : (0 : ℝ) < (Nat.totient (natRad q) : ℝ) :=
      Nat.cast_pos.mpr (Nat.totient_pos.mpr hrq1)
    have hkq_pos_R : (0 : ℝ) < ((q / natRad q : ℕ) : ℝ) := Nat.cast_pos.mpr hkq_pos
    have hq_cast : (q : ℝ) = (natRad q : ℝ) * ((q / natRad q : ℕ) : ℝ) := by
      exact_mod_cast hq_split.symm
    rw [hq_cast, htot_q]
    push_cast
    field_simp [hφrq_pos.ne', hkq_pos_R.ne']
  rw [hQd_sum] at hfactor
  have hq_pos_R : (0 : ℝ) < (q : ℝ) := Nat.cast_pos.mpr hq
  have hφq_pos_R : (0 : ℝ) < (Nat.totient q : ℝ) := Nat.cast_pos.mpr (Nat.totient_pos.mpr hq)
  calc
    ((Nat.totient q : ℝ) / (q : ℝ)) * Real.log ((z : ℝ) + 1)
      ≤ ((Nat.totient q : ℝ) / (q : ℝ)) * (∑ n ∈ Sq, (1 : ℝ) / (Nat.totient n : ℝ)) :=
        mul_le_mul_of_nonneg_left hharm (by positivity)
    _ ≤ ((Nat.totient q : ℝ) / (q : ℝ)) *
          (((q : ℝ) / (Nat.totient q : ℝ)) * (∑ r ∈ D, (1 : ℝ) / (Nat.totient r : ℝ))) :=
        mul_le_mul_of_nonneg_left hfactor (by positivity)
    _ = ∑ r ∈ D, (1 : ℝ) / (Nat.totient r : ℝ) := by
        field_simp [hq_pos_R.ne', hφq_pos_R.ne']

/-! ## Diagonalized Selberg sieve on arithmetic progressions -/

private def primeOmega (n : ℕ) : ℕ :=
  if n ≤ 1 then 0 else 1 + primeOmega (n / n.minFac)
termination_by n
decreasing_by
  exact Nat.div_lt_self (by omega) (Nat.minFac_prime (by omega)).one_lt

private theorem primeOmega_one : primeOmega 1 = 0 := by
  rw [primeOmega]
  simp

private theorem primeOmega_mul_prime :
    ∀ m : ℕ, 1 ≤ m → ∀ {p : ℕ}, Nat.Prime p → primeOmega (p * m) = 1 + primeOmega m := by
  intro m
  induction m using Nat.strong_induction_on with
  | ind m ih =>
    intro hm1 p hp
    have hpm_gt1 : ¬ p * m ≤ 1 := by
      have hp2 : 2 ≤ p := hp.two_le
      nlinarith
    rw [primeOmega, ite_eq_right hpm_gt1]
    let r := (p * m).minFac
    have hr : Nat.Prime r := Nat.minFac_prime (by omega)
    have hr_dvd : r ∣ p * m := Nat.minFac_dvd (p * m)
    change 1 + primeOmega ((p * m) / r) = 1 + primeOmega m
    by_cases hrp : r = p
    · rw [hrp, Nat.mul_div_cancel_left m hp.pos]
    · have hrm : r ∣ m := by
        rcases hr.dvd_mul.mp hr_dvd with h1 | h2
        · exact False.elim (hrp ((hp.dvd_iff_eq hr.ne_one).mp h1).symm)
        · exact h2
      have hm_ne1 : m ≠ 1 := fun h1 ↦ by
        rw [h1] at hrm
        exact absurd (Nat.le_of_dvd Nat.one_pos hrm) (not_le.mpr hr.one_lt)
      have hm_lt : m / r < m := Nat.div_lt_self (by omega) hr.one_lt
      have hm'_pos : 1 ≤ m / r := Nat.div_pos (Nat.le_of_dvd (by omega) hrm) hr.pos
      have hdiv_eq : (p * m) / r = p * (m / r) := by
        apply Nat.eq_of_mul_eq_mul_left hr.pos
        have hr_pm : r * ((p * m) / r) = p * m := Nat.mul_div_cancel' hr_dvd
        have hr_m : r * (m / r) = m := Nat.mul_div_cancel' hrm
        calc
          r * ((p * m) / r) = p * m := hr_pm
          _ = p * (r * (m / r)) := by congr 1; exact hr_m.symm
          _ = r * (p * (m / r)) := by ring
      have hm_split : r * (m / r) = m := Nat.mul_div_cancel' hrm
      have hmr : primeOmega (r * (m / r)) = 1 + primeOmega (m / r) :=
        ih (m / r) hm_lt hm'_pos hr
      rw [hm_split] at hmr
      rw [hdiv_eq, ih (m / r) hm_lt hm'_pos hp, hmr]

private theorem primeOmega_mul :
    ∀ a b : ℕ, 1 ≤ a → 1 ≤ b → primeOmega (a * b) = primeOmega a + primeOmega b := by
  intro a
  induction a using Nat.strong_induction_on with
  | ind a ih =>
    intro b ha1 hb1
    by_cases ha_le : a ≤ 1
    · have ha_eq : a = 1 := by omega
      rw [ha_eq, one_mul, primeOmega_one, zero_add]
    · let p := a.minFac
      have hp : Nat.Prime p := Nat.minFac_prime (by omega)
      have hpa : p ∣ a := Nat.minFac_dvd a
      have ha_eq : p * (a / p) = a := Nat.mul_div_cancel' hpa
      have ha'_lt : a / p < a := Nat.div_lt_self (by omega) hp.one_lt
      have ha'_pos : 1 ≤ a / p := Nat.div_pos (Nat.le_of_dvd (by omega) hpa) hp.pos
      have hab_eq : a * b = p * ((a / p) * b) := by
        calc
          a * b = (p * (a / p)) * b := by congr 1; exact ha_eq.symm
          _ = p * ((a / p) * b) := by ring
      have hap : primeOmega (p * (a / p)) = 1 + primeOmega (a / p) :=
        primeOmega_mul_prime (a / p) ha'_pos hp
      rw [ha_eq] at hap
      rw [hab_eq, primeOmega_mul_prime ((a / p) * b) (Nat.mul_pos ha'_pos hb1) hp,
        ih (a / p) ha'_lt b ha'_pos hb1, hap]
      omega

private theorem sum_neg_one_pow_primeOmega_divisors {n : ℕ} (hn1 : 1 ≤ n) (hsq : Squarefree n) :
    (∑ e ∈ n.divisors, (-1 : ℝ) ^ primeOmega e) = if n = 1 then 1 else 0 := by
  by_cases hn_eq1 : n = 1
  · subst hn_eq1
    simp [primeOmega_one]
  · rw [ite_eq_right hn_eq1]
    let p := n.minFac
    have hp : Nat.Prime p := Nat.minFac_prime hn_eq1
    have hpn : p ∣ n := Nat.minFac_dvd n
    let m := n / p
    have hn_eq : p * m = n := Nat.mul_div_cancel' hpn
    have _hm_pos : 1 ≤ m := Nat.div_pos (Nat.le_of_dvd (by omega) hpn) hp.pos
    have hnot_pm : ¬ p ∣ m := fun hdiv ↦ by
      have hpp : p * p ∣ n := by
        rw [← hn_eq]
        exact Nat.mul_dvd_mul_left p hdiv
      exact hp.ne_one (Nat.isUnit_iff.mp (hsq p hpp))
    have hdiv_union : n.divisors = m.divisors ∪ m.divisors.image (p * ·) := by
      ext e
      simp only [Finset.mem_union, Finset.mem_image, Nat.mem_divisors]
      constructor
      · rintro ⟨hen, _⟩
        rw [← hn_eq] at hen
        by_cases hpe : p ∣ e
        · right
          have hep_m : e / p ∣ m :=
            (Nat.mul_dvd_mul_iff_left hp.pos).mp (by rwa [Nat.mul_div_cancel' hpe])
          exact ⟨e / p, ⟨hep_m, by omega⟩, Nat.mul_div_cancel' hpe⟩
        · left
          have hcop_ep : Nat.Coprime e p := (hp.coprime_iff_not_dvd.mpr hpe).symm
          exact ⟨hcop_ep.dvd_of_dvd_mul_left hen, by omega⟩
      · rintro (⟨hem, _⟩ | ⟨b, ⟨hbm, _⟩, rfl⟩)
        · exact ⟨hem.trans ⟨p, by rw [mul_comm, hn_eq]⟩, by omega⟩
        · exact ⟨hn_eq ▸ Nat.mul_dvd_mul_left p hbm, by omega⟩
    have hdisj : Disjoint m.divisors (m.divisors.image (p * ·)) := by
      rw [Finset.disjoint_left]
      intro e hem heimg
      rcases Finset.mem_image.mp heimg with ⟨b, -, rfl⟩
      exact hnot_pm ((dvd_mul_right p b).trans (Nat.dvd_of_mem_divisors hem))
    have hinj : ∀ b₁ ∈ m.divisors, ∀ b₂ ∈ m.divisors, p * b₁ = p * b₂ → b₁ = b₂ :=
      fun _ _ _ _ h ↦ Nat.eq_of_mul_eq_mul_left hp.pos h
    rw [hdiv_union, Finset.sum_union hdisj, Finset.sum_image hinj, ← Finset.sum_add_distrib]
    refine Finset.sum_eq_zero fun b hb ↦ ?_
    have hb_pos : 1 ≤ b := Nat.pos_of_mem_divisors hb
    rw [primeOmega_mul_prime b hb_pos hp, pow_add, pow_one]
    ring

/-- Explicit finite Selberg quadratic-sieve upper bound on an arithmetic progression:
for `0 ≤ x`, `0 ≤ y`, `1 ≤ q`, `gcd(a, q) = 1`, and sieve level `1 ≤ z`,
`π(x + y; q, a) - π(x; q, a) ≤ z + (⌊y / q⌋₊ + 2) * (q / φ(q)) / log(z + 1) + z²`. -/
theorem primeCountingAP_sub_le_selberg {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    {q : ℕ} (hq : 0 < q) (a : ℤ) (_hcop_aq : Int.gcd a (q : ℤ) = 1)
    {z : ℕ} (hz : 1 ≤ z) :
    ((primeCountingAP (x + y) (q : ℤ) a - primeCountingAP x (q : ℤ) a : ℕ) : ℝ) ≤
      (z : ℝ) +
        (((⌊y / (q : ℝ)⌋₊ + 2 : ℕ) : ℝ) * ((q : ℝ) / (Nat.totient q : ℝ))) /
          Real.log ((z : ℝ) + 1) +
        (z : ℝ) ^ 2 := by
  let a₀ : ℕ := (a % (q : ℤ)).toNat
  have ha₀_mod : (a₀ : ℤ) = a % (q : ℤ) :=
    Int.toNat_of_nonneg (Int.emod_nonneg a (Nat.cast_ne_zero.mpr hq.ne'))
  have ha₀_lt_Z : (a₀ : ℤ) < (q : ℤ) := by
    rw [ha₀_mod]
    exact Int.emod_lt_of_pos a (Nat.cast_pos.mpr hq)
  have ha₀_lt : a₀ < q := by exact_mod_cast ha₀_lt_Z
  let M₀ : ℕ := ⌊x / (q : ℝ)⌋₊
  let N : ℕ := ⌊y / (q : ℝ)⌋₊ + 2
  let A : Finset ℕ := Finset.Ico M₀ (M₀ + N)
  let D : Finset ℕ := (Finset.Icc 1 z).filter fun d ↦ Squarefree d ∧ Nat.Coprime d q
  have h1D : 1 ∈ D :=
    Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨le_rfl, hz⟩, squarefree_one, Nat.coprime_one_left q⟩
  -- Step 1: Split primes p ∈ (⌊x⌋₊, ⌊x + y⌋₊] with q ∣ (p - a) into p ≤ z (at most z)
  -- and p > z (injecting into S = {m ∈ A | ∀ d ∈ D, d ∣ m * q + a₀ → d = 1})
  let Pset := (Finset.Ioc ⌊x⌋₊ ⌊x + y⌋₊).filter fun p ↦ Nat.Prime p ∧ (q : ℤ) ∣ ((p : ℤ) - a)
  let Psmall := Pset.filter (· ≤ z)
  let Plarge := Pset.filter (fun p ↦ z < p)
  have hP_split : Pset.card = Psmall.card + Plarge.card := by
    have hunion : Pset = Psmall ∪ Plarge := by
      ext p
      simp only [Psmall, Plarge, Finset.mem_union, Finset.mem_filter]
      exact ⟨fun hp ↦ (le_or_gt p z).imp (fun h ↦ ⟨hp, h⟩) (fun h ↦ ⟨hp, h⟩),
        fun h ↦ h.elim And.left And.left⟩
    have hdisj : Disjoint Psmall Plarge := by
      rw [Finset.disjoint_left]
      intro p hp1 hp2
      have h1 := (Finset.mem_filter.mp hp1).2
      have h2 := (Finset.mem_filter.mp hp2).2
      omega
    rw [hunion, Finset.card_union_of_disjoint hdisj]
  have hPsmall_le : Psmall.card ≤ z := by
    have hsub : Psmall ⊆ Finset.Icc 1 z := by
      intro p hp
      obtain ⟨hpP, hpz⟩ := Finset.mem_filter.mp hp
      have hprime := (Finset.mem_filter.mp hpP).2.1
      exact Finset.mem_Icc.mpr ⟨hprime.pos, hpz⟩
    calc
      Psmall.card ≤ (Finset.Icc 1 z).card := Finset.card_le_card hsub
      _ = z := by simp
  let S := A.filter fun m ↦ ∀ d ∈ D, d ∣ m * q + a₀ → d = 1
  have hPlarge_le_S : Plarge.card ≤ S.card := by
    have hrec : ∀ p ∈ Plarge, ((p - a₀) / q) * q + a₀ = p := by
      intro p hp
      obtain ⟨hpP, _⟩ := Finset.mem_filter.mp hp
      obtain ⟨_, _, hdvd⟩ := Finset.mem_filter.mp hpP
      have hdvd_a₀ : (q : ℤ) ∣ ((p : ℤ) - (a₀ : ℤ)) := by
        have hmod_dvd : (q : ℤ) ∣ (a - (a₀ : ℤ)) := by
          rw [ha₀_mod]
          exact ⟨a / (q : ℤ), by linarith [Int.mul_ediv_add_emod a (q : ℤ)]⟩
        have hsum := dvd_add hdvd hmod_dvd
        rwa [show ((p : ℤ) - a) + (a - (a₀ : ℤ)) = (p : ℤ) - (a₀ : ℤ) by ring] at hsum
      have ha₀_le_p : a₀ ≤ p := by
        by_contra! hlt
        rcases hdvd_a₀ with ⟨k, hk⟩
        have hlt_Z : (p : ℤ) < (a₀ : ℤ) := by exact_mod_cast hlt
        have hq_pos_Z : (0 : ℤ) < (q : ℤ) := by exact_mod_cast hq
        have hk_neg : k ≤ -1 := by
          by_contra! hk0
          have h0 : (0 : ℤ) ≤ (q : ℤ) * k := mul_nonneg hq_pos_Z.le (by omega)
          linarith
        have hle_neg : (p : ℤ) - (a₀ : ℤ) ≤ -(q : ℤ) := by
          calc
            (p : ℤ) - (a₀ : ℤ) = (q : ℤ) * k := hk
            _ ≤ (q : ℤ) * (-1) := mul_le_mul_of_nonneg_left hk_neg hq_pos_Z.le
            _ = -(q : ℤ) := by ring
        have hp_nonneg : (0 : ℤ) ≤ (p : ℤ) := Nat.cast_nonneg p
        linarith
      have hdvd_nat : q ∣ p - a₀ := by
        have hz_cast : (q : ℤ) ∣ (((p - a₀ : ℕ) : ℤ)) := by rwa [Nat.cast_sub ha₀_le_p]
        exact_mod_cast hz_cast
      rw [mul_comm, Nat.mul_div_cancel' hdvd_nat, Nat.sub_add_cancel ha₀_le_p]
    refine Finset.card_le_card_of_injOn (fun p ↦ (p - a₀) / q) ?_ ?_
    · intro p hp
      have hpm_eq : ((p - a₀) / q) * q + a₀ = p := hrec p hp
      obtain ⟨hpP, hpz⟩ := Finset.mem_filter.mp hp
      obtain ⟨hpIoc, hprime, _⟩ := Finset.mem_filter.mp hpP
      rcases Finset.mem_Ioc.mp hpIoc with ⟨hpx_fl, hpxy_fl⟩
      have hpx : x < (p : ℝ) := Nat.lt_of_floor_lt hpx_fl
      have hpxy : (p : ℝ) ≤ x + y := (Nat.le_floor_iff (add_nonneg hx hy)).mp hpxy_fl
      let m := (p - a₀) / q
      change m * q + a₀ = p at hpm_eq
      have hq_pos_R : (0 : ℝ) < (q : ℝ) := Nat.cast_pos.mpr hq
      have hm_ge : M₀ ≤ m := by
        by_contra! hlt
        have hm1 : m + 1 ≤ M₀ := hlt
        have hM₀_le : (M₀ : ℝ) ≤ x / (q : ℝ) := Nat.floor_le (div_nonneg hx hq_pos_R.le)
        have hmul_le : ((m + 1 : ℕ) : ℝ) * (q : ℝ) ≤ x := by
          have : ((m + 1 : ℕ) : ℝ) ≤ x / (q : ℝ) :=
            (Nat.cast_le.mpr hm1).trans hM₀_le
          exact (le_div_iff₀ hq_pos_R).mp this
        have hp_lt : p < (m + 1) * q := by
          rw [← hpm_eq, add_mul, one_mul]
          exact Nat.add_lt_add_left ha₀_lt (m * q)
        have hp_lt_R : (p : ℝ) < ((m + 1 : ℕ) : ℝ) * (q : ℝ) := by exact_mod_cast hp_lt
        linarith
      have hm_lt : m < M₀ + N := by
        by_contra! hge
        have hM₀_gt : x / (q : ℝ) - 1 < (M₀ : ℝ) := by
          have := Nat.lt_floor_add_one (x / (q : ℝ))
          linarith
        have hN_gt : y / (q : ℝ) + 1 < (N : ℝ) := by
          dsimp [N]
          push_cast
          have := Nat.lt_floor_add_one (y / (q : ℝ))
          linarith
        have hm_gt_R : (x + y) / (q : ℝ) < (m : ℝ) := by
          have hge_R : (M₀ : ℝ) + (N : ℝ) ≤ (m : ℝ) := by exact_mod_cast hge
          rw [add_div]
          linarith
        have hmq_gt : x + y < (m : ℝ) * (q : ℝ) := (div_lt_iff₀ hq_pos_R).mp hm_gt_R
        have hp_ge_mq : (m : ℝ) * (q : ℝ) ≤ (p : ℝ) := by
          have : m * q ≤ p := by rw [← hpm_eq]; omega
          exact_mod_cast this
        linarith
      refine Finset.mem_filter.mpr ⟨Finset.mem_Ico.mpr ⟨hm_ge, hm_lt⟩, fun d hdD hdp ↦ ?_⟩
      rw [hpm_eq] at hdp
      rcases hprime.eq_one_or_self_of_dvd d hdp with hd1 | hdp_eq
      · exact hd1
      · have hdz : d ≤ z := (Finset.mem_Icc.mp (Finset.mem_filter.mp hdD).1).2
        omega
    · intro p₁ hp₁ p₂ hp₂ heq
      change (p₁ - a₀) / q = (p₂ - a₀) / q at heq
      rw [← hrec p₁ hp₁, heq, hrec p₂ hp₂]
  -- Step 2: Apply Selberg's diagonalized weights on D
  let V : ℝ := ∑ k ∈ D, (1 : ℝ) / (Nat.totient k : ℝ)
  have hV_ge1 : (1 : ℝ) ≤ V := by
    have h1term : (1 : ℝ) / (Nat.totient 1 : ℝ) = 1 := by simp
    rw [← h1term]
    exact Finset.single_le_sum (f := fun k : ℕ ↦ (1 : ℝ) / (Nat.totient k : ℝ))
      (fun _ _ ↦ by positivity) h1D
  have hV_pos : 0 < V := zero_lt_one.trans_le hV_ge1
  let ξ : ℕ → ℝ := fun k ↦
    if k ∈ D then ((-1 : ℝ) ^ primeOmega k) / ((Nat.totient k : ℝ) * V) else 0
  let w : ℕ → ℝ := fun d ↦
    (d : ℝ) * ∑ k ∈ D with d ∣ k, ((-1 : ℝ) ^ primeOmega (k / d)) * ξ k
  -- Verify w 1 = 1
  have hw1 : w 1 = 1 := by
    dsimp [w]
    rw [Nat.cast_one, one_mul]
    have hfilt : D.filter (fun k ↦ 1 ∣ k) = D :=
      Finset.filter_true_of_mem fun k _ ↦ one_dvd k
    rw [hfilt]
    have hterm : ∀ k ∈ D,
        ((-1 : ℝ) ^ primeOmega (k / 1)) * ξ k =
          ((1 : ℝ) / (Nat.totient k : ℝ)) / V := by
      intro k hk
      dsimp [ξ]
      rw [ite_eq_left hk, Nat.div_one]
      have hmu_sq_R : ((-1 : ℝ) ^ primeOmega k) ^ 2 = 1 := by
        rw [← pow_mul, mul_comm, pow_mul]
        norm_num
      calc
        ((-1 : ℝ) ^ primeOmega k) *
            (((-1 : ℝ) ^ primeOmega k) / ((Nat.totient k : ℝ) * V))
          = (((-1 : ℝ) ^ primeOmega k) ^ 2) / ((Nat.totient k : ℝ) * V) := by ring
        _ = 1 / ((Nat.totient k : ℝ) * V) := by rw [hmu_sq_R]
        _ = ((1 : ℝ) / (Nat.totient k : ℝ)) / V := by ring
    rw [Finset.sum_congr rfl hterm, ← Finset.sum_div]
    exact div_self hV_pos.ne'
  -- Verify Möbius inversion from above: for k ∈ D, ∑_{d ∈ D, k ∣ d} w d / d = ξ k
  have hinv : ∀ k ∈ D, (∑ d ∈ D with k ∣ d, w d / (d : ℝ)) = ξ k := by
    intro k hk
    have hk_pos : 0 < k := (Finset.mem_Icc.mp (Finset.mem_filter.mp hk).1).1
    have hwd : ∀ d ∈ D.filter (fun d ↦ k ∣ d),
        w d / (d : ℝ) = ∑ m ∈ D with d ∣ m,
          ((-1 : ℝ) ^ primeOmega (m / d)) * ξ m := by
      intro d hd
      have hdD := (Finset.mem_filter.mp hd).1
      have hd_pos : (0 : ℝ) < (d : ℝ) :=
        Nat.cast_pos.mpr (Finset.mem_Icc.mp (Finset.mem_filter.mp hdD).1).1
      dsimp [w]
      exact mul_div_cancel_left₀ _ hd_pos.ne'
    rw [Finset.sum_congr (s₁ := D.filter (fun d ↦ k ∣ d)) rfl hwd]
    -- Rewrite double sum over {(d, m) ∈ D × D | k ∣ d ∧ d ∣ m}
    have hswap :
        (∑ d ∈ D with k ∣ d, ∑ m ∈ D with d ∣ m,
          ((-1 : ℝ) ^ primeOmega (m / d)) * ξ m) =
        ∑ m ∈ D with k ∣ m, ξ m *
          (∑ d ∈ D with k ∣ d ∧ d ∣ m, (-1 : ℝ) ^ primeOmega (m / d)) := by
      calc
        (∑ d ∈ D with k ∣ d, ∑ m ∈ D with d ∣ m,
            ((-1 : ℝ) ^ primeOmega (m / d)) * ξ m)
          = ∑ d ∈ D, ∑ m ∈ D,
              if k ∣ d ∧ d ∣ m then
                ((-1 : ℝ) ^ primeOmega (m / d)) * ξ m else 0 := by
              rw [Finset.sum_filter]
              refine Finset.sum_congr rfl fun d _ ↦ ?_
              split_ifs with hkd
              · rw [Finset.sum_filter]
                refine Finset.sum_congr rfl fun m _ ↦ ?_
                simp [hkd]
              · symm
                refine Finset.sum_eq_zero fun m _ ↦ ?_
                simp [hkd]
        _ = ∑ m ∈ D, ∑ d ∈ D,
              if k ∣ d ∧ d ∣ m then ((-1 : ℝ) ^ primeOmega (m / d)) * ξ m else 0 :=
              Finset.sum_comm
        _ = ∑ m ∈ D with k ∣ m, ξ m *
              (∑ d ∈ D with k ∣ d ∧ d ∣ m, (-1 : ℝ) ^ primeOmega (m / d)) := by
              have hrhs1 : (∑ m ∈ D with k ∣ m, ξ m *
                  (∑ d ∈ D with k ∣ d ∧ d ∣ m, (-1 : ℝ) ^ primeOmega (m / d))) =
                  ∑ m ∈ D, if k ∣ m then ξ m *
                    (∑ d ∈ D with k ∣ d ∧ d ∣ m, (-1 : ℝ) ^ primeOmega (m / d)) else 0 :=
                Finset.sum_filter _ _
              rw [hrhs1]
              refine Finset.sum_congr rfl fun m _ ↦ ?_
              split_ifs with hkm
              · have hrhs2 : (∑ d ∈ D with k ∣ d ∧ d ∣ m, (-1 : ℝ) ^ primeOmega (m / d)) =
                    ∑ d ∈ D, if k ∣ d ∧ d ∣ m then (-1 : ℝ) ^ primeOmega (m / d) else 0 :=
                  Finset.sum_filter _ _
                rw [hrhs2, Finset.mul_sum]
                refine Finset.sum_congr rfl fun d _ ↦ ?_
                split_ifs <;> ring
              · refine Finset.sum_eq_zero fun d _ ↦ ?_
                split_ifs with hdm
                · exact False.elim (hkm (hdm.1.trans hdm.2))
                · rfl
    rw [hswap]
    have hinner : ∀ m ∈ D.filter (fun m ↦ k ∣ m),
        ξ m * (∑ d ∈ D with k ∣ d ∧ d ∣ m, (-1 : ℝ) ^ primeOmega (m / d)) =
          if m = k then ξ k else 0 := by
      intro m hm
      obtain ⟨hmD, hkm⟩ := Finset.mem_filter.mp hm
      obtain ⟨hmIcc, hmsq, hmcop⟩ := Finset.mem_filter.mp hmD
      have hm_pos : 0 < m := (Finset.mem_Icc.mp hmIcc).1
      -- Reindex {d ∈ D | k ∣ d ∧ d ∣ m} with e = m / d ∈ (m / k).divisors!
      have hmk_pos : 0 < m / k := Nat.div_pos (Nat.le_of_dvd hm_pos hkm) hk_pos
      have hbij_mu :
          (∑ d ∈ D with k ∣ d ∧ d ∣ m, (-1 : ℝ) ^ primeOmega (m / d)) =
            ∑ e ∈ (m / k).divisors, (-1 : ℝ) ^ primeOmega e := by
        refine Finset.sum_bij (fun d _ ↦ m / d) ?_ ?_ ?_ ?_
        · intro d hd
          obtain ⟨_, hkd, hdm⟩ := Finset.mem_filter.mp hd
          refine Nat.mem_divisors.mpr ⟨?_, hmk_pos.ne'⟩
          obtain ⟨c, hc⟩ := hkd
          have hm_eq : m = (k * c) * (m / d) := by rw [← hc, Nat.mul_div_cancel' hdm]
          have hmk_eq : m / k = c * (m / d) := by
            apply Nat.eq_of_mul_eq_mul_left hk_pos
            calc
              k * (m / k) = m := Nat.mul_div_cancel' hkm
              _ = (k * c) * (m / d) := hm_eq
              _ = k * (c * (m / d)) := mul_assoc k c (m / d)
          exact ⟨c, by rw [hmk_eq, mul_comm]⟩
        · intro d₁ hd₁ d₂ hd₂ heq
          have hdm1 := (Finset.mem_filter.mp hd₁).2.2
          have hdm2 := (Finset.mem_filter.mp hd₂).2.2
          have h1 := Nat.div_div_self hdm1 hm_pos.ne'
          have h2 := Nat.div_div_self hdm2 hm_pos.ne'
          rw [← h1, heq, h2]
        · intro e he
          have he_dvd : e ∣ m / k := Nat.dvd_of_mem_divisors he
          have he_pos : 0 < e := Nat.pos_of_mem_divisors he
          have he_dvd_m : e ∣ m := he_dvd.trans (Nat.div_dvd_of_dvd hkm)
          let d := m / e
          have hdm : d ∣ m := Nat.div_dvd_of_dvd he_dvd_m
          have hkd : k ∣ d := by
            obtain ⟨c, hc⟩ := he_dvd
            have hm_eq : m = (k * c) * e := by
              calc
                m = k * (m / k) := (Nat.mul_div_cancel' hkm).symm
                _ = k * (e * c) := by rw [hc]
                _ = (k * c) * e := by ring
            have hd_eq : d = k * c := by
              dsimp [d]
              rw [hm_eq, Nat.mul_div_cancel _ he_pos]
            exact ⟨c, hd_eq⟩
          have hd_pos : 1 ≤ d := Nat.pos_of_dvd_of_pos hdm hm_pos
          have hd_le_z : d ≤ z := (Nat.le_of_dvd hm_pos hdm).trans (Finset.mem_Icc.mp hmIcc).2
          have hdD : d ∈ D := Finset.mem_filter.mpr
            ⟨Finset.mem_Icc.mpr ⟨hd_pos, hd_le_z⟩,
              hmsq.squarefree_of_dvd hdm, hmcop.coprime_dvd_left hdm⟩
          refine ⟨d, Finset.mem_filter.mpr ⟨hdD, hkd, hdm⟩, ?_⟩
          exact Nat.div_div_self he_dvd_m hm_pos.ne'
        · intro _ _; rfl
      rw [hbij_mu]
      have hmksq : Squarefree (m / k) := hmsq.squarefree_of_dvd (Nat.div_dvd_of_dvd hkm)
      have hmoeb_R : (∑ e ∈ (m / k).divisors, (-1 : ℝ) ^ primeOmega e) =
          if m / k = 1 then 1 else 0 :=
        sum_neg_one_pow_primeOmega_divisors hmk_pos hmksq
      rw [hmoeb_R]
      have hmk1_iff : m / k = 1 ↔ m = k := by
        constructor
        · intro h1
          have := Nat.mul_div_cancel' hkm
          rw [h1, mul_one] at this
          exact this.symm
        · rintro rfl
          exact Nat.div_self hk_pos
      simp only [hmk1_iff]
      split_ifs with hmk_eq
      · subst hmk_eq; ring
      · ring
    rw [Finset.sum_congr (s₁ := D.filter (fun m ↦ k ∣ m)) rfl hinner]
    have hk_mem_filt : k ∈ D.filter (fun m ↦ k ∣ m) := Finset.mem_filter.mpr ⟨hk, dvd_rfl⟩
    simp [hk_mem_filt]
  -- Verify |w d| ≤ 1 for all d ∈ D
  have hw_abs : ∀ d ∈ D, |w d| ≤ 1 := by
    intro d hd
    obtain ⟨hdIcc, hdsq, hdcop⟩ := Finset.mem_filter.mp hd
    rcases Finset.mem_Icc.mp hdIcc with ⟨hd1, _hdz⟩
    let Rset := (Finset.Icc 1 (z / d)).filter fun r ↦
      Squarefree r ∧ Nat.Coprime r d ∧ Nat.Coprime r q
    -- Every k ∈ D with d ∣ k has the form k = d * r with r ∈ Rset, and μ(r) * μ(d * r) = μ(d)
    have hw_eq : |w d| =
        ((d : ℝ) / ((Nat.totient d : ℝ) * V)) *
          (∑ r ∈ Rset, (1 : ℝ) / (Nat.totient r : ℝ)) := by
      dsimp [w]
      have hbij_r :
          (∑ k ∈ D with d ∣ k, ((-1 : ℝ) ^ primeOmega (k / d)) * ξ k) =
            (((-1 : ℝ) ^ primeOmega d) / ((Nat.totient d : ℝ) * V)) *
              (∑ r ∈ Rset, (1 : ℝ) / (Nat.totient r : ℝ)) := by
        rw [Finset.mul_sum]
        refine Finset.sum_bij (fun k _ ↦ k / d) ?_ ?_ ?_ ?_
        · intro k hk
          obtain ⟨hkD, hdk⟩ := Finset.mem_filter.mp hk
          obtain ⟨hkIcc, hksq, hkcop⟩ := Finset.mem_filter.mp hkD
          rcases Finset.mem_Icc.mp hkIcc with ⟨hk1, hkz⟩
          have hr1 : 1 ≤ k / d := Nat.div_pos (Nat.le_of_dvd hk1 hdk) hd1
          have hrz : k / d ≤ z / d := Nat.div_le_div_right hkz
          have hrsq : Squarefree (k / d) := hksq.squarefree_of_dvd (Nat.div_dvd_of_dvd hdk)
          have hrcop_d : Nat.Coprime (k / d) d := (coprime_div_of_squarefree hksq hdk).symm
          have hrcop_q : Nat.Coprime (k / d) q := hkcop.coprime_dvd_left (Nat.div_dvd_of_dvd hdk)
          exact Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨hr1, hrz⟩, hrsq, hrcop_d, hrcop_q⟩
        · intro k₁ hk₁ k₂ hk₂ heq
          have h1 := Nat.mul_div_cancel' (Finset.mem_filter.mp hk₁).2
          have h2 := Nat.mul_div_cancel' (Finset.mem_filter.mp hk₂).2
          rw [← h1, heq, h2]
        · intro r hr
          obtain ⟨hrIcc, hrsq, hrcop_d, hrcop_q⟩ := Finset.mem_filter.mp hr
          rcases Finset.mem_Icc.mp hrIcc with ⟨hr1, hrz⟩
          have hkd1 : 1 ≤ d * r := Nat.mul_pos hd1 hr1
          have hkdz : d * r ≤ z :=
            (Nat.mul_le_mul_left d hrz).trans (by rw [mul_comm]; exact Nat.div_mul_le_self z d)
          -- Squarefree (d * r) from Squarefree d, Squarefree r, Coprime d r:
          have hkdsq : Squarefree (d * r) := by
            intro c hc
            -- Any prime dividing c divides d or r, cannot divide both by Coprime d r
            by_contra hnu
            have hc_ne1 : c ≠ 1 := fun h1 ↦ hnu (h1 ▸ isUnit_one)
            let p := c.minFac
            have hp : Nat.Prime p := Nat.minFac_prime hc_ne1
            have hpc : p ∣ c := Nat.minFac_dvd c
            have hpp : p * p ∣ d * r := (Nat.mul_dvd_mul hpc hpc).trans hc
            rcases hp.dvd_mul.mp ((dvd_mul_right p p).trans hpp) with hpd | hpr
            · have hcop_pr : Nat.Coprime (p * p) r := by
                have h1 : Nat.Coprime p r := (hrcop_d.coprime_dvd_right hpd).symm
                exact h1.mul_left h1
              exact hp.ne_one (Nat.isUnit_iff.mp (hdsq p (hcop_pr.dvd_of_dvd_mul_right hpp)))
            · have hcop_pd : Nat.Coprime (p * p) d := by
                have h1 : Nat.Coprime p d := hrcop_d.coprime_dvd_left hpr
                exact h1.mul_left h1
              exact hp.ne_one (Nat.isUnit_iff.mp (hrsq p (hcop_pd.dvd_of_dvd_mul_left hpp)))
          have hkD : d * r ∈ D := Finset.mem_filter.mpr
            ⟨Finset.mem_Icc.mpr ⟨hkd1, hkdz⟩, hkdsq, hdcop.mul_left hrcop_q⟩
          exact ⟨d * r, Finset.mem_filter.mpr ⟨hkD, dvd_mul_right d r⟩,
            Nat.mul_div_cancel_left r hd1⟩
        · intro k hk
          obtain ⟨hkD, hdk⟩ := Finset.mem_filter.mp hk
          have hk1 : 1 ≤ k := (Finset.mem_Icc.mp (Finset.mem_filter.mp hkD).1).1
          have hr1 : 1 ≤ k / d := Nat.div_pos (Nat.le_of_dvd hk1 hdk) hd1
          have hksq : Squarefree k := (Finset.mem_filter.mp hkD).2.1
          have hcop_dr : Nat.Coprime d (k / d) := coprime_div_of_squarefree hksq hdk
          have hk_split : d * (k / d) = k := Nat.mul_div_cancel' hdk
          have hmu_mul : (-1 : ℝ) ^ primeOmega k =
              ((-1 : ℝ) ^ primeOmega d) * ((-1 : ℝ) ^ primeOmega (k / d)) := by
            conv_lhs => rw [← hk_split]
            rw [primeOmega_mul d (k / d) hd1 hr1, pow_add]
          have hmu_r_sq : ((-1 : ℝ) ^ primeOmega (k / d)) ^ 2 = 1 := by
            rw [← pow_mul, mul_comm, pow_mul]
            norm_num
          have htot_mul : Nat.totient k = Nat.totient d * Nat.totient (k / d) := by
            conv_lhs => rw [← hk_split]
            exact Nat.totient_mul hcop_dr
          dsimp [ξ]
          rw [ite_eq_left hkD, hmu_mul, htot_mul]
          push_cast
          calc
            ((-1 : ℝ) ^ primeOmega (k / d)) *
                ((((-1 : ℝ) ^ primeOmega d) * ((-1 : ℝ) ^ primeOmega (k / d))) /
                (((Nat.totient d : ℝ) * (Nat.totient (k / d) : ℝ)) * V))
              = (((-1 : ℝ) ^ primeOmega d) * (((-1 : ℝ) ^ primeOmega (k / d)) ^ 2)) /
                (((Nat.totient d : ℝ) * V) * (Nat.totient (k / d) : ℝ)) := by ring
            _ = ((-1 : ℝ) ^ primeOmega d) /
                (((Nat.totient d : ℝ) * V) * (Nat.totient (k / d) : ℝ)) := by
                rw [hmu_r_sq, mul_one]
            _ = (((-1 : ℝ) ^ primeOmega d) / ((Nat.totient d : ℝ) * V)) *
                (1 / (Nat.totient (k / d) : ℝ)) := by ring
      rw [hbij_r, abs_mul, abs_mul, abs_div]
      have hmu_d_abs : |(-1 : ℝ) ^ primeOmega d| = 1 := by simp
      have hsum_nonneg : 0 ≤ ∑ r ∈ Rset, (1 : ℝ) / (Nat.totient r : ℝ) :=
        Finset.sum_nonneg fun _ _ ↦ by positivity
      have hd_nonneg : (0 : ℝ) ≤ (d : ℝ) := by positivity
      have hden_pos : 0 < (Nat.totient d : ℝ) * V :=
        mul_pos (Nat.cast_pos.mpr (Nat.totient_pos.mpr hd1)) hV_pos
      rw [abs_of_nonneg hd_nonneg, hmu_d_abs, abs_of_pos hden_pos, abs_of_nonneg hsum_nonneg]
      ring
    rw [hw_eq]
    -- Inject d.divisors ×ˢ Rset into D via (e, r) ↦ e * r
    have hprod_le_V :
        ((d : ℝ) / (Nat.totient d : ℝ)) * (∑ r ∈ Rset, (1 : ℝ) / (Nat.totient r : ℝ)) ≤ V := by
      rw [← sum_inv_totient_divisors_of_squarefree hd1 hdsq, Finset.sum_mul_sum,
        ← Finset.sum_product']
      let μmap : ℕ × ℕ → ℕ := fun p ↦ p.1 * p.2
      have hmaps : (d.divisors ×ˢ Rset).image μmap ⊆ D := by
        intro k hk
        rcases Finset.mem_image.mp hk with ⟨⟨e, r⟩, her, rfl⟩
        rcases Finset.mem_product.mp her with ⟨he, hr⟩
        have hed : e ∣ d := Nat.dvd_of_mem_divisors he
        have he1 : 1 ≤ e := Nat.pos_of_mem_divisors he
        obtain ⟨hrIcc, hrsq, hrcop_d, hrcop_q⟩ := Finset.mem_filter.mp hr
        rcases Finset.mem_Icc.mp hrIcc with ⟨hr1, hrz⟩
        have her1 : 1 ≤ e * r := Nat.mul_pos he1 hr1
        have herz : e * r ≤ z :=
          (Nat.mul_le_mul (Nat.le_of_dvd hd1 hed) hrz).trans
            (by rw [mul_comm]; exact Nat.div_mul_le_self z d)
        have hesq : Squarefree e := hdsq.squarefree_of_dvd hed
        have hcop_er : Nat.Coprime e r := (hrcop_d.coprime_dvd_right hed).symm
        have hersq : Squarefree (e * r) := by
          intro c hc
          by_contra hnu
          have hc_ne1 : c ≠ 1 := fun h1 ↦ hnu (h1 ▸ isUnit_one)
          let p := c.minFac
          have hp : Nat.Prime p := Nat.minFac_prime hc_ne1
          have hpc : p ∣ c := Nat.minFac_dvd c
          have hpp : p * p ∣ e * r := (Nat.mul_dvd_mul hpc hpc).trans hc
          rcases hp.dvd_mul.mp ((dvd_mul_right p p).trans hpp) with hpe | hpr
          · have hcop_pr : Nat.Coprime (p * p) r :=
              (hcop_er.coprime_dvd_left hpe).mul_left (hcop_er.coprime_dvd_left hpe)
            exact hp.ne_one (Nat.isUnit_iff.mp (hesq p (hcop_pr.dvd_of_dvd_mul_right hpp)))
          · have hcop_pe : Nat.Coprime (p * p) e :=
              ((hcop_er.coprime_dvd_right hpr).symm).mul_left
                ((hcop_er.coprime_dvd_right hpr).symm)
            exact hp.ne_one (Nat.isUnit_iff.mp (hrsq p (hcop_pe.dvd_of_dvd_mul_left hpp)))
        exact Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨her1, herz⟩, hersq,
          (hdcop.coprime_dvd_left hed).mul_left hrcop_q⟩
      have hinj : ∀ p₁ ∈ d.divisors ×ˢ Rset, ∀ p₂ ∈ d.divisors ×ˢ Rset,
          μmap p₁ = μmap p₂ → p₁ = p₂ := by
        rintro ⟨e₁, r₁⟩ hp₁ ⟨e₂, r₂⟩ hp₂ heq
        dsimp [μmap] at heq
        rcases Finset.mem_product.mp hp₁ with ⟨he₁, hr₁⟩
        rcases Finset.mem_product.mp hp₂ with ⟨he₂, hr₂⟩
        have hgcd1 : Nat.gcd (e₁ * r₁) d = e₁ := by
          obtain ⟨c₁, hc₁⟩ := Nat.dvd_of_mem_divisors he₁
          have hcop1 : Nat.Coprime r₁ c₁ :=
            (Finset.mem_filter.mp hr₁).2.2.1.coprime_dvd_right ⟨e₁, by rw [mul_comm, hc₁]⟩
          calc
            Nat.gcd (e₁ * r₁) d = Nat.gcd (e₁ * r₁) (e₁ * c₁) := by rw [hc₁]
            _ = e₁ * Nat.gcd r₁ c₁ := Nat.gcd_mul_left e₁ r₁ c₁
            _ = e₁ := by rw [hcop1.gcd_eq_one, mul_one]
        have hgcd2 : Nat.gcd (e₂ * r₂) d = e₂ := by
          obtain ⟨c₂, hc₂⟩ := Nat.dvd_of_mem_divisors he₂
          have hcop2 : Nat.Coprime r₂ c₂ :=
            (Finset.mem_filter.mp hr₂).2.2.1.coprime_dvd_right ⟨e₂, by rw [mul_comm, hc₂]⟩
          calc
            Nat.gcd (e₂ * r₂) d = Nat.gcd (e₂ * r₂) (e₂ * c₂) := by rw [hc₂]
            _ = e₂ * Nat.gcd r₂ c₂ := Nat.gcd_mul_left e₂ r₂ c₂
            _ = e₂ := by rw [hcop2.gcd_eq_one, mul_one]
        have he_eq : e₁ = e₂ := by rw [← hgcd1, heq, hgcd2]
        subst he_eq
        have hr_eq : r₁ = r₂ := Nat.eq_of_mul_eq_mul_left (Nat.pos_of_mem_divisors he₁) heq
        rw [hr_eq]
      calc
        (∑ p ∈ d.divisors ×ˢ Rset,
            ((1 : ℝ) / (Nat.totient p.1 : ℝ)) * ((1 : ℝ) / (Nat.totient p.2 : ℝ)))
          = ∑ p ∈ d.divisors ×ˢ Rset, (1 : ℝ) / (Nat.totient (μmap p) : ℝ) := by
              refine Finset.sum_congr rfl fun ⟨e, r⟩ hp ↦ ?_
              rcases Finset.mem_product.mp hp with ⟨he, hr⟩
              have hcop_er : Nat.Coprime e r :=
                ((Finset.mem_filter.mp hr).2.2.1.coprime_dvd_right
                  (Nat.dvd_of_mem_divisors he)).symm
              dsimp [μmap]
              rw [Nat.totient_mul hcop_er, Nat.cast_mul]
              ring
        _ = ∑ k ∈ (d.divisors ×ˢ Rset).image μmap, (1 : ℝ) / (Nat.totient k : ℝ) := by
              rw [Finset.sum_image hinj]
        _ ≤ ∑ k ∈ D, (1 : ℝ) / (Nat.totient k : ℝ) :=
              Finset.sum_le_sum_of_subset_of_nonneg hmaps fun _ _ _ ↦ by positivity
    have hφd_pos : 0 < (Nat.totient d : ℝ) := Nat.cast_pos.mpr (Nat.totient_pos.mpr hd1)
    calc
      ((d : ℝ) / ((Nat.totient d : ℝ) * V)) * (∑ r ∈ Rset, (1 : ℝ) / (Nat.totient r : ℝ))
        = (((d : ℝ) / (Nat.totient d : ℝ)) * (∑ r ∈ Rset, (1 : ℝ) / (Nat.totient r : ℝ))) / V := by
            field_simp [hφd_pos.ne', hV_pos.ne']
      _ ≤ V / V := div_le_div_of_nonneg_right hprod_le_V hV_pos.le
      _ = 1 := div_self hV_pos.ne'
  -- Step 3: Diagonalize the quadratic form and bound the remainder by z²
  have hS_quad := sifted_card_le_selberg_quadratic_apply A D w (fun m ↦ m * q + a₀) h1D hw1
  have hquad_split :
      (∑ d₁ ∈ D, ∑ d₂ ∈ D,
          w d₁ * w d₂ * ((A.filter fun m ↦ Nat.lcm d₁ d₂ ∣ m * q + a₀).card : ℝ)) ≤
        (N : ℝ) * (∑ d₁ ∈ D, ∑ d₂ ∈ D, w d₁ * w d₂ / (Nat.lcm d₁ d₂ : ℝ)) +
          (∑ d ∈ D, |w d|) ^ 2 := by
    have hpt : ∀ d₁ ∈ D, ∀ d₂ ∈ D,
        w d₁ * w d₂ * ((A.filter fun m ↦ Nat.lcm d₁ d₂ ∣ m * q + a₀).card : ℝ) ≤
          (N : ℝ) * (w d₁ * w d₂ / (Nat.lcm d₁ d₂ : ℝ)) + |w d₁| * |w d₂| := by
      intro d₁ hd₁ d₂ hd₂
      have hd₁_pos : 0 < d₁ := (Finset.mem_Icc.mp (Finset.mem_filter.mp hd₁).1).1
      have hd₂_pos : 0 < d₂ := (Finset.mem_Icc.mp (Finset.mem_filter.mp hd₂).1).1
      have hl_pos : 0 < Nat.lcm d₁ d₂ := Nat.lcm_pos hd₁_pos hd₂_pos
      have hl_cop : Nat.Coprime (Nat.lcm d₁ d₂) q :=
        (((Finset.mem_filter.mp hd₁).2.2).mul_left
          (Finset.mem_filter.mp hd₂).2.2).coprime_dvd_left
          (Nat.lcm_dvd (dvd_mul_right d₁ d₂) (dvd_mul_left d₂ d₁))
      have hrem := abs_card_Ico_filter_dvd_ap_sub_le_one M₀ N q a₀ hl_pos hl_cop
      set C_l : ℝ := ((A.filter fun m ↦ Nat.lcm d₁ d₂ ∣ m * q + a₀).card : ℝ)
      have hprod_err : w d₁ * w d₂ * (C_l - (N : ℝ) / (Nat.lcm d₁ d₂ : ℝ)) ≤ |w d₁| * |w d₂| := by
        calc
          w d₁ * w d₂ * (C_l - (N : ℝ) / (Nat.lcm d₁ d₂ : ℝ))
            ≤ |w d₁ * w d₂ * (C_l - (N : ℝ) / (Nat.lcm d₁ d₂ : ℝ))| := le_abs_self _
          _ = |w d₁| * |w d₂| * |C_l - (N : ℝ) / (Nat.lcm d₁ d₂ : ℝ)| := by
              rw [abs_mul, abs_mul]
          _ ≤ |w d₁| * |w d₂| * 1 :=
              mul_le_mul_of_nonneg_left hrem (by positivity)
          _ = |w d₁| * |w d₂| := mul_one _
      linarith [show w d₁ * w d₂ * C_l =
        (N : ℝ) * (w d₁ * w d₂ / (Nat.lcm d₁ d₂ : ℝ)) +
          w d₁ * w d₂ * (C_l - (N : ℝ) / (Nat.lcm d₁ d₂ : ℝ)) by ring]
    calc
      (∑ d₁ ∈ D, ∑ d₂ ∈ D, w d₁ * w d₂ * ((A.filter fun m ↦ Nat.lcm d₁ d₂ ∣ m * q + a₀).card : ℝ))
        ≤ ∑ d₁ ∈ D, ∑ d₂ ∈ D, ((N : ℝ) * (w d₁ * w d₂ / (Nat.lcm d₁ d₂ : ℝ)) + |w d₁| * |w d₂|) :=
          Finset.sum_le_sum fun d₁ hd₁ ↦ Finset.sum_le_sum fun d₂ hd₂ ↦ hpt d₁ hd₁ d₂ hd₂
      _ = (N : ℝ) * (∑ d₁ ∈ D, ∑ d₂ ∈ D, w d₁ * w d₂ / (Nat.lcm d₁ d₂ : ℝ)) +
            (∑ d ∈ D, |w d|) ^ 2 := by
          simp_rw [Finset.sum_add_distrib, ← Finset.mul_sum]
          rw [← Finset.sum_mul, ← sq]
  -- Evaluate the main quadratic form: ∑_{d₁, d₂ ∈ D} w d₁ * w d₂ / lcm(d₁, d₂) = 1 / V
  have hmain_eq : (∑ d₁ ∈ D, ∑ d₂ ∈ D, w d₁ * w d₂ / (Nat.lcm d₁ d₂ : ℝ)) = 1 / V := by
    have hlcm_id : ∀ d₁ ∈ D, ∀ d₂ ∈ D,
        w d₁ * w d₂ / (Nat.lcm d₁ d₂ : ℝ) =
          ∑ k ∈ D, if k ∣ d₁ ∧ k ∣ d₂ then
            (Nat.totient k : ℝ) * (w d₁ / (d₁ : ℝ)) * (w d₂ / (d₂ : ℝ)) else 0 := by
      intro d₁ hd₁ d₂ hd₂
      obtain ⟨hd₁Icc, hd₁sq, hd₁cop⟩ := Finset.mem_filter.mp hd₁
      have hd₁_pos : 0 < d₁ := (Finset.mem_Icc.mp hd₁Icc).1
      have hd₂_pos : 0 < d₂ := (Finset.mem_Icc.mp (Finset.mem_filter.mp hd₂).1).1
      have hl_pos : 0 < Nat.lcm d₁ d₂ := Nat.lcm_pos hd₁_pos hd₂_pos
      have hmul_lcm : (Nat.gcd d₁ d₂ : ℝ) * (Nat.lcm d₁ d₂ : ℝ) = (d₁ : ℝ) * (d₂ : ℝ) := by
        exact_mod_cast Nat.gcd_mul_lcm d₁ d₂
      have hdiv_eq : (Nat.gcd d₁ d₂).divisors = D.filter (fun k ↦ k ∣ d₁ ∧ k ∣ d₂) := by
        ext k
        constructor
        · intro hkdiv
          rcases (Nat.dvd_gcd_iff.mp (Nat.dvd_of_mem_divisors hkdiv)) with ⟨hk1, hk2⟩
          have hk_pos : 1 ≤ k := Nat.pos_of_dvd_of_pos hk1 hd₁_pos
          have hk_z : k ≤ z := (Nat.le_of_dvd hd₁_pos hk1).trans (Finset.mem_Icc.mp hd₁Icc).2
          have hkD : k ∈ D := Finset.mem_filter.mpr
            ⟨Finset.mem_Icc.mpr ⟨hk_pos, hk_z⟩,
              hd₁sq.squarefree_of_dvd hk1, hd₁cop.coprime_dvd_left hk1⟩
          exact Finset.mem_filter.mpr ⟨hkD, hk1, hk2⟩
        · intro hkfilt
          rcases Finset.mem_filter.mp hkfilt with ⟨_, hk1, hk2⟩
          exact Nat.mem_divisors.mpr
            ⟨Nat.dvd_gcd hk1 hk2, (Nat.gcd_pos_of_pos_left d₂ hd₁_pos).ne'⟩
      have hgcd_tot : (Nat.gcd d₁ d₂ : ℝ) =
          ∑ k ∈ D with k ∣ d₁ ∧ k ∣ d₂, (Nat.totient k : ℝ) := by
        rw [← hdiv_eq]
        exact_mod_cast
          (sum_totient_divisors_eq (Nat.gcd d₁ d₂) (Nat.gcd_pos_of_pos_left d₂ hd₁_pos)).symm
      rw [← Finset.sum_filter]
      calc
        w d₁ * w d₂ / (Nat.lcm d₁ d₂ : ℝ)
          = (Nat.gcd d₁ d₂ : ℝ) * (w d₁ / (d₁ : ℝ)) * (w d₂ / (d₂ : ℝ)) := by
              have hd₁R : (d₁ : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hd₁_pos.ne'
              have hd₂R : (d₂ : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hd₂_pos.ne'
              have hlR : (Nat.lcm d₁ d₂ : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hl_pos.ne'
              field_simp [hd₁R, hd₂R, hlR]
              calc
                w d₁ * w d₂ * (d₁ : ℝ) * (d₂ : ℝ)
                  = w d₁ * w d₂ * ((d₁ : ℝ) * (d₂ : ℝ)) := by ring
                _ = w d₁ * w d₂ * ((Nat.gcd d₁ d₂ : ℝ) * (Nat.lcm d₁ d₂ : ℝ)) := by rw [hmul_lcm]
                _ = w d₁ * w d₂ * (Nat.lcm d₁ d₂ : ℝ) * (Nat.gcd d₁ d₂ : ℝ) := by ring
        _ = (∑ k ∈ D with k ∣ d₁ ∧ k ∣ d₂, (Nat.totient k : ℝ)) *
              (w d₁ / (d₁ : ℝ)) * (w d₂ / (d₂ : ℝ)) := by rw [hgcd_tot]
        _ = ∑ k ∈ D with k ∣ d₁ ∧ k ∣ d₂,
              (Nat.totient k : ℝ) * (w d₁ / (d₁ : ℝ)) * (w d₂ / (d₂ : ℝ)) := by
              rw [Finset.sum_mul, Finset.sum_mul]
    calc
      (∑ d₁ ∈ D, ∑ d₂ ∈ D, w d₁ * w d₂ / (Nat.lcm d₁ d₂ : ℝ))
        = ∑ d₁ ∈ D, ∑ d₂ ∈ D, ∑ k ∈ D,
            if k ∣ d₁ ∧ k ∣ d₂ then
              (Nat.totient k : ℝ) * (w d₁ / (d₁ : ℝ)) * (w d₂ / (d₂ : ℝ)) else 0 :=
            Finset.sum_congr rfl fun d₁ hd₁ ↦
              Finset.sum_congr rfl fun d₂ hd₂ ↦ hlcm_id d₁ hd₁ d₂ hd₂
      _ = ∑ k ∈ D, (Nat.totient k : ℝ) * (∑ d ∈ D with k ∣ d, w d / (d : ℝ)) ^ 2 := by
            rw [Finset.sum_congr rfl fun d₁ _ ↦ Finset.sum_comm, Finset.sum_comm]
            refine Finset.sum_congr rfl fun k _ ↦ ?_
            have hfilt_d : (∑ d ∈ D with k ∣ d, w d / (d : ℝ)) =
                ∑ d ∈ D, if k ∣ d then w d / (d : ℝ) else 0 :=
              Finset.sum_filter _ _
            rw [hfilt_d, sq, Finset.sum_mul_sum, Finset.mul_sum]
            refine Finset.sum_congr rfl fun d₁ _ ↦ ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun d₂ _ ↦ ?_
            (by_cases h1 : k ∣ d₁ <;> by_cases h2 : k ∣ d₂ <;> simp [h1, h2]); ring
      _ = ∑ k ∈ D, (Nat.totient k : ℝ) * (ξ k) ^ 2 :=
            Finset.sum_congr rfl fun k hk ↦ by rw [hinv k hk]
      _ = ∑ k ∈ D, ((1 : ℝ) / (Nat.totient k : ℝ)) / V ^ 2 := by
            refine Finset.sum_congr rfl fun k hk ↦ ?_
            have hk_pos : 0 < k := (Finset.mem_Icc.mp (Finset.mem_filter.mp hk).1).1
            have hφk : (Nat.totient k : ℝ) ≠ 0 :=
              Nat.cast_ne_zero.mpr (Nat.totient_pos.mpr hk_pos).ne'
            have hmu_sq : ((-1 : ℝ) ^ primeOmega k) ^ 2 = 1 := by
              rw [← pow_mul, mul_comm, pow_mul]
              norm_num
            dsimp [ξ]
            rw [ite_eq_left hk]
            field_simp [hφk, hV_pos.ne']
            rw [hmu_sq]
      _ = V / V ^ 2 := by rw [← Finset.sum_div]
      _ = 1 / V := by field_simp [hV_pos.ne']
  have herr_le : (∑ d ∈ D, |w d|) ^ 2 ≤ (z : ℝ) ^ 2 := by
    have hsum_le : (∑ d ∈ D, |w d|) ≤ (z : ℝ) := by
      calc
        (∑ d ∈ D, |w d|) ≤ ∑ _d ∈ D, (1 : ℝ) := Finset.sum_le_sum fun d hd ↦ hw_abs d hd
        _ = (D.card : ℝ) := by simp
        _ ≤ ((Finset.Icc 1 z).card : ℝ) :=
              Nat.cast_le.mpr (Finset.card_le_card (Finset.filter_subset _ _))
        _ = (z : ℝ) := by simp
    exact sq_le_sq' (by linarith [Finset.sum_nonneg fun d (_ : d ∈ D) ↦ abs_nonneg (w d)]) hsum_le
  -- Combine with Ward's lower bound on V:
  have hlog_pos : 0 < Real.log ((z : ℝ) + 1) :=
    Real.log_pos (by exact_mod_cast (by omega : 1 < z + 1))
  have hV_lower : ((Nat.totient q : ℝ) / (q : ℝ)) * Real.log ((z : ℝ) + 1) ≤ V :=
    log_mul_totient_div_le_sum_inv_totient_coprime hq
  have hq_pos_R : (0 : ℝ) < (q : ℝ) := Nat.cast_pos.mpr hq
  have hφq_pos_R : (0 : ℝ) < (Nat.totient q : ℝ) := Nat.cast_pos.mpr (Nat.totient_pos.mpr hq)
  have hNV_le : (N : ℝ) * (1 / V) ≤
      ((N : ℝ) * ((q : ℝ) / (Nat.totient q : ℝ))) / Real.log ((z : ℝ) + 1) := by
    have hden_pos : 0 < ((Nat.totient q : ℝ) / (q : ℝ)) * Real.log ((z : ℝ) + 1) := by positivity
    have hinv_le : 1 / V ≤ 1 / (((Nat.totient q : ℝ) / (q : ℝ)) * Real.log ((z : ℝ) + 1)) :=
      one_div_le_one_div_of_le hden_pos hV_lower
    calc
      (N : ℝ) * (1 / V)
        ≤ (N : ℝ) * (1 / (((Nat.totient q : ℝ) / (q : ℝ)) * Real.log ((z : ℝ) + 1))) :=
          mul_le_mul_of_nonneg_left hinv_le (by positivity)
      _ = ((N : ℝ) * ((q : ℝ) / (Nat.totient q : ℝ))) / Real.log ((z : ℝ) + 1) := by
          field_simp [hq_pos_R.ne', hφq_pos_R.ne', hlog_pos.ne']
  rw [primeCountingAP_sub_eq_card_Ioc hx hy]
  change (Pset.card : ℝ) ≤ _
  have hcard_le : (Pset.card : ℝ) ≤ (z : ℝ) + (S.card : ℝ) := by
    rw [hP_split, Nat.cast_add]
    exact add_le_add (Nat.cast_le.mpr hPsmall_le) (Nat.cast_le.mpr hPlarge_le_S)
  rw [hmain_eq] at hquad_split
  linarith [hS_quad, hquad_split, herr_le, hNV_le]

/-! ## Uniform `(2 + ε)` asymptotic Brun–Titchmarsh bound and Titchmarsh's 1929 theorem -/

/-- Uniform asymptotic Brun–Titchmarsh upper bound: for every `ε > 0`, there exists `U₀ > 1`
such that whenever `0 ≤ x`, `1 ≤ q`, `gcd(a, q) = 1`, and `y ≥ U₀ * q`,
`π(x + y; q, a) - π(x; q, a) ≤ (2 + ε) * y / (φ(q) * log(y / q))`. -/
theorem eventually_primeCountingAP_sub_le {ε : ℝ} (hε : 0 < ε) :
    ∃ U₀ : ℝ, 1 < U₀ ∧
      ∀ (x y : ℝ) (q : ℕ) (a : ℤ),
        0 ≤ x → 0 < q → Int.gcd a (q : ℤ) = 1 → U₀ * (q : ℝ) ≤ y →
        ((primeCountingAP (x + y) (q : ℤ) a - primeCountingAP x (q : ℤ) a : ℕ) : ℝ) ≤
          (2 + ε) * y / ((Nat.totient q : ℝ) * Real.log (y / (q : ℝ))) := by
  let ε₀ : ℝ := min ε 1
  have hε₀_pos : 0 < ε₀ := lt_min hε zero_lt_one
  have hε₀_le1 : ε₀ ≤ 1 := min_le_right ε 1
  have hε₀_le : ε₀ ≤ ε := min_le_left ε 1
  let δ : ℝ := ε₀ / 16
  have hδ_pos : 0 < δ := by positivity
  have hδ_le : δ ≤ 1 / 16 := by dsimp [δ]; linarith
  have h2_div : 2 / (1 - 2 * δ) ≤ 2 + ε₀ / 3 := by
    have hden_pos : 0 < 1 - 2 * δ := by linarith
    rw [div_le_iff₀ hden_pos]
    dsimp [δ]
    nlinarith [sq_nonneg ε₀]
  let U₁ : ℝ := (2 / ((2 * δ) * (ε₀ / 16))) ^ (2 / (2 * δ))
  let U₀ : ℝ := max (max U₁ 100) (16 / ε₀)
  refine ⟨U₀, by dsimp [U₀]; linarith [le_max_left (max U₁ 100) (16 / ε₀), le_max_right U₁ 100], ?_⟩
  intro x y q a hx hq hcop hyU
  have hq_pos : (0 : ℝ) < (q : ℝ) := Nat.cast_pos.mpr hq
  let u : ℝ := y / (q : ℝ)
  have hu_ge : U₀ ≤ u := (le_div_iff₀ hq_pos).mpr hyU
  have hu100 : (100 : ℝ) ≤ u :=
    ((le_max_right U₁ 100).trans (le_max_left _ _)).trans hu_ge
  have hu16ε : 16 / ε₀ ≤ u := (le_max_right _ _).trans hu_ge
  have huU₁ : U₁ ≤ u := ((le_max_left U₁ 100).trans (le_max_left _ _)).trans hu_ge
  have hu_pos : 0 < u := by linarith
  have hy_nonneg : 0 ≤ y := by
    have hy_eq : u * (q : ℝ) = y := div_mul_cancel₀ y hq_pos.ne'
    rw [← hy_eq]
    exact mul_nonneg hu_pos.le hq_pos.le
  have hlogu_pos : 0 < Real.log u := Real.log_pos (by linarith)
  let z : ℕ := ⌊u ^ (1 / 2 - δ)⌋₊
  have hexp_ge : (1 / 4 : ℝ) ≤ 1 / 2 - δ := by linarith
  have hpow_ge2 : (2 : ℝ) ≤ u ^ (1 / 2 - δ) := by
    have h2 : (2 : ℝ) = (16 : ℝ) ^ (1 / 4 : ℝ) := by
      rw [show (16 : ℝ) = (2 : ℝ) ^ (4 : ℕ) by norm_num, ← Real.rpow_natCast,
        ← Real.rpow_mul (by norm_num)]
      norm_num
    calc
      (2 : ℝ) = (16 : ℝ) ^ (1 / 4 : ℝ) := h2
      _ ≤ u ^ (1 / 4 : ℝ) := Real.rpow_le_rpow (by norm_num) (by linarith) (by norm_num)
      _ ≤ u ^ (1 / 2 - δ) := Real.rpow_le_rpow_of_exponent_le (by linarith) hexp_ge
  have hz1 : 1 ≤ z := Nat.le_floor (by linarith)
  have hz_gt : u ^ (1 / 2 - δ) < (z : ℝ) + 1 := Nat.lt_floor_add_one _
  have hz_le : (z : ℝ) ≤ u ^ (1 / 2 - δ) := Nat.floor_le (by positivity)
  have hlogz_ge : (1 / 2 - δ) * Real.log u ≤ Real.log ((z : ℝ) + 1) := by
    calc
      (1 / 2 - δ) * Real.log u = Real.log (u ^ (1 / 2 - δ)) := (Real.log_rpow hu_pos _).symm
      _ ≤ Real.log ((z : ℝ) + 1) := Real.log_le_log (by positivity) hz_gt.le
  have hsel := primeCountingAP_sub_le_selberg hx hy_nonneg hq a hcop hz1
  have hφq_pos : (0 : ℝ) < (Nat.totient q : ℝ) := Nat.cast_pos.mpr (Nat.totient_pos.mpr hq)
  have hφq_le_q : (Nat.totient q : ℝ) ≤ (q : ℝ) := Nat.cast_le.mpr (Nat.totient_le q)
  have hN_le : ((⌊u⌋₊ + 2 : ℕ) : ℝ) ≤ u * (1 + ε₀ / 8) := by
    push_cast
    have hfl : (⌊u⌋₊ : ℝ) ≤ u := Nat.floor_le hu_pos.le
    have h2u : (2 : ℝ) ≤ (ε₀ / 8) * u := by
      have := (div_le_iff₀ hε₀_pos).mp hu16ε
      linarith
    linarith
  have hmain_bd :
      (((⌊u⌋₊ + 2 : ℕ) : ℝ) * ((q : ℝ) / (Nat.totient q : ℝ))) / Real.log ((z : ℝ) + 1) ≤
        ((2 + ε₀ / 3) * (1 + ε₀ / 8)) * (y / ((Nat.totient q : ℝ) * Real.log u)) := by
    have hden_ge : ((1 - 2 * δ) / 2) * Real.log u ≤ Real.log ((z : ℝ) + 1) := by linarith
    have hden_pos : 0 < ((1 - 2 * δ) / 2) * Real.log u := mul_pos (by linarith) hlogu_pos
    have hy_eq : u * (q : ℝ) = y := div_mul_cancel₀ y hq_pos.ne'
    calc
      (((⌊u⌋₊ + 2 : ℕ) : ℝ) * ((q : ℝ) / (Nat.totient q : ℝ))) / Real.log ((z : ℝ) + 1)
        ≤ ((u * (1 + ε₀ / 8)) * ((q : ℝ) / (Nat.totient q : ℝ))) /
            (((1 - 2 * δ) / 2) * Real.log u) :=
          (div_le_div_of_nonneg_right
            (mul_le_mul_of_nonneg_right hN_le (by positivity))
            (hden_pos.trans_le hden_ge).le).trans
            (div_le_div_of_nonneg_left (by positivity) hden_pos hden_ge)
      _ = (2 / (1 - 2 * δ)) * (1 + ε₀ / 8) *
            ((u * (q : ℝ)) / ((Nat.totient q : ℝ) * Real.log u)) := by
          have h12 : (1 : ℝ) - 2 * δ ≠ 0 := by linarith
          field_simp [hφq_pos.ne', hlogu_pos.ne', h12]
      _ ≤ ((2 + ε₀ / 3) * (1 + ε₀ / 8)) * (y / ((Nat.totient q : ℝ) * Real.log u)) := by
          rw [hy_eq]
          exact mul_le_mul_of_nonneg_right
            (mul_le_mul_of_nonneg_right h2_div (by positivity)) (by positivity)
  have hzz_bd : (z : ℝ) + (z : ℝ) ^ 2 ≤ (ε₀ / 8) * (y / ((Nat.totient q : ℝ) * Real.log u)) := by
    have hz1_R : (1 : ℝ) ≤ (z : ℝ) := by exact_mod_cast hz1
    have hz_le_sq : (z : ℝ) ≤ (z : ℝ) ^ 2 := by nlinarith
    have hz_sq_le : (z : ℝ) ^ 2 ≤ u / u ^ (2 * δ) := by
      calc
        (z : ℝ) ^ 2 ≤ (u ^ (1 / 2 - δ)) ^ (2 : ℕ) :=
          pow_le_pow_left₀ (by positivity) hz_le 2
        _ = u ^ ((1 / 2 - δ) * 2) := by
          rw [← Real.rpow_natCast, ← Real.rpow_mul hu_pos.le]
          norm_num
        _ = u ^ (1 - 2 * δ) := by congr 1; ring
        _ = u / u ^ (2 * δ) := by rw [Real.rpow_sub hu_pos, Real.rpow_one]
    have hu2δ_pos : 0 < u ^ (2 * δ) := Real.rpow_pos_of_pos hu_pos (2 * δ)
    have hlog_u_le : Real.log u ≤ (ε₀ / 16) * u ^ (2 * δ) :=
      log_le_mul_rpow_of_ge_sieve (by positivity : 0 < 2 * δ) (by positivity)
        (by linarith) huU₁
    have h2u_div : 2 * (u / u ^ (2 * δ)) ≤ (ε₀ / 8) * (u / Real.log u) := by
      have h1 : 2 * (u / u ^ (2 * δ)) = (2 * u) / u ^ (2 * δ) := by ring
      have h2 : (ε₀ / 8) * (u / Real.log u) = ((ε₀ / 8) * u) / Real.log u := by ring
      rw [h1, h2, div_le_div_iff₀ hu2δ_pos hlogu_pos]
      nlinarith [hu_pos, hlog_u_le]
    have hu_to_y : u / Real.log u ≤ y / ((Nat.totient q : ℝ) * Real.log u) := by
      have hy_eq : u = y / (q : ℝ) := rfl
      rw [hy_eq, div_div]
      exact div_le_div_of_nonneg_left hy_nonneg (mul_pos hφq_pos hlogu_pos)
        (mul_le_mul_of_nonneg_right hφq_le_q hlogu_pos.le)
    calc
      (z : ℝ) + (z : ℝ) ^ 2 ≤ 2 * (u / u ^ (2 * δ)) := by linarith
      _ ≤ (ε₀ / 8) * (u / Real.log u) := h2u_div
      _ ≤ (ε₀ / 8) * (y / ((Nat.totient q : ℝ) * Real.log u)) :=
        mul_le_mul_of_nonneg_left hu_to_y (by positivity)
  have hcoeff : (2 + ε₀ / 3) * (1 + ε₀ / 8) + ε₀ / 8 ≤ 2 + ε := by
    nlinarith [hε₀_pos, hε₀_le1, hε₀_le]
  have hrhs_pos : 0 ≤ y / ((Nat.totient q : ℝ) * Real.log u) := by positivity
  calc
    ((primeCountingAP (x + y) (q : ℤ) a - primeCountingAP x (q : ℤ) a : ℕ) : ℝ)
      ≤ ((2 + ε₀ / 3) * (1 + ε₀ / 8) + ε₀ / 8) * (y / ((Nat.totient q : ℝ) * Real.log u)) := by
        linarith [hsel, hmain_bd, hzz_bd]
    _ ≤ (2 + ε) * (y / ((Nat.totient q : ℝ) * Real.log u)) :=
        mul_le_mul_of_nonneg_right hcoeff hrhs_pos
    _ = (2 + ε) * y / ((Nat.totient q : ℝ) * Real.log u) := by ring

/-- **Titchmarsh's Brun–Titchmarsh theorem (1929)** (blueprint Theorem `brun-titchmarsh-1929`):
for fixed `0 < θ < 1`, there exists `C > 0` such that whenever `2 ≤ x`, `1 ≤ q ≤ x ^ θ`,
and `gcd(a, q) = 1`, one has `π(x; q, a) ≤ C * x / (φ(q) * log x)`. -/
theorem brun_titchmarsh_1929 {θ : ℝ} (_hθ0 : 0 < θ) (hθ1 : θ < 1) :
    ∃ C : ℝ, 0 < C ∧
      ∀ (x : ℝ) (q : ℕ) (a : ℤ),
        2 ≤ x → 0 < q → (q : ℝ) ≤ x ^ θ → Int.gcd a (q : ℤ) = 1 →
        (primeCountingAP x (q : ℤ) a : ℝ) ≤ C * x / ((Nat.totient q : ℝ) * Real.log x) := by
  obtain ⟨U₀, hU₀, hbt⟩ := eventually_primeCountingAP_sub_le (by norm_num : (0 : ℝ) < 1)
  have h1θ : 0 < 1 - θ := by linarith
  let X₀ : ℝ := max 2 (U₀ ^ (1 / (1 - θ)))
  let C : ℝ := max (3 / (1 - θ)) (X₀ * Real.log X₀)
  refine ⟨C, lt_of_lt_of_le (by positivity) (le_max_left _ _), ?_⟩
  intro x q a hx2 hq hqxθ hcop
  have hx_pos : 0 < x := by linarith
  have hlogx_pos : 0 < Real.log x := Real.log_pos (by linarith)
  have hφq_pos : (0 : ℝ) < (Nat.totient q : ℝ) := Nat.cast_pos.mpr (Nat.totient_pos.mpr hq)
  by_cases hxX : X₀ ≤ x
  · have hUx : U₀ ^ (1 / (1 - θ)) ≤ x := (le_max_right _ _).trans hxX
    have hU_le : U₀ ≤ x ^ (1 - θ) := by
      calc
        U₀ = (U₀ ^ (1 / (1 - θ))) ^ (1 - θ) := by
          rw [← Real.rpow_mul (by linarith [hU₀]),
            show (1 / (1 - θ)) * (1 - θ) = 1 by field_simp [h1θ.ne'], Real.rpow_one]
        _ ≤ x ^ (1 - θ) :=
          Real.rpow_le_rpow (Real.rpow_nonneg (by linarith [hU₀]) _) hUx h1θ.le
    have hx_sub : x ^ (1 - θ) = x / x ^ θ := by
      rw [Real.rpow_sub hx_pos, Real.rpow_one]
    have hq_pos_R : (0 : ℝ) < (q : ℝ) := Nat.cast_pos.mpr hq
    have hUq_le_x : U₀ * (q : ℝ) ≤ x := by
      have : U₀ ≤ x / (q : ℝ) :=
        hU_le.trans (by
          rw [hx_sub]
          exact div_le_div_of_nonneg_left hx_pos.le hq_pos_R hqxθ)
      exact (le_div_iff₀ hq_pos_R).mp this
    have hpi0 : primeCountingAP 0 (q : ℤ) a = 0 := by
      rw [primeCountingAP_of_nonneg le_rfl, Finset.card_eq_zero, Finset.filter_eq_empty_iff]
      intro p hp
      have hp0 : p = 0 := by simp at hp; omega
      subst hp0
      exact fun ⟨h0, _⟩ ↦ Nat.not_prime_zero h0
    have hraw := hbt 0 x q a le_rfl hq hcop hUq_le_x
    rw [zero_add, hpi0, Nat.sub_zero, show (2 + 1 : ℝ) = 3 by norm_num] at hraw
    have hlog_xq : (1 - θ) * Real.log x ≤ Real.log (x / (q : ℝ)) := by
      have hdiv_ge : x ^ (1 - θ) ≤ x / (q : ℝ) := by
        rw [hx_sub]
        exact div_le_div_of_nonneg_left hx_pos.le hq_pos_R hqxθ
      calc
        (1 - θ) * Real.log x = Real.log (x ^ (1 - θ)) := (Real.log_rpow hx_pos _).symm
        _ ≤ Real.log (x / (q : ℝ)) := Real.log_le_log (by positivity) hdiv_ge
    calc
      (primeCountingAP x (q : ℤ) a : ℝ)
        ≤ 3 * x / ((Nat.totient q : ℝ) * Real.log (x / (q : ℝ))) := hraw
      _ ≤ 3 * x / ((Nat.totient q : ℝ) * ((1 - θ) * Real.log x)) :=
          div_le_div_of_nonneg_left (by positivity)
            (mul_pos hφq_pos (mul_pos h1θ hlogx_pos))
            (mul_le_mul_of_nonneg_left hlog_xq hφq_pos.le)
      _ = (3 / (1 - θ)) * x / ((Nat.totient q : ℝ) * Real.log x) := by
          field_simp [hφq_pos.ne', h1θ.ne', hlogx_pos.ne']
      _ ≤ C * x / ((Nat.totient q : ℝ) * Real.log x) := by
          refine div_le_div_of_nonneg_right ?_ (by positivity)
          exact mul_le_mul_of_nonneg_right (le_max_left _ _) hx_pos.le
  · have hx_lt : x < X₀ := not_le.mp hxX
    have hpi_le_x : (primeCountingAP x (q : ℤ) a : ℝ) ≤ x := by
      rw [primeCountingAP_of_nonneg hx_pos.le]
      have hsub : (Finset.range (⌊x⌋₊ + 1)).filter
          (fun p ↦ Nat.Prime p ∧ (q : ℤ) ∣ ((p : ℤ) - a)) ⊆ Finset.Icc 1 ⌊x⌋₊ := by
        intro p hp
        obtain ⟨hp_lt, hp_prime, _⟩ := Finset.mem_filter.mp hp
        rw [Finset.mem_range] at hp_lt
        exact Finset.mem_Icc.mpr ⟨hp_prime.pos, by omega⟩
      calc
        (((Finset.range (⌊x⌋₊ + 1)).filter _).card : ℝ)
          ≤ ((Finset.Icc 1 ⌊x⌋₊).card : ℝ) := Nat.cast_le.mpr (Finset.card_le_card hsub)
        _ = (⌊x⌋₊ : ℝ) := by simp
        _ ≤ x := Nat.floor_le hx_pos.le
    have hφq_le_X₀ : (Nat.totient q : ℝ) ≤ X₀ := by
      calc
        (Nat.totient q : ℝ) ≤ (q : ℝ) := Nat.cast_le.mpr (Nat.totient_le q)
        _ ≤ x ^ θ := hqxθ
        _ ≤ x ^ (1 : ℝ) := Real.rpow_le_rpow_of_exponent_le (by linarith) hθ1.le
        _ = x := Real.rpow_one x
        _ ≤ X₀ := hx_lt.le
    have hlogx_le : Real.log x ≤ Real.log X₀ := Real.log_le_log hx_pos hx_lt.le
    rw [le_div_iff₀ (mul_pos hφq_pos hlogx_pos)]
    calc
      (primeCountingAP x (q : ℤ) a : ℝ) * ((Nat.totient q : ℝ) * Real.log x)
        ≤ x * (X₀ * Real.log X₀) :=
          mul_le_mul hpi_le_x (mul_le_mul hφq_le_X₀ hlogx_le hlogx_pos.le (by positivity))
            (by positivity) hx_pos.le
      _ = (X₀ * Real.log X₀) * x := by ring
      _ ≤ C * x := mul_le_mul_of_nonneg_right (le_max_right _ _) hx_pos.le

end Expdb

end
