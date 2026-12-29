/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.WaringGoldbach.AdditiveBasis
public import Mathlib.Data.Finset.Max
public import Mathlib.Data.Nat.Prime.Basic

/-!
# Waring–Goldbach local conditions and `H(k)`

This module formalizes Section 2 (`Goldbach-Style Problems`) of the blueprint's Waring and
Goldbach type problems, and Schnirelman's constant chapter (`waring-goldbach-schnirelman-chapter`),
defining prime `k`-th powers, the Kawada–Wooley local exponent `θ(p, k)`, `γ(k, p)`, the local
modulus `K(k)` (with kernel-checked evaluations `K(4) = 240` and `K(5) = 2`), and the
Waring–Goldbach order `H(k)`.
-/

@[expose] public section

namespace Expdb

/-! ## Computable Kawada–Wooley local modulus `K(k)` -/

/-- The computable `p`-adic exponent `θ(p, k) = #{1 ≤ e ≤ k | p^e ∣ k}`, equal to the greatest
power of `p` dividing `k` whenever `p > 1` and `k > 0`. -/
def waringGoldbachTheta (p k : ℕ) : ℕ :=
  ((Finset.Icc 1 k).filter (fun e ↦ p ^ e ∣ k)).card

private lemma self_lt_two_pow : ∀ m : ℕ, m < 2 ^ m
  | 0 => by decide
  | m + 1 => by
    have ih := self_lt_two_pow m
    rw [pow_succ]
    omega

private lemma filter_pow_dvd_eq_Icc {p k : ℕ} (_hp : 1 < p) (_hk : 0 < k) :
    (Finset.Icc 1 k).filter (fun e ↦ p ^ e ∣ k) = Finset.Icc 1 (waringGoldbachTheta p k) := by
  let S : Finset ℕ := (Finset.Icc 1 k).filter (fun e ↦ p ^ e ∣ k)
  change S = Finset.Icc 1 S.card
  by_cases hS : S.Nonempty
  · let M : ℕ := S.max' hS
    have hM_mem : M ∈ S := Finset.max'_mem S hS
    have hM_Icc : 1 ≤ M ∧ M ≤ k := Finset.mem_Icc.mp (Finset.mem_filter.mp hM_mem).1
    have hM_dvd : p ^ M ∣ k := (Finset.mem_filter.mp hM_mem).2
    have hS_eq : S = Finset.Icc 1 M := by
      ext e
      simp only [S, Finset.mem_filter, Finset.mem_Icc]
      refine ⟨fun ⟨⟨he1, hek⟩, hed⟩ ↦ ⟨he1,
          Finset.le_max' S e (Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨he1, hek⟩, hed⟩)⟩,
        fun ⟨he1, heM⟩ ↦ ⟨⟨he1, le_trans heM hM_Icc.2⟩,
          dvd_trans (Nat.pow_dvd_pow p heM) hM_dvd⟩⟩
    have hcard : S.card = M := by
      rw [hS_eq, Nat.card_Icc]
      omega
    rw [hcard, hS_eq]
  · have hEmpty : S = ∅ := Finset.not_nonempty_iff_eq_empty.mp hS
    rw [hEmpty, Finset.card_empty]
    simp

/-- For `p > 1` and `k > 0`, `p ^ θ(p, k)` divides `k`. -/
theorem pow_waringGoldbachTheta_dvd {p k : ℕ} (hp : 1 < p) (hk : 0 < k) :
    p ^ waringGoldbachTheta p k ∣ k := by
  rcases Nat.eq_zero_or_pos (waringGoldbachTheta p k) with h0 | hpos
  · rw [h0, pow_zero]
    exact one_dvd k
  · have hmem : waringGoldbachTheta p k ∈ (Finset.Icc 1 k).filter (fun e ↦ p ^ e ∣ k) := by
      rw [filter_pow_dvd_eq_Icc hp hk]
      exact Finset.mem_Icc.mpr ⟨hpos, le_rfl⟩
    exact (Finset.mem_filter.mp hmem).2

/-- For `p > 1` and `k > 0`, `p ^ (θ(p, k) + 1)` does not divide `k`. -/
theorem not_pow_waringGoldbachTheta_succ_dvd {p k : ℕ} (hp : 1 < p) (hk : 0 < k) :
    ¬ p ^ (waringGoldbachTheta p k + 1) ∣ k := by
  intro hdvd
  have hle_k : waringGoldbachTheta p k + 1 ≤ k := by
    have hpow_le : p ^ (waringGoldbachTheta p k + 1) ≤ k := Nat.le_of_dvd hk hdvd
    have h2_le : 2 ^ (waringGoldbachTheta p k + 1) ≤ p ^ (waringGoldbachTheta p k + 1) :=
      Nat.pow_le_pow_left hp _
    have hlt := self_lt_two_pow (waringGoldbachTheta p k + 1)
    omega
  have hmem : waringGoldbachTheta p k + 1 ∈ (Finset.Icc 1 k).filter (fun e ↦ p ^ e ∣ k) :=
    Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨by omega, hle_k⟩, hdvd⟩
  rw [filter_pow_dvd_eq_Icc hp hk] at hmem
  have hle := (Finset.mem_Icc.mp hmem).2
  omega

/-- The local prime-power exponent `γ(k, p)` of Kawada and Wooley: `θ + 2` if `p = 2` and `θ > 0`,
and `θ + 1` otherwise. -/
def waringGoldbachGamma (k p : ℕ) : ℕ :=
  let θ := waringGoldbachTheta p k
  if p = 2 ∧ 0 < θ then θ + 2 else θ + 1

/-- The Kawada–Wooley local modulus `K(k) = ∏_{p prime, (p - 1) ∣ k} p^{γ(k, p)}`
(blueprint Section `When k = 4, 5`). -/
def waringGoldbachModulus (k : ℕ) : ℕ :=
  ∏ p ∈ (Finset.Icc 2 (k + 1)).filter (fun p ↦ p.Prime ∧ (p - 1) ∣ k),
    p ^ waringGoldbachGamma k p

/-- Exact evaluation `K(4) = 240` (`2^4 * 3^1 * 5^1 = 240`). -/
theorem waringGoldbachModulus_four :
    waringGoldbachModulus 4 = 240 := by
  decide

/-- Exact evaluation `K(5) = 2` (`2^1 = 2`). -/
theorem waringGoldbachModulus_five :
    waringGoldbachModulus 5 = 2 := by
  decide

/-! ## Prime `k`-th powers, four-prime-squares exceptions, and `H(k)` -/

noncomputable section

/-- The set `{p^k | p prime}` of `k`-th powers of prime numbers
(blueprint equation `GoldbachEqn`). -/
def primeKthPowers (k : ℕ) : Set ℕ :=
  {m : ℕ | ∃ p : ℕ, p.Prime ∧ p ^ k = m}

/-- Exception count `E(N)` for integers `1 ≤ n ≤ N` with `n ≡ 4 (mod 24)` that cannot be written
as a sum of four squares of primes (blueprint Theorem `liu-wooley-yu`). -/
def goldbachFourSquaresExceptions (N : ℕ) : ℕ := by
  classical
  exact ((Finset.Icc 1 N).filter
    (fun n ↦ n % 24 = 4 ∧ n ∉ iteratedSumset (primeKthPowers 2) 4)).card

/-- Predicate that `s ≥ 1` prime `k`-th powers represent every sufficiently large integer `n`
satisfying the local congruence condition `n ≡ s (mod K(k))` (blueprint Definition `H-def`). -/
def IsWaringGoldbachOrder (k s : ℕ) : Prop :=
  1 ≤ s ∧
    ∃ N : ℕ, ∀ n : ℕ, N < n →
      n % waringGoldbachModulus k = s % waringGoldbachModulus k →
        n ∈ iteratedSumset (primeKthPowers k) s

/-- The Waring–Goldbach function `H(k)` (blueprint Definition `H-def`). -/
def waringGoldbachH (k : ℕ) : ℕ :=
  sInf {s : ℕ | IsWaringGoldbachOrder k s}

end

end Expdb
