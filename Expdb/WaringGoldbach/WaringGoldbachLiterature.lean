/-
Copyright (c) 2026 Expdb contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Expdb contributors
-/
module

public import Expdb.WaringGoldbach.Schnirelmann
public import Expdb.WaringGoldbach.WaringGoldbach
public import Mathlib.Analysis.Asymptotics.Defs
public import Mathlib.NumberTheory.LSeries.DirichletContinuation

/-!
# Literature theorems and tables for Waring, Waring–Goldbach, and Schnirelmann problems

This module records the external literature theorems and upper-bound tables from the blueprint's
Waring and Goldbach type problems, and Schnirelman's constant chapter
(`waring-goldbach-schnirelman-chapter`).
-/

@[expose] public section

open Filter Topology

noncomputable section

namespace Expdb

/-! ## Section 1 literature: Hilbert–Linnik, Mahler, Davenport, Brüdern–Wooley, Kamke -/

/-- Statement of Hilbert and Linnik's theorem (1909/1943): `g(k)` exists (`A_k` is an additive
basis) for every `k ≥ 1` (blueprint Theorem `HilbertExistence`). -/
def LinnikHilbertWaringStatement : Prop :=
  ∀ k : ℕ, 1 ≤ k → IsAdditiveBasis (kthPowers k)

/-- Statement of Mahler's theorem (1957): the ideal formula `waringIdealSmallG k` equals `g(k)`
with at most finitely many exceptions `k ≥ 1`. -/
def MahlerWaringIdealFormulaStatement : Prop :=
  ∀ᶠ k : ℕ in atTop, waringSmallG k = waringIdealSmallG k

/-- Statement of Davenport's theorem (1939): `G(4) = 16`. -/
def DavenportBigGFourStatement : Prop :=
  waringBigG 4 = 16

/-- Statement of the five known exact values of `G₁(k)` in Table `tab:G1values`:
`G₁(3) = 4` (Davenport 1939), `G₁(4) = 15` (Hardy–Littlewood 1925), `G₁(8) = 32` (Vaughan 1986),
`G₁(16) = 64` and `G₁(32) = 128` (Wooley 1992). -/
def KnownWaringDensityG1Statement : Prop :=
  waringDensityG1 3 = 4 ∧
  waringDensityG1 4 = 15 ∧
  waringDensityG1 8 = 32 ∧
  waringDensityG1 16 = 64 ∧
  waringDensityG1 32 = 128

/-- Statement of Brüdern and Wooley's general upper bound (2022) on `G(k)`
(blueprint Theorem `BW2022`). -/
def BrudernWooley2022Statement : Prop :=
  (∃ C₁ C₂ : ℝ, ∀ k : ℕ, 1 ≤ k →
    (waringBigG k : ℝ) < (k : ℝ) * (Real.log (k : ℝ) + C₁) + C₂) ∧
  (∀ k : ℕ, 1 ≤ k →
    waringBigG k ≤ ⌈(k : ℝ) * (Real.log (k : ℝ) + (420032 : ℝ) / 100000)⌉₊)

/-- Statement of Linnik's upper bound `G(3) ≤ 7` (1943)
(blueprint Theorem `linnik-G3-upper`). -/
def LinnikCubesSevenStatement : Prop :=
  IsAsymptoticBasisOfOrder (kthPowers 3) 7 ∧ waringBigG 3 ≤ 7

/-- Table `tab:Gkforsmallk` of best known upper bounds and conjectured values `(k, bound, conj)`
for `G(k)` in the range `7 ≤ k ≤ 20`. -/
def smallWaringBigGTable : List (ℕ × ℕ × ℕ) :=
  [(7, 31, 8), (8, 39, 32), (9, 47, 13), (10, 55, 12), (11, 63, 12),
   (12, 72, 16), (13, 81, 14), (14, 89, 15), (15, 97, 16), (16, 105, 64),
   (17, 113, 18), (18, 121, 27), (19, 129, 20), (20, 137, 25)]

/-- Statement that `G(k)` satisfies all best known upper bounds in Table `tab:Gkforsmallk`
(`7 ≤ k ≤ 20`). -/
def SmallWaringBigGBoundsStatement : Prop :=
  ∀ entry ∈ smallWaringBigGTable, waringBigG entry.1 ≤ entry.2.1

/-- Statement of Kamke's polynomial Waring theorem (1921) for nonnegative-valued integer
polynomials with no fixed divisor `d > 1` (blueprint Theorem `kamke-thm`). -/
def KamkePolynomialBasisStatement : Prop :=
  ∀ f : ℕ → ℕ,
    (∃ P : Polynomial ℤ, (∀ n : ℕ, P.eval (n : ℤ) = (f n : ℤ)) ∧ 1 ≤ P.natDegree) →
    (¬ ∃ d : ℕ, 1 < d ∧ ∀ n : ℕ, d ∣ f n) →
    ∃ k N : ℕ, 1 ≤ k ∧ ∀ m : ℕ, N < m → m ∈ iteratedSumset (Set.range f) k

/-- Generalized Riemann Hypothesis for Dirichlet `L`-functions, used in Wooley's conditional mixed
Waring theorem. -/
def GeneralizedRiemannHypothesisL : Prop :=
  ∀ (q : ℕ) [NeZero q] (χ : DirichletCharacter ℂ q) (s : ℂ),
    DirichletCharacter.LFunction χ s = 0 → 0 < s.re → s.re < 1 → s.re = 1 / 2

/-- Statement of Wooley's conditional theorem under GRH for
`x₁^2 + x₂^2 + x₃^3 + x₄^3 + x₅^6 + x₆^6 = n` (blueprint Theorem `wooley-grh-thm`). -/
def WooleyMixedPowersGRHStatement : Prop :=
  GeneralizedRiemannHypothesisL →
    let kVec : Fin 6 → ℕ := ![2, 2, 3, 3, 6, 6]
    (∃ N₀ : ℕ, ∀ n : ℕ, N₀ < n → IsGeneralizedWaringSolvable kVec n) ∧
    (∀ ε : ℝ, 0 < ε →
      Asymptotics.IsBigO atTop
        (fun N : ℕ ↦ (posCount {n : ℕ | ¬ IsGeneralizedWaringSolvable kVec n} N : ℝ))
        (fun N : ℕ ↦ (Real.log (N : ℝ)) ^ ((3 : ℝ) + ε)))

/-! ## Section 2 literature: Liu–Wooley–Yu, Kawada–Wooley, Zhao, Kumchev–Wooley -/

/-- Statement of Liu, Wooley, and Yu's exception bound `E(N) ≪ N^{3/8 + ε}` for four squares of
primes (2004; blueprint Theorem `liu-wooley-yu`). -/
def LiuWooleyYuFourPrimeSquaresStatement : Prop :=
  ∀ ε : ℝ, 0 < ε →
    Asymptotics.IsBigO atTop
      (fun N : ℕ ↦ (goldbachFourSquaresExceptions N : ℝ))
      (fun N : ℕ ↦ (N : ℝ) ^ ((3 : ℝ) / 8 + ε))

/-- Statement of Wooley and Kawada's Waring–Goldbach bounds for fourth and fifth powers (2001;
blueprint Theorem `wooley-kawada-2001`). -/
def WooleyKawada2001Statement : Prop :=
  IsWaringGoldbachOrder 4 14 ∧
  waringGoldbachH 4 ≤ 14 ∧
  (∀ A : ℝ, 0 < A →
    Asymptotics.IsBigO atTop
      (fun N : ℕ ↦
        (posCount {n : ℕ | n % 240 = 7 ∧ n ∉ iteratedSumset (primeKthPowers 4) 7} N : ℝ))
      (fun N : ℕ ↦ (N : ℝ) * (Real.log (N : ℝ)) ^ (-A))) ∧
  IsWaringGoldbachOrder 5 21 ∧
  waringGoldbachH 5 ≤ 21 ∧
  (∀ A : ℝ, 0 < A →
    Asymptotics.IsBigO atTop
      (fun N : ℕ ↦
        (posCount {n : ℕ | n % 2 = 1 ∧ n ∉ iteratedSumset (primeKthPowers 5) 11} N : ℝ))
      (fun N : ℕ ↦ (N : ℝ) * (Real.log (N : ℝ)) ^ (-A)))

/-- Statement of Zhao's 2014 improvements `H(4) ≤ 13` and `H(6) ≤ 32`. -/
def Zhao2014WaringGoldbachStatement : Prop :=
  waringGoldbachH 4 ≤ 13 ∧ waringGoldbachH 6 ≤ 32

/-- Table `tab:Hkbounds` of best known upper bounds `(k, bound)` for `H(k)` (`7 ≤ k ≤ 20`). -/
def waringGoldbachHBoundsTable : List (ℕ × ℕ) :=
  [(7, 45), (8, 57), (9, 69), (10, 81), (11, 93), (12, 107), (13, 121),
   (14, 134), (15, 149), (16, 163), (17, 177), (18, 193), (19, 207), (20, 223)]

/-- Statement of Kumchev and Wooley's asymptotic upper bound on `H(k)` and Table `tab:Hkbounds`
(2016; blueprint Theorem `kumchev-wooley-2016`). -/
def KumchevWooley2016Statement : Prop :=
  (∀ᶠ k : ℕ in atTop,
    (waringGoldbachH k : ℝ) ≤
      (4 * (k : ℝ) - 2) * Real.log (k : ℝ) - (2 * Real.log 2 - 1) * (k : ℝ) - 3) ∧
  (∀ entry ∈ waringGoldbachHBoundsTable, waringGoldbachH entry.1 ≤ entry.2)

/-! ## Section 3 literature: Schnirelmann on primes, Romanoff, Linnik, Ruzsa -/

/-- Statement of Schnirelmann's prime sumset density theorem `δ(ℙ + ℙ) > 0` and finite basis order
for the primes (1933; blueprint Theorem `schnirelmann-primes`). -/
def SchnirelmannPrimeBasisStatement : Prop :=
  0 < lowerAsymptoticDensity (sumset primeSet primeSet) ∧
  ∃ C : ℕ, 1 ≤ C ∧ ∀ n : ℕ, 2 ≤ n → IsPrimeSumAtMost C n

/-- The Romanoff set `𝔖_a = {p + a^k | p prime, k ≥ 1}`
(blueprint Theorem `romanoff-thm`). -/
def romanoffSet (a : ℕ) : Set ℕ :=
  {m : ℕ | ∃ p k : ℕ, p.Prime ∧ 1 ≤ k ∧ p + a ^ k = m}

/-- Statement of Romanoff's theorem (1934): for every `a ≥ 2`, `σ(𝔖_a) > 0`, and hence `0 ∪ 𝔖_a`
is an additive basis (blueprint Theorem `romanoff-thm`). -/
def RomanoffTheoremStatement : Prop :=
  ∀ a : ℕ, 2 ≤ a → 0 < schnirelmannDensity (romanoffSet a)

/-- Deduction from Romanoff's density bound `σ(𝔖_a) > 0` and Schnirelmann's additive basis theorem
`schnirelmann_additive_basis` that `{0} ∪ 𝔖_a` is an additive basis of `ℕ`, so every natural
number is a sum of at most `C_a` primes and `C_a` powers of `a`. -/
theorem romanoff_additive_basis_of_density
    (hrom : RomanoffTheoremStatement) {a : ℕ} (ha : 2 ≤ a) :
    IsAdditiveBasis (insert 0 (romanoffSet a)) := by
  have hcnt : ∀ n : ℕ, posCount (insert 0 (romanoffSet a)) n = posCount (romanoffSet a) n := by
    classical
    intro n
    unfold posCount
    congr 1
    ext x
    simp only [Finset.mem_filter, Finset.mem_Icc, Set.mem_insert_iff]
    refine ⟨fun ⟨hx, hmem⟩ ↦ ⟨hx, hmem.resolve_left (by omega)⟩,
      fun ⟨hx, hmem⟩ ↦ ⟨hx, Or.inr hmem⟩⟩
  have hdens : schnirelmannDensity (insert 0 (romanoffSet a)) =
      schnirelmannDensity (romanoffSet a) := by
    simp only [schnirelmannDensity, hcnt]
  refine (schnirelmann_additive_basis (Set.mem_insert 0 _) ?_).1
  rw [hdens]
  exact hrom a ha

/-- Statement of Linnik's 1933 existence of an essential component that is not an additive basis. -/
def LinnikNonBasisEssentialComponentStatement : Prop :=
  ∃ B : Set ℕ, 0 ∈ B ∧ IsEssentialComponent B ∧ ¬ IsAdditiveBasis B

/-- Statement of Ruzsa's 1987 optimal growth theorem for essential components: for every `ε > 0`
there exists an essential component `H` with `#(H ∩ J_n) ≪ (log n)^{1 + ε}`, whereas no essential
component satisfies `#(H ∩ J_n) ≪ (log n)^{1 + o(1)}`. -/
def RuzsaEssentialComponentTheoremStatement : Prop :=
  (∀ ε : ℝ, 0 < ε →
    ∃ H : Set ℕ, 0 ∈ H ∧ IsEssentialComponent H ∧
      Asymptotics.IsBigO atTop
        (fun n : ℕ ↦ (posCount H n : ℝ))
        (fun n : ℕ ↦ (Real.log (n : ℝ)) ^ ((1 : ℝ) + ε))) ∧
  (¬ ∃ H : Set ℕ, 0 ∈ H ∧ IsEssentialComponent H ∧
      ∀ ε : ℝ, 0 < ε →
        Asymptotics.IsBigO atTop
          (fun n : ℕ ↦ (posCount H n : ℝ))
          (fun n : ℕ ↦ (Real.log (n : ℝ)) ^ ((1 : ℝ) + ε)))

end Expdb

end
