import ArgLS.Model

/-!
# Copying by an unphased diploid

The hidden state is an ordered pair of nodes. The homologues move independently, and a
genotype couples them because it records only the number of copies of allele 1. The two
alleles are `false` (allele 0) and `true` (allele 1).
-/

open Finset

namespace ArgLS

/-- An observed genotype: two copies of the same allele, or a heterozygote. -/
inductive Genotype
  | hom (a : Bool)
  | het
  deriving DecidableEq, Fintype

section Pair

variable {N K : Type*} [Fintype N] [DecidableEq N] [CommSemiring K]

/-- Each homologue starts independently. -/
def pairStart (s : N → K) (x : N × N) : K := s x.1 * s x.2

/-- Each homologue moves independently. -/
def pairTrans (T : ℕ → N → N → K) (j : ℕ) (x y : N × N) : K := T j x.1 y.1 * T j x.2 y.2

/-- The weight of a genotype given the emission weights `ε a u` of one homologue. For a
missing genotype each homologue contributes `w`. -/
def genoEmission (ε : Bool → N → K) (w : K) : Option Genotype → N × N → K
  | none, _ => w * w
  | some (.hom a), x => ε a x.1 * ε a x.2
  | some .het, x => ε false x.1 * ε true x.2 + ε true x.1 * ε false x.2

/-- The emission weight of one homologue when the phase bit is `x`: the bit is the allele it
carries at a heterozygote, and has no effect elsewhere. -/
def hapEmission (ε : Bool → N → K) (w : K) : Option Genotype → Bool → N → K
  | none, _, _ => w
  | some (.hom a), _, u => ε a u
  | some .het, x, u => ε x u

/-- The transition of the weight matrix is `Tᵀ F T`, followed by the observation. -/
theorem fwd_pair_succ (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N × N → K) (m : ℕ) (u v : N) :
    fwd (pairStart s) (pairTrans T) e (m + 1) (u, v) =
      (∑ a, ∑ b, T (m + 1) a u * fwd (pairStart s) (pairTrans T) e m (a, b) * T (m + 1) b v) *
        e (m + 1) (u, v) := by
  simp only [fwd, pairTrans, Fintype.sum_prod_type]
  congr 1
  exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring

/-- If the emission weights factorise, so do the forward weights. -/
theorem fwd_pair (s : N → K) (T : ℕ → N → N → K) (e e' : ℕ → N → K) (m : ℕ) (x : N × N) :
    fwd (pairStart s) (pairTrans T) (fun j y => e j y.1 * e' j y.2) m x =
      fwd s T e m x.1 * fwd s T e' m x.2 := by
  induction m generalizing x with
  | zero => simp only [fwd, pairStart]; ring
  | succ m ih =>
    simp only [fwd, ih, pairTrans, Fintype.sum_prod_type]
    rw [show (∑ u, fwd s T e m u * T (m + 1) u x.1) * e (m + 1) x.1 *
        ((∑ v, fwd s T e' m v * T (m + 1) v x.2) * e' (m + 1) x.2) =
        (∑ u, fwd s T e m u * T (m + 1) u x.1) * (∑ v, fwd s T e' m v * T (m + 1) v x.2) *
        (e (m + 1) x.1 * e' (m + 1) x.2) by ring, Finset.sum_mul_sum]
    congr 1
    exact Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => by ring

/-- A heterozygote sums over its two phases, and any other observation has one term. -/
theorem genoEmission_eq_sum (ε : Bool → N → K) (w : K) (g : Option Genotype) (x : N × N) :
    genoEmission ε w g x = ∑ b : Bool, if g = some .het ∨ b = false then
      hapEmission ε w g b x.1 * hapEmission ε w g (!b) x.2 else 0 := by
  rcases g with _ | a | _ <;> simp [genoEmission, hapEmission, add_comm]

theorem fwd_eq_zero (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) {m j : ℕ} (hj : j ≤ m)
    (he : ∀ v, e j v = 0) (v : N) : fwd s T e m v = 0 := by
  rw [fwd_eq_sum_paths]
  refine Finset.sum_eq_zero fun p _ => ?_
  split_ifs
  · unfold pathWeight
    rw [Finset.prod_eq_zero (Finset.mem_univ (⟨j, by omega⟩ : Fin (m + 1))) (he _), mul_zero]
  · rfl

/-- The phase bit at site `j` of a history over sites `0, …, m`. -/
def bit {m : ℕ} (b : Fin (m + 1) → Bool) (j : ℕ) : Bool :=
  if h : j < m + 1 then b ⟨j, h⟩ else false

/-- The forward weights when the phase bit `b` is allowed at site `j` only if `A j b`. -/
theorem fwd_sum_allowed (s : N → K) (T : ℕ → N → N → K) (ε : ℕ → Bool → N → K) (w : ℕ → K)
    (g : ℕ → Option Genotype) (A : ℕ → Bool → Prop) [∀ j b, Decidable (A j b)] (m : ℕ)
    (u v : N) :
    fwd (pairStart s) (pairTrans T) (fun j x => ∑ b : Bool, if A j b then
        hapEmission (ε j) (w j) (g j) b x.1 * hapEmission (ε j) (w j) (g j) (!b) x.2 else 0)
        m (u, v) =
      ∑ b : Fin (m + 1) → Bool, if ∀ j : Fin (m + 1), A j (b j) then
        fwd s T (fun j => hapEmission (ε j) (w j) (g j) (bit b j)) m u *
          fwd s T (fun j => hapEmission (ε j) (w j) (g j) (!bit b j)) m v else 0 := by
  rw [fwd_sum_emission _ _ (fun j b (x : N × N) => if A j b then
    hapEmission (ε j) (w j) (g j) b x.1 * hapEmission (ε j) (w j) (g j) (!b) x.2 else 0) false]
  refine Finset.sum_congr rfl fun b _ => ?_
  split_ifs with hb
  · refine Eq.trans (congrFun (fwd_congr _ _ m fun j hj => ?_) _) (fwd_pair s T
      (fun j => hapEmission (ε j) (w j) (g j) (bit b j))
      (fun j => hapEmission (ε j) (w j) (g j) (!bit b j)) m (u, v))
    funext x
    have := hb ⟨j, by omega⟩
    simp only [bit, show j < m + 1 by omega, dite_true]
    rw [ite_eq_left this]
  · push Not at hb
    obtain ⟨j, hj⟩ := hb
    refine fwd_eq_zero _ _ _ (j := j) (by omega) (fun x => ?_) _
    simp only [Fin.is_lt, dite_true, Fin.eta]
    simp [hj]

/-- **Conditional on a phase history the homologues factorise.** The weight matrix is the sum,
over every phase of the observed heterozygotes, of products of two haploid forward vectors. -/
theorem fwd_diploid_eq_sum_phase (s : N → K) (T : ℕ → N → N → K) (ε : ℕ → Bool → N → K)
    (w : ℕ → K) (g : ℕ → Option Genotype) (m : ℕ) (u v : N) :
    fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m (u, v) =
      ∑ b : Fin (m + 1) → Bool, if ∀ j : Fin (m + 1), g j = some .het ∨ b j = false then
        fwd s T (fun j => hapEmission (ε j) (w j) (g j) (bit b j)) m u *
          fwd s T (fun j => hapEmission (ε j) (w j) (g j) (!bit b j)) m v else 0 := by
  rw [← fwd_sum_allowed s T ε w g fun j b => g j = some .het ∨ b = false]
  congr 1
  funext j x
  exact genoEmission_eq_sum _ _ _ _

theorem sum_pairStart {s : N → K} (hs : ∑ v, s v = 1) : ∑ x, pairStart s x = 1 := by
  simp only [pairStart, Fintype.sum_prod_type, ← Finset.mul_sum, hs, mul_one]

theorem sum_pairTrans {T : ℕ → N → N → K} (hT : ∀ j u, ∑ v, T j u v = 1) (j : ℕ) (x : N × N) :
    ∑ y, pairTrans T j x y = 1 := by
  simp only [pairTrans, Fintype.sum_prod_type, ← Finset.mul_sum, hT, mul_one]

/-- The weights of the three genotypes sum to one. -/
theorem sum_genoEmission {ε : Bool → N → K} (hε : ∀ u, ε false u + ε true u = 1) (w : K)
    (x : N × N) : ∑ g, genoEmission ε w (some g) x = 1 := by
  have : (univ : Finset Genotype) = {.hom false, .hom true, .het} := by decide
  rw [this]
  simp only [genoEmission, Finset.mem_insert, Finset.mem_singleton, reduceCtorEq,
    Genotype.hom.injEq, Bool.false_eq_true, or_self, not_false_eq_true, Finset.sum_insert,
    Finset.sum_singleton]
  calc _ = (ε false x.1 + ε true x.1) * (ε false x.2 + ε true x.2) := by ring
    _ = 1 := by rw [hε, hε, one_mul]

end Pair

/-! ## Genotype probabilities and dosage -/

/-- The emission weight of allele `a` at a biallelic site. -/
def biallelic {N K : Type*} [Field K] (allele : N → Bool) (μ : K) (a : Bool) (u : N) : K :=
  if allele u = a then 1 - μ else μ

/-- This is the haploid emission weight at a site with two alleles. -/
theorem biallelic_eq_emission {N K : Type*} [Field K] (allele : N → Bool) (μ : K) (a : Bool)
    (u : N) : biallelic allele μ a u = emission univ μ (allele u) (some a) := by
  simp only [biallelic, emission, Finset.mem_univ, ite_true, Finset.card_univ, Fintype.card_bool,
    eq_comm (a := a)]
  split_ifs <;> norm_num

/-- The missing weight of one homologue, whose square is that of a missing genotype. -/
theorem missing_eq_emission {K : Type*} [Field K] (μ : K) (a : Bool) :
    emission univ μ a none = 1 - μ := by
  simp only [emission, Finset.card_univ, Fintype.card_bool]
  norm_num

section Dosage

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K]

/-- The number of copies of allele 1 carried by a pair of donors. -/
def alleleCount (allele : N → Bool) (x : N × N) : ℕ :=
  (allele x.1).toNat + (allele x.2).toNat

/-- The dosage `P(1) + 2 P(2)` is the sum over the homologues of the posterior probability of
copying allele 1. -/
theorem dosage_eq (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N × N → K) (m : ℕ)
    (j : Fin (m + 1)) (allele : N → Bool) :
    posterior (pairStart s) (pairTrans T) e m (fun p => alleleCount allele (p j) = 1) +
      2 * posterior (pairStart s) (pairTrans T) e m (fun p => alleleCount allele (p j) = 2) =
    posterior (pairStart s) (pairTrans T) e m (fun p => allele (p j).1 = true) +
      posterior (pairStart s) (pairTrans T) e m (fun p => allele (p j).2 = true) := by
  simp only [posterior, ← mul_div_assoc, ← add_div, Finset.mul_sum, ← Finset.sum_add_distrib]
  congr 1
  refine Finset.sum_congr rfl fun p _ => ?_
  rcases Bool.eq_false_or_eq_true (allele (p j).1) with h₁ | h₁ <;>
    rcases Bool.eq_false_or_eq_true (allele (p j).2) with h₂ | h₂ <;>
    simp [alleleCount, h₁, h₂, two_mul]

/-- The three genotype probabilities sum to one. -/
theorem genotype_posterior_sum (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N × N → K) (m : ℕ)
    (j : Fin (m + 1)) (allele : N → Bool) (h : total (pairStart s) (pairTrans T) e m ≠ 0) :
    ∑ k ∈ range 3, posterior (pairStart s) (pairTrans T) e m
      (fun p => alleleCount allele (p j) = k) = 1 := by
  simp only [posterior, ← Finset.sum_div]
  rw [Finset.sum_comm, div_eq_one_iff_eq h, total]
  refine Finset.sum_congr rfl fun p _ => ?_
  rcases Bool.eq_false_or_eq_true (allele (p j).1) with h₁ | h₁ <;>
    rcases Bool.eq_false_or_eq_true (allele (p j).2) with h₂ | h₂ <;>
    simp [alleleCount, h₁, h₂]

end Dosage

/-- In `conserving`, the diploid model is a probability distribution over genotypes. -/
theorem conserving_sum_genotypes {N K : Type*} [Fintype N] [DecidableEq N] [Field K]
    [LinearOrder K] [IsStrictOrderedRing K] (x : Genealogy N K) (hS : ∀ j, (x.S j).Nonempty)
    (allele : ℕ → N → Bool) (μ w : ℕ → K) (m : ℕ) :
    ∑ g : Fin (m + 1) → Genotype, total (pairStart (x.start .conserving))
      (pairTrans (x.trans .conserving)) (fun j => genoEmission (biallelic (allele j) (μ j)) (w j)
        (if h : j < m + 1 then some (g ⟨j, h⟩) else none)) m = 1 := by
  have hT := sum_pairTrans fun j => x.conserving_row_sum (hS j)
  rw [← sum_fwd_one_of_stochastic (sum_pairStart (x.start_sum (hS 0) (M := .conserving) (by simp))) hT m, sum_fwd,
    ← sum_total_observations _ _
      (fun j g => genoEmission (biallelic (allele j) (μ j)) (w j) (some g)) Genotype.het
      fun j y => sum_genoEmission (fun u => by cases h : allele j u <;> simp [biallelic, h]) _ y]
  refine Finset.sum_congr rfl fun g _ => ?_
  simp only [← sum_fwd]
  refine Finset.sum_congr rfl fun v _ => congrFun (fwd_congr _ _ m fun j hj => ?_) v
  simp [show j < m + 1 by omega]

end ArgLS
