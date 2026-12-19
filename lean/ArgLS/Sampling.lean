import ArgLS.Diploid

/-!
# Sampling paths, and known phase
-/

open Finset

namespace ArgLS

section Sampling

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K] [LinearOrder K]
  [IsStrictOrderedRing K]

/-- The probability of drawing the path `p` from right to left: the last node in proportion to its
forward weight, and then each node `u` in proportion to `α_j(u) T_{j+1}(u, v)`, given the node
`v` drawn after it. -/
def drawProb (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ) (p : Fin (m + 1) → N) : K :=
  fwd s T e m (p (Fin.last m)) / (∑ v, fwd s T e m v) *
    ∏ j : Fin m, fwd s T e j (p j.castSucc) * T (j + 1) (p j.castSucc) (p j.succ) /
      ∑ u, fwd s T e j u * T (j + 1) u (p j.succ)

/-- **The sampler draws each path with its posterior probability.** If the total weight is zero,
both sides are zero by the convention for division, and neither is a probability. -/
theorem drawProb_eq {s : N → K} {T : ℕ → N → N → K} {e : ℕ → N → K} (hs : ∀ v, 0 ≤ s v)
    (hT : ∀ j u v, 0 ≤ T j u v) (he : ∀ j v, 0 ≤ e j v) (m : ℕ) (p : Fin (m + 1) → N) :
    drawProb s T e m p = pathWeight s T e m p / total s T e m := by
  rw [drawProb, sum_fwd, div_mul_eq_mul_div]
  congr 1
  induction m with
  | zero => simp [pathWeight, fwd]
  | succ m ih =>
    rw [Fin.prod_univ_castSucc, pathWeight_succ, ← ih fun i => p i.castSucc]
    simp only [Fin.val_castSucc, Fin.val_last, Fin.succ_last, Fin.succ_castSucc]
    set u := p (Fin.last m).castSucc
    set v := p (Fin.last (m + 1))
    set D := ∑ u, fwd s T e m u * T (m + 1) u v with hD
    have hf := fwd_nonneg hs hT he m
    rw [show fwd s T e (m + 1) v = D * e (m + 1) v from rfl]
    by_cases h : D = 0
    · have h0 : fwd s T e m u * T (m + 1) u v = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg fun a _ => mul_nonneg (hf a) (hT _ _ _)).1 h u
          (Finset.mem_univ u)
      rw [h]
      linear_combination (-(∏ j : Fin m, fwd s T e j (p j.castSucc.castSucc) *
        T (j + 1) (p j.castSucc.castSucc) (p j.succ.castSucc) /
          ∑ u, fwd s T e j u * T (j + 1) u (p j.succ.castSucc)) * e (m + 1) v) * h0
    · field_simp

end Sampling

/-! ## Known phase -/

section Phased

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K]

theorem pathWeight_homologues (s : N → K) (T : ℕ → N → N → K) (e e' : ℕ → N → K) (m : ℕ)
    (p q : Fin (m + 1) → N) :
    pathWeight (pairStart s) (pairTrans T) (fun j x => e j x.1 * e' j x.2) m
        (fun j => (p j, q j)) = pathWeight s T e m p * pathWeight s T e' m q := by
  simp only [pathWeight, pairStart, pairTrans, Finset.prod_mul_distrib]
  ring

/-- **With known phase the homologues are independent**, given the observations on each. -/
theorem posterior_homologues (s : N → K) (T : ℕ → N → N → K) (e e' : ℕ → N → K) (m : ℕ)
    (P Q : (Fin (m + 1) → N) → Prop) [DecidablePred P] [DecidablePred Q] :
    posterior (pairStart s) (pairTrans T) (fun j x => e j x.1 * e' j x.2) m
        (fun p => P (fun j => (p j).1) ∧ Q fun j => (p j).2) =
      posterior s T e m P * posterior s T e' m Q := by
  have key : ∀ f : (Fin (m + 1) → N × N) → K, ∑ p, f p =
      ∑ p : Fin (m + 1) → N, ∑ q : Fin (m + 1) → N, f fun j => (p j, q j) := by
    intro f
    rw [← Fintype.sum_prod_type (f := fun x : (Fin (m + 1) → N) × (Fin (m + 1) → N) =>
      f fun j => (x.1 j, x.2 j))]
    exact Fintype.sum_equiv (Equiv.arrowProdEquivProdArrow _ _ _) _ _ fun _ => rfl
  simp only [posterior, total, key, pathWeight_homologues, div_mul_div_comm, Finset.sum_mul_sum]
  congr 1
  refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => ?_
  by_cases hP : P p <;> by_cases hQ : Q q <;> simp [hP, hQ]

theorem posterior_not {s : N → K} {T : ℕ → N → N → K} {e : ℕ → N → K} {m : ℕ}
    (h : total s T e m ≠ 0) (P : (Fin (m + 1) → N) → Prop) [DecidablePred P] :
    posterior s T e m (fun p => ¬P p) = 1 - posterior s T e m P := by
  rw [eq_sub_iff_add_eq, posterior, posterior, ← add_div, ← Finset.sum_add_distrib,
    div_eq_one_iff_eq h, total]
  exact Finset.sum_congr rfl fun p _ => by by_cases hp : P p <;> simp [hp]

/-- **Genotype probabilities with known phase.** They are those of two independent alleles, which
are 1 with the haploid posterior probabilities `a` and `b`. -/
theorem phased_genotypes (s : N → K) (T : ℕ → N → N → K) (e e' : ℕ → N → K) (m : ℕ)
    (h : total s T e m ≠ 0) (h' : total s T e' m ≠ 0) (j : Fin (m + 1)) (allele : N → Bool) :
    let a := posterior s T e m fun p => allele (p j) = true
    let b := posterior s T e' m fun p => allele (p j) = true
    let G := fun k => posterior (pairStart s) (pairTrans T) (fun j x => e j x.1 * e' j x.2) m
      fun p => alleleCount allele (p j) = k
    G 0 = (1 - a) * (1 - b) ∧ G 1 = a * (1 - b) + (1 - a) * b ∧ G 2 = a * b := by
  intro a b G
  have H : ∀ (P Q : N → Prop) [DecidablePred P] [DecidablePred Q], _ := fun P Q _ _ =>
    posterior_homologues s T e e' m (fun p => P (p j)) fun p => Q (p j)
  have ha : 1 - a = posterior s T e m fun p => ¬allele (p j) = true := (posterior_not h _).symm
  have hb : 1 - b = posterior s T e' m fun p => ¬allele (p j) = true := (posterior_not h' _).symm
  rw [ha, hb]
  simp only [a, b, G]
  rw [← H (fun u => ¬allele u = true) (fun u => ¬allele u = true),
    ← H (fun u => allele u = true) (fun u => ¬allele u = true),
    ← H (fun u => ¬allele u = true) (fun u => allele u = true),
    ← H (fun u => allele u = true) (fun u => allele u = true)]
  simp only [posterior, ← add_div, ← Finset.sum_add_distrib]
  refine ⟨?_, ?_, ?_⟩ <;> congr 1 <;> refine Finset.sum_congr rfl fun p _ => ?_ <;>
    rcases Bool.eq_false_or_eq_true (allele (p j).1) with h₁ | h₁ <;>
    rcases Bool.eq_false_or_eq_true (allele (p j).2) with h₂ | h₂ <;>
    simp [alleleCount, h₁, h₂]

end Phased

end ArgLS
