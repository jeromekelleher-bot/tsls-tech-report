import ArgLS.Phase

/-!
# Sites without an observation

A site at which every state has the same emission weight can be left out, if its transition is
combined with the next. Within one tree, `tree_nodes` and `conserving` combine two steps into a
step with recombination probability `1 - (1 - r₁) (1 - r₂)`. This is how the probabilities
`1 - exp (-d)` combine over distances, so the results do not depend on the number of unobserved
sites. `ArgLS.Examples` shows that this fails for `all_nodes` and across a change of tree.
-/

open Finset

namespace ArgLS

/-- The index, before site `i` is left out, of what becomes site `j`. -/
def skip (i j : ℕ) : ℕ := if j < i then j else j + 1

theorem skip_lt {i j : ℕ} (h : j < i) : skip i j = j := ite_eq_left h

theorem skip_ge {i j : ℕ} (h : i ≤ j) : skip i j = j + 1 := ite_eq_right (not_lt.2 h)

section Chain

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K]

/-- The transitions when site `i` is left out. -/
def dropTrans (T : ℕ → N → N → K) (i j : ℕ) (u v : N) : K :=
  if j = i then ∑ w, T i u w * T (i + 1) w v else T (skip i j) u v

variable (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) {i : ℕ}

theorem fwd_drop (hi : 0 < i) (he : ∀ v, e i v = 1) (j : ℕ) (v : N) :
    fwd s (dropTrans T i) (fun j => e (skip i j)) j v = fwd s T e (skip i j) v := by
  induction j generalizing v with
  | zero => rw [skip_lt hi]; simp only [fwd, skip_lt hi]
  | succ j ih =>
    simp only [fwd, ih]
    rcases lt_trichotomy (j + 1) i with h | h | h
    · simp only [dropTrans, h.ne, ite_false, skip_lt h, skip_lt (show j < i by omega), fwd]
    · subst h
      simp only [dropTrans, ite_true, skip_ge le_rfl, skip_lt (Nat.lt_succ_self j), fwd, he,
        mul_one]
      congr 1
      simp only [Finset.mul_sum, Finset.sum_mul]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    · simp only [dropTrans, h.ne', ite_false, skip_ge h.le, skip_ge (show i ≤ j by omega), fwd]

theorem bwd_drop (he : ∀ v, e i v = 1) {m : ℕ} (him : i ≤ m) (k j : ℕ)
    (hj : j + k = m) (u : N) :
    bwd (dropTrans T i) (fun j => e (skip i j)) j k u = bwd T e (skip i j) (m + 1 - skip i j) u := by
  induction k generalizing j u with
  | zero => rw [skip_ge (by omega), show m + 1 - (j + 1) = 0 by omega]; rfl
  | succ k ih =>
    simp only [bwd, ih (j + 1) (by omega)]
    rcases lt_trichotomy (j + 1) i with h | h | h
    · simp only [dropTrans, h.ne, ite_false, skip_lt h, skip_lt (show j < i by omega)]
      rw [show m + 1 - j = (m + 1 - (j + 1)) + 1 by omega, bwd]
    · subst h
      simp only [dropTrans, ite_true, skip_ge le_rfl, skip_lt (Nat.lt_succ_self j)]
      rw [show m + 1 - j = (m + 1 - (j + 1 + 1)) + 1 + 1 by omega]
      simp only [bwd, he, mul_one, Finset.mul_sum, Finset.sum_mul]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    · simp only [dropTrans, h.ne', ite_false, skip_ge h.le, skip_ge (show i ≤ j by omega)]
      rw [show m + 1 - (j + 1) = (m + 1 - (j + 1 + 1)) + 1 by omega, bwd]

/-- The place of a remaining site among all the sites. -/
def skipFin (i : ℕ) {m : ℕ} (j : Fin (m + 1)) : Fin (m + 1 + 1) :=
  ⟨skip i j, by unfold skip; split_ifs <;> omega⟩

/-- **A site that tells the states apart by nothing can be left out.** The posterior probabilities
at every other site stay the same. -/
theorem posterior_drop {c : K} (hc : c ≠ 0) (hi : 0 < i) (he : ∀ v, e i v = c) {m : ℕ}
    (him : i ≤ m) (j : Fin (m + 1)) (P : N → Prop) [DecidablePred P] :
    posterior s (dropTrans T i) (fun j => e (skip i j)) m (fun p => P (p j)) =
      posterior s T e (m + 1) (fun p => P (p (skipFin i j))) := by
  let e' : ℕ → N → K := fun j v => if j = i then 1 else e j v
  have h1 : posterior s T e (m + 1) (fun p => P (p (skipFin i j))) =
      posterior s T e' (m + 1) (fun p => P (p (skipFin i j))) := by
    let a : ℕ → K := fun j => if j = i then c else 1
    refine posterior_of_proportional (c := ∏ j : Fin (m + 1 + 1), a j) ?_ (fun p => ?_) _
    · refine Finset.prod_ne_zero_iff.2 fun j _ => ?_
      simp only [a]; split_ifs
      exacts [hc, one_ne_zero]
    · have := pathWeight_scale s T e' 1 (fun _ => 1) a (m + 1) p
      simp only [one_mul, Finset.prod_const_one] at this
      rw [← this]
      congr 1
      funext j v
      by_cases hj : j = i
      · simp [a, e', hj, he]
      · simp [a, e', hj]
  have h2 : (fun j => e (skip i j)) = fun j => e' (skip i j) := by
    funext j v
    have : skip i j ≠ i := by unfold skip; split_ifs <;> omega
    simp only [e', this, ite_false]
  have h3 : ∀ v, e' i v = 1 := fun v => ite_eq_left rfl
  rw [h1, h2, posterior_site, posterior_site]
  simp only [fwd_drop s T e' hi h3, bwd_drop T e' h3 him (m - j) j (by omega), skipFin]

end Chain

/-! ## The copying models -/

theorem pairTrans_drop {N K : Type*} [Fintype N] [DecidableEq N] [Field K] (T : ℕ → N → N → K)
    (i : ℕ) : pairTrans (dropTrans T i) = dropTrans (pairTrans T) i := by
  funext j x y
  unfold pairTrans dropTrans
  split_ifs
  · rw [Finset.sum_mul_sum, Fintype.sum_prod_type]
    exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
  · rfl

namespace Genealogy

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K]

/-- The genealogy without site `i`. The next recombination probability covers both steps. -/
def drop (x : Genealogy N K) (i : ℕ) : Genealogy N K where
  S j := x.S (skip i j)
  C j := if j = i then x.C i ∩ x.C (i + 1) else x.C (skip i j)
  C_subset j := by
    split_ifs with h
    · subst h
      rw [skip_ge le_rfl]
      exact Finset.inter_subset_right.trans (x.C_subset _)
    · exact x.C_subset _
  r j := if j = i then 1 - (1 - x.r i) * (1 - x.r (i + 1)) else x.r (skip i j)

/-- The conditions for leaving out site `i`: the same nodes are in every tree from site `i` to the
next site, and in `tree_nodes` every node at the site before persists to site `i`. Equal trees at
the two sites are not enough, since a node can leave and return between them. -/
structure SameTree (x : Genealogy N K) (M : Model) (i : ℕ) : Prop where
  pos : 0 < i
  nonempty : (x.S i).Nonempty
  next : x.S (i + 1) = x.S i
  persist : x.C (i + 1) = x.S i
  notAll : M ≠ .allNodes
  prev : M = .treeNodes → x.S (i - 1) ⊆ x.C i

variable [CharZero K]

/-- Two steps in one tree make one step. -/
theorem trans_comp (x : Genealogy N K) {M : Model} {i : ℕ} (h : x.SameTree M i) {u : N}
    (hu : u ∈ x.S (i - 1)) (v : N) :
    ∑ w, x.trans M i u w * x.trans M (i + 1) w v = (x.drop i).trans M i u v := by
  have hn := card_ne_zero (K := K) h.nonempty
  have hS : (x.drop i).S i = x.S i := by simp only [drop, skip_ge le_rfl, h.next]
  have hC : (x.drop i).C i = x.C i := by
    simp only [drop, ite_true, h.persist]
    exact Finset.inter_eq_left.2 (x.C_subset i)
  have hr : (x.drop i).r i = 1 - (1 - x.r i) * (1 - x.r (i + 1)) := by simp only [drop, ite_true]
  by_cases hv : v ∈ x.S i
  swap
  · simp [trans, hS, h.next, hv]
  have hrec : ∀ w ∈ x.S i, x.recomb M (i + 1) w = x.r (i + 1) / (x.S i).card := by
    intro w hw
    cases M
    · exact absurd rfl h.notAll
    · simp only [recomb, denom, h.next]
    · simp only [recomb, denom, h.next, h.persist, hw, ite_true]
  have hin : ∀ w ∈ x.S i, x.trans M (i + 1) w v =
      (if w = v then 1 - x.r (i + 1) else 0) + x.r (i + 1) / (x.S i).card := by
    intro w hw
    rw [trans, h.next, ite_eq_left hv, h.persist, hrec w hw]
    simp only [hw, true_and]
  have hsum : ∑ w, x.trans M i u w * x.trans M (i + 1) w v = ∑ w ∈ x.S i,
      ((if u ∈ x.C i ∧ u = w then 1 - x.r i else 0) + x.recomb M i u) *
        ((if w = v then 1 - x.r (i + 1) else 0) + x.r (i + 1) / (x.S i).card) := by
    rw [← Finset.sum_subset (Finset.subset_univ (x.S i)) fun w _ hw => by simp [trans, hw]]
    refine Finset.sum_congr rfl fun w hw => ?_
    rw [hin w hw, trans, ite_eq_left hw]
  rw [hsum, trans, hS, hC, hr, ite_eq_left hv]
  simp only [add_mul, mul_add, Finset.sum_add_distrib]
  by_cases huC : u ∈ x.C i
  · have huS := x.C_subset i huC
    have hb : x.recomb M i u = x.r i / (x.S i).card := by
      cases M
      · exact absurd rfl h.notAll
      · simp only [recomb, denom]
      · simp only [recomb, denom, huC, ite_true]
    have hb' : (x.drop i).recomb M i u =
        (1 - (1 - x.r i) * (1 - x.r (i + 1))) / (x.S i).card := by
      cases M
      · exact absurd rfl h.notAll
      · simp only [recomb, denom, hS, hr]
      · simp only [recomb, denom, hS, hC, hr, huC, ite_true]
    rw [hb, hb']
    by_cases huv : u = v
    · subst huv
      simp [huC, huS, Finset.sum_ite_eq, Finset.sum_ite_eq']
      field_simp
      ring
    · simp [huC, huS, hv, huv, Finset.sum_ite_eq, Finset.sum_ite_eq']
      field_simp
      ring
  · cases M with
    | allNodes => exact absurd rfl h.notAll
    | treeNodes => exact absurd (h.prev rfl hu) huC
    | conserving =>
      simp [recomb, denom, huC, hS, hC, hv, Finset.sum_ite_eq']
      field_simp
      ring

theorem drop_transIn (x : Genealogy N K) {M : Model} {i : ℕ} (h : x.SameTree M i) :
    (x.drop i).transIn M = dropTrans (x.transIn M) i := by
  have hi := h.pos
  have hlt : ∀ j, j ≤ i → (x.drop i).S (j - 1) = x.S (j - 1) := fun j hj => by
    simp only [drop, skip_lt (show j - 1 < i by omega)]
  funext j u v
  have hcongr : ∀ j, j ≠ i → (x.drop i).trans M j u v = x.trans M (skip i j) u v := by
    intro j hj
    cases M <;> simp only [trans, recomb, denom, drop, hj, ite_false]
  rcases lt_trichotomy j i with hj | hj | hj
  · rw [transIn, hcongr j hj.ne, dropTrans, ite_eq_right hj.ne, transIn]
    rw [hlt j hj.le, skip_lt hj]
  · subst hj
    rw [dropTrans, ite_eq_left rfl, transIn]
    rw [hlt j le_rfl]
    by_cases hu : u ∈ x.S (j - 1)
    · rw [ite_eq_left hu, ← x.trans_comp h hu]
      refine Finset.sum_congr rfl fun w _ => ?_
      rw [transIn, ite_eq_left hu, transIn, Nat.add_sub_cancel]
      by_cases hw : w ∈ x.S j
      · rw [ite_eq_left hw]
      · simp [trans, hw]
    · rw [ite_eq_right hu]
      exact (Finset.sum_eq_zero fun w _ => by rw [transIn, ite_eq_right hu, zero_mul]).symm
  · rw [transIn, hcongr j hj.ne', dropTrans, ite_eq_right hj.ne', transIn]
    simp only [drop, skip_ge hj.le, skip_ge (show i ≤ j - 1 by omega)]
    rw [show j - 1 + 1 = j + 1 - 1 by omega]

omit [CharZero K] in
theorem drop_start (x : Genealogy N K) (M : Model) {i : ℕ} (hi : 0 < i) :
    (x.drop i).start M = x.start M := by
  funext v
  cases M <;> simp only [start, denom, drop, skip_lt hi]

theorem posterior_transIn (x : Genealogy N K) (M : Model) (e : ℕ → N → K) (m : ℕ)
    (P : (Fin (m + 1) → N) → Prop) [DecidablePred P] :
    posterior (x.start M) (x.transIn M) e m P = posterior (x.start M) (x.trans M) e m P := by
  simp only [posterior, total, pathWeight_transIn]

theorem posterior_pair_transIn (x : Genealogy N K) (M : Model) (e : ℕ → N × N → K) (m : ℕ)
    (P : (Fin (m + 1) → N × N) → Prop) [DecidablePred P] :
    posterior (pairStart (x.start M)) (pairTrans (x.transIn M)) e m P =
      posterior (pairStart (x.start M)) (pairTrans (x.trans M)) e m P := by
  simp only [posterior, total, pathWeight_pair_transIn]

/-- **Copying probabilities do not depend on unobserved sites in the same tree.** -/
theorem posterior_unobserved (x : Genealogy N K) {M : Model} {i : ℕ} (h : x.SameTree M i)
    {e : ℕ → N → K} {c : K} (hc : c ≠ 0) (he : ∀ v, e i v = c) {m : ℕ} (him : i ≤ m)
    (j : Fin (m + 1)) (P : N → Prop) [DecidablePred P] :
    posterior ((x.drop i).start M) ((x.drop i).trans M) (fun j => e (skip i j)) m
        (fun p => P (p j)) =
      posterior (x.start M) (x.trans M) e (m + 1) (fun p => P (p (skipFin i j))) := by
  rw [← (x.drop i).posterior_transIn, ← x.posterior_transIn, x.drop_transIn h,
    x.drop_start M h.pos]
  exact posterior_drop _ _ e hc h.pos he him j P

/-- The same holds for pairs of donors, and so for genotype probabilities and dosage. -/
theorem posterior_unobserved_pair (x : Genealogy N K) {M : Model} {i : ℕ} (h : x.SameTree M i)
    {e : ℕ → N × N → K} {c : K} (hc : c ≠ 0) (he : ∀ y, e i y = c) {m : ℕ} (him : i ≤ m)
    (j : Fin (m + 1)) (P : N × N → Prop) [DecidablePred P] :
    posterior (pairStart ((x.drop i).start M)) (pairTrans ((x.drop i).trans M))
        (fun j => e (skip i j)) m (fun p => P (p j)) =
      posterior (pairStart (x.start M)) (pairTrans (x.trans M)) e (m + 1)
        (fun p => P (p (skipFin i j))) := by
  rw [← (x.drop i).posterior_pair_transIn, ← x.posterior_pair_transIn, x.drop_transIn h,
    x.drop_start M h.pos, pairTrans_drop]
  exact posterior_drop _ _ e hc h.pos he him j P

end Genealogy

end ArgLS
