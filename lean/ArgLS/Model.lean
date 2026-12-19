import ArgLS.Chain

/-!
# The three copying models

A `Genealogy` records only what the model needs: the nodes `S j` in the local tree at each
site, and the nodes `C j` that persist in every tree from site `j - 1` to site `j`. All the
results hold for any such sets, whether or not they come from a tree sequence.
-/

open Finset

namespace ArgLS

/-- How weight is distributed after recombination. -/
inductive Model
  | allNodes
  | treeNodes
  | conserving
  deriving DecidableEq

/-- The copying states at each site, and the recombination probability on entry to it. -/
structure Genealogy (N K : Type*) where
  /-- The nodes in the tree at site `j`. -/
  S : ℕ → Finset N
  /-- The nodes in every tree from site `j - 1` to site `j`, inclusive. -/
  C : ℕ → Finset N
  C_subset : ∀ j, C j ⊆ S j
  /-- The recombination probability. The value at site 0 is not used. -/
  r : ℕ → K

namespace Genealogy

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K]

/-- The number of nodes among which a recombination chooses. -/
def denom (x : Genealogy N K) (M : Model) (j : ℕ) : K :=
  match M with
  | .allNodes => Fintype.card N
  | .treeNodes | .conserving => (x.S j).card

/-- The weight `b_j(u)` given to each destination after recombination. -/
def recomb (x : Genealogy N K) (M : Model) (j : ℕ) (u : N) : K :=
  match M with
  | .allNodes => x.r j / x.denom .allNodes j
  | .treeNodes => x.r j / x.denom .treeNodes j
  | .conserving => if u ∈ x.C j then x.r j / x.denom .conserving j else 1 / x.denom .conserving j

/-- The transition weight `T_j(u, v) = (1 - r_j) C_j(u) 1[u = v] + b_j(u)` for `v ∈ S_j`. -/
def trans (x : Genealogy N K) (M : Model) (j : ℕ) (u v : N) : K :=
  if v ∈ x.S j then (if u ∈ x.C j ∧ u = v then 1 - x.r j else 0) + x.recomb M j u else 0

/-- The initial weights. -/
def start (x : Genealogy N K) (M : Model) (v : N) : K :=
  if v ∈ x.S 0 then 1 / x.denom M 0 else 0

/-- The same genealogy with other recombination probabilities. -/
def withRate (x : Genealogy N K) (r' : ℕ → K) : Genealogy N K := { x with r := r' }

/-- The weight of switching to a given node, relative to staying. -/
def switchOdds (r D : K) : K := (r / D) / (1 - r + r / D)

/-! ### A transition needs only one shared total -/

/-- A step of the forward recursion is a diagonal term plus the same amount for every node. -/
theorem step_eq (x : Genealogy N K) (M : Model) (j : ℕ) (f : N → K) (v : N) :
    ∑ u, f u * x.trans M j u v =
      if v ∈ x.S j then (if v ∈ x.C j then (1 - x.r j) * f v else 0) +
        ∑ u, f u * x.recomb M j u else 0 := by
  by_cases hv : v ∈ x.S j
  · simp only [trans, hv, ite_true, mul_add, Finset.sum_add_distrib]
    congr 1
    rw [Finset.sum_eq_single v]
    · split_ifs <;> simp_all [mul_comm]
    · intro u _ huv; simp [huv]
    · simp
  · simp [trans, hv]

/-- The weight leaving `u` in each model. -/
theorem row_sum (x : Genealogy N K) (M : Model) (j : ℕ) (u : N) :
    ∑ v, x.trans M j u v =
      (if u ∈ x.C j then 1 - x.r j else 0) + (x.S j).card * x.recomb M j u := by
  simp only [trans, Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_add_distrib,
    Finset.sum_const, nsmul_eq_mul]
  congr 1
  by_cases hu : u ∈ x.C j
  · simp [hu, x.C_subset j hu]
  · simp [hu]

section Char

variable [CharZero K]

theorem card_ne_zero {x : Genealogy N K} {j : ℕ} (hS : (x.S j).Nonempty) :
    ((x.S j).card : K) ≠ 0 := by exact_mod_cast hS.card_pos.ne'

/-- `conserving` is a hidden Markov model whenever each site has a copying state. -/
theorem conserving_row_sum (x : Genealogy N K) {j : ℕ} (hS : (x.S j).Nonempty) (u : N) :
    ∑ v, x.trans .conserving j u v = 1 := by
  have := card_ne_zero (K := K) hS
  rw [row_sum]
  by_cases hu : u ∈ x.C j <;> simp [recomb, denom, hu] <;> field_simp
  ring

/-- `tree_nodes` keeps all the weight of a node that persists, and only `r` of the weight of a
node that disappears. -/
theorem treeNodes_row_sum (x : Genealogy N K) {j : ℕ} (hS : (x.S j).Nonempty) (u : N) :
    ∑ v, x.trans .treeNodes j u v = if u ∈ x.C j then 1 else x.r j := by
  have := card_ne_zero (K := K) hS
  rw [row_sum]
  by_cases hu : u ∈ x.C j <;> simp [recomb, denom, hu] <;> field_simp
  ring

/-- `all_nodes` also loses the weight assigned to absent nodes. -/
theorem allNodes_row_sum (x : Genealogy N K) (j : ℕ) (u : N) :
    ∑ v, x.trans .allNodes j u v =
      (if u ∈ x.C j then 1 - x.r j else 0) + x.r j * ((x.S j).card / Fintype.card N) := by
  rw [row_sum]; simp only [recomb, denom]; ring

theorem start_sum (x : Genealogy N K) (hS : (x.S 0).Nonempty) {M : Model}
    (hM : M ≠ .allNodes) : ∑ v, x.start M v = 1 := by
  have := card_ne_zero (K := K) hS
  cases M <;> simp_all [start, denom]

/-! ### `tree_nodes` and `conserving` differ only where nodes disappear -/

/-- A path that visits a node outside the tree has weight zero. -/
theorem pathWeight_eq_zero (x : Genealogy N K) (M : Model) (e : ℕ → N → K) {m : ℕ}
    {p : Fin (m + 1) → N} {j : Fin (m + 1)} (hj : p j ∉ x.S j) :
    pathWeight (x.start M) (x.trans M) e m p = 0 := by
  unfold pathWeight
  refine Fin.cases (motive := fun j => p j ∉ x.S j → _) (fun h => ?_) (fun i h => ?_) j hj
  · simp [start, show p 0 ∉ x.S 0 from h]
  · rw [Finset.prod_eq_zero (Finset.mem_univ i)]
    · simp
    · simp only [trans, Fin.val_succ] at h ⊢; simp [h]

/-- If every node persists to the next site, the two models are the same. -/
theorem treeNodes_eq_conserving (x : Genealogy N K) (hC : ∀ j, x.S j ⊆ x.C (j + 1))
    (e : ℕ → N → K) (m : ℕ) (p : Fin (m + 1) → N) :
    pathWeight (x.start .treeNodes) (x.trans .treeNodes) e m p =
      pathWeight (x.start .conserving) (x.trans .conserving) e m p := by
  by_cases h : ∀ j : Fin (m + 1), p j ∈ x.S j
  · unfold pathWeight
    congr 2
    refine Finset.prod_congr rfl fun j _ => ?_
    have : p j.castSucc ∈ x.C (j + 1) := hC j (h j.castSucc)
    simp [trans, recomb, denom, this]
  · push Not at h
    obtain ⟨j, hj⟩ := h
    rw [pathWeight_eq_zero x _ e hj, pathWeight_eq_zero x _ e hj]

end Char

section Order

variable [LinearOrder K] [IsStrictOrderedRing K]

theorem card_pos {x : Genealogy N K} {j : ℕ} (hS : (x.S j).Nonempty) :
    (0 : K) < (x.S j).card := by exact_mod_cast hS.card_pos

theorem denom_pos (x : Genealogy N K) (M : Model) {j : ℕ} (hS : (x.S j).Nonempty) :
    0 < x.denom M j := by
  cases M
  · have : Nonempty N := ⟨hS.choose⟩
    simp only [denom]; exact_mod_cast Fintype.card_pos
  all_goals exact card_pos hS

theorem denom_nonneg (x : Genealogy N K) (M : Model) (j : ℕ) : 0 ≤ x.denom M j := by
  cases M <;> simp [denom]

theorem recomb_nonneg (x : Genealogy N K) (M : Model) {j : ℕ} (h0 : 0 ≤ x.r j) (u : N) :
    0 ≤ x.recomb M j u := by
  have := x.denom_nonneg
  cases M <;> simp only [recomb]
  · exact div_nonneg h0 (this _ _)
  · exact div_nonneg h0 (this _ _)
  · split_ifs
    exacts [div_nonneg h0 (this _ _), div_nonneg zero_le_one (this _ _)]

theorem trans_nonneg (x : Genealogy N K) (M : Model) {j : ℕ} (h0 : 0 ≤ x.r j) (h1 : x.r j ≤ 1)
    (u v : N) : 0 ≤ x.trans M j u v := by
  have := x.recomb_nonneg M h0 u
  unfold trans
  split_ifs <;> linarith

theorem start_nonneg (x : Genealogy N K) (M : Model) (v : N) : 0 ≤ x.start M v := by
  unfold start
  split_ifs
  exacts [div_nonneg zero_le_one (x.denom_nonneg _ _), le_rfl]

/-- No model creates weight. -/
theorem row_sum_le_one (x : Genealogy N K) (M : Model) {j : ℕ} (hS : (x.S j).Nonempty)
    (h0 : 0 ≤ x.r j) (h1 : x.r j ≤ 1) (u : N) : ∑ v, x.trans M j u v ≤ 1 := by
  cases M
  · have hN := x.denom_pos .allNodes hS
    simp only [denom] at hN
    have hle : ((x.S j).card : K) / Fintype.card N ≤ 1 :=
      (div_le_one hN).2 (by exact_mod_cast Finset.card_le_univ _)
    have := mul_le_mul_of_nonneg_left hle h0
    rw [allNodes_row_sum]
    split_ifs <;> linarith
  · rw [treeNodes_row_sum x hS]; split_ifs <;> linarith
  · exact (conserving_row_sum x hS u).le

theorem start_sum_le_one (x : Genealogy N K) (M : Model) (hS : (x.S 0).Nonempty) :
    ∑ v, x.start M v ≤ 1 := by
  cases M
  · have hN := x.denom_pos .allNodes hS
    simp only [denom] at hN
    simp only [start, denom, Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const,
      nsmul_eq_mul, mul_one_div]
    exact (div_le_one hN).2 (by exact_mod_cast Finset.card_le_univ _)
  all_goals exact (start_sum x hS (by simp)).le

/-! ### The cost of a switch -/

/-- Switching to a given node never outweighs staying on a node that persists. -/
theorem switchOdds_mem_unit {r D : K} (h0 : 0 ≤ r) (h1 : r ≤ 1) (hD : 0 < D) :
    0 ≤ switchOdds r D ∧ switchOdds r D ≤ 1 := by
  have h : 0 ≤ r / D := div_nonneg h0 hD.le
  exact ⟨div_nonneg h (by linarith), div_le_one_of_le₀ (by linarith) (by linarith)⟩

theorem recomb_eq_of_switchOdds {r r' D D' : K} (h0 : 0 ≤ r) (h1 : r < 1) (h0' : 0 ≤ r')
    (h1' : r' < 1) (hD : 0 < D) (hD' : 0 < D') (h : switchOdds r D = switchOdds r' D') :
    r / D = (1 - r) / (1 - r') * (r' / D') := by
  have a : 0 ≤ r / D := div_nonneg h0 hD.le
  have a' : 0 ≤ r' / D' := div_nonneg h0' hD'.le
  unfold switchOdds at h
  generalize r / D = y at *
  generalize r' / D' = y' at *
  rw [div_eq_div_iff (by linarith) (by linarith)] at h
  have : 1 - r' ≠ 0 := by linarith
  field_simp
  linear_combination h

/-- With equal switch odds, `all_nodes` and `tree_nodes` transitions are proportional. -/
theorem allNodes_trans_eq (x : Genealogy N K) (r' : ℕ → K) {j : ℕ} (hS : (x.S j).Nonempty)
    (h0 : 0 ≤ x.r j) (h1 : x.r j < 1) (h0' : 0 ≤ r' j) (h1' : r' j < 1)
    (h : switchOdds (x.r j) (x.denom .allNodes j) = switchOdds (r' j) (x.denom .treeNodes j))
    (u v : N) :
    x.trans .allNodes j u v =
      (1 - x.r j) / (1 - r' j) * (x.withRate r').trans .treeNodes j u v := by
  have key := recomb_eq_of_switchOdds h0 h1 h0' h1' (x.denom_pos _ hS) (x.denom_pos _ hS) h
  have hne : 1 - r' j ≠ 0 := by linarith
  change _ = _ * (if v ∈ x.S j then (if u ∈ x.C j ∧ u = v then 1 - r' j else 0) +
    r' j / x.denom .treeNodes j else 0)
  simp only [trans, recomb, key]
  split_ifs <;> field_simp <;> ring

/-- With equal switch odds at every site, every path has the same weight in the two models up
to one common positive factor. -/
theorem allNodes_proportional (x : Genealogy N K) (r' : ℕ → K) (hS : ∀ j, (x.S j).Nonempty)
    (h0 : ∀ j, 0 ≤ x.r j) (h1 : ∀ j, x.r j < 1) (h0' : ∀ j, 0 ≤ r' j) (h1' : ∀ j, r' j < 1)
    (h : ∀ j, switchOdds (x.r j) (x.denom .allNodes j) =
      switchOdds (r' j) (x.denom .treeNodes j)) (e : ℕ → N → K) (m : ℕ) :
    ∃ c : K, 0 < c ∧ ∀ p, pathWeight (x.start .allNodes) (x.trans .allNodes) e m p =
      c * pathWeight ((x.withRate r').start .treeNodes) ((x.withRate r').trans .treeNodes)
        e m p := by
  have hN := x.denom_pos .allNodes (hS 0)
  have hn := x.denom_pos .treeNodes (hS 0)
  have hs : x.start .allNodes = fun v => x.denom .treeNodes 0 / x.denom .allNodes 0 *
      (x.withRate r').start .treeNodes v := by
    funext v
    change _ = _ * (if v ∈ x.S 0 then 1 / x.denom .treeNodes 0 else 0)
    unfold start
    split_ifs
    · field_simp
    · simp
  have ht : x.trans .allNodes = fun j u v => (1 - x.r j) / (1 - r' j) *
      (x.withRate r').trans .treeNodes j u v := by
    funext j u v
    exact x.allNodes_trans_eq r' (hS j) (h0 j) (h1 j) (h0' j) (h1' j) (h j) u v
  refine ⟨x.denom .treeNodes 0 / x.denom .allNodes 0 *
    ∏ j : Fin m, (1 - x.r (j + 1)) / (1 - r' (j + 1)), ?_, fun p => ?_⟩
  · exact mul_pos (div_pos hn hN) (Finset.prod_pos fun j _ =>
      div_pos (by linarith [h1 (j + 1)]) (by linarith [h1' (j + 1)]))
  · have := pathWeight_scale ((x.withRate r').start .treeNodes)
      ((x.withRate r').trans .treeNodes) e (x.denom .treeNodes 0 / x.denom .allNodes 0)
      (fun j => (1 - x.r j) / (1 - r' j)) (fun _ => 1) m p
    simp only [one_mul, Finset.prod_const_one, mul_one] at this
    rw [hs, ht, this]

/-- The two models then agree on every posterior probability. -/
theorem allNodes_posterior_eq (x : Genealogy N K) (r' : ℕ → K) (hS : ∀ j, (x.S j).Nonempty)
    (h0 : ∀ j, 0 ≤ x.r j) (h1 : ∀ j, x.r j < 1) (h0' : ∀ j, 0 ≤ r' j) (h1' : ∀ j, r' j < 1)
    (h : ∀ j, switchOdds (x.r j) (x.denom .allNodes j) =
      switchOdds (r' j) (x.denom .treeNodes j)) (e : ℕ → N → K) (m : ℕ)
    (P : (Fin (m + 1) → N) → Prop) [DecidablePred P] :
    posterior (x.start .allNodes) (x.trans .allNodes) e m P =
      posterior ((x.withRate r').start .treeNodes) ((x.withRate r').trans .treeNodes) e m P := by
  obtain ⟨c, hc, hp⟩ := x.allNodes_proportional r' hS h0 h1 h0' h1' h e m
  exact posterior_of_proportional hc.ne' hp P

/-- They also rank every pair of paths in the same order, so have the same Viterbi paths. -/
theorem allNodes_le_iff (x : Genealogy N K) (r' : ℕ → K) (hS : ∀ j, (x.S j).Nonempty)
    (h0 : ∀ j, 0 ≤ x.r j) (h1 : ∀ j, x.r j < 1) (h0' : ∀ j, 0 ≤ r' j) (h1' : ∀ j, r' j < 1)
    (h : ∀ j, switchOdds (x.r j) (x.denom .allNodes j) =
      switchOdds (r' j) (x.denom .treeNodes j)) (e : ℕ → N → K) (m : ℕ)
    (p q : Fin (m + 1) → N) :
    pathWeight (x.start .allNodes) (x.trans .allNodes) e m p ≤
        pathWeight (x.start .allNodes) (x.trans .allNodes) e m q ↔
      pathWeight ((x.withRate r').start .treeNodes) ((x.withRate r').trans .treeNodes) e m p ≤
        pathWeight ((x.withRate r').start .treeNodes) ((x.withRate r').trans .treeNodes)
          e m q := by
  obtain ⟨c, hc, hp⟩ := x.allNodes_proportional r' hS h0 h1 h0' h1' h e m
  rw [hp p, hp q]
  exact mul_le_mul_iff_right₀ hc

end Order

end Genealogy

/-! ## Alleles -/

/-- The weight with which a donor carrying `a` emits an observation, at a site with alleles
`As` and mismatch probability `μ`. A missing observation is `none`. -/
def emission {A K : Type*} [DecidableEq A] [Field K] (As : Finset A) (μ : K) (a : A) :
    Option A → K
  | none => 1 - (As.card - 1) * μ
  | some o => if o = a then 1 - (As.card - 1) * μ else if o ∈ As then μ else 0

section Emission

variable {A K : Type*} [DecidableEq A] [Field K]

/-- The emission weights of the alleles sum to one. -/
theorem sum_emission [Fintype A] (As : Finset A) (μ : K) {a : A} (ha : a ∈ As) :
    ∑ o, emission As μ a (some o) = 1 := by
  have h : ∀ o, emission As μ a (some o) =
      (if o = a then 1 - (As.card - 1) * μ - μ else 0) + if o ∈ As then μ else 0 := by
    intro o
    by_cases hoa : o = a
    · simp [emission, hoa, ha]
    · simp [emission, hoa]
  simp only [h, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true,
    Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]
  ring

theorem emission_nonneg [LinearOrder K] [IsStrictOrderedRing K] (As : Finset A) {μ : K}
    (h0 : 0 ≤ μ) (h1 : (As.card - 1) * μ ≤ 1) (a : A) (o : Option A) :
    0 ≤ emission As μ a o := by
  cases o with
  | none => simp only [emission]; linarith
  | some o => simp only [emission]; split_ifs <;> linarith

/-- A mismatch outweighs a match only if `A_j μ_j > 1`. -/
theorem mismatch_le_match_iff [LinearOrder K] [IsStrictOrderedRing K] (As : Finset A) (μ : K) :
    μ ≤ 1 - (As.card - 1) * μ ↔ As.card * μ ≤ 1 := by
  constructor <;> intro h <;> linarith

end Emission

/-- A reference genealogy with an allele for each node at each site. -/
structure Panel (N A K : Type*) extends Genealogy N K where
  /-- The alleles at site `j`. -/
  alleles : ℕ → Finset A
  /-- The allele of each node. -/
  allele : ℕ → N → A
  allele_mem : ∀ j v, allele j v ∈ alleles j
  /-- The mismatch probability. -/
  μ : ℕ → K

namespace Panel

variable {N A K : Type*} [Fintype N] [DecidableEq N] [DecidableEq A] [Field K]

/-- The emission weights for a query, which may have missing observations. -/
def emit (x : Panel N A K) (h : ℕ → Option A) (j : ℕ) (v : N) : K :=
  emission (x.alleles j) (x.μ j) (x.allele j v) (h j)

/-- A haplotype with an observed allele at each of the sites `0, …, m`. -/
def observed {m : ℕ} (h : Fin (m + 1) → A) (j : ℕ) : Option A :=
  if hj : j < m + 1 then some (h ⟨j, hj⟩) else none

/-- The likelihood of a query. -/
def likelihood (x : Panel N A K) (M : Model) (m : ℕ) (h : ℕ → Option A) : K :=
  total (x.start M) (x.trans M) (x.emit h) m

/-- The likelihoods of all haplotypes sum to the weight that survives to the last site. -/
theorem sum_likelihood [Fintype A] (x : Panel N A K) (M : Model) (m : ℕ) :
    ∑ h : Fin (m + 1) → A, x.likelihood M m (observed h) =
      ∑ v, fwd (x.start M) (x.trans M) (fun _ _ => 1) m v := by
  rcases isEmpty_or_nonempty N with hN | ⟨⟨v₀⟩⟩
  · simp [likelihood, ← sum_fwd]
  rw [sum_fwd, ← sum_total_observations _ _
    (fun j o v => emission (x.alleles j) (x.μ j) (x.allele j v) (some o)) (x.allele 0 v₀)
    (fun j v => sum_emission _ _ (x.allele_mem j v))]
  refine Finset.sum_congr rfl fun h _ => ?_
  simp only [likelihood, ← sum_fwd]
  refine Finset.sum_congr rfl fun v _ => congrFun (fwd_congr _ _ m fun j hj => ?_) v
  funext u
  simp [emit, observed, show j < m + 1 by omega]

/-- In `conserving`, the likelihood is a probability distribution over haplotypes. -/
theorem conserving_sum_likelihood [Fintype A] [CharZero K] (x : Panel N A K)
    (hS : ∀ j, (x.S j).Nonempty) (m : ℕ) :
    ∑ h : Fin (m + 1) → A, x.likelihood .conserving m (observed h) = 1 := by
  rw [sum_likelihood]
  exact sum_fwd_one_of_stochastic (x.start_sum (hS 0) (by simp))
    (fun j => x.conserving_row_sum (hS j)) m

/-- In every model the likelihoods of all haplotypes sum to at most one. -/
theorem sum_likelihood_le_one [Fintype A] [LinearOrder K] [IsStrictOrderedRing K]
    (x : Panel N A K) (M : Model) (hS : ∀ j, (x.S j).Nonempty) (h0 : ∀ j, 0 ≤ x.r j)
    (h1 : ∀ j, x.r j ≤ 1) (m : ℕ) :
    ∑ h : Fin (m + 1) → A, x.likelihood M m (observed h) ≤ 1 := by
  rw [sum_likelihood]
  exact sum_fwd_one_le (x.start_nonneg M) (fun j => x.trans_nonneg M (h0 j) (h1 j))
    (x.start_sum_le_one M (hS 0)) (fun j => x.row_sum_le_one M (hS j) (h0 j) (h1 j)) m

/-- Missing observations cancel: they could be left out of the emissions altogether. -/
theorem posterior_missing (x : Panel N A K) (M : Model) (h : ℕ → Option A) (m : ℕ)
    (hm : ∀ j, 1 - ((x.alleles j).card - 1) * x.μ j ≠ 0)
    (P : (Fin (m + 1) → N) → Prop) [DecidablePred P] :
    posterior (x.start M) (x.trans M) (x.emit h) m P =
      posterior (x.start M) (x.trans M)
        (fun j v => if h j = none then 1 else x.emit h j v) m P := by
  let c : ℕ → K := fun j => if h j = none then 1 - ((x.alleles j).card - 1) * x.μ j else 1
  refine posterior_of_proportional (c := ∏ j : Fin (m + 1), c j) ?_ (fun p => ?_) P
  · refine Finset.prod_ne_zero_iff.2 fun j _ => ?_
    simp only [c]; split_ifs
    exacts [hm j, one_ne_zero]
  · have := pathWeight_scale (x.start M) (x.trans M)
      (fun j v => if h j = none then 1 else x.emit h j v) 1 (fun _ => 1) c m p
    simp only [one_mul, Finset.prod_const_one] at this
    rw [← this]
    congr 1
    funext j v
    by_cases hj : h j = none <;> simp [c, emit, emission, hj]

/-- The imputation formula: the posterior probability of copying allele `a` at a site. -/
theorem imputation (x : Panel N A K) (M : Model) (h : ℕ → Option A) (m : ℕ)
    (j : Fin (m + 1)) (a : A) :
    posterior (x.start M) (x.trans M) (x.emit h) m (fun p => x.allele j (p j) = a) =
      (∑ v, if x.allele j v = a then fwd (x.start M) (x.trans M) (x.emit h) j v *
          bwd (x.trans M) (x.emit h) j (m - j) v else 0) /
        ∑ v, fwd (x.start M) (x.trans M) (x.emit h) j v *
          bwd (x.trans M) (x.emit h) j (m - j) v :=
  posterior_site _ _ _ m j fun v => x.allele j v = a

end Panel

end ArgLS
