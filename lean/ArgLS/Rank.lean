import ArgLS.Diploid

/-!
# The rank-limited approximation for diploids

The approximation replaces the matrix of pair weights by `∑ₖ wₖ pₖ qₖᵀ`, with one term for each
retained phase history. The homologues are labelled so that the first carries allele 0 at the
latest heterozygote. When there are more than `R` histories, those that differ only in the oldest
retained phase choice are merged.

`run` defines the forward recursion in exact arithmetic without rescaling. The rescaling
used in practice changes neither the matrix, up to a constant, nor the merged terms.
-/

open Finset

namespace ArgLS

/-- A phase history: a weight and a vector for each homologue. -/
abbrev History (N K : Type*) := K × (N → K) × (N → K)

section Defs

variable {N K : Type*} [Fintype N] [Field K]

/-- The matrix represented by a list of histories. -/
def mat (H : List (History N K)) (u v : N) : K :=
  (H.map fun h => h.1 * h.2.1 u * h.2.2 v).sum

/-- One haploid transition, `pᵀ T`. -/
def push (T : N → N → K) (p : N → K) (v : N) : K := ∑ u, p u * T u v

/-- Replace two histories by the product of the marginals of their sum. -/
def merge (h k : History N K) : History N K :=
  ((h.1 * (∑ u, h.2.1 u) * (∑ v, h.2.2 v) + k.1 * (∑ u, k.2.1 u) * ∑ v, k.2.2 v)⁻¹,
    fun u => h.1 * h.2.1 u * (∑ v, h.2.2 v) + k.1 * k.2.1 u * ∑ v, k.2.2 v,
    fun v => h.1 * (∑ u, h.2.1 u) * h.2.2 v + k.1 * (∑ u, k.2.1 u) * k.2.2 v)

/-- Merge adjacent histories. The newest phase choice varies slowest along the list, so
neighbours differ in the oldest. -/
def mergePairs : List (History N K) → List (History N K)
  | h :: k :: H => merge h k :: mergePairs H
  | H => H

/-- Limit the number of histories. -/
def cap (R : ℕ) (H : List (History N K)) : List (History N K) :=
  if R < H.length then mergePairs H else H

/-- Include an observation. A heterozygote after the first (`anchored`) considers both
orientations relative to the last one. The first only fixes the labels. -/
def observe (ε : Bool → N → K) (w : K) (g : Option Genotype) (anchored : Prop)
    [Decidable anchored] (H : List (History N K)) : List (History N K) :=
  (if g = some .het then
      if anchored then H ++ H.map (fun h => (h.1, h.2.2, h.2.1))
      else H.map fun h => (2 * h.1, h.2)
    else H).map
  fun h => (h.1, fun u => h.2.1 u * hapEmission ε w g false u,
    fun v => h.2.2 v * hapEmission ε w g true v)

/-- The number of observed heterozygotes before site `j`. -/
def hets (g : ℕ → Option Genotype) : ℕ → ℕ
  | 0 => 0
  | j + 1 => hets g j + if g j = some .het then 1 else 0

/-- The forward recursion over histories, applying `limit` after each site. -/
def run (limit : List (History N K) → List (History N K)) (s : N → K) (T : ℕ → N → N → K)
    (ε : ℕ → Bool → N → K) (w : ℕ → K) (g : ℕ → Option Genotype) : ℕ → List (History N K)
  | 0 => limit (observe (ε 0) (w 0) (g 0) False [(1, s, s)])
  | m + 1 => limit (observe (ε (m + 1)) (w (m + 1)) (g (m + 1)) (0 < hets g (m + 1))
      ((run limit s T ε w g m).map fun h => (h.1, push (T (m + 1)) h.2.1, push (T (m + 1)) h.2.2)))

end Defs

section Exact

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K]

theorem mat_append (H H' : List (History N K)) (u v : N) :
    mat (H ++ H') u v = mat H u v + mat H' u v := by simp [mat]

theorem mat_swap (H : List (History N K)) (u v : N) :
    mat (H.map fun h => (h.1, h.2.2, h.2.1)) u v = mat H v u := by
  induction H with
  | nil => rfl
  | cons h H ih =>
    simp only [mat, List.map_cons, List.sum_cons] at ih ⊢
    rw [ih]; ring

theorem mat_weigh (l r : N → K) (H : List (History N K)) (u v : N) :
    mat (H.map fun h => (h.1, (fun a => h.2.1 a * l a), fun b => h.2.2 b * r b)) u v =
      mat H u v * (l u * r v) := by
  induction H with
  | nil => simp [mat]
  | cons h H ih =>
    simp only [mat, List.map_cons, List.sum_cons] at ih ⊢
    rw [ih]; ring

/-- A transition of every history is the transition of the matrix. -/
theorem mat_push (T : N → N → K) (H : List (History N K)) (u v : N) :
    mat (H.map fun h => (h.1, push T h.2.1, push T h.2.2)) u v =
      ∑ a, ∑ b, T a u * mat H a b * T b v := by
  induction H with
  | nil => simp [mat]
  | cons h H ih =>
    simp only [mat, List.map_cons, List.sum_cons] at ih ⊢
    simp only [ih, mul_add, add_mul, Finset.sum_add_distrib]
    congr 1
    simp only [push]
    rw [mul_assoc, Finset.sum_mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun b _ => by ring

/-- Away from heterozygotes an observation only weights the matrix. -/
theorem mat_observe_of_ne (ε : Bool → N → K) (w : K) {g : Option Genotype} (hg : g ≠ some .het)
    (anchored : Prop) [Decidable anchored] (H : List (History N K)) (u v : N) :
    mat (observe ε w g anchored H) u v = mat H u v * genoEmission ε w g (u, v) := by
  unfold observe
  rw [mat_weigh, ite_eq_right hg]
  rcases g with _ | a | _
  · rfl
  · rfl
  · exact absurd rfl hg

/-- At a heterozygote an observation labels the homologues: the first carries allele 0. -/
theorem mat_observe_het (ε : Bool → N → K) (w : K) (anchored : Prop) [Decidable anchored]
    (H : List (History N K)) (F : N × N → K) (h1 : ¬anchored → ∃ c p, H = [(c, p, p)])
    (hF : ∀ u v, mat H u v + mat H v u = 2 * F (u, v)) (u v : N) :
    mat (observe ε w (some .het) anchored H) u v = 2 * F (u, v) * (ε false u * ε true v) := by
  unfold observe
  rw [mat_weigh, ite_eq_left rfl]
  congr 1
  split_ifs with ha
  · rw [mat_append, mat_swap, hF]
  · obtain ⟨c, p, rfl⟩ := h1 ha
    rw [← hF]
    simp only [mat, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    ring

/-- A transition keeps the symmetrised matrix equal to the matrix of ordered pairs. -/
theorem push_symm (T : N → N → K) (H : List (History N K)) (F : N × N → K)
    (hF : ∀ u v, mat H u v + mat H v u = 2 * F (u, v)) (u v : N) :
    mat (H.map fun h => (h.1, push T h.2.1, push T h.2.2)) u v +
        mat (H.map fun h => (h.1, push T h.2.1, push T h.2.2)) v u =
      2 * ∑ a, ∑ b, T a u * F (a, b) * T b v := by
  rw [mat_push, mat_push, Finset.sum_comm (γ := N) (f := fun a b => T a v * _ * _),
    ← Finset.sum_add_distrib, Finset.mul_sum]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [← Finset.sum_add_distrib, Finset.mul_sum]
  refine Finset.sum_congr rfl fun b _ => ?_
  linear_combination (T a u * T b v) * hF a b

/-- An observation keeps the symmetrised matrix equal to the matrix of ordered pairs. -/
theorem observe_symm [CharZero K] (ε : Bool → N → K) (w : K) (g : Option Genotype)
    (anchored : Prop) [Decidable anchored] (H : List (History N K)) (F : N × N → K)
    (h1 : ¬anchored → ∃ c p, H = [(c, p, p)])
    (hF : ∀ u v, mat H u v + mat H v u = 2 * F (u, v)) (u v : N) :
    mat (observe ε w g anchored H) u v + mat (observe ε w g anchored H) v u =
      2 * (F (u, v) * genoEmission ε w g (u, v)) := by
  by_cases hg : g = some .het
  · have hs : F (v, u) = F (u, v) := by
      have := hF u v
      rw [add_comm, hF v u] at this
      exact mul_left_cancel₀ two_ne_zero this
    subst hg
    rw [mat_observe_het ε w anchored H F h1 hF, mat_observe_het ε w anchored H F h1 hF, hs]
    simp only [genoEmission]; ring
  · have he : genoEmission ε w g (v, u) = genoEmission ε w g (u, v) := by
      rcases g with _ | a | _ <;> simp only [genoEmission] <;> ring
    rw [mat_observe_of_ne ε w hg, mat_observe_of_ne ε w hg, he]
    linear_combination genoEmission ε w g (u, v) * hF u v

theorem length_observe (ε : Bool → N → K) (w : K) (g : Option Genotype) (anchored : Prop)
    [Decidable anchored] (H : List (History N K)) :
    (observe ε w g anchored H).length =
      if g = some .het ∧ anchored then 2 * H.length else H.length := by
  unfold observe
  by_cases hg : g = some .het <;> by_cases ha : anchored <;> simp [hg, ha, two_mul]

theorem observe_single (ε : Bool → N → K) (w : K) {g : Option Genotype} (hg : g ≠ some .het)
    (anchored : Prop) [Decidable anchored] (c : K) (p : N → K) :
    ∃ c' p', observe ε w g anchored [(c, p, p)] = [(c', p', p')] := by
  unfold observe
  rcases g with _ | a | _
  · exact ⟨c, fun u => p u * w, by simp [hapEmission]⟩
  · exact ⟨c, fun u => p u * ε a u, by simp [hapEmission]⟩
  · exact absurd rfl hg

variable (s : N → K) (T : ℕ → N → N → K) (ε : ℕ → Bool → N → K) (w : ℕ → K)
  (g : ℕ → Option Genotype)

theorem run_single (m : ℕ) (h : hets g (m + 1) = 0) :
    ∃ c p, run id s T ε w g m = [(c, p, p)] := by
  induction m with
  | zero =>
    refine observe_single _ _ (fun hg => ?_) _ _ _
    simp [hets, hg] at h
  | succ m ih =>
    rw [hets] at h
    have hg : g (m + 1) ≠ some .het := fun hg => by simp [hg] at h
    obtain ⟨c, p, hc⟩ := ih (by omega)
    simp only [run, hc, List.map_cons, List.map_nil, id]
    exact observe_single _ _ hg _ _ _

/-- Each heterozygote after the first doubles the number of histories. -/
theorem length_run (m : ℕ) :
    (run id s T ε w g m).length = 2 ^ (hets g (m + 1) - 1) := by
  induction m with
  | zero =>
    simp only [run, id, length_observe, and_false, ite_false, List.length_singleton, hets]
    split_ifs <;> simp
  | succ m ih =>
    simp only [run, id, length_observe, List.length_map, ih]
    rw [hets.eq_2 g (m + 1)]
    by_cases hg : g (m + 1) = some .het <;> by_cases h0 : 0 < hets g (m + 1)
    · simp only [hg, h0, and_self, ite_true]
      rw [← pow_succ']
      congr 1; omega
    · simp [hg, show hets g (m + 1) = 0 by omega]
    · simp [hg]
    · simp [hg]

/-- Without merging, the recursion over histories is exact. Its matrix labels the homologues by
the latest heterozygote, and averaging over the two labellings gives the weight of each ordered
pair of donors in the diploid model. -/
theorem run_exact [CharZero K] (m : ℕ) (u v : N) :
    mat (run id s T ε w g m) u v + mat (run id s T ε w g m) v u =
      2 * fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m (u, v) := by
  induction m generalizing u v with
  | zero =>
    refine observe_symm (ε 0) (w 0) (g 0) False [(1, s, s)] (pairStart s)
      (fun _ => ⟨1, s, rfl⟩) (fun u v => ?_) u v
    simp only [mat, pairStart, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    ring
  | succ m ih =>
    rw [fwd_pair_succ]
    refine observe_symm _ _ _ _ _ (fun x => ∑ a, ∑ b, T (m + 1) a x.1 *
      fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m (a, b) *
        T (m + 1) b x.2) (fun h => ?_) (fun u v => ?_) u v
    · obtain ⟨c, p, hc⟩ := run_single s T ε w g m (by omega)
      exact ⟨c, push (T (m + 1)) p, by rw [hc]; rfl⟩
    · exact push_symm _ _ _ ih u v

theorem hets_mono {i j : ℕ} (h : i ≤ j) : hets g i ≤ hets g j := by
  induction h with
  | refl => exact le_rfl
  | step _ ih => rw [hets]; omega

/-- With few enough heterozygotes, no histories are merged. -/
theorem run_cap_eq {R m : ℕ} (h : 2 ^ (hets g (m + 1) - 1) ≤ R) :
    run (cap R) s T ε w g m = run id s T ε w g m := by
  induction m with
  | zero =>
    have := length_run s T ε w g 0
    simp only [run, id] at this ⊢
    simp only [cap, this, not_lt.2 h, ite_false]
  | succ m ih =>
    have hm : 2 ^ (hets g (m + 1) - 1) ≤ R := le_trans
      (Nat.pow_le_pow_right two_pos (Nat.sub_le_sub_right (hets_mono g (Nat.le_succ _)) 1)) h
    have := length_run s T ε w g (m + 1)
    simp only [run, id, ih hm] at this ⊢
    simp only [cap, this, not_lt.2 h, ite_false]

/-- **Rank `2 ^ b` is exact for up to `b + 1` observed heterozygotes.** The histories label the
homologues by the last heterozygote, so the exact matrix is the average of their matrix and its
transpose. -/
theorem rank_exact [CharZero K] {b m : ℕ} (h : hets g (m + 1) ≤ b + 1) (u v : N) :
    mat (run (cap (2 ^ b)) s T ε w g m) u v + mat (run (cap (2 ^ b)) s T ε w g m) v u =
      2 * fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m (u, v) := by
  rw [run_cap_eq s T ε w g (Nat.pow_le_pow_right two_pos (by omega)), run_exact]

end Exact

/-! ## What a merge changes -/

section Merge

variable {N K : Type*} [Fintype N] [Field K]

/-- The total weight of a history. -/
def mass (h : History N K) : K := h.1 * (∑ u, h.2.1 u) * ∑ v, h.2.2 v

/-- A merge keeps the distribution of the donor of the first homologue. -/
theorem merge_fst (h k : History N K) (hW : mass h + mass k ≠ 0) (u : N) :
    ∑ v, mat [merge h k] u v = ∑ v, mat [h, k] u v := by
  unfold mass at hW
  simp only [mat, merge, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero,
    Finset.sum_add_distrib, ← Finset.mul_sum]
  field_simp

/-- A merge keeps the distribution of the donor of the second homologue. -/
theorem merge_snd (h k : History N K) (hW : mass h + mass k ≠ 0) (v : N) :
    ∑ u, mat [merge h k] u v = ∑ u, mat [h, k] u v := by
  unfold mass at hW
  simp only [mat, merge, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero,
    Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
  field_simp

/-- For distributions `p`, `q`, `x` and `y`, a merge averages each homologue's distribution
separately, and its error is the product of the differences on the two homologues. -/
theorem merge_error {c d : K} (hcd : c + d ≠ 0) {p q x y : N → K} (hp : ∑ u, p u = 1)
    (hq : ∑ u, q u = 1) (hx : ∑ u, x u = 1) (hy : ∑ u, y u = 1) (u v : N) :
    mat [(c, p, q), (d, x, y)] u v - mat [merge (c, p, q) (d, x, y)] u v =
      c * d / (c + d) * ((p u - x u) * (q v - y v)) := by
  simp only [mat, merge, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, hp, hq, hx, hy]
  field_simp
  ring

/-- Transitions over `k` sites after `j`, with no observations. -/
def evolve (T : ℕ → N → N → K) (j : ℕ) : ℕ → (N → K) → N → K
  | 0, p => p
  | k + 1, p => push (T (j + k + 1)) (evolve T j k p)

theorem evolve_linear (T : ℕ → N → N → K) (j k : ℕ) (a b : K) (p q : N → K) :
    evolve T j k (fun u => a * p u + b * q u) =
      fun v => a * evolve T j k p v + b * evolve T j k q v := by
  induction k with
  | zero => rfl
  | succ k ih =>
    funext v
    simp only [evolve, ih, push, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun u _ => by ring

/-- The error of a merge after `k` further sites with no observations. -/
theorem merge_error_evolve (T : ℕ → N → N → K) (j k : ℕ) {c d : K} (hcd : c + d ≠ 0)
    {p q x y : N → K} (hp : ∑ u, p u = 1) (hq : ∑ u, q u = 1) (hx : ∑ u, x u = 1)
    (hy : ∑ u, y u = 1) (u v : N) :
    let step := fun h : History N K => (h.1, evolve T j k h.2.1, evolve T j k h.2.2)
    mat [step (c, p, q), step (d, x, y)] u v - mat [step (merge (c, p, q) (d, x, y))] u v =
      c * d / (c + d) * (evolve T j k (fun a => p a - x a) u *
        evolve T j k (fun a => q a - y a) v) := by
  have hl := evolve_linear T j k
  have h1 : ∀ p x : N → K, evolve T j k (fun a => p a - x a) =
      fun v => evolve T j k p v - evolve T j k x v := by
    intro p x
    have := hl 1 (-1) p x
    simpa only [one_mul, neg_mul, ← sub_eq_add_neg] using this
  simp only [mat, merge, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, hp, hq, hx, hy,
    mul_one, hl c d, h1]
  field_simp
  ring

end Merge

section Contraction

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K] [LinearOrder K]
  [IsStrictOrderedRing K]

/-- **Transitions shrink differences.** In every model, a step from `j - 1` to `j` multiplies
the total absolute difference of two distributions by at most `1 - r_j`. The vectors after the step
are not normalised. -/
theorem contraction (x : Genealogy N K) (M : Model) {j : ℕ} (hS : (x.S j).Nonempty)
    (h1 : x.r j ≤ 1) (d : N → K) (hd : ∑ u, d u = 0) :
    ∑ v, |push (x.trans M j) d v| ≤ (1 - x.r j) * ∑ u, |d u| := by
  have hn := Genealogy.card_pos (K := K) hS
  have h1' : 0 ≤ 1 - x.r j := by linarith
  have hsplit : ∀ f : N → K, ∑ u, f u = ∑ u ∈ x.C j, f u + ∑ u ∈ (x.C j)ᶜ, f u :=
    fun f => (Finset.sum_add_sum_compl _ f).symm
  -- The amount that every node receives from recombination
  have hκ : (x.S j).card * |∑ u, d u * x.recomb M j u| ≤
      (1 - x.r j) * ∑ u ∈ (x.C j)ᶜ, |d u| := by
    have hnn := mul_nonneg h1' (Finset.sum_nonneg fun u (_ : u ∈ (x.C j)ᶜ) => abs_nonneg (d u))
    cases M
    · simpa only [Genealogy.recomb, ← Finset.sum_mul, hd, zero_mul, abs_zero, mul_zero] using hnn
    · simpa only [Genealogy.recomb, ← Finset.sum_mul, hd, zero_mul, abs_zero, mul_zero] using hnn
    · have : ∑ u, d u * x.recomb .conserving j u =
          (1 - x.r j) * (∑ u ∈ (x.C j)ᶜ, d u) / (x.S j).card := by
        have hC : ∑ u ∈ x.C j, d u = -∑ u ∈ (x.C j)ᶜ, d u := by
          rw [hsplit d] at hd; linarith
        rw [hsplit, Finset.sum_congr rfl (g := fun u => d u * (x.r j / (x.S j).card))
            fun u hu => by simp [Genealogy.recomb, Genealogy.denom, hu],
          Finset.sum_congr (s₁ := (x.C j)ᶜ) rfl (g := fun u => d u * (1 / (x.S j).card))
            fun u hu => by
              simp [Genealogy.recomb, Genealogy.denom, Finset.mem_compl.1 hu],
          ← Finset.sum_mul, ← Finset.sum_mul, hC]
        field_simp
        ring
      rw [this, abs_div, abs_of_pos hn, mul_div_cancel₀ _ hn.ne', abs_mul, abs_of_nonneg h1']
      exact mul_le_mul_of_nonneg_left (Finset.abs_sum_le_sum_abs _ _) h1'
  calc ∑ v, |push (x.trans M j) d v|
      ≤ ∑ v, ((if v ∈ x.C j then (1 - x.r j) * |d v| else 0) +
          if v ∈ x.S j then |∑ u, d u * x.recomb M j u| else 0) := by
        refine Finset.sum_le_sum fun v _ => ?_
        rw [push, x.step_eq]
        by_cases hv : v ∈ x.S j
        · simp only [hv, ite_true]
          refine (abs_add_le _ _).trans (add_le_add_left (le_of_eq ?_) _)
          split_ifs
          · rw [abs_mul, abs_of_nonneg h1']
          · exact abs_zero
        · simp [hv, show v ∉ x.C j from fun h => hv (x.C_subset j h)]
    _ = (1 - x.r j) * ∑ u ∈ x.C j, |d u| + (x.S j).card * |∑ u, d u * x.recomb M j u| := by
        simp only [Finset.sum_add_distrib, Finset.sum_ite_mem, Finset.univ_inter,
          Finset.sum_const, nsmul_eq_mul, Finset.mul_sum]
    _ ≤ (1 - x.r j) * ∑ u, |d u| := by
        rw [hsplit fun u => |d u|, mul_add]
        exact add_le_add_right hκ _

/-- In `conserving` the bound accumulates along the sequence. -/
theorem contraction_evolve (x : Genealogy N K) (hS : ∀ j, (x.S j).Nonempty)
    (h1 : ∀ j, x.r j ≤ 1) (j k : ℕ) (d : N → K) (hd : ∑ u, d u = 0) :
    ∑ v, |evolve (x.trans .conserving) j k d v| ≤
      (∏ i ∈ range k, (1 - x.r (j + i + 1))) * ∑ u, |d u| := by
  have hz : ∀ k, ∑ v, evolve (x.trans .conserving) j k d v = 0 := by
    intro k
    induction k with
    | zero => exact hd
    | succ k ih =>
      simp only [evolve, push]
      rw [Finset.sum_comm]
      simpa only [← Finset.mul_sum, x.conserving_row_sum (hS _), mul_one] using ih
  induction k with
  | zero => simp [evolve]
  | succ k ih =>
    refine (contraction x .conserving (hS _) (h1 _) _ (hz k)).trans ?_
    rw [Finset.prod_range_succ, mul_comm (∏ i ∈ range k, _), mul_assoc]
    exact mul_le_mul_of_nonneg_left ih (by linarith [h1 (j + k + 1)])

/-- **The effect of a merge fades between observations.** In `conserving`, the total absolute
error in the matrix `k` unobserved sites after a merge is at most the weight of the merged
histories times `∏ (1 - r)²`. -/
theorem merge_error_bound (x : Genealogy N K) (hS : ∀ j, (x.S j).Nonempty)
    (h1 : ∀ j, x.r j ≤ 1) (j k : ℕ) {c d : K} (hc : 0 < c) (hd : 0 < d) {p q y z : N → K}
    (hp0 : ∀ u, 0 ≤ p u) (hq0 : ∀ u, 0 ≤ q u) (hy0 : ∀ u, 0 ≤ y u) (hz0 : ∀ u, 0 ≤ z u)
    (hp : ∑ u, p u = 1) (hq : ∑ u, q u = 1) (hy : ∑ u, y u = 1) (hz : ∑ u, z u = 1) :
    let step := fun h : History N K =>
      (h.1, evolve (x.trans .conserving) j k h.2.1, evolve (x.trans .conserving) j k h.2.2)
    ∑ u, ∑ v, |mat [step (c, p, q), step (d, y, z)] u v -
        mat [step (merge (c, p, q) (d, y, z))] u v| ≤
      (c + d) * ∏ i ∈ range k, (1 - x.r (j + i + 1)) ^ 2 := by
  intro step
  have hP : 0 ≤ ∏ i ∈ range k, (1 - x.r (j + i + 1)) :=
    Finset.prod_nonneg fun i _ => by linarith [h1 (j + i + 1)]
  have hl : ∀ a b : N → K, (∀ u, 0 ≤ a u) → (∀ u, 0 ≤ b u) → ∑ u, a u = 1 → ∑ u, b u = 1 →
      ∑ v, |evolve (x.trans .conserving) j k (fun u => a u - b u) v| ≤
        (∏ i ∈ range k, (1 - x.r (j + i + 1))) * 2 := by
    intro a b ha hb ha1 hb1
    refine (contraction_evolve x hS h1 j k _ ?_).trans (mul_le_mul_of_nonneg_left ?_ hP)
    · rw [Finset.sum_sub_distrib, ha1, hb1, sub_self]
    · calc ∑ u, |a u - b u| ≤ ∑ u, (a u + b u) := Finset.sum_le_sum fun u _ =>
            abs_le.2 ⟨by linarith [ha u, hb u], by linarith [ha u, hb u]⟩
        _ = 2 := by rw [Finset.sum_add_distrib, ha1, hb1]; norm_num
  have hcd : 0 < c + d := add_pos hc hd
  have hk : 0 ≤ c * d / (c + d) := (div_pos (mul_pos hc hd) hcd).le
  have hq4 : c * d / (c + d) * 4 ≤ c + d := by
    rw [div_mul_eq_mul_div, div_le_iff₀ hcd]; nlinarith [sq_nonneg (c - d)]
  have e := merge_error_evolve (x.trans .conserving) j k hcd.ne' hp hq hy hz
  simp only [step, e, abs_mul, ← Finset.mul_sum, ← Finset.sum_mul, abs_of_nonneg hk]
  rw [Finset.prod_pow]
  calc _ ≤ c * d / (c + d) * (((∏ i ∈ range k, (1 - x.r (j + i + 1))) * 2) *
        ((∏ i ∈ range k, (1 - x.r (j + i + 1))) * 2)) :=
        mul_le_mul_of_nonneg_left (mul_le_mul (hl p y hp0 hy0 hp hy) (hl q z hq0 hz0 hq hz)
          (Finset.sum_nonneg fun _ _ => abs_nonneg _) (mul_nonneg hP zero_le_two)) hk
    _ = c * d / (c + d) * 4 * (∏ i ∈ range k, (1 - x.r (j + i + 1))) ^ 2 := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right hq4 (sq_nonneg _)

end Contraction

end ArgLS
