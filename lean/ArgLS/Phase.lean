import ArgLS.Rank

/-!
# The backward pass over phase histories, and the choice of phase

The backward pass mirrors the forward pass of `ArgLS.Rank`. Its histories are labelled so that
the first homologue carries allele 0 at the next heterozygote. Combining the two passes gives the
genotype probabilities at each site and the probability that the orientation stays the same from
one heterozygote to the next, from which the phase is decided.
-/

open Finset

namespace ArgLS

section Backward

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K]

/-- The number of observed heterozygotes at sites `j + 1, …, j + k`. -/
def hetsAfter (g : ℕ → Option Genotype) : ℕ → ℕ → ℕ
  | _, 0 => 0
  | j, k + 1 => hetsAfter g (j + 1) k + if g (j + 1) = some .het then 1 else 0

/-- The backward recursion over histories, from `k` sites after site `j`, applying `limit` after
each observation. A transition back multiplies each vector by `T`, not its transpose. -/
def runBack (limit : List (History N K) → List (History N K)) (T : ℕ → N → N → K)
    (ε : ℕ → Bool → N → K) (w : ℕ → K) (g : ℕ → Option Genotype) :
    ℕ → ℕ → List (History N K)
  | _, 0 => [(1, fun _ => 1, fun _ => 1)]
  | j, k + 1 => (limit (observe (ε (j + 1)) (w (j + 1)) (g (j + 1)) (0 < hetsAfter g (j + 1) k)
      (runBack limit T ε w g (j + 1) k))).map
    fun h => (h.1, push (fun v u => T (j + 1) u v) h.2.1, push (fun v u => T (j + 1) u v) h.2.2)

variable (T : ℕ → N → N → K) (ε : ℕ → Bool → N → K) (w : ℕ → K) (g : ℕ → Option Genotype)

theorem bwd_pair_succ (e : ℕ → N × N → K) (j k : ℕ) (u v : N) :
    bwd (pairTrans T) e j (k + 1) (u, v) = ∑ a, ∑ b, T (j + 1) u a *
      (bwd (pairTrans T) e (j + 1) k (a, b) * e (j + 1) (a, b)) * T (j + 1) v b := by
  simp only [bwd, pairTrans, Fintype.sum_prod_type]
  exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring

theorem runBack_single (j k : ℕ) (h : hetsAfter g j k = 0) :
    ∃ c p, runBack id T ε w g j k = [(c, p, p)] := by
  induction k generalizing j with
  | zero => exact ⟨1, fun _ => 1, rfl⟩
  | succ k ih =>
    rw [hetsAfter] at h
    have hg : g (j + 1) ≠ some .het := fun hg => by simp [hg] at h
    obtain ⟨c, p, hc⟩ := ih (j + 1) (by omega)
    obtain ⟨c', p', hc'⟩ := observe_single (ε (j + 1)) (w (j + 1)) hg
      (0 < hetsAfter g (j + 1) k) c p
    exact ⟨c', push (fun v u => T (j + 1) u v) p', by simp only [runBack, hc, hc', id]; rfl⟩

/-- Each heterozygote before the last doubles the number of histories. -/
theorem length_runBack (j k : ℕ) :
    (runBack id T ε w g j k).length = 2 ^ (hetsAfter g j k - 1) := by
  induction k generalizing j with
  | zero => rfl
  | succ k ih =>
    simp only [runBack, id, length_observe, List.length_map, ih]
    rw [hetsAfter]
    by_cases hg : g (j + 1) = some .het <;> by_cases h0 : 0 < hetsAfter g (j + 1) k
    · simp only [hg, h0, and_self, ite_true]
      rw [← pow_succ']
      congr 1; omega
    · simp [hg, show hetsAfter g (j + 1) k = 0 by omega]
    · simp [hg]
    · simp [hg]

/-- Without merging, the backward recursion over histories is exact. -/
theorem runBack_exact [CharZero K] (j k : ℕ) (u v : N) :
    mat (runBack id T ε w g j k) u v + mat (runBack id T ε w g j k) v u =
      2 * bwd (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) j k (u, v) := by
  induction k generalizing j u v with
  | zero => simp only [runBack, mat, bwd, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil]; ring
  | succ k ih =>
    rw [bwd_pair_succ]
    exact push_symm _ _ (fun x => bwd (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j))
      (j + 1) k x * genoEmission (ε (j + 1)) (w (j + 1)) (g (j + 1)) x)
      (observe_symm _ _ _ _ _ _ (fun h => runBack_single T ε w g (j + 1) k (by omega))
        (ih (j + 1))) u v

theorem runBack_cap_eq {R : ℕ} (j k : ℕ) (h : 2 ^ (hetsAfter g j k - 1) ≤ R) :
    runBack (cap R) T ε w g j k = runBack id T ε w g j k := by
  induction k generalizing j with
  | zero => rfl
  | succ k ih =>
    have hm : 2 ^ (hetsAfter g (j + 1) k - 1) ≤ R := le_trans
      (Nat.pow_le_pow_right two_pos (by rw [hetsAfter]; omega)) h
    have := length_runBack T ε w g j (k + 1)
    simp only [runBack, id, List.length_map, ih (j + 1) hm] at this ⊢
    simp only [cap, this, not_lt.2 h, ite_false]

/-- **The backward pass at rank `2 ^ b` is exact for up to `b + 1` later heterozygotes.** -/
theorem rank_exact_back [CharZero K] {b j k : ℕ} (h : hetsAfter g j k ≤ b + 1) (u v : N) :
    mat (runBack (cap (2 ^ b)) T ε w g j k) u v + mat (runBack (cap (2 ^ b)) T ε w g j k) v u =
      2 * bwd (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) j k (u, v) := by
  rw [runBack_cap_eq T ε w g j k (Nat.pow_le_pow_right two_pos (by omega)), runBack_exact]

end Backward

/-! ## Genotype probabilities -/

section Combine

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K] [CharZero K]

/-- If both passes are exact, summing over the two alignments of their labels gives the posterior
probability of any property of the pair that ignores the order of the homologues. -/
theorem posterior_of_passes (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N × N → K) (m : ℕ)
    (j : Fin (m + 1)) (F B : List (History N K))
    (hF : ∀ u v, mat F u v + mat F v u = 2 * fwd (pairStart s) (pairTrans T) e j (u, v))
    (hB : ∀ u v, mat B u v + mat B v u = 2 * bwd (pairTrans T) e j (m - j) (u, v))
    (P : N × N → Prop) [DecidablePred P] (hP : ∀ x, P x.swap ↔ P x) :
    posterior (pairStart s) (pairTrans T) e m (fun p => P (p j)) =
      (∑ u, ∑ v, if P (u, v) then mat F u v * (mat B u v + mat B v u) else 0) /
        ∑ u, ∑ v, mat F u v * (mat B u v + mat B v u) := by
  have key : ∀ (Q : N × N → Prop) [DecidablePred Q], (∀ x, Q x.swap ↔ Q x) →
      ∑ u, ∑ v, (if Q (u, v) then mat F u v * (mat B u v + mat B v u) else 0) =
        2 * ∑ x, if Q x then fwd (pairStart s) (pairTrans T) e j x *
          bwd (pairTrans T) e j (m - j) x else 0 := by
    intro Q _ hQ
    let t := ∑ u, ∑ v, if Q (u, v) then mat F u v * (mat B u v + mat B v u) else 0
    have hswap : t = ∑ u, ∑ v, if Q (u, v) then mat F v u * (mat B u v + mat B v u) else 0 := by
      simp only [t]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => ?_
      rw [add_comm (mat B v u)]
      exact if_congr (hQ (u, v)) rfl rfl
    have h2 : 2 * t = 2 * (2 * ∑ x, if Q x then fwd (pairStart s) (pairTrans T) e j x *
          bwd (pairTrans T) e j (m - j) x else 0) := by
      rw [two_mul, show t + t = t + ∑ u, ∑ v, if Q (u, v) then
        mat F v u * (mat B u v + mat B v u) else 0 from by rw [← hswap]]
      simp only [t, Fintype.sum_prod_type, ← Finset.sum_add_distrib, Finset.mul_sum]
      refine Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => ?_
      split_ifs
      · rw [hB]
        linear_combination (2 * bwd (pairTrans T) e j (m - j) (u, v)) * hF u v
      · ring
    exact mul_left_cancel₀ two_ne_zero h2
  rw [posterior_site, key P hP]
  have := key (fun _ => True) fun _ => Iff.rfl
  simp only [ite_true] at this
  rw [this, mul_div_mul_left _ _ two_ne_zero]

/-- **The genotype probabilities at rank `2 ^ b` are exact** at any site with at most `b + 1`
heterozygotes up to it and at most `b + 1` after it. -/
theorem genotype_posterior (s : N → K) (T : ℕ → N → N → K) (ε : ℕ → Bool → N → K) (w : ℕ → K)
    (g : ℕ → Option Genotype) {b m : ℕ} (j : Fin (m + 1)) (hf : hets g (j + 1) ≤ b + 1)
    (hb : hetsAfter g j (m - j) ≤ b + 1) (allele : N → Bool) (c : ℕ) :
    posterior (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m
        (fun p => alleleCount allele (p j) = c) =
      (∑ u, ∑ v, if alleleCount allele (u, v) = c then
        mat (run (cap (2 ^ b)) s T ε w g j) u v *
          (mat (runBack (cap (2 ^ b)) T ε w g j (m - j)) u v +
            mat (runBack (cap (2 ^ b)) T ε w g j (m - j)) v u) else 0) /
        ∑ u, ∑ v, mat (run (cap (2 ^ b)) s T ε w g j) u v *
          (mat (runBack (cap (2 ^ b)) T ε w g j (m - j)) u v +
            mat (runBack (cap (2 ^ b)) T ε w g j (m - j)) v u) :=
  posterior_of_passes s T _ m j _ _ (rank_exact s T ε w g hf) (rank_exact_back T ε w g hb)
    (fun x => alleleCount allele x = c) fun x => by
      simp only [alleleCount, Prod.fst_swap, Prod.snd_swap, add_comm]

end Combine

/-! ## Orientation at consecutive heterozygotes -/

section Link

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K]

/-- The weight of a complete phase history, summed over the paths of both homologues. The bit at
a heterozygote is the allele of the first homologue, and other sites have the bit `false`. -/
def phaseWeight (s : N → K) (T : ℕ → N → N → K) (ε : ℕ → Bool → N → K) (w : ℕ → K)
    (g : ℕ → Option Genotype) (m : ℕ) (b : Fin (m + 1) → Bool) : K :=
  if ∀ j : Fin (m + 1), g j = some .het ∨ b j = false then
    total s T (fun j => hapEmission (ε j) (w j) (g j) (bit b j)) m *
      total s T (fun j => hapEmission (ε j) (w j) (g j) (!bit b j)) m
  else 0

/-- The posterior probability that the first homologue carries the same allele at two
heterozygotes. -/
def sameProb (s : N → K) (T : ℕ → N → N → K) (ε : ℕ → Bool → N → K) (w : ℕ → K)
    (g : ℕ → Option Genotype) (m : ℕ) (i i' : Fin (m + 1)) : K :=
  (∑ b, if b i = b i' then phaseWeight s T ε w g m b else 0) / ∑ b, phaseWeight s T ε w g m b

/-- The weight of a heterozygote whose first homologue carries allele `a`. -/
def phased (ε : Bool → N → K) (a : Bool) (x : N × N) : K := ε a x.1 * ε (!a) x.2

variable (s : N → K) (T : ℕ → N → N → K) (ε : ℕ → Bool → N → K) (w : ℕ → K)
  (g : ℕ → Option Genotype)

/-- The emission weights of the genotypes, with the phase fixed at one site. -/
def fixOne (i : ℕ) (a : Bool) : ℕ → N × N → K :=
  Function.update (fun j => genoEmission (ε j) (w j) (g j)) i (phased (ε i) a)

/-- The emission weights of the genotypes, with the phase fixed at two sites. -/
def fixTwo (i i' : ℕ) (a a' : Bool) : ℕ → N × N → K :=
  Function.update (fixOne ε w g i a) i' (phased (ε i') a')

/-- The phase histories with given bits at two heterozygotes. -/
theorem sum_phaseWeight_fixed {m : ℕ} {i i' : Fin (m + 1)} (hne : i ≠ i')
    (hi : g i = some .het) (hi' : g i' = some .het) (a a' : Bool) :
    (∑ b, if b i = a ∧ b i' = a' then phaseWeight s T ε w g m b else 0) =
      total (pairStart s) (pairTrans T) (fixTwo ε w g i i' a a') m := by
  have he : fixTwo ε w g i i' a a' = fun j x => ∑ b : Bool,
      if (g j = some .het ∨ b = false) ∧ (j = i → b = a) ∧ (j = i' → b = a') then
        hapEmission (ε j) (w j) (g j) b x.1 * hapEmission (ε j) (w j) (g j) (!b) x.2 else 0 := by
    funext j x
    unfold fixTwo fixOne
    by_cases h' : j = i'
    · subst h'
      have : (i' : ℕ) ≠ i := fun h => hne (Fin.ext h.symm)
      rw [Function.update_self]
      cases a' <;> simp [phased, hapEmission, hi', this]
    · rw [Function.update_of_ne h']
      by_cases h : j = i
      · subst h
        rw [Function.update_self]
        cases a <;> simp [phased, hapEmission, hi, h']
      · rw [Function.update_of_ne h, genoEmission_eq_sum]
        simp [h, h']
  rw [he, ← sum_fwd, Fintype.sum_prod_type]
  simp only [fwd_sum_allowed s T ε w g fun j b =>
    (g j = some .het ∨ b = false) ∧ (j = i → b = a) ∧ (j = i' → b = a')]
  rw [Finset.sum_congr rfl fun u _ => Finset.sum_comm, Finset.sum_comm]
  refine Finset.sum_congr rfl fun b _ => ?_
  have hiff : (∀ j : Fin (m + 1), (g j = some .het ∨ b j = false) ∧
      ((j : ℕ) = i → b j = a) ∧ ((j : ℕ) = i' → b j = a')) ↔
      (b i = a ∧ b i' = a') ∧ ∀ j : Fin (m + 1), g j = some .het ∨ b j = false :=
    ⟨fun h => ⟨⟨(h i).2.1 rfl, (h i').2.2 rfl⟩, fun j => (h j).1⟩, fun h j => ⟨h.2 j,
      fun hj => Fin.ext hj ▸ h.1.1, fun hj => Fin.ext hj ▸ h.1.2⟩⟩
  simp only [hiff, phaseWeight, ← sum_fwd, Finset.sum_mul_sum]
  by_cases h1 : b i = a ∧ b i' = a' <;>
    by_cases h2 : ∀ j : Fin (m + 1), g j = some .het ∨ b j = false <;>
    simp only [h1, h2, and_self, and_false, false_and, ite_true, ite_false,
      Finset.sum_const_zero, implies_true]

/-! ### The homologues are exchangeable -/

theorem fwd_swap (e : ℕ → N × N → K) (m : ℕ) (x : N × N) :
    fwd (pairStart s) (pairTrans T) (fun j x => e j x.swap) m x =
      fwd (pairStart s) (pairTrans T) e m x.swap := by
  induction m generalizing x with
  | zero => simp only [fwd, pairStart, Prod.fst_swap, Prod.snd_swap]; ring
  | succ m ih =>
    simp only [fwd, ih]
    rw [← (Equiv.prodComm N N).sum_comp]
    congr 1
    refine Finset.sum_congr rfl fun y _ => ?_
    simp only [Equiv.prodComm_apply, Prod.swap_swap, pairTrans, Prod.fst_swap, Prod.snd_swap]
    ring

theorem bwd_swap (e : ℕ → N × N → K) (j k : ℕ) (x : N × N) :
    bwd (pairTrans T) (fun j x => e j x.swap) j k x = bwd (pairTrans T) e j k x.swap := by
  induction k generalizing j x with
  | zero => rfl
  | succ k ih =>
    simp only [bwd, ih]
    rw [← (Equiv.prodComm N N).sum_comp]
    refine Finset.sum_congr rfl fun y _ => ?_
    simp only [Equiv.prodComm_apply, Prod.swap_swap, pairTrans, Prod.fst_swap, Prod.snd_swap]
    ring

theorem fixOne_swap (i : ℕ) (a : Bool) :
    (fun j (x : N × N) => fixOne ε w g i a j x.swap) = fixOne ε w g i (!a) := by
  funext j x
  unfold fixOne
  by_cases h : j = i
  · subst h
    simp only [Function.update_self, phased, Prod.fst_swap, Prod.snd_swap, Bool.not_not]
    ring
  · simp only [Function.update_of_ne h]
    rcases g j with _ | c | _ <;> simp only [genoEmission, Prod.fst_swap, Prod.snd_swap] <;> ring

theorem fixTwo_swap (i i' : ℕ) (a a' : Bool) :
    (fun j (x : N × N) => fixTwo ε w g i i' a a' j x.swap) = fixTwo ε w g i i' (!a) (!a') := by
  funext j x
  unfold fixTwo
  by_cases h : j = i'
  · subst h
    simp only [Function.update_self, phased, Prod.fst_swap, Prod.snd_swap, Bool.not_not]
    ring
  · simp only [Function.update_of_ne h]
    exact congrFun (congrFun (fixOne_swap ε w g i a) j) x

theorem total_fixTwo_swap (i i' : ℕ) (a a' : Bool) (m : ℕ) :
    total (pairStart s) (pairTrans T) (fixTwo ε w g i i' (!a) (!a')) m =
      total (pairStart s) (pairTrans T) (fixTwo ε w g i i' a a') m := by
  rw [← sum_fwd, ← sum_fwd, ← fixTwo_swap, ← (Equiv.prodComm N N).sum_comp]
  exact Finset.sum_congr rfl fun x _ => by
    rw [fwd_swap]; simp only [Equiv.prodComm_apply, Prod.swap_swap]

/-! ### What the labelled matrices mean -/

section Labels

variable [CharZero K]

/-- At a heterozygote, the forward matrix fixes allele 0 on the first homologue there. -/
theorem run_het {m : ℕ} (hg : g m = some .het) (u v : N) :
    mat (run id s T ε w g m) u v =
      2 * fwd (pairStart s) (pairTrans T) (fixOne ε w g m false) m (u, v) := by
  cases m with
  | zero =>
    simp only [run, id, hg]
    rw [mat_observe_het (ε 0) (w 0) False [(1, s, s)] (pairStart s) (fun _ => ⟨1, s, rfl⟩)
      (fun u v => by
        simp only [mat, pairStart, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
        ring)]
    simp only [fwd, fixOne, Function.update_self, phased, Bool.not_false]
    ring
  | succ m =>
    have hc : fwd (pairStart s) (pairTrans T) (fixOne ε w g (m + 1) false) m =
        fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m :=
      fwd_congr _ _ m fun j hj => Function.update_of_ne (by omega) _ _
    rw [fwd_pair_succ, hc]
    simp only [run, id, hg]
    rw [mat_observe_het _ _ _ _ (fun x => ∑ a, ∑ b, T (m + 1) a x.1 *
      fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m (a, b) *
        T (m + 1) b x.2) (fun h => ?_) (fun u v => ?_)]
    · simp only [fixOne, Function.update_self, phased, Bool.not_false]
      ring
    · obtain ⟨c, p, hc⟩ := run_single s T ε w g m (by omega)
      exact ⟨c, push (T (m + 1)) p, by rw [hc]; rfl⟩
    · exact push_symm _ _ _ (run_exact s T ε w g m) u v

/-- Before the next heterozygote, the backward matrix fixes allele 0 on the first homologue at
that heterozygote. -/
theorem runBack_het {i' : ℕ} (hg : g i' = some .het) (j k : ℕ) (hj : j < i') (hk : i' ≤ j + k)
    (hn : ∀ l, j < l → l < i' → g l ≠ some .het) (u v : N) :
    mat (runBack id T ε w g j k) u v =
      2 * bwd (pairTrans T) (fixOne ε w g i' false) j k (u, v) := by
  induction k generalizing j u v with
  | zero => omega
  | succ k ih =>
    rw [bwd_pair_succ]
    simp only [runBack, id]
    rw [mat_push, Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun b _ => ?_
    rcases (show j + 1 ≤ i' from hj).eq_or_lt with h | h
    · subst h
      have hc : bwd (pairTrans T) (fixOne ε w g (j + 1) false) (j + 1) k =
          bwd (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) (j + 1) k :=
        bwd_congr _ _ k fun l hl => Function.update_of_ne (by omega) _ _
      rw [hc, hg, mat_observe_het _ _ _ _ _
        (fun h => runBack_single T ε w g (j + 1) k (by omega))
        (runBack_exact T ε w g (j + 1) k)]
      simp only [fixOne, Function.update_self, phased, Bool.not_false]
      ring
    · have hne := hn (j + 1) (by omega) h
      rw [mat_observe_of_ne _ _ hne, ih (j + 1) h (by omega) fun l hl => hn l (by omega)]
      rw [show fixOne ε w g i' false (j + 1) = genoEmission (ε (j + 1)) (w (j + 1)) (g (j + 1))
        from Function.update_of_ne (by omega) _ _]
      ring

/-- Sites `i < i'` are consecutive observed heterozygotes. -/
def Consecutive (i i' : ℕ) : Prop :=
  i < i' ∧ g i = some .het ∧ g i' = some .het ∧ ∀ l, i < l → l < i' → g l ≠ some .het

/-- A cut at the first of two heterozygotes with fixed phase. -/
theorem sum_fixed_cut {m : ℕ} {i i' : Fin (m + 1)} (h : (i : ℕ) < i') (a a' : Bool) :
    ∑ u, ∑ v, fwd (pairStart s) (pairTrans T) (fixOne ε w g i a) i (u, v) *
        bwd (pairTrans T) (fixOne ε w g i' a') i (m - i) (u, v) =
      total (pairStart s) (pairTrans T) (fixTwo ε w g i i' a a') m := by
  have hf : fwd (pairStart s) (pairTrans T) (fixOne ε w g i a) i =
      fwd (pairStart s) (pairTrans T) (fixTwo ε w g i i' a a') i :=
    fwd_congr _ _ _ fun j hj => (Function.update_of_ne (by omega) _ _).symm
  have hb : bwd (pairTrans T) (fixOne ε w g i' a') i (m - i) =
      bwd (pairTrans T) (fixTwo ε w g i i' a a') i (m - i) := by
    refine bwd_congr _ _ _ fun j hj => ?_
    unfold fixTwo fixOne
    by_cases hj' : j = i'
    · subst hj'; rw [Function.update_self, Function.update_self]
    · rw [Function.update_of_ne hj', Function.update_of_ne hj', Function.update_of_ne (by omega)]
  rw [hf, hb, ← Fintype.sum_prod_type (f := fun x => fwd (pairStart s) (pairTrans T)
    (fixTwo ε w g i i' a a') i x * bwd (pairTrans T) (fixTwo ε w g i i' a a') i (m - i) x),
    sum_fwd_mul_bwd, show (i : ℕ) + (m - i) = m by omega, sum_fwd]

/-- Matching labels: the weight of the histories with the same orientation. -/
theorem sum_aligned {m : ℕ} {i i' : Fin (m + 1)} (h : Consecutive g i i') :
    ∑ u, ∑ v, mat (run id s T ε w g i) u v * mat (runBack id T ε w g i (m - i)) u v =
      2 * ∑ b, if b i = b i' then phaseWeight s T ε w g m b else 0 := by
  obtain ⟨hlt, hi, hi', hn⟩ := h
  have hne : i ≠ i' := fun h => by subst h; omega
  have hs : (∑ b, if b i = b i' then phaseWeight s T ε w g m b else 0) =
      (∑ b, if b i = false ∧ b i' = false then phaseWeight s T ε w g m b else 0) +
        ∑ b, if b i = true ∧ b i' = true then phaseWeight s T ε w g m b else 0 := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun b _ => ?_
    rcases Bool.eq_false_or_eq_true (b i) with h₁ | h₁ <;>
      rcases Bool.eq_false_or_eq_true (b i') with h₂ | h₂ <;> simp [h₁, h₂]
  rw [hs, sum_phaseWeight_fixed s T ε w g hne hi hi', sum_phaseWeight_fixed s T ε w g hne hi hi',
    ← total_fixTwo_swap s T ε w g i i' true true, Bool.not_true,
    ← sum_fixed_cut s T ε w g hlt]
  simp only [run_het s T ε w g hi, runBack_het T ε w g hi' i (m - i) hlt (by omega) hn,
    Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => by ring

/-- Opposite labels: the weight of the histories whose orientation changes. -/
theorem sum_opposed {m : ℕ} {i i' : Fin (m + 1)} (h : Consecutive g i i') :
    ∑ u, ∑ v, mat (run id s T ε w g i) u v * mat (runBack id T ε w g i (m - i)) v u =
      2 * ∑ b, if b i = b i' then 0 else phaseWeight s T ε w g m b := by
  obtain ⟨hlt, hi, hi', hn⟩ := h
  have hne : i ≠ i' := fun h => by subst h; omega
  have hs : (∑ b, if b i = b i' then 0 else phaseWeight s T ε w g m b) =
      (∑ b, if b i = false ∧ b i' = true then phaseWeight s T ε w g m b else 0) +
        ∑ b, if b i = true ∧ b i' = false then phaseWeight s T ε w g m b else 0 := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun b _ => ?_
    rcases Bool.eq_false_or_eq_true (b i) with h₁ | h₁ <;>
      rcases Bool.eq_false_or_eq_true (b i') with h₂ | h₂ <;> simp [h₁, h₂]
  have hsw : ∀ u v, bwd (pairTrans T) (fixOne ε w g i' false) i (m - i) (v, u) =
      bwd (pairTrans T) (fixOne ε w g i' true) i (m - i) (u, v) := by
    intro u v
    rw [← Bool.not_false, ← fixOne_swap, bwd_swap]; rfl
  rw [hs, sum_phaseWeight_fixed s T ε w g hne hi hi', sum_phaseWeight_fixed s T ε w g hne hi hi',
    ← total_fixTwo_swap s T ε w g i i' true false, Bool.not_true, Bool.not_false,
    ← sum_fixed_cut s T ε w g hlt]
  simp only [run_het s T ε w g hi, runBack_het T ε w g hi' i (m - i) hlt (by omega) hn, hsw,
    Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => by ring

/-- **The probability used to decide phase.** At rank `2 ^ b`, with at most `b + 1` heterozygotes
up to `i` and at most `b + 1` after it, comparing the two alignments of the passes at `i` gives
the posterior probability that the orientation is the same at the next heterozygote. -/
theorem link_posterior {b m : ℕ} {i i' : Fin (m + 1)} (h : Consecutive g i i')
    (hf : hets g (i + 1) ≤ b + 1) (hb : hetsAfter g i (m - i) ≤ b + 1) :
    let F := mat (run (cap (2 ^ b)) s T ε w g i)
    let B := mat (runBack (cap (2 ^ b)) T ε w g i (m - i))
    (∑ u, ∑ v, F u v * B u v) / (∑ u, ∑ v, F u v * B u v + ∑ u, ∑ v, F u v * B v u) =
      sameProb s T ε w g m i i' := by
  intro F B
  simp only [F, B, run_cap_eq s T ε w g (Nat.pow_le_pow_right two_pos (show
    hets g (i + 1) - 1 ≤ b by omega)), runBack_cap_eq T ε w g i (m - i)
    (Nat.pow_le_pow_right two_pos (show hetsAfter g i (m - i) - 1 ≤ b by omega)),
    sum_aligned s T ε w g h, sum_opposed s T ε w g h]
  rw [← mul_add, mul_div_mul_left _ _ two_ne_zero, ← Finset.sum_add_distrib, sameProb]
  congr 1
  exact Finset.sum_congr rfl fun b _ => by split_ifs <;> simp

end Labels

end Link

/-! ## Nodes outside the tree

Going forward, a node outside the tree has weight zero, so the transitions out of it do not matter.
Going backward they do once histories are merged, because the merge weights are sums over nodes.
The backward pass therefore uses transitions that vanish on these nodes. -/

namespace Genealogy

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K] [CharZero K]

/-- The transitions of the model, set to zero from nodes outside the previous tree. -/
def transIn (x : Genealogy N K) (M : Model) (j : ℕ) (u v : N) : K :=
  if u ∈ x.S (j - 1) then x.trans M j u v else 0

/-- No path changes weight. -/
theorem pathWeight_transIn (x : Genealogy N K) (M : Model) (e : ℕ → N → K) (m : ℕ)
    (p : Fin (m + 1) → N) :
    pathWeight (x.start M) (x.transIn M) e m p = pathWeight (x.start M) (x.trans M) e m p := by
  induction m with
  | zero => simp [pathWeight]
  | succ m ih =>
    rw [pathWeight_succ, pathWeight_succ, ih]
    by_cases h : p (Fin.last m).castSucc ∈ x.S m
    · rw [transIn, Nat.add_sub_cancel, ite_eq_left h]
    · rw [pathWeight_eq_zero x M e (p := fun i => p i.castSucc) (j := Fin.last m) h]
      simp only [zero_mul]

theorem pathWeight_pair (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N × N → K) (m : ℕ)
    (p : Fin (m + 1) → N × N) :
    pathWeight (pairStart s) (pairTrans T) e m p =
      pathWeight s T (fun _ _ => 1) m (fun j => (p j).1) *
        pathWeight s T (fun _ _ => 1) m (fun j => (p j).2) * ∏ j : Fin (m + 1), e j (p j) := by
  simp only [pathWeight, pairStart, pairTrans, Finset.prod_mul_distrib, Finset.prod_const_one]
  ring

/-- No pair of paths changes weight. -/
theorem pathWeight_pair_transIn (x : Genealogy N K) (M : Model) (e : ℕ → N × N → K) (m : ℕ)
    (p : Fin (m + 1) → N × N) :
    pathWeight (pairStart (x.start M)) (pairTrans (x.transIn M)) e m p =
      pathWeight (pairStart (x.start M)) (pairTrans (x.trans M)) e m p := by
  rw [pathWeight_pair, pathWeight_pair, pathWeight_transIn, pathWeight_transIn]

theorem sameProb_transIn (x : Genealogy N K) (M : Model) (ε : ℕ → Bool → N → K) (w : ℕ → K)
    (g : ℕ → Option Genotype) (m : ℕ) (i i' : Fin (m + 1)) :
    sameProb (x.start M) (x.transIn M) ε w g m i i' =
      sameProb (x.start M) (x.trans M) ε w g m i i' := by
  simp only [sameProb, phaseWeight, total, pathWeight_transIn]

/-- **Genotype probabilities in the copying models** from the two passes at rank `2 ^ b`. The
genotype is that of the copied donors, which can differ from the one observed at the site. -/
theorem genotype_posterior (x : Genealogy N K) (M : Model) (ε : ℕ → Bool → N → K) (w : ℕ → K)
    (g : ℕ → Option Genotype) {b m : ℕ} (j : Fin (m + 1)) (hf : hets g (j + 1) ≤ b + 1)
    (hb : hetsAfter g j (m - j) ≤ b + 1) (allele : N → Bool) (c : ℕ) :
    let F := mat (run (cap (2 ^ b)) (x.start M) (x.transIn M) ε w g j)
    let B := mat (runBack (cap (2 ^ b)) (x.transIn M) ε w g j (m - j))
    (∑ u, ∑ v, if alleleCount allele (u, v) = c then F u v * (B u v + B v u) else 0) /
        ∑ u, ∑ v, F u v * (B u v + B v u) =
      posterior (pairStart (x.start M)) (pairTrans (x.trans M))
        (fun j => genoEmission (ε j) (w j) (g j)) m (fun p => alleleCount allele (p j) = c) := by
  intro F B
  rw [← ArgLS.genotype_posterior (x.start M) (x.transIn M) ε w g j hf hb allele c]
  simp only [posterior, total, pathWeight_pair_transIn]

/-- **The probability used to decide phase in the copying models**, from the two passes at rank
`2 ^ b`. -/
theorem link_posterior (x : Genealogy N K) (M : Model) (ε : ℕ → Bool → N → K) (w : ℕ → K)
    (g : ℕ → Option Genotype) {b m : ℕ} {i i' : Fin (m + 1)} (h : Consecutive g i i')
    (hf : hets g (i + 1) ≤ b + 1) (hb : hetsAfter g i (m - i) ≤ b + 1) :
    let F := mat (run (cap (2 ^ b)) (x.start M) (x.transIn M) ε w g i)
    let B := mat (runBack (cap (2 ^ b)) (x.transIn M) ε w g i (m - i))
    (∑ u, ∑ v, F u v * B u v) / (∑ u, ∑ v, F u v * B u v + ∑ u, ∑ v, F u v * B v u) =
      sameProb (x.start M) (x.trans M) ε w g m i i' := by
  intro F B
  rw [← sameProb_transIn]
  exact ArgLS.link_posterior (x.start M) (x.transIn M) ε w g h hf hb

end Genealogy

/-! ## The decision -/

section Decision

/-- The phase bits decoded from left to right. At each heterozygote, `keep` says whether to keep
the orientation of the one before. -/
def decode (g : ℕ → Option Genotype) (keep : ℕ → Bool) : ℕ → Bool
  | 0 => false
  | j + 1 => if g (j + 1) = some .het ∧ keep (j + 1) = false then !decode g keep j
      else decode g keep j

/-- The decoded phase follows the decision at each pair of consecutive heterozygotes. -/
theorem decode_consecutive (g : ℕ → Option Genotype) (keep : ℕ → Bool) {i i' : ℕ}
    (h : Consecutive g i i') : decode g keep i = decode g keep i' ↔ keep i' = true := by
  obtain ⟨hlt, -, hi', hn⟩ := h
  obtain ⟨l, rfl⟩ : ∃ l, i' = l + 1 := ⟨i' - 1, by omega⟩
  have hc : ∀ d, i + d ≤ l → decode g keep (i + d) = decode g keep i := by
    intro d
    induction d with
    | zero => intro _; rfl
    | succ d ih =>
      intro hd
      rw [← add_assoc, decode, ite_eq_right fun h => hn (i + d + 1) (by omega) (by omega) h.1]
      exact ih (by omega)
  have := hc (l - i) (by omega)
  rw [show i + (l - i) = l by omega] at this
  rw [decode, this]
  cases keep (l + 1) <;> simp [hi']

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- The number of pairs in `Λ` at which the orientation changes in one of two phasings but not in
the other. With `Λ` the pairs of consecutive heterozygotes, this counts switch errors. -/
def switchErrors {m : ℕ} (Λ : Finset (Fin (m + 1) × Fin (m + 1))) (b c : Fin (m + 1) → Bool) : ℕ :=
  (Λ.filter fun l => ¬(b l.1 = b l.2 ↔ c l.1 = c l.2)).card

/-- The expected number of switch errors of `c`, for phasings with weights `W`. -/
def expectedSwitchErrors {m : ℕ} (W : (Fin (m + 1) → Bool) → K)
    (Λ : Finset (Fin (m + 1) × Fin (m + 1))) (c : Fin (m + 1) → Bool) : K :=
  (∑ b, W b * switchErrors Λ b c) / ∑ b, W b

/-- Each pair contributes the posterior probability that its orientation is wrong. -/
theorem expectedSwitchErrors_eq {m : ℕ} {W : (Fin (m + 1) → Bool) → K} (hW : ∑ b, W b ≠ 0)
    (Λ : Finset (Fin (m + 1) × Fin (m + 1))) (c : Fin (m + 1) → Bool) :
    expectedSwitchErrors W Λ c = ∑ l ∈ Λ,
      let p := (∑ b, if b l.1 = b l.2 then W b else 0) / ∑ b, W b
      if c l.1 = c l.2 then 1 - p else p := by
  have h1 : ∀ b, W b * (switchErrors Λ b c : K) =
      ∑ l ∈ Λ, if (b l.1 = b l.2 ↔ c l.1 = c l.2) then 0 else W b := by
    intro b
    rw [switchErrors, Finset.card_filter, Nat.cast_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun l _ => ?_
    split_ifs <;> simp_all
  simp only [expectedSwitchErrors, h1]
  rw [Finset.sum_comm, Finset.sum_div]
  refine Finset.sum_congr rfl fun l _ => ?_
  by_cases hc : c l.1 = c l.2
  · simp only [hc, iff_true, ite_true]
    rw [eq_sub_iff_add_eq, ← add_div, ← Finset.sum_add_distrib, div_eq_one_iff_eq hW]
    exact Finset.sum_congr rfl fun b _ => by split_ifs <;> simp
  · simp only [hc, iff_false, ite_false]
    congr 1
    exact Finset.sum_congr rfl fun b _ => by split_ifs <;> simp_all

/-- **The decision rule is optimal for switch errors.** Suppose that `c` keeps the orientation
from one heterozygote to the next exactly when the probability that it is the same is at least one
half. Then no other phasing has fewer expected switch errors. -/
theorem decision_optimal {m : ℕ} {W : (Fin (m + 1) → Bool) → K} (hW : ∑ b, W b ≠ 0)
    (Λ : Finset (Fin (m + 1) × Fin (m + 1))) {c : Fin (m + 1) → Bool}
    (hc : ∀ l ∈ Λ, c l.1 = c l.2 ↔
      1 / 2 ≤ (∑ b, if b l.1 = b l.2 then W b else 0) / ∑ b, W b)
    (c' : Fin (m + 1) → Bool) :
    expectedSwitchErrors W Λ c ≤ expectedSwitchErrors W Λ c' := by
  rw [expectedSwitchErrors_eq hW, expectedSwitchErrors_eq hW]
  refine Finset.sum_le_sum fun l hl => ?_
  have := hc l hl
  simp only
  split_ifs with h1 h2 h2
  · exact le_rfl
  · linarith [this.1 h1]
  · linarith [not_le.1 fun h => h1 (this.2 h)]
  · exact le_rfl

/-- **Decoding phase from left to right minimises the expected number of switch errors.** The
rule keeps the orientation at each heterozygote if `keep` does, which holds when the posterior
probability of the same orientation as at the one before is at least one half. -/
theorem decode_optimal {N : Type*} [Fintype N] [DecidableEq N] (s : N → K) (T : ℕ → N → N → K)
    (ε : ℕ → Bool → N → K) (w : ℕ → K) (g : ℕ → Option Genotype) {m : ℕ}
    (hW : ∑ b, phaseWeight s T ε w g m b ≠ 0) (keep : ℕ → Bool)
    (hk : ∀ i i' : Fin (m + 1), Consecutive g i i' →
      (keep i' = true ↔ 1 / 2 ≤ sameProb s T ε w g m i i'))
    (Λ : Finset (Fin (m + 1) × Fin (m + 1))) (hΛ : ∀ l ∈ Λ, Consecutive g l.1 l.2)
    (c : Fin (m + 1) → Bool) :
    expectedSwitchErrors (phaseWeight s T ε w g m) Λ (fun j => decode g keep j) ≤
      expectedSwitchErrors (phaseWeight s T ε w g m) Λ c :=
  decision_optimal hW Λ (fun l hl =>
    (decode_consecutive g keep (hΛ l hl)).trans (hk l.1 l.2 (hΛ l hl))) c

end Decision

end ArgLS
