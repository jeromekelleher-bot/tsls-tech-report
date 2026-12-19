import ArgLS.Chain

/-!
# Viterbi matching

The recursion `V_j(v) = e_j(v) max_u V_{j-1}(u) T_j(u, v)` and its traceback.
-/

open Finset

namespace ArgLS

variable {N K : Type*} [Fintype N] [DecidableEq N] [Nonempty N] [Field K] [LinearOrder K]
  [IsStrictOrderedRing K]

/-- The Viterbi recursion. -/
def vit (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) : ℕ → N → K
  | 0, v => s v * e 0 v
  | m + 1, v => univ.sup' univ_nonempty (fun u => vit s T e m u * T (m + 1) u v) * e (m + 1) v

/-- `p` is a possible traceback: it ends at a node of maximum value and each earlier node
attains the maximum in the recursion for the node after it. Ties are broken arbitrarily. -/
def IsTraceback (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ)
    (p : Fin (m + 1) → N) : Prop :=
  (∀ u, vit s T e m u ≤ vit s T e m (p (Fin.last m))) ∧
    ∀ (j : Fin m) (u : N), vit s T e j u * T (j + 1) u (p j.succ) ≤
      vit s T e j (p j.castSucc) * T (j + 1) (p j.castSucc) (p j.succ)

variable {s : N → K} {T : ℕ → N → N → K} {e : ℕ → N → K}

/-- No path that ends at `v` outweighs the Viterbi value at `v`. -/
theorem pathWeight_le_vit (hT : ∀ j u v, 0 ≤ T j u v) (he : ∀ j v, 0 ≤ e j v) (m : ℕ)
    (p : Fin (m + 1) → N) : pathWeight s T e m p ≤ vit s T e m (p (Fin.last m)) := by
  induction m with
  | zero => simp [pathWeight, vit]
  | succ m ih =>
    rw [pathWeight_succ, vit]
    refine mul_le_mul_of_nonneg_right ?_ (he _ _)
    refine le_trans (mul_le_mul_of_nonneg_right (ih fun i => p i.castSucc) (hT _ _ _)) ?_
    exact Finset.le_sup' (fun u => vit s T e m u * T (m + 1) u (p (Fin.last (m + 1))))
      (Finset.mem_univ (p (Fin.last m).castSucc))

/-- Following the maximisers back recovers a path with exactly the Viterbi value. -/
theorem pathWeight_eq_vit (m : ℕ) (p : Fin (m + 1) → N)
    (hp : ∀ (j : Fin m) (u : N), vit s T e j u * T (j + 1) u (p j.succ) ≤
      vit s T e j (p j.castSucc) * T (j + 1) (p j.castSucc) (p j.succ)) :
    pathWeight s T e m p = vit s T e m (p (Fin.last m)) := by
  induction m with
  | zero => simp [pathWeight, vit]
  | succ m ih =>
    rw [pathWeight_succ, vit, ih (fun i => p i.castSucc) fun j u => hp j.castSucc u]
    congr 1
    refine le_antisymm ?_ (Finset.sup'_le _ _ fun u _ => hp (Fin.last m) u)
    exact Finset.le_sup' (fun u => vit s T e m u * T (m + 1) u (p (Fin.last (m + 1))))
      (Finset.mem_univ (p (Fin.last m).castSucc))

/-- Every traceback is a path of maximum weight. -/
theorem traceback_optimal (hT : ∀ j u v, 0 ≤ T j u v) (he : ∀ j v, 0 ≤ e j v) {m : ℕ}
    {p : Fin (m + 1) → N} (hp : IsTraceback s T e m p) (q : Fin (m + 1) → N) :
    pathWeight s T e m q ≤ pathWeight s T e m p :=
  (pathWeight_le_vit hT he m q).trans
    ((hp.1 _).trans (pathWeight_eq_vit m p hp.2).ge)

/-- A traceback always exists. -/
theorem exists_traceback (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ) :
    ∃ p, IsTraceback s T e m p := by
  have step : ∀ (m : ℕ) (v : N), ∃ p : Fin (m + 1) → N, p (Fin.last m) = v ∧
      ∀ (j : Fin m) (u : N), vit s T e j u * T (j + 1) u (p j.succ) ≤
        vit s T e j (p j.castSucc) * T (j + 1) (p j.castSucc) (p j.succ) := by
    intro m
    induction m with
    | zero => exact fun v => ⟨fun _ => v, rfl, fun j => j.elim0⟩
    | succ m ih =>
      intro v
      obtain ⟨w, hw⟩ := Finite.exists_max fun u => vit s T e m u * T (m + 1) u v
      obtain ⟨p, hpw, hp⟩ := ih w
      refine ⟨Fin.snoc (α := fun _ => N) p v, by simp, fun j u => ?_⟩
      refine Fin.lastCases ?_ (fun i => ?_) j
      · simpa [Fin.succ_last, hpw] using hw u
      · simpa only [Fin.succ_castSucc, Fin.snoc_castSucc, Fin.val_castSucc] using hp i u
  obtain ⟨v, hv⟩ := Finite.exists_max (vit s T e m)
  obtain ⟨p, hpv, hp⟩ := step m v
  exact ⟨p, fun u => hpv ▸ hv u, hp⟩

/-- The best path weighs no more than the likelihood. -/
theorem pathWeight_le_total (hs : ∀ v, 0 ≤ s v) (hT : ∀ j u v, 0 ≤ T j u v)
    (he : ∀ j v, 0 ≤ e j v) (m : ℕ) (p : Fin (m + 1) → N) :
    pathWeight s T e m p ≤ total s T e m :=
  Finset.single_le_sum (f := pathWeight s T e m)
    (fun q _ => pathWeight_nonneg hs hT he m q) (Finset.mem_univ p)

end ArgLS
