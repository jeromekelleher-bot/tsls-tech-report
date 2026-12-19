import Mathlib.Tactic
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/-!
# Copying paths and the forward and backward recursions

A chain has start weights `s`, transitions `T j u v` on entry to site `j` and emission
weights `e j v`. Nothing here is specific to ancestral recombination graphs. The weights
need not be probabilities, which matters because two of the three models lose weight.
-/

open Finset

namespace ArgLS

section Semiring

variable {N K : Type*} [Fintype N] [DecidableEq N] [CommSemiring K]

/-- The weight of copying `p 0, …, p m` at sites `0, …, m`. -/
def pathWeight (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ)
    (p : Fin (m + 1) → N) : K :=
  s (p 0) * (∏ j : Fin m, T (j + 1) (p j.castSucc) (p j.succ)) *
    ∏ j : Fin (m + 1), e j (p j)

/-- The total weight of all paths over sites `0, …, m`, the likelihood of the query. -/
def total (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ) : K :=
  ∑ p : Fin (m + 1) → N, pathWeight s T e m p

/-- The forward recursion. -/
def fwd (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) : ℕ → N → K
  | 0, v => s v * e 0 v
  | m + 1, v => (∑ u, fwd s T e m u * T (m + 1) u v) * e (m + 1) v

/-- The backward recursion at site `j` with `k` further sites. -/
def bwd (T : ℕ → N → N → K) (e : ℕ → N → K) : ℕ → ℕ → N → K
  | _, 0, _ => 1
  | j, k + 1, u => ∑ v, T (j + 1) u v * e (j + 1) v * bwd T e (j + 1) k v

theorem pathWeight_succ (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ)
    (p : Fin (m + 2) → N) :
    pathWeight s T e (m + 1) p = pathWeight s T e m (fun i => p i.castSucc) *
      T (m + 1) (p (Fin.last m).castSucc) (p (Fin.last (m + 1))) *
      e (m + 1) (p (Fin.last (m + 1))) := by
  unfold pathWeight
  rw [Fin.prod_univ_castSucc (n := m), Fin.prod_univ_castSucc (n := m + 1)]
  simp only [Fin.val_castSucc, Fin.val_last, Fin.succ_last, Fin.succ_castSucc, Fin.castSucc_zero]
  ring

/-- The forward value at `v` is the total weight of the paths that end at `v`. -/
theorem fwd_eq_sum_paths (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ) (v : N) :
    fwd s T e m v = ∑ p : Fin (m + 1) → N,
      if p (Fin.last m) = v then pathWeight s T e m p else 0 := by
  induction m generalizing v with
  | zero =>
    rw [← (Equiv.funUnique (Fin 1) N).symm.sum_comp]
    simp [fwd, pathWeight]
  | succ m ih =>
    rw [← (Fin.snocEquiv (fun _ : Fin (m + 2) => N)).sum_comp, Fintype.sum_prod_type]
    simp only [Fin.snocEquiv, Equiv.coe_fn_mk, pathWeight_succ, Fin.snoc_last,
      Fin.snoc_castSucc, fwd, ih]
    simp only [Finset.sum_mul, ite_mul, zero_mul]
    rw [Finset.sum_comm]
    simp [Finset.sum_ite_eq]

/-- Forward computes the likelihood. -/
theorem sum_fwd (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ) :
    ∑ v, fwd s T e m v = total s T e m := by
  simp only [fwd_eq_sum_paths, total]
  rw [Finset.sum_comm]
  simp

/-- Any cut of the sequence gives the same total. -/
theorem sum_fwd_mul_bwd (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (j k : ℕ) :
    ∑ u, fwd s T e j u * bwd T e j k u = ∑ v, fwd s T e (j + k) v := by
  induction k generalizing j with
  | zero => simp [bwd]
  | succ k ih =>
    rw [show j + (k + 1) = j + 1 + k by omega, ← ih (j + 1)]
    simp only [bwd, fwd, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun v _ => Finset.sum_congr rfl fun u _ => by ring

theorem fwd_congr (s : N → K) (T : ℕ → N → N → K) {e e' : ℕ → N → K} (m : ℕ)
    (h : ∀ j ≤ m, e j = e' j) : fwd s T e m = fwd s T e' m := by
  induction m with
  | zero => funext v; simp [fwd, h 0 le_rfl]
  | succ m ih =>
    funext v
    simp only [fwd, ih fun j hj => h j (by omega), h (m + 1) le_rfl]

theorem bwd_congr (T : ℕ → N → N → K) {e e' : ℕ → N → K} (j k : ℕ)
    (h : ∀ i, j < i → e i = e' i) : bwd T e j k = bwd T e' j k := by
  induction k generalizing j with
  | zero => rfl
  | succ k ih =>
    funext u
    simp only [bwd, h (j + 1) (by omega), ih (j + 1) fun i hi => h i (by omega)]

/-- Forward times backward is the total weight of the paths that copy `v` at site `j`. -/
theorem fwd_mul_bwd (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ)
    (j : Fin (m + 1)) (v : N) :
    fwd s T e j v * bwd T e j (m - j) v =
      ∑ p : Fin (m + 1) → N, if p j = v then pathWeight s T e m p else 0 := by
  -- Restrict the emission at site `j` to `v` and take the total of the restricted chain.
  let e' : ℕ → N → K := fun i u => if i = j then (if u = v then e i u else 0) else e i u
  have hw : ∀ p, pathWeight s T e' m p = if p j = v then pathWeight s T e m p else 0 := by
    intro p
    have : ∏ i : Fin (m + 1), e' i (p i) =
        if p j = v then ∏ i : Fin (m + 1), e i (p i) else 0 := by
      split_ifs with h
      · refine Finset.prod_congr rfl fun i _ => ?_
        by_cases hi : i = j
        · subst hi; simp [e', h]
        · simp [e', Fin.val_inj, hi]
      · exact Finset.prod_eq_zero (Finset.mem_univ j) (by simp [e', h])
    unfold pathWeight
    rw [this]; split_ifs <;> simp
  have hf : ∀ u, fwd s T e' j u = if u = v then fwd s T e j u else 0 := by
    intro u
    obtain ⟨j, hj⟩ := j
    cases j with
    | zero => simp only [fwd, e']; split_ifs <;> simp
    | succ i =>
      have : fwd s T e' i = fwd s T e i :=
        fwd_congr s T i fun l hl => by funext w; simp [e', show l ≠ i + 1 by omega]
      simp only [fwd, this, e']; split_ifs <;> simp
  have hb : bwd T e' j (m - j) = bwd T e j (m - j) :=
    bwd_congr T _ _ fun i hi => by funext w; simp [e', show i ≠ (j : ℕ) by omega]
  have key := sum_fwd_mul_bwd s T e' j (m - j)
  rw [show (j : ℕ) + (m - j) = m by omega, sum_fwd, total] at key
  simp only [hw, hf, hb, ite_mul, zero_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true] at key
  exact key

/-- Scaling the start, a transition or the emissions at a site scales every path equally. -/
theorem pathWeight_scale (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (a : K)
    (t c : ℕ → K) (m : ℕ) (p : Fin (m + 1) → N) :
    pathWeight (fun v => a * s v) (fun j u v => t j * T j u v) (fun j v => c j * e j v) m p =
      (a * (∏ j : Fin m, t (j + 1)) * ∏ j : Fin (m + 1), c j) * pathWeight s T e m p := by
  unfold pathWeight
  simp only [Finset.prod_mul_distrib]
  ring

/-- If the emission weight is a sum of terms indexed by `X`, the total is the sum of the totals
over every way to choose one term per site. -/
theorem fwd_sum_emission {X : Type*} [Fintype X] [DecidableEq X] (s : N → K)
    (T : ℕ → N → N → K) (ε : ℕ → X → N → K) (d : X) (m : ℕ) (v : N) :
    fwd s T (fun j u => ∑ x, ε j x u) m v = ∑ x : Fin (m + 1) → X,
      fwd s T (fun j u => ε j (if h : j < m + 1 then x ⟨j, h⟩ else d) u) m v := by
  simp only [fwd_eq_sum_paths]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun p _ => ?_
  split_ifs with h
  · unfold pathWeight
    rw [Finset.prod_univ_sum, Fintype.piFinset_univ, Finset.mul_sum]
    simp only [Fin.is_lt, dite_true, Fin.eta]
  · simp

end Semiring

section Field

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K]

/-- The posterior probability that the copying path satisfies `P`. -/
def posterior (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ)
    (P : (Fin (m + 1) → N) → Prop) [DecidablePred P] : K :=
  (∑ p, if P p then pathWeight s T e m p else 0) / total s T e m

/-- Posterior decoding from the forward and backward values at one site. This includes
the imputation formula, where `P` selects the nodes that carry allele 1. -/
theorem posterior_site (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (m : ℕ)
    (j : Fin (m + 1)) (P : N → Prop) [DecidablePred P] :
    posterior s T e m (fun p => P (p j)) =
      (∑ v, if P v then fwd s T e j v * bwd T e j (m - j) v else 0) /
        ∑ v, fwd s T e j v * bwd T e j (m - j) v := by
  unfold posterior
  congr 1
  · simp only [fwd_mul_bwd]
    calc _ = ∑ p : Fin (m + 1) → N, ∑ v, if P v then
          (if p j = v then pathWeight s T e m p else 0) else 0 := by
          refine Finset.sum_congr rfl fun p _ => ?_
          rw [Finset.sum_eq_single (p j)] <;> simp +contextual [eq_comm]
      _ = _ := by
          rw [Finset.sum_comm]
          exact Finset.sum_congr rfl fun v _ => by split_ifs <;> simp
  · rw [sum_fwd_mul_bwd, show (j : ℕ) + (m - j) = m by omega, sum_fwd]

/-- Chains whose path weights are proportional have the same posterior. -/
theorem posterior_of_proportional {s s' : N → K} {T T' : ℕ → N → N → K} {e e' : ℕ → N → K}
    {m : ℕ} {c : K} (hc : c ≠ 0) (h : ∀ p, pathWeight s' T' e' m p = c * pathWeight s T e m p)
    (P : (Fin (m + 1) → N) → Prop) [DecidablePred P] :
    posterior s' T' e' m P = posterior s T e m P := by
  unfold posterior total
  simp only [h, ← mul_ite_zero, ← Finset.mul_sum]
  exact mul_div_mul_left _ _ hc

/-! ### Total weight over every possible query -/

/-- Summing over the observations removes the emissions and leaves the weight that survives. -/
theorem sum_total_observations {O : Type*} [Fintype O] [DecidableEq O]
    (s : N → K) (T : ℕ → N → N → K) (em : ℕ → O → N → K) (d : O)
    (hem : ∀ j v, ∑ o, em j o v = 1) (m : ℕ) :
    ∑ h : Fin (m + 1) → O,
      total s T (fun j v => em j (if hj : j < m + 1 then h ⟨j, hj⟩ else d) v) m =
      total s T (fun _ _ => 1) m := by
  simp only [← sum_fwd]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun v _ => ?_
  rw [← fwd_sum_emission s T em d m v]
  simp only [hem]

/-- With stochastic rows nothing is lost. -/
theorem sum_fwd_one_of_stochastic {s : N → K} {T : ℕ → N → N → K} (hs : ∑ v, s v = 1)
    (hT : ∀ j u, ∑ v, T j u v = 1) (m : ℕ) : ∑ v, fwd s T (fun _ _ => 1) m v = 1 := by
  induction m with
  | zero => simpa [fwd] using hs
  | succ m ih =>
    simp only [fwd, mul_one]
    rw [Finset.sum_comm]
    simpa only [← Finset.mul_sum, hT, mul_one] using ih

end Field

section Order

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K] [LinearOrder K]
  [IsStrictOrderedRing K]

theorem pathWeight_nonneg {s : N → K} {T : ℕ → N → N → K} {e : ℕ → N → K}
    (hs : ∀ v, 0 ≤ s v) (hT : ∀ j u v, 0 ≤ T j u v) (he : ∀ j v, 0 ≤ e j v) (m : ℕ)
    (p : Fin (m + 1) → N) : 0 ≤ pathWeight s T e m p :=
  mul_nonneg (mul_nonneg (hs _) (Finset.prod_nonneg fun _ _ => hT _ _ _))
    (Finset.prod_nonneg fun _ _ => he _ _)

theorem fwd_nonneg {s : N → K} {T : ℕ → N → N → K} {e : ℕ → N → K}
    (hs : ∀ v, 0 ≤ s v) (hT : ∀ j u v, 0 ≤ T j u v) (he : ∀ j v, 0 ≤ e j v) (m : ℕ) (v : N) :
    0 ≤ fwd s T e m v := by
  induction m generalizing v with
  | zero => exact mul_nonneg (hs v) (he 0 v)
  | succ m ih =>
    exact mul_nonneg (Finset.sum_nonneg fun u _ => mul_nonneg (ih u) (hT _ u v)) (he _ v)

/-- Posterior probabilities, and so imputed allele probabilities, lie in `[0, 1]`. -/
theorem posterior_mem_unit {s : N → K} {T : ℕ → N → N → K} {e : ℕ → N → K}
    (hs : ∀ v, 0 ≤ s v) (hT : ∀ j u v, 0 ≤ T j u v) (he : ∀ j v, 0 ≤ e j v) (m : ℕ)
    (P : (Fin (m + 1) → N) → Prop) [DecidablePred P] :
    0 ≤ posterior s T e m P ∧ posterior s T e m P ≤ 1 := by
  have hw := pathWeight_nonneg hs hT he m
  have h0 : 0 ≤ total s T e m := Finset.sum_nonneg fun p _ => hw p
  refine ⟨div_nonneg (Finset.sum_nonneg fun p _ => ?_) h0, div_le_one_of_le₀ ?_ h0⟩
  · split_ifs
    exacts [hw p, le_rfl]
  · refine Finset.sum_le_sum fun p _ => ?_
    split_ifs
    exacts [le_rfl, hw p]

/-- With substochastic rows the surviving weight is at most one. -/
theorem sum_fwd_one_le {s : N → K} {T : ℕ → N → N → K} (hs0 : ∀ v, 0 ≤ s v)
    (hT0 : ∀ j u v, 0 ≤ T j u v) (hs : ∑ v, s v ≤ 1) (hT : ∀ j u, ∑ v, T j u v ≤ 1) (m : ℕ) :
    ∑ v, fwd s T (fun _ _ => 1) m v ≤ 1 := by
  induction m with
  | zero => simpa [fwd] using hs
  | succ m ih =>
    simp only [fwd, mul_one]
    rw [Finset.sum_comm]
    refine le_trans (Finset.sum_le_sum fun u _ => ?_) ih
    rw [← Finset.mul_sum]
    exact mul_le_of_le_one_right
      (fwd_nonneg hs0 hT0 (fun _ _ => zero_le_one) m u) (hT _ u)

end Order

end ArgLS
