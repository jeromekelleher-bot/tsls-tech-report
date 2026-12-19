import ArgLS.Pruning

/-!
# Path weight and path cost

If the mismatch odds and the switch odds are the same at every site, the weight of a path depends
only on its numbers of mismatches and switches. A path of maximum weight then also has least cost,
and moving a breakpoint past a site that both donors match equally well changes nothing.
-/

open Finset

namespace ArgLS.Panel

variable {N A K : Type*} [Fintype N] [DecidableEq N] [DecidableEq A] [Field K] [LinearOrder K]
  [IsStrictOrderedRing K]

/-- The conditions under which every mismatch has odds `ε` and every switch has odds `q`. In
`conserving` a switch from a node that leaves the tree has other odds, so there every node must
persist. -/
structure Constant (x : Panel N A K) (M : Model) (h : ℕ → Option A) (ε q : K) : Prop where
  regular : x.Regular
  mismatch : ∀ j, x.μ j / x.matching j = ε
  switch : ∀ j, Genealogy.switchOdds (x.r (j + 1)) (x.denom M (j + 1)) = q
  persist : M = .conserving → ∀ j, x.S j ⊆ x.C (j + 1)
  observed : ∀ j o, h j = some o → o ∈ x.alleles j

variable {x : Panel N A K} {M : Model} {h : ℕ → Option A} {ε q : K}

theorem trans_eq_stay_mul (hx : x.Constant M h ε q) {j : ℕ} {u v : N} (hu : u ∈ x.S j)
    (hv : v ∈ x.S (j + 1)) :
    x.trans M (j + 1) u v =
      x.stay M (j + 1) * if ¬(u ∈ x.C (j + 1) ∧ u = v) then q else 1 := by
  have hs := stay_pos hx.regular M (j + 1)
  have hrec : x.recomb M (j + 1) u = x.r (j + 1) / x.denom M (j + 1) := by
    cases M
    · rfl
    · rfl
    · simp only [Genealogy.recomb, hx.persist rfl j hu, ite_true]
  have hq : x.stay M (j + 1) * q = x.r (j + 1) / x.denom M (j + 1) := by
    rw [← hx.switch j]; exact mul_div_cancel₀ _ hs.ne'
  simp only [Genealogy.trans, hv, ite_true, hrec]
  by_cases h : u ∈ x.C (j + 1) ∧ u = v
  · rw [ite_eq_left h, ite_eq_right (not_not.2 h), mul_one, stay]
  · rw [ite_eq_right h, ite_eq_left h, zero_add, hq]

theorem emit_eq_matching_mul (hx : x.Constant M h ε q) (j : ℕ) (v : N) :
    x.emit h j v =
      x.matching j * if h j ≠ none ∧ h j ≠ some (x.allele j v) then ε else 1 := by
  have hm := matching_pos hx.regular j
  unfold emit
  cases ho : h j with
  | none => simp [emission, matching]
  | some o =>
    by_cases hoa : o = x.allele j v
    · simp [emission, hoa, matching]
    · simp only [emission, hoa, hx.observed j o ho, ite_true, ite_false, ne_eq, reduceCtorEq,
        not_false_eq_true, Option.some.injEq, and_self]
      rw [← hx.mismatch j]
      exact (mul_div_cancel₀ _ hm.ne').symm

/-- **The weight of a path with `a` mismatches and `t` switches is `ε ^ a * q ^ t` times the
ideal.** -/
theorem pathWeight_eq (hx : x.Constant M h ε q) {m : ℕ} {p : Fin (m + 1) → N}
    (hp : ∀ j : Fin (m + 1), p j ∈ x.S j) :
    pathWeight (x.start M) (x.trans M) (x.emit h) m p =
      ε ^ x.mismatches h p * q ^ x.switches p * x.ideal M m := by
  have hsw : q ^ x.switches p = ∏ j : Fin m,
      if ¬(p j.castSucc ∈ x.C (j + 1) ∧ p j.castSucc = p j.succ) then q else 1 := by
    rw [Finset.prod_ite, Finset.prod_const, Finset.prod_const_one, mul_one, switches]
  have hmm : ε ^ x.mismatches h p = ∏ j : Fin (m + 1),
      if h j ≠ none ∧ h j ≠ some (x.allele j (p j)) then ε else 1 := by
    rw [Finset.prod_ite, Finset.prod_const, Finset.prod_const_one, mul_one, mismatches]
  have hst : x.start M (p 0) = 1 / x.denom M 0 := by
    simp [Genealogy.start, show p 0 ∈ x.S 0 from hp 0]
  have h1 : ∏ j : Fin m, x.trans M (j + 1) (p j.castSucc) (p j.succ) = ∏ j : Fin m,
      (x.stay M (j + 1) *
        if ¬(p j.castSucc ∈ x.C (j + 1) ∧ p j.castSucc = p j.succ) then q else 1) :=
    Finset.prod_congr rfl fun j _ => trans_eq_stay_mul hx (hp j.castSucc) (hp j.succ)
  have h2 : ∏ j : Fin (m + 1), x.emit h j (p j) = ∏ j : Fin (m + 1), (x.matching j *
      if h j ≠ none ∧ h j ≠ some (x.allele j (p j)) then ε else 1) :=
    Finset.prod_congr rfl fun j _ => emit_eq_matching_mul hx j (p j)
  unfold pathWeight
  rw [hst, hsw, hmm, ideal, Finset.prod_range fun j => x.stay M (j + 1), Finset.prod_range,
    h1, h2, Finset.prod_mul_distrib, Finset.prod_mul_distrib]
  ring

/-- **A path of maximum weight has least cost.** Let a switch have the odds of `k` mismatches times
a factor `ρ ≥ 1`. If `ρ ^ t * ε < 1` for the number `t` of switches in a path of maximum weight, then
no path costs less. If `ρ > 1`, no path of the same cost has more switches. -/
theorem least_cost {ρ : K} {k : ℕ} (hx : x.Constant M h ε (ρ * ε ^ k)) (hε : 0 < ε) (hρ : 1 ≤ ρ)
    {m : ℕ} {p : Fin (m + 1) → N}
    (hp : ∀ p', pathWeight (x.start M) (x.trans M) (x.emit h) m p' ≤
      pathWeight (x.start M) (x.trans M) (x.emit h) m p)
    (ht : ρ ^ x.switches p * ε < 1) {p' : Fin (m + 1) → N}
    (hp' : ∀ j : Fin (m + 1), p' j ∈ x.S j) :
    x.cost h k p ≤ x.cost h k p' ∧
      (1 < ρ → x.cost h k p = x.cost h k p' → x.switches p' ≤ x.switches p) := by
  have hρ0 : 0 < ρ := zero_lt_one.trans_le hρ
  have hI := ideal_pos hx.regular M m
  have hw : ∀ {p : Fin (m + 1) → N}, (∀ j : Fin (m + 1), p j ∈ x.S j) →
      pathWeight (x.start M) (x.trans M) (x.emit h) m p =
        ε ^ x.cost h k p * ρ ^ x.switches p * x.ideal M m := by
    intro p hp
    rw [pathWeight_eq hx hp, cost, mul_pow, ← pow_mul, pow_add]
    ring
  have hpS : ∀ j : Fin (m + 1), p j ∈ x.S j := by
    by_contra hcon
    push Not at hcon
    obtain ⟨j, hj⟩ := hcon
    have := hp p'
    rw [x.pathWeight_eq_zero M _ hj, hw hp'] at this
    exact absurd this (not_le.2 (by positivity))
  have hle := hp p'
  rw [hw hp', hw hpS, mul_le_mul_iff_left₀ hI] at hle
  have hε1 : ε ≤ 1 := by
    rw [← hx.mismatch 0]
    exact (div_le_one (matching_pos hx.regular 0)).2 (μ_le_matching hx.regular 0)
  constructor
  · by_contra hlt
    have h1 : ε ^ x.cost h k p ≤ ε ^ x.cost h k p' * ε := by
      rw [← pow_succ]; exact pow_le_pow_of_le_one hε.le hε1 (by omega)
    have h2 : ε ^ x.cost h k p' ≤ ε ^ x.cost h k p' * ρ ^ x.switches p' :=
      le_mul_of_one_le_right (by positivity) (one_le_pow₀ hρ)
    have h3 : ε ^ x.cost h k p * ρ ^ x.switches p ≤
        ε ^ x.cost h k p' * (ρ ^ x.switches p * ε) := by
      calc _ ≤ ε ^ x.cost h k p' * ε * ρ ^ x.switches p :=
            mul_le_mul_of_nonneg_right h1 (by positivity)
        _ = _ := by ring
    have h4 : ε ^ x.cost h k p' * (ρ ^ x.switches p * ε) < ε ^ x.cost h k p' :=
      mul_lt_of_lt_one_right (by positivity) ht
    linarith
  · intro hρ1 heq
    rw [heq, mul_le_mul_iff_right₀ (by positivity)] at hle
    exact (pow_le_pow_iff_right₀ hρ1).1 hle

/-! ## Breakpoints -/

/-- **A breakpoint can move past a site that both donors match equally well.** The path `p` copies
`u` up to the site before `i` and `v` from site `i` to the one after it. Copying `u` at site `i` as
well gives a path of the same weight. Here `i = a + 1 = b`. -/
theorem breakpoint_move (hx : x.Constant M h ε q) {m : ℕ} {p : Fin (m + 1) → N}
    (hp : ∀ j : Fin (m + 1), p j ∈ x.S j) {a b : Fin m} (hab : a.succ = b.castSucc)
    (hne : p a.castSucc ≠ p a.succ) (hv : p b.succ = p a.succ)
    (hu : p a.castSucc ∈ x.C (a + 1)) (hvC : p a.succ ∈ x.C (b + 1))
    (hobs : h (a + 1) = none ∨ (h (a + 1) = some (x.allele (a + 1) (p a.castSucc)) ↔
      h (a + 1) = some (x.allele (a + 1) (p a.succ)))) :
    pathWeight (x.start M) (x.trans M) (x.emit h) m (Function.update p a.succ (p a.castSucc)) =
      pathWeight (x.start M) (x.trans M) (x.emit h) m p := by
  have hb : (b : ℕ) = a + 1 := by simpa using (congrArg Fin.val hab).symm
  have hp' : ∀ j : Fin (m + 1), Function.update p a.succ (p a.castSucc) j ∈ x.S j := by
    intro j
    by_cases hj : j = a.succ
    · subst hj
      rw [Function.update_self]
      exact x.C_subset _ hu
    · rw [Function.update_of_ne hj]; exact hp j
  have hmm : x.mismatches h (Function.update p a.succ (p a.castSucc)) = x.mismatches h p := by
    unfold mismatches
    congr 1
    refine Finset.filter_congr fun j _ => ?_
    by_cases hj : j = a.succ
    · subst hj
      rw [Function.update_self]
      simp only [Fin.val_succ]
      rcases hobs with h0 | h0
      · simp [h0]
      · simp only [ne_eq, h0]
    · rw [Function.update_of_ne hj]
  have hsw : x.switches (Function.update p a.succ (p a.castSucc)) = x.switches p := by
    unfold switches
    have hba : b ≠ a := fun h => by rw [h] at hb; omega
    have hac : a.castSucc ≠ a.succ := (Fin.castSucc_lt_succ).ne
    have hbs : b.succ ≠ a.succ := fun h => hba (Fin.succ_injective _ h)
    refine Finset.card_equiv (Equiv.swap a b) fun j => ?_
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    by_cases hja : j = a
    · subst hja
      rw [Equiv.swap_apply_left, Function.update_self, Function.update_of_ne hac, ← hab, hv]
      simp [hu, hvC]
    by_cases hjb : j = b
    · subst hjb
      rw [Equiv.swap_apply_right, ← hab, Function.update_self, Function.update_of_ne hbs, hv]
      simp [hne]
    · have h1 : j.castSucc ≠ a.succ := fun h => hjb (Fin.castSucc_injective _ (h.trans hab))
      have h2 : j.succ ≠ a.succ := fun h => hja (Fin.succ_injective _ h)
      rw [Equiv.swap_apply_of_ne_of_ne hja hjb, Function.update_of_ne h1, Function.update_of_ne h2]
  rw [pathWeight_eq hx hp', pathWeight_eq hx hp, hmm, hsw]

end ArgLS.Panel
