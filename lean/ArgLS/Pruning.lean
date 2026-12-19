import ArgLS.Model
import ArgLS.Viterbi

/-!
# Pruning the Viterbi recursion

At each site, pruning discards the nodes whose value is less than `θ` times the best value there.
It can lose the best path. The results here give a condition, which can be checked from the
returned path alone, under which it does not. They cover the cost budgets used by sc2ts, where a
switch costs as much as `k` mismatches.
-/

open Finset

namespace ArgLS

section General

variable {N K : Type*} [Fintype N] [DecidableEq N] [Nonempty N] [Field K] [LinearOrder K]
  [IsStrictOrderedRing K]

/-- `L` prunes the values at each site with threshold `θ`. It keeps a value that is at least `θ`
times every other, and may replace the rest by anything no larger, such as zero. -/
structure IsPruning (θ : K) (L : ℕ → (N → K) → N → K) : Prop where
  le : ∀ j f v, L j f v ≤ f v
  keep : ∀ j f v, (∀ u, θ * f u ≤ f v) → L j f v = f v

/-- Replace pruned values by zero. A value below zero, which no path has, is left alone. -/
def dropBelow (θ : K) (_ : ℕ) (f : N → K) (v : N) : K :=
  if ∀ u, θ * f u ≤ f v then f v else min (f v) 0

theorem dropBelow_isPruning (θ : K) : IsPruning θ (dropBelow (N := N) θ) where
  le _ _ _ := by unfold dropBelow; split_ifs; exacts [le_rfl, min_le_left _ _]
  keep _ _ _ h := ite_eq_left h

/-- The values at a site before pruning, computed from the pruned values at the last one. -/
def rawVit (L : ℕ → (N → K) → N → K) (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) :
    ℕ → N → K
  | 0, v => s v * e 0 v
  | m + 1, v => univ.sup' univ_nonempty
      (fun u => L m (rawVit L s T e m) u * T (m + 1) u v) * e (m + 1) v

/-- The Viterbi recursion with pruning. -/
def prunedVit (L : ℕ → (N → K) → N → K) (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K)
    (m : ℕ) : N → K := L m (rawVit L s T e m)

/-- `I j` bounds the weight of every path over sites `0, …, j`, one step at a time. -/
structure IsIdeal (s : N → K) (T : ℕ → N → N → K) (e : ℕ → N → K) (I : ℕ → K) : Prop where
  pos : ∀ j, 0 < I j
  start : ∀ v, s v * e 0 v ≤ I 0
  step : ∀ j u v, I j * (T (j + 1) u v * e (j + 1) v) ≤ I (j + 1)

variable {θ : K} {L : ℕ → (N → K) → N → K} {s : N → K} {T : ℕ → N → N → K} {e : ℕ → N → K}
  {I : ℕ → K}

theorem rawVit_le_ideal (hL : IsPruning θ L) (hI : IsIdeal s T e I) (hT : ∀ j u v, 0 ≤ T j u v)
    (he : ∀ j v, 0 ≤ e j v) (m : ℕ) (v : N) : rawVit L s T e m v ≤ I m := by
  induction m generalizing v with
  | zero => exact hI.start v
  | succ m ih =>
    obtain ⟨u, -, hu⟩ := Finset.exists_mem_eq_sup' (univ_nonempty (α := N))
      fun u => L m (rawVit L s T e m) u * T (m + 1) u v
    rw [rawVit, hu, mul_assoc]
    exact (mul_le_mul_of_nonneg_right ((hL.le _ _ _).trans (ih u))
      (mul_nonneg (hT _ _ _) (he _ _))).trans (hI.step m u v)

/-- A path that weighs at least `θ` times the ideal is never pruned. -/
theorem pathWeight_le_prunedVit (hθ : 0 ≤ θ) (hL : IsPruning θ L) (hI : IsIdeal s T e I)
    (hs : ∀ v, 0 ≤ s v) (hT : ∀ j u v, 0 ≤ T j u v) (he : ∀ j v, 0 ≤ e j v) (m : ℕ)
    (p : Fin (m + 1) → N) (hp : θ * I m ≤ pathWeight s T e m p) :
    pathWeight s T e m p ≤ prunedVit L s T e m (p (Fin.last m)) := by
  -- It is enough to bound the value before pruning, which is then kept.
  suffices h : pathWeight s T e m p ≤ rawVit L s T e m (p (Fin.last m)) by
    rw [prunedVit, hL.keep m _ _ fun u => ?_]
    · exact h
    · exact (mul_le_mul_of_nonneg_left (rawVit_le_ideal hL hI hT he m u) hθ).trans (hp.trans h)
  induction m with
  | zero => simp [pathWeight, rawVit]
  | succ m ih =>
    have hw := pathWeight_nonneg hs hT he m fun i => p i.castSucc
    have hst := hI.step m (p (Fin.last m).castSucc) (p (Fin.last (m + 1)))
    have hTe : 0 ≤ T (m + 1) (p (Fin.last m).castSucc) (p (Fin.last (m + 1))) *
        e (m + 1) (p (Fin.last (m + 1))) := mul_nonneg (hT _ _ _) (he _ _)
    rw [pathWeight_succ, mul_assoc] at hp ⊢
    -- Extending a path cannot increase its weight relative to the ideal
    have hpre : θ * I m ≤ pathWeight s T e m fun i => p i.castSucc := by
      rcases hTe.eq_or_lt with h0 | h0
      · rw [← h0, mul_zero] at hp
        have : θ = 0 := le_antisymm (nonpos_of_mul_nonpos_left hp (hI.pos _)) hθ
        simpa [this] using hw
      · refine le_of_mul_le_mul_right ?_ h0
        rw [mul_assoc]
        exact (mul_le_mul_of_nonneg_left hst hθ).trans hp
    have hkeep : pathWeight s T e m (fun i => p i.castSucc) ≤
        L m (rawVit L s T e m) (p (Fin.last m).castSucc) := by
      have h := ih _ hpre
      rw [hL.keep m _ _ fun u => ?_]
      · exact h
      · exact (mul_le_mul_of_nonneg_left (rawVit_le_ideal hL hI hT he m u) hθ).trans
          (hpre.trans h)
    rw [rawVit, ← mul_assoc]
    refine mul_le_mul_of_nonneg_right ?_ (he _ _)
    refine (mul_le_mul_of_nonneg_right hkeep (hT _ _ _)).trans ?_
    exact Finset.le_sup'
      (fun u => L m (rawVit L s T e m) u * T (m + 1) u (p (Fin.last (m + 1))))
      (Finset.mem_univ (p (Fin.last m).castSucc))

/-- The path traced back weighs at least its pruned value. -/
theorem prunedVit_le_pathWeight (hL : IsPruning θ L) (hT : ∀ j u v, 0 ≤ T j u v)
    (he : ∀ j v, 0 ≤ e j v) (m : ℕ) (p : Fin (m + 1) → N)
    (hp : ∀ (j : Fin m) (u : N), prunedVit L s T e j u * T (j + 1) u (p j.succ) ≤
      prunedVit L s T e j (p j.castSucc) * T (j + 1) (p j.castSucc) (p j.succ)) :
    prunedVit L s T e m (p (Fin.last m)) ≤ pathWeight s T e m p := by
  induction m with
  | zero => exact (hL.le _ _ _).trans (by simp [pathWeight, rawVit])
  | succ m ih =>
    refine (hL.le _ _ _).trans ?_
    rw [rawVit, pathWeight_succ]
    refine mul_le_mul_of_nonneg_right ?_ (he _ _)
    refine (Finset.sup'_le _ _ fun u _ => hp (Fin.last m) u).trans ?_
    exact mul_le_mul_of_nonneg_right (ih (fun i => p i.castSucc) fun j u => hp j.castSucc u)
      (hT _ _ _)

/-- **Pruning is lossless if some path weighs at least `θ` times the ideal.** -/
theorem pruned_optimal (hθ : 0 ≤ θ) (hL : IsPruning θ L) (hI : IsIdeal s T e I)
    (hs : ∀ v, 0 ≤ s v) (hT : ∀ j u v, 0 ≤ T j u v) (he : ∀ j v, 0 ≤ e j v) {m : ℕ}
    {p : Fin (m + 1) → N} (hp : IsTraceback (prunedVit L s T e) T m p)
    {w : Fin (m + 1) → N} (hw : θ * I m ≤ pathWeight s T e m w) (q : Fin (m + 1) → N) :
    pathWeight s T e m q ≤ pathWeight s T e m p := by
  have key : ∀ q : Fin (m + 1) → N, θ * I m ≤ pathWeight s T e m q →
      pathWeight s T e m q ≤ pathWeight s T e m p := fun q hq =>
    (pathWeight_le_prunedVit hθ hL hI hs hT he m q hq).trans
      ((hp.1 _).trans (prunedVit_le_pathWeight hL hT he m p hp.2))
  rcases le_total (θ * I m) (pathWeight s T e m q) with h | h
  exacts [key q h, h.trans (hw.trans (key w hw))]

end General

/-! ## Budgets of mismatches and switches -/

/-- The threshold for a cost of at most `b`, where a switch costs `k` mismatches: the smallest
weight of the ways to spend it, for mismatch odds `ε` and switch odds `q`. -/
def budget {K : Type*} [Field K] [LinearOrder K] (ε q : K) (k b : ℕ) : K :=
  (range (b / k + 1)).inf' nonempty_range_add_one fun t => ε ^ (b - k * t) * q ^ t

section Budget

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

theorem budget_nonneg {ε q : K} (hε : 0 ≤ ε) (hq : 0 ≤ q) (k b : ℕ) : 0 ≤ budget ε q k b :=
  Finset.le_inf' _ _ fun _ _ => mul_nonneg (pow_nonneg hε _) (pow_nonneg hq _)

theorem budget_le {ε q : K} (hε : 0 ≤ ε) (hε1 : ε ≤ 1) (hq : 0 ≤ q) {k b a t : ℕ} (hk : 0 < k)
    (h : a + k * t ≤ b) : budget ε q k b ≤ ε ^ a * q ^ t := by
  have ht : t ≤ b / k := (Nat.le_div_iff_mul_le hk).2 (by rw [mul_comm]; omega)
  refine (Finset.inf'_le _ (Finset.mem_range.2 (Nat.lt_succ_of_le ht))).trans ?_
  exact mul_le_mul_of_nonneg_right (pow_le_pow_of_le_one hε hε1 (by omega)) (pow_nonneg hq _)

end Budget

namespace Panel

variable {N A K : Type*} [Fintype N] [DecidableEq N] [DecidableEq A] [Field K] [LinearOrder K]
  [IsStrictOrderedRing K]

/-- The conditions on the parameters: probabilities, a node to copy at every site, and a mismatch
that is no more likely than a match. -/
structure Regular (x : Panel N A K) : Prop where
  nonempty : ∀ j, (x.S j).Nonempty
  r_nonneg : ∀ j, 0 ≤ x.r j
  r_le_one : ∀ j, x.r j ≤ 1
  μ_nonneg : ∀ j, 0 ≤ x.μ j
  μ_le : ∀ j, (x.alleles j).card * x.μ j ≤ 1

/-- The weight of staying on a node that persists. -/
def stay (x : Panel N A K) (M : Model) (j : ℕ) : K := 1 - x.r j + x.r j / x.denom M j

/-- The weight of a match. -/
def matching (x : Panel N A K) (j : ℕ) : K := 1 - ((x.alleles j).card - 1) * x.μ j

/-- The weight of a path that never switches or mismatches. No such path need exist. -/
def ideal (x : Panel N A K) (M : Model) (m : ℕ) : K :=
  1 / x.denom M 0 * (∏ j ∈ range m, x.stay M (j + 1)) * ∏ j ∈ range (m + 1), x.matching j

/-- The number of switches in a path. Returning to a node after it has left the tree counts. -/
def switches (x : Panel N A K) {m : ℕ} (p : Fin (m + 1) → N) : ℕ :=
  (univ.filter fun j : Fin m => ¬(p j.castSucc ∈ x.C (j + 1) ∧ p j.castSucc = p j.succ)).card

/-- The number of observed sites at which a path mismatches the query. -/
def mismatches (x : Panel N A K) (h : ℕ → Option A) {m : ℕ} (p : Fin (m + 1) → N) : ℕ :=
  (univ.filter fun j : Fin (m + 1) => h j ≠ none ∧ h j ≠ some (x.allele j (p j))).card

/-- The cost of a path, where a switch costs `k` mismatches. -/
def cost (x : Panel N A K) (h : ℕ → Option A) (k : ℕ) {m : ℕ} (p : Fin (m + 1) → N) : ℕ :=
  x.mismatches h p + k * x.switches p

variable {x : Panel N A K}

theorem one_le_denom (hx : x.Regular) (M : Model) (j : ℕ) : 1 ≤ x.denom M j := by
  have hc : 1 ≤ (x.S j).card := (hx.nonempty j).card_pos
  cases M
  · exact Nat.one_le_cast.2 (hc.trans (Finset.card_le_univ _))
  all_goals exact Nat.one_le_cast.2 hc

theorem stay_pos (hx : x.Regular) (M : Model) (j : ℕ) : 0 < x.stay M j := by
  have hD := one_le_denom hx M j
  have hD0 : 0 < x.denom M j := zero_lt_one.trans_le hD
  have h0 := hx.r_nonneg j
  have : 0 ≤ x.r j / x.denom M j := div_nonneg h0 hD0.le
  rcases (hx.r_le_one j).eq_or_lt with h1 | h1
  · have : 0 < x.r j / x.denom M j := div_pos (by linarith) hD0
    unfold stay; linarith
  · unfold stay; linarith

theorem μ_le_matching (hx : x.Regular) (j : ℕ) : x.μ j ≤ x.matching j :=
  (mismatch_le_match_iff _ _).2 (hx.μ_le j)

theorem matching_pos (hx : x.Regular) (j : ℕ) : 0 < x.matching j := by
  rcases (hx.μ_nonneg j).eq_or_lt with h | h
  · simp [matching, ← h]
  · exact h.trans_le (μ_le_matching hx j)

theorem ideal_pos (hx : x.Regular) (M : Model) (m : ℕ) : 0 < x.ideal M m :=
  mul_pos (mul_pos (div_pos one_pos (zero_lt_one.trans_le (one_le_denom hx M 0)))
    (Finset.prod_pos fun _ _ => stay_pos hx M _)) (Finset.prod_pos fun j _ => matching_pos hx j)

/-- No transition outweighs staying on a node, even a forced switch in `conserving`. -/
theorem trans_le_stay (hx : x.Regular) (M : Model) (j : ℕ) (u v : N) :
    x.trans M j u v ≤ x.stay M j := by
  have hD := one_le_denom hx M j
  have hD0 : 0 < x.denom M j := zero_lt_one.trans_le hD
  have h0 := hx.r_nonneg j
  have h1 : 0 ≤ 1 - x.r j := by linarith [hx.r_le_one j]
  have hrec : x.recomb M j u ≤ (if u ∈ x.C j then 0 else 1 - x.r j) + x.r j / x.denom M j := by
    have hnn : 0 ≤ if u ∈ x.C j then 0 else 1 - x.r j := by split_ifs; exacts [le_rfl, h1]
    cases M
    · exact le_add_of_nonneg_left hnn
    · exact le_add_of_nonneg_left hnn
    · simp only [Genealogy.recomb]
      split_ifs
      · simp
      · have : (1 - x.r j) / x.denom .conserving j ≤ 1 - x.r j := div_le_self h1 hD
        calc 1 / x.denom .conserving j
            = (1 - x.r j) / x.denom .conserving j + x.r j / x.denom .conserving j := by ring
          _ ≤ _ := by linarith
  have hpos := (stay_pos hx M j).le
  unfold stay at hpos ⊢
  unfold Genealogy.trans
  by_cases hv : v ∈ x.S j
  · by_cases hu : u ∈ x.C j
    · simp only [hv, hu, true_and, ite_true] at hrec ⊢
      split_ifs <;> linarith
    · simp only [hv, hu, false_and, ite_true, ite_false] at hrec ⊢
      linarith
  · simpa only [hv, ite_false] using hpos

/-- A switch weighs at least the switch odds times staying. -/
theorem stay_mul_le_trans (hx : x.Regular) (M : Model) {j : ℕ} {q : K}
    (hq : q ≤ Genealogy.switchOdds (x.r j) (x.denom M j)) {u v : N} (hv : v ∈ x.S j) :
    x.stay M j * (if ¬(u ∈ x.C j ∧ u = v) then q else 1) ≤ x.trans M j u v := by
  have hD0 : 0 < x.denom M j := zero_lt_one.trans_le (one_le_denom hx M j)
  have hs := stay_pos hx M j
  have hrec : x.r j / x.denom M j ≤ x.recomb M j u := by
    cases M
    · exact le_rfl
    · exact le_rfl
    · simp only [Genealogy.recomb]
      split_ifs
      exacts [le_rfl, div_le_div_of_nonneg_right (hx.r_le_one j) hD0.le]
  simp only [Genealogy.trans, hv, ite_true]
  by_cases h : u ∈ x.C j ∧ u = v
  · rw [ite_eq_right (not_not.2 h), ite_eq_left h, mul_one, stay]
    linarith
  · simp only [h, not_false_eq_true, ite_true, ite_false, zero_add]
    refine le_trans ?_ hrec
    calc x.stay M j * q ≤ x.stay M j * Genealogy.switchOdds (x.r j) (x.denom M j) :=
          mul_le_mul_of_nonneg_left hq hs.le
      _ = x.r j / x.denom M j := mul_div_cancel₀ _ hs.ne'

theorem emit_nonneg (hx : x.Regular) (h : ℕ → Option A) (j : ℕ) (v : N) : 0 ≤ x.emit h j v :=
  emission_nonneg _ (hx.μ_nonneg j) (sub_nonneg.1 (matching_pos hx j).le) _ _

theorem emit_le_matching (hx : x.Regular) (h : ℕ → Option A) (j : ℕ) (v : N) :
    x.emit h j v ≤ x.matching j := by
  have := μ_le_matching hx j
  have h0 := (matching_pos hx j).le
  unfold emit
  cases h j with
  | none => exact le_rfl
  | some o => simp only [emission]; split_ifs; exacts [le_rfl, this, h0]

/-- A mismatch weighs at least the mismatch odds times a match. -/
theorem matching_mul_le_emit (hx : x.Regular) {h : ℕ → Option A} {j : ℕ} {ε : K}
    (hε : ε ≤ x.μ j / x.matching j) (hh : ∀ o, h j = some o → o ∈ x.alleles j) (v : N) :
    x.matching j * (if h j ≠ none ∧ h j ≠ some (x.allele j v) then ε else 1) ≤
      x.emit h j v := by
  have hm := matching_pos hx j
  unfold emit
  cases ho : h j with
  | none => simp [emission, matching]
  | some o =>
    by_cases hoa : o = x.allele j v
    · simp [emission, hoa, matching]
    · simp only [emission, hoa, hh o ho, ite_true, ite_false, ne_eq, reduceCtorEq,
        not_false_eq_true, Option.some.injEq, and_self]
      calc _ ≤ x.matching j * (x.μ j / x.matching j) := mul_le_mul_of_nonneg_left hε hm.le
        _ = _ := mul_div_cancel₀ _ hm.ne'

theorem isIdeal (hx : x.Regular) (M : Model) (h : ℕ → Option A) :
    IsIdeal (x.start M) (x.trans M) (x.emit h) (x.ideal M) where
  pos := ideal_pos hx M
  start v := by
    have hD : 0 ≤ 1 / x.denom M 0 := div_nonneg zero_le_one (x.denom_nonneg M 0)
    simp only [ideal, Finset.prod_range_zero, mul_one, zero_add, Finset.prod_range_one]
    refine mul_le_mul ?_ (emit_le_matching hx h 0 v) (emit_nonneg hx h 0 v) hD
    unfold Genealogy.start
    split_ifs
    exacts [le_rfl, hD]
  step j u v := by
    have hI := (ideal_pos hx M j).le
    calc _ ≤ x.ideal M j * (x.stay M (j + 1) * x.matching (j + 1)) :=
          mul_le_mul_of_nonneg_left (mul_le_mul (trans_le_stay hx M _ u v)
            (emit_le_matching hx h _ v) (emit_nonneg hx h _ v) (stay_pos hx M _).le) hI
      _ = x.ideal M (j + 1) := by
          simp only [ideal, Finset.prod_range_succ]; ring

/-- A path with `a` mismatches and `t` switches weighs at least `ε ^ a * q ^ t` times the ideal,
where `ε` is at most the mismatch odds at every site, and `q` at most the switch odds on entry to
every site after the first. -/
theorem ideal_mul_le_pathWeight (hx : x.Regular) (M : Model) {h : ℕ → Option A} {ε q : K}
    (hε0 : 0 ≤ ε) (hε : ∀ j, ε ≤ x.μ j / x.matching j) (hq0 : 0 ≤ q)
    (hq : ∀ j, q ≤ Genealogy.switchOdds (x.r (j + 1)) (x.denom M (j + 1)))
    (hh : ∀ j o, h j = some o → o ∈ x.alleles j) {m : ℕ} {p : Fin (m + 1) → N}
    (hp : ∀ j : Fin (m + 1), p j ∈ x.S j) :
    ε ^ x.mismatches h p * q ^ x.switches p * x.ideal M m ≤
      pathWeight (x.start M) (x.trans M) (x.emit h) m p := by
  have hsw : q ^ x.switches p = ∏ j : Fin m,
      if ¬(p j.castSucc ∈ x.C (j + 1) ∧ p j.castSucc = p j.succ) then q else 1 := by
    rw [Finset.prod_ite, Finset.prod_const, Finset.prod_const_one, mul_one, switches]
  have hmm : ε ^ x.mismatches h p = ∏ j : Fin (m + 1),
      if h j ≠ none ∧ h j ≠ some (x.allele j (p j)) then ε else 1 := by
    rw [Finset.prod_ite, Finset.prod_const, Finset.prod_const_one, mul_one, mismatches]
  have hst : x.start M (p 0) = 1 / x.denom M 0 := by
    simp [Genealogy.start, show p 0 ∈ x.S 0 from hp 0]
  have hD : 0 ≤ 1 / x.denom M 0 := div_nonneg zero_le_one (x.denom_nonneg M 0)
  have hif : ∀ {c : K} {P : Prop} [Decidable P], 0 ≤ c → 0 ≤ if P then c else 1 := by
    intro c P _ hc; split_ifs; exacts [hc, zero_le_one]
  have h1 : ∏ j : Fin m, (x.stay M (j + 1) *
      if ¬(p j.castSucc ∈ x.C (j + 1) ∧ p j.castSucc = p j.succ) then q else 1) ≤
      ∏ j : Fin m, x.trans M (j + 1) (p j.castSucc) (p j.succ) :=
    Finset.prod_le_prod₀ (fun _ _ => mul_nonneg (stay_pos hx M _).le (hif hq0))
      fun j _ => stay_mul_le_trans hx M (hq _) (hp j.succ)
  have h2 : ∏ j : Fin (m + 1), (x.matching j *
      if h j ≠ none ∧ h j ≠ some (x.allele j (p j)) then ε else 1) ≤
      ∏ j : Fin (m + 1), x.emit h j (p j) :=
    Finset.prod_le_prod₀ (fun _ _ => mul_nonneg (matching_pos hx _).le (hif hε0)) fun j _ => matching_mul_le_emit hx (hε _) (hh _) _
  have hT : 0 ≤ ∏ j : Fin m, x.trans M (j + 1) (p j.castSucc) (p j.succ) :=
    Finset.prod_nonneg fun j _ => x.trans_nonneg M (hx.r_nonneg _) (hx.r_le_one _) _ _
  have hE : 0 ≤ ∏ j : Fin (m + 1), (x.matching j *
      if h j ≠ none ∧ h j ≠ some (x.allele j (p j)) then ε else 1) :=
    Finset.prod_nonneg fun _ _ => mul_nonneg (matching_pos hx _).le (hif hε0)
  unfold pathWeight
  rw [hst, hsw, hmm, ideal, Finset.prod_range fun j => x.stay M (j + 1), Finset.prod_range]
  refine le_trans (le_of_eq ?_)
    (mul_le_mul (mul_le_mul_of_nonneg_left h1 hD) h2 hE (mul_nonneg hD hT))
  rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib]
  ring

/-- **The guarantee behind matching with a cost budget.** Prune with the threshold for a budget
`b`. If any path costs at most `b`, then every traceback through the pruned values is a path of
maximum weight. The cost counts a return to a node that has left the tree, and the switch odds at
site 0 are not used. -/
theorem budget_optimal [Nonempty N] (hx : x.Regular) (M : Model) {h : ℕ → Option A} {ε q : K}
    (hε0 : 0 ≤ ε) (hε : ∀ j, ε ≤ x.μ j / x.matching j) (hq0 : 0 ≤ q)
    (hq : ∀ j, q ≤ Genealogy.switchOdds (x.r (j + 1)) (x.denom M (j + 1)))
    (hh : ∀ j o, h j = some o → o ∈ x.alleles j) {k b m : ℕ} (hk : 0 < k)
    {L : ℕ → (N → K) → N → K} (hL : IsPruning (budget ε q k b) L)
    {p : Fin (m + 1) → N}
    (hp : IsTraceback (prunedVit L (x.start M) (x.trans M) (x.emit h)) (x.trans M) m p)
    {w : Fin (m + 1) → N} (hwS : ∀ j : Fin (m + 1), w j ∈ x.S j) (hw : x.cost h k w ≤ b)
    (p' : Fin (m + 1) → N) :
    pathWeight (x.start M) (x.trans M) (x.emit h) m p' ≤
      pathWeight (x.start M) (x.trans M) (x.emit h) m p := by
  have hε1 : ε ≤ 1 := (hε 0).trans ((div_le_one (matching_pos hx 0)).2 (μ_le_matching hx 0))
  refine pruned_optimal (budget_nonneg hε0 hq0 k b) hL (isIdeal hx M h) (x.start_nonneg M)
    (fun j => x.trans_nonneg M (hx.r_nonneg j) (hx.r_le_one j)) (emit_nonneg hx h) hp (w := w)
    ?_ p'
  exact (mul_le_mul_of_nonneg_right (budget_le hε0 hε1 hq0 hk hw) (ideal_pos hx M m).le).trans
    (ideal_mul_le_pathWeight hx M hε0 hε hq0 hq hh hwS)

end Panel

end ArgLS
