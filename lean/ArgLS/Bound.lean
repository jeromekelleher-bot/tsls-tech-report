import ArgLS.Loss

/-!
# An average bound on the error of limiting the rank

For a particular sequence of genotypes, a later observation can amplify the error of a merge. Summed
over the possible genotypes it cannot, because their emission weights sum to one. The total error
over all sequences is therefore at most the total of the losses when histories are merged. The
phase decision combines two approximate passes, so its bound also has a term for the interaction of
their errors.

These are totals over every sequence, weighted by the probability of the sequence. The mean error
over a set of sequences, such as those with two heterozygotes to phase, is at most the bound divided
by the weight of the set.
-/

open Finset

namespace ArgLS

variable {N K : Type*} [Fintype N] [DecidableEq N] [Field K] [LinearOrder K]
  [IsStrictOrderedRing K]

/-- The conditions on the model: weights are nonnegative, no weight is created, and the emission
weights of the two alleles sum to one. -/
structure Proper (s : N → K) (T : ℕ → N → N → K) (ε : ℕ → Bool → N → K) (w : ℕ → K) : Prop where
  start_nonneg : ∀ v, 0 ≤ s v
  trans_nonneg : ∀ j u v, 0 ≤ T j u v
  trans_sum : ∀ j u, ∑ v, T j u v ≤ 1
  emit_nonneg : ∀ j a u, 0 ≤ ε j a u
  emit_sum : ∀ j u, ε j false u + ε j true u = 1
  missing_nonneg : ∀ j, 0 ≤ w j
  missing_le : ∀ j, w j ≤ 1

variable (s : N → K) (T : ℕ → N → N → K) (ε : ℕ → Bool → N → K) (w : ℕ → K)

/-! ## The passes depend only on the sites they cover -/

theorem hets_congr {g g' : ℕ → Option Genotype} (m : ℕ) (h : ∀ i < m, g i = g' i) :
    hets g m = hets g' m := by
  induction m with
  | zero => rfl
  | succ m ih => rw [hets, hets, ih fun i hi => h i (by omega), h m (by omega)]

theorem run_congr (limit : List (History N K) → List (History N K)) {g g' : ℕ → Option Genotype}
    (m : ℕ) (h : ∀ i ≤ m, g i = g' i) : run limit s T ε w g m = run limit s T ε w g' m := by
  induction m with
  | zero => simp only [run, h 0 le_rfl]
  | succ m ih =>
    have hh := hets_congr (m + 1) fun i hi => h i (by omega)
    simp only [run, ih fun i hi => h i (by omega), h (m + 1) le_rfl, hh]

theorem hetsAfter_congr {g g' : ℕ → Option Genotype} (k j : ℕ) (h : ∀ i, j < i → g i = g' i) :
    hetsAfter g j k = hetsAfter g' j k := by
  induction k generalizing j with
  | zero => rfl
  | succ k ih => rw [hetsAfter, hetsAfter, ih (j + 1) fun i hi => h i (by omega), h (j + 1) (by omega)]

theorem runBack_congr (limit : List (History N K) → List (History N K))
    {g g' : ℕ → Option Genotype} (k j : ℕ) (h : ∀ i, j < i → g i = g' i) :
    runBack limit T ε w g j k = runBack limit T ε w g' j k := by
  induction k generalizing j with
  | zero => rfl
  | succ k ih =>
    have hh := hetsAfter_congr k (j + 1) fun i hi => h i (by omega)
    simp only [runBack, ih (j + 1) fun i hi => h i (by omega), h (j + 1) (by omega), hh]

/-! ## One observation -/

/-- Including an observation changes the difference between two lists of histories no more than it
changes a matrix. -/
theorem size_observe_sub_le {ω : N → K} (hω : ∀ u, 0 ≤ ω u) (e : Bool → N → K) (c : K)
    (g : Option Genotype) (anchored : Prop) [Decidable anchored] {H H' : List (History N K)}
    (h : ¬anchored → H = H') :
    size ω (fun u v => mat (observe e c g anchored H) u v - mat (observe e c g anchored H') u v) ≤
      size ω (obsMat e c g fun u v => mat H u v - mat H' u v) := by
  by_cases ha : anchored
  · simp only [mat_observe_anchored e c g ha, obsMat_sub]; exact le_rfl
  · rw [h ha]
    simp only [sub_self]
    exact (show size ω (fun _ _ => (0 : K)) = 0 by simp [size]).le.trans (size_nonneg hω _)

theorem size_cap_sub_le {ω : N → K} (hω : ∀ u, 0 ≤ ω u) (R : ℕ) {H : List (History N K)}
    (hH : Nonneg H) (H' : List (History N K)) :
    size ω (fun u v => mat (cap R H) u v - mat H' u v) ≤
      size ω (fun u v => mat H u v - mat H' u v) + capLoss ω R H := by
  have : (fun u v => mat (cap R H) u v - mat H' u v) = fun u v =>
      (mat H u v - mat H' u v) + (mat (cap R H) u v - mat H u v) := by funext u v; ring
  rw [this]
  exact (size_add_le hω _ _).trans (add_le_add le_rfl (size_cap_le hω R hH))

/-! ## The forward pass -/

/-- The histories at site `m` before limiting their number there. -/
def rawRun (R : ℕ) (g : ℕ → Option Genotype) : ℕ → List (History N K)
  | 0 => observe (ε 0) (w 0) (g 0) False [(1, s, s)]
  | m + 1 => observe (ε (m + 1)) (w (m + 1)) (g (m + 1)) (0 < hets g (m + 1))
      ((run (cap R) s T ε w g m).map fun h => (h.1, push (T (m + 1)) h.2.1, push (T (m + 1)) h.2.2))

theorem run_eq_cap (R : ℕ) (g : ℕ → Option Genotype) (m : ℕ) :
    run (cap R) s T ε w g m = cap R (rawRun s T ε w R g m) := by cases m <;> rfl

/-- The change in the forward matrix from limiting the rank. -/
def fwdError (R : ℕ) (g : ℕ → Option Genotype) (m : ℕ) (u v : N) : K :=
  mat (run (cap R) s T ε w g m) u v - mat (run id s T ε w g m) u v

variable (observed : ℕ → Bool)

/-- The sum over genotypes at the sites `0, …, m`. -/
def sumPrefix (m : ℕ) (f : (ℕ → Option Genotype) → K) : K :=
  sumOver (possible observed) (fun _ => none) (upTo m) f

/-- The sum over genotypes at the sites `j + 1, …, j + k`. -/
def sumSuffix (j k : ℕ) (f : (ℕ → Option Genotype) → K) : K :=
  sumOver (possible observed) (fun _ => none) (after j k) f

/-- The total loss of the forward pass up to site `m`: the loss at each site, summed over every
sequence of genotypes up to that site. The histories are not normalised, so their weights include
that of the genotypes, as computed with the limit on their number. -/
def forwardLoss (R m : ℕ) : K :=
  ∑ j ∈ range (m + 1), sumPrefix observed j fun g => capLoss (fun _ => 1) R (rawRun s T ε w R g j)

section Proofs

variable {s T ε w} (hp : Proper s T ε w)

include hp

theorem nonneg_run (R : ℕ) (g : ℕ → Option Genotype) (m : ℕ) :
    Nonneg (rawRun s T ε w R g m) ∧ Nonneg (run (cap R) s T ε w g m) := by
  induction m with
  | zero =>
    have : Nonneg (rawRun s T ε w R g 0) := nonneg_observe (hp.emit_nonneg 0) (hp.missing_nonneg 0)
      _ _ fun x hx => by
        rw [List.mem_singleton.1 hx]
        exact ⟨zero_le_one, hp.start_nonneg, hp.start_nonneg⟩
    exact ⟨this, by rw [run_eq_cap]; exact nonneg_cap R this⟩
  | succ m ih =>
    have : Nonneg (rawRun s T ε w R g (m + 1)) := nonneg_observe (hp.emit_nonneg _)
      (hp.missing_nonneg _) _ _ (nonneg_push (hp.trans_nonneg _) ih.2)
    exact ⟨this, by rw [run_eq_cap]; exact nonneg_cap R this⟩

/-- **The forward pass.** Summed over genotypes, the error in the weights of pairs of donors is at
most the total loss of the merges. -/
theorem forward_bound {R : ℕ} (hR : 1 ≤ R) (m : ℕ) :
    sumPrefix observed m (fun g => size (fun _ => 1) (fwdError s T ε w R g m)) ≤
      forwardLoss s T ε w observed R m := by
  have h1 : ∀ _ : N, (0 : K) ≤ 1 := fun _ => zero_le_one
  induction m with
  | zero =>
    rw [forwardLoss, Finset.sum_range_one]
    refine sumOver_mono _ _ _ fun g => ?_
    have := size_cap_sub_le h1 R (nonneg_run hp R g 0).1 (rawRun s T ε w R g 0)
    simpa [size, fwdError, run_eq_cap, rawRun, run] using this
  | succ m ih =>
    rw [forwardLoss, Finset.sum_range_succ]
    refine le_trans ?_ (add_le_add ih le_rfl)
    simp only [sumPrefix, upTo, sumOver, ← sumOver_add]
    refine sumOver_mono _ _ _ fun g => ?_
    have key : ∀ a, size (fun _ => 1) (fwdError s T ε w R (Function.update g (m + 1) a) (m + 1)) ≤
        size (fun _ => 1) (obsMat (ε (m + 1)) (w (m + 1)) a fun u v =>
          ∑ x, ∑ y, T (m + 1) x u * fwdError s T ε w R g m x y * T (m + 1) y v) +
        capLoss (fun _ => 1) R (rawRun s T ε w R (Function.update g (m + 1) a) (m + 1)) := by
      intro a
      set g' := Function.update g (m + 1) a with hg'
      have hgm : ∀ i ≤ m, g' i = g i := fun i hi => Function.update_of_ne (by omega) _ _
      have ha : g' (m + 1) = a := Function.update_self _ _ _
      unfold fwdError
      rw [run_eq_cap]
      refine (size_cap_sub_le h1 R (nonneg_run hp R g' (m + 1)).1 _).trans
        (add_le_add ?_ le_rfl)
      refine (size_observe_sub_le h1 _ _ _ _ fun h0 => ?_).trans (le_of_eq ?_)
      · rw [run_cap_eq s T ε w g' (m := m) (R := R)]
        rw [show hets g' (m + 1) = 0 by omega]; exact hR
      · rw [ha]
        congr 2
        funext u v
        rw [mat_push, mat_push, run_congr s T ε w _ m hgm, run_congr s T ε w _ m hgm]
        simp only [← Finset.sum_sub_distrib]
        exact Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => by ring
    refine (Finset.sum_le_sum fun a _ => key a).trans ?_
    rw [Finset.sum_add_distrib]
    refine add_le_add ?_ le_rfl
    refine (sum_size_obsMat_le h1 (hp.emit_nonneg _) (hp.emit_sum _) (hp.missing_nonneg _)
      (hp.missing_le _) observed (m + 1) _).trans ?_
    exact size_trans_le h1 h1 (hp.trans_nonneg _)
      (fun a => by simpa only [mul_one] using hp.trans_sum (m + 1) a) _

end Proofs

/-! ## The backward pass -/

/-- The probability of each node at site `j` before any observation. -/
def prior (j : ℕ) : N → K := fwd s T (fun _ _ => 1) j

/-- The change in the backward matrix from limiting the rank. -/
def bwdError (R : ℕ) (g : ℕ → Option Genotype) (j k : ℕ) (u v : N) : K :=
  mat (runBack (cap R) T ε w g j k) u v - mat (runBack id T ε w g j k) u v

/-- The total loss of the backward pass from site `j + k` to site `j`: the loss at each site after
`j`, summed over every sequence of genotypes from that site on. Differences are weighted by the
prior probabilities of the donors, and the histories are not normalised. -/
def backwardLoss (R : ℕ) : ℕ → ℕ → K
  | _, 0 => 0
  | j, k + 1 => backwardLoss R (j + 1) k + sumSuffix observed j (k + 1) fun g =>
      capLoss (prior s T (j + 1)) R (observe (ε (j + 1)) (w (j + 1)) (g (j + 1))
        (0 < hetsAfter g (j + 1) k) (runBack (cap R) T ε w g (j + 1) k))

section Proofs

variable {s T ε w} (hp : Proper s T ε w)

include hp

theorem prior_nonneg (j : ℕ) (u : N) : 0 ≤ prior s T j u :=
  fwd_nonneg hp.start_nonneg hp.trans_nonneg (fun _ _ => zero_le_one) j u

theorem nonneg_runBack (R : ℕ) (g : ℕ → Option Genotype) (k j : ℕ) :
    Nonneg (runBack (cap R) T ε w g j k) := by
  induction k generalizing j with
  | zero =>
    intro x hx
    rw [runBack, List.mem_singleton] at hx
    rw [hx]
    exact ⟨zero_le_one, fun _ => zero_le_one, fun _ => zero_le_one⟩
  | succ k ih =>
    exact nonneg_push (T := fun v u => T (j + 1) u v) (fun a b => hp.trans_nonneg _ b a)
      (nonneg_cap R (nonneg_observe (hp.emit_nonneg _) (hp.missing_nonneg _) _ _ (ih (j + 1))))

/-- **The backward pass.** The same bound, for donors weighted by their prior probabilities. -/
theorem backward_bound {R : ℕ} (hR : 1 ≤ R) (k j : ℕ) :
    sumSuffix observed j k (fun g => size (prior s T j) (bwdError T ε w R g j k)) ≤
      backwardLoss s T ε w observed R j k := by
  induction k generalizing j with
  | zero => simp [sumSuffix, after, sumOver, size, bwdError, runBack, backwardLoss]
  | succ k ih =>
    have hω := prior_nonneg hp (j + 1)
    rw [backwardLoss]
    refine le_trans ?_ (add_le_add (ih (j + 1)) le_rfl)
    simp only [sumSuffix, after, sumOver, ← sumOver_add]
    refine sumOver_mono _ _ _ fun g => ?_
    have key : ∀ a, size (prior s T j) (bwdError T ε w R (Function.update g (j + 1) a) j (k + 1)) ≤
        size (prior s T (j + 1)) (obsMat (ε (j + 1)) (w (j + 1)) a (bwdError T ε w R g (j + 1) k)) +
        capLoss (prior s T (j + 1)) R (observe (ε (j + 1)) (w (j + 1))
          (Function.update g (j + 1) a (j + 1))
          (0 < hetsAfter (Function.update g (j + 1) a) (j + 1) k)
          (runBack (cap R) T ε w (Function.update g (j + 1) a) (j + 1) k)) := by
      intro a
      set g' := Function.update g (j + 1) a with hg'
      have hgm : ∀ i, j + 1 < i → g' i = g i := fun i hi => Function.update_of_ne (by omega) _ _
      have ha : g' (j + 1) = a := Function.update_self _ _ _
      let H := observe (ε (j + 1)) (w (j + 1)) (g' (j + 1)) (0 < hetsAfter g' (j + 1) k)
        (runBack (cap R) T ε w g' (j + 1) k)
      let H' := observe (ε (j + 1)) (w (j + 1)) (g' (j + 1)) (0 < hetsAfter g' (j + 1) k)
        (runBack id T ε w g' (j + 1) k)
      have h1 : bwdError T ε w R g' j (k + 1) = fun u v => ∑ x, ∑ y,
          T (j + 1) u x * (mat (cap R H) x y - mat H' x y) * T (j + 1) v y := by
        funext u v
        simp only [bwdError, runBack, id]
        rw [mat_push, mat_push]
        simp only [← Finset.sum_sub_distrib]
        exact Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => by
          simp only [H, H', mul_sub, sub_mul]
      rw [h1]
      refine (size_trans_le (prior_nonneg hp j) hω (k := fun x u => T (j + 1) u x)
        (fun x u => hp.trans_nonneg _ u x) (fun x => le_of_eq ?_) _).trans ?_
      · simp only [prior, fwd, mul_one]
        exact Finset.sum_congr rfl fun u _ => mul_comm _ _
      refine (size_cap_sub_le hω R (nonneg_observe (hp.emit_nonneg _) (hp.missing_nonneg _) _ _
        (nonneg_runBack hp R g' k (j + 1))) _).trans (add_le_add ?_ le_rfl)
      refine (size_observe_sub_le hω _ _ _ _ fun h0 => ?_).trans (le_of_eq ?_)
      · rw [runBack_cap_eq T ε w g' (j + 1) k (R := R)]
        rw [show hetsAfter g' (j + 1) k = 0 by omega]; exact hR
      · rw [ha, runBack_congr T ε w _ k (j + 1) hgm, runBack_congr T ε w _ k (j + 1) hgm]
        rfl
    refine (Finset.sum_le_sum fun a _ => key a).trans ?_
    rw [Finset.sum_add_distrib]
    exact add_le_add (sum_size_obsMat_le hω (hp.emit_nonneg _) (hp.emit_sum _)
      (hp.missing_nonneg _) (hp.missing_le _) observed (j + 1) _) le_rfl

/-! ## The exact passes, summed over genotypes -/

theorem sum_geno_le (j : ℕ) (x : N × N) :
    ∑ a ∈ possible observed j, genoEmission (ε j) (w j) a x ≤ 1 := by
  unfold possible
  split_ifs
  · rw [Finset.sum_insert (by decide), Finset.sum_insert (by decide), Finset.sum_singleton]
    simp only [genoEmission]
    refine le_of_eq ?_
    calc _ = (ε j false x.1 + ε j true x.1) * (ε j false x.2 + ε j true x.2) := by ring
      _ = 1 := by rw [hp.emit_sum, hp.emit_sum, one_mul]
  · rw [Finset.sum_singleton]
    have := hp.missing_nonneg j
    have := hp.missing_le j
    simp only [genoEmission]; nlinarith

theorem geno_nonneg (j : ℕ) (a : Option Genotype) (x : N × N) :
    0 ≤ genoEmission (ε j) (w j) a x := by
  have h := hp.emit_nonneg j
  rcases a with _ | a | _
  · exact mul_nonneg (hp.missing_nonneg j) (hp.missing_nonneg j)
  · exact mul_nonneg (h _ _) (h _ _)
  · exact add_nonneg (mul_nonneg (h _ _) (h _ _)) (mul_nonneg (h _ _) (h _ _))

theorem fwd_pair_nonneg (g : ℕ → Option Genotype) (m : ℕ) (x : N × N) :
    0 ≤ fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m x :=
  fwd_nonneg (s := pairStart s) (T := pairTrans T) (fun x => mul_nonneg (hp.start_nonneg x.1) (hp.start_nonneg x.2))
    (fun j x y => mul_nonneg (hp.trans_nonneg j x.1 y.1) (hp.trans_nonneg j x.2 y.2))
    (fun j => geno_nonneg hp j (g j)) m x

theorem bwd_pair_nonneg (g : ℕ → Option Genotype) (k j : ℕ) (x : N × N) :
    0 ≤ bwd (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) j k x := by
  induction k generalizing j x with
  | zero => exact zero_le_one
  | succ k ih =>
    exact Finset.sum_nonneg fun y _ => mul_nonneg (mul_nonneg
      (mul_nonneg (hp.trans_nonneg _ _ _) (hp.trans_nonneg _ _ _)) (geno_nonneg hp _ _ _)) (ih _ _)

theorem sumPrefix_fwd_le (m : ℕ) (u v : N) :
    sumPrefix observed m (fun g => fwd (pairStart s) (pairTrans T)
      (fun j => genoEmission (ε j) (w j) (g j)) m (u, v)) ≤ prior s T m u * prior s T m v := by
  induction m generalizing u v with
  | zero =>
    simp only [sumPrefix, upTo, sumOver, fwd, Function.update_self, ← Finset.mul_sum, prior, mul_one]
    exact mul_le_of_le_one_right (mul_nonneg (hp.start_nonneg u) (hp.start_nonneg v))
      (sum_geno_le observed hp 0 (u, v))
  | succ m ih =>
    simp only [sumPrefix, upTo, sumOver]
    have key : ∀ g : ℕ → Option Genotype, ∑ a ∈ possible observed (m + 1),
        fwd (pairStart s) (pairTrans T)
          (fun j => genoEmission (ε j) (w j) (Function.update g (m + 1) a j)) (m + 1) (u, v) ≤
        ∑ x, ∑ y, T (m + 1) x u * T (m + 1) y v * fwd (pairStart s) (pairTrans T)
          (fun j => genoEmission (ε j) (w j) (g j)) m (x, y) := by
      intro g
      have h1 : ∀ a, fwd (pairStart s) (pairTrans T)
          (fun j => genoEmission (ε j) (w j) (Function.update g (m + 1) a j)) m =
          fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m :=
        fun a => fwd_congr _ _ m fun j hj => by rw [Function.update_of_ne (by omega)]
      simp only [fwd_pair_succ, h1, Function.update_self, ← Finset.mul_sum]
      refine (mul_le_of_le_one_right ?_ (sum_geno_le observed hp (m + 1) (u, v))).trans
        (le_of_eq ?_)
      · exact Finset.sum_nonneg fun x _ => Finset.sum_nonneg fun y _ => mul_nonneg
          (mul_nonneg (hp.trans_nonneg _ _ _) (fwd_pair_nonneg hp g m _)) (hp.trans_nonneg _ _ _)
      · exact Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => by ring
    refine (sumOver_mono _ _ _ key).trans ?_
    simp only [sumOver_sum, sumOver_mul]
    calc _ ≤ ∑ x, ∑ y, T (m + 1) x u * T (m + 1) y v * (prior s T m x * prior s T m y) :=
          Finset.sum_le_sum fun x _ => Finset.sum_le_sum fun y _ => mul_le_mul_of_nonneg_left
            (ih x y) (mul_nonneg (hp.trans_nonneg _ _ _) (hp.trans_nonneg _ _ _))
      _ = _ := by
        simp only [prior, fwd, mul_one, Finset.sum_mul_sum]
        exact Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => by ring

theorem sumSuffix_bwd_le (k j : ℕ) (x : N × N) :
    sumSuffix observed j k (fun g => bwd (pairTrans T)
      (fun j => genoEmission (ε j) (w j) (g j)) j k x) ≤ 1 := by
  induction k generalizing j x with
  | zero => exact le_rfl
  | succ k ih =>
    simp only [sumSuffix, after, sumOver]
    have key : ∀ g : ℕ → Option Genotype, ∑ a ∈ possible observed (j + 1), bwd (pairTrans T)
        (fun i => genoEmission (ε i) (w i) (Function.update g (j + 1) a i)) j (k + 1) x ≤
        ∑ y, pairTrans T (j + 1) x y * bwd (pairTrans T)
          (fun i => genoEmission (ε i) (w i) (g i)) (j + 1) k y := by
      intro g
      have h1 : ∀ a, bwd (pairTrans T)
          (fun i => genoEmission (ε i) (w i) (Function.update g (j + 1) a i)) (j + 1) k =
          bwd (pairTrans T) (fun i => genoEmission (ε i) (w i) (g i)) (j + 1) k :=
        fun a => bwd_congr _ _ k fun i hi => by rw [Function.update_of_ne (by omega)]
      simp only [bwd, h1, Function.update_self]
      rw [Finset.sum_comm]
      refine Finset.sum_le_sum fun y _ => ?_
      rw [← Finset.sum_mul, ← Finset.mul_sum]
      exact mul_le_mul_of_nonneg_right (mul_le_of_le_one_right
        (mul_nonneg (hp.trans_nonneg _ _ _) (hp.trans_nonneg _ _ _))
        (sum_geno_le observed hp (j + 1) y)) (bwd_pair_nonneg hp g k (j + 1) y)
    refine (sumOver_mono _ _ _ key).trans ?_
    simp only [sumOver_sum, sumOver_mul]
    calc _ ≤ ∑ y, pairTrans T (j + 1) x y * 1 := Finset.sum_le_sum fun y _ =>
          mul_le_mul_of_nonneg_left (ih (j + 1) y)
            (mul_nonneg (hp.trans_nonneg _ _ _) (hp.trans_nonneg _ _ _))
      _ = (∑ a, T (j + 1) x.1 a) * ∑ b, T (j + 1) x.2 b := by
          simp only [mul_one, pairTrans, Fintype.sum_prod_type, Finset.sum_mul_sum]
      _ ≤ 1 := (mul_le_mul (hp.trans_sum _ _) (hp.trans_sum _ _)
          (Finset.sum_nonneg fun _ _ => hp.trans_nonneg _ _ _) zero_le_one).trans (one_mul 1).le

end Proofs

/-! ## Combining the passes -/

section Combine

/-- The weight of keeping the orientation, from the matrices of the two passes. -/
def aligned (F B : N → N → K) : K := ∑ u, ∑ v, F u v * B u v

/-- The weight of changing the orientation. -/
def opposed (F B : N → N → K) : K := ∑ u, ∑ v, F u v * B v u

/-- The probability of the same orientation at site `i` and at the next heterozygote, as computed
with a limit on the number of histories. -/
def sameEstimate (limit : List (History N K) → List (History N K)) (g : ℕ → Option Genotype)
    (i k : ℕ) : K :=
  let F := mat (run limit s T ε w g i)
  let B := mat (runBack limit T ε w g i k)
  aligned F B / (aligned F B + opposed F B)

/-- The weight of a sequence of genotypes at the sites `0, …, m`. In `conserving` it is their
probability times a factor `w j ^ 2` for each unobserved site `j`, by `sum_genoWeight`. -/
def genoWeight (g : ℕ → Option Genotype) (m : ℕ) : K :=
  total (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m

/-- The genotypes `g` up to site `i`, and `g'` after it. -/
def join (i : ℕ) (g g' : ℕ → Option Genotype) (j : ℕ) : Option Genotype :=
  if j ≤ i then g j else g' j

/-- The sum over genotypes at every site up to `i + k`. -/
def sumGenotypes (i k : ℕ) (f : (ℕ → Option Genotype) → K) : K :=
  sumPrefix observed i fun g => sumSuffix observed i k fun g' => f (join i g g')

/-- The total weight of the sequences of genotypes in the set `A`. -/
def setWeight (A : (ℕ → Option Genotype) → Prop) [DecidablePred A] (i k : ℕ) : K :=
  sumGenotypes observed i k fun g => if A g then genoWeight s T ε w g (i + k) else 0

/-- The mean of `f` over the sequences of genotypes in the set `A`. Factors from unobserved sites
cancel. -/
def mean (A : (ℕ → Option Genotype) → Prop) [DecidablePred A] (i k : ℕ)
    (f : (ℕ → Option Genotype) → K) : K :=
  sumGenotypes observed i k (fun g => if A g then genoWeight s T ε w g (i + k) * f g else 0) /
    setWeight s T ε w observed A i k

/-- Site `i` is an observed heterozygote, and so is one of the next `k` sites. Phase is only decided
for these sequences. -/
def HasLink (i k : ℕ) (g : ℕ → Option Genotype) : Prop :=
  g i = some .het ∧ 0 < hetsAfter g i k

instance (i k : ℕ) : DecidablePred (HasLink i k) := fun g => by unfold HasLink; infer_instance

/-- The interaction of the errors of the two passes at site `i`. -/
def interaction (R i k : ℕ) : K :=
  sumPrefix observed i fun g => sumSuffix observed i k fun g' =>
    (∑ u, ∑ v, |fwdError s T ε w R g i u v| *
      (|bwdError T ε w R g' i k u v| + |bwdError T ε w R g' i k v u|)) / 2

/-- The probability of a wrong orientation, if the orientation is the same with probability `p`
and we keep it or not. -/
def wrong (p : K) (keep : Prop) [Decidable keep] : K := if keep then 1 - p else p

omit [DecidableEq N] in
theorem change_le {F F' B B' : N → N → K} (hF : ∀ u v, 0 ≤ F u v) (hB : ∀ u v, 0 ≤ B u v) :
    |aligned F' B' - aligned F B| + |opposed F' B' - opposed F B| ≤
      ∑ u, ∑ v, |F' u v - F u v| * (B u v + B v u) +
        ∑ u, ∑ v, (F u v + F v u) * |B' u v - B u v| +
        ∑ u, ∑ v, |F' u v - F u v| * (|B' u v - B u v| + |B' v u - B v u|) := by
  have key : ∀ C C' : N → N → K, (∀ u v, 0 ≤ C u v) →
      |∑ u, ∑ v, F' u v * C' u v - ∑ u, ∑ v, F u v * C u v| ≤
        ∑ u, ∑ v, (|F' u v - F u v| * C u v + F u v * |C' u v - C u v| +
          |F' u v - F u v| * |C' u v - C u v|) := by
    intro C C' hC
    simp only [← Finset.sum_sub_distrib]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun u _ => ?_)
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun v _ => ?_)
    rw [show F' u v * C' u v - F u v * C u v = (F' u v - F u v) * C u v +
      F u v * (C' u v - C u v) + (F' u v - F u v) * (C' u v - C u v) by ring]
    refine (abs_add_three _ _ _).trans (le_of_eq ?_)
    rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg (hC u v), abs_of_nonneg (hF u v)]
  have hsw : ∑ u, ∑ v, F v u * |B' u v - B u v| = ∑ u, ∑ v, F u v * |B' v u - B v u| :=
    Finset.sum_comm
  refine (add_le_add (key B B' hB) (key (fun u v => B v u) (fun u v => B' v u)
    fun u v => hB v u)).trans (le_of_eq ?_)
  simp only [add_mul, mul_add, Finset.sum_add_distrib, hsw]
  ring

omit [Fintype N] [DecidableEq N] in
/-- The error of a ratio, weighted by its denominator. -/
theorem ratio_error_le {a b a' b' : K} (ha : 0 ≤ a) (hb : 0 ≤ b) (ha' : 0 ≤ a') (hb' : 0 ≤ b') :
    (a + b) * |a' / (a' + b') - a / (a + b)| ≤ |a' - a| + |b' - b| := by
  rcases (add_nonneg ha hb).eq_or_lt with h | h
  · rw [← h, zero_mul]; positivity
  rcases (add_nonneg ha' hb').eq_or_lt with h' | h'
  · have ha0 : a' = 0 := by linarith
    rw [← h', div_zero, zero_sub, abs_neg, abs_of_nonneg (div_nonneg ha h.le),
      mul_div_cancel₀ _ h.ne', ha0, zero_sub, abs_neg, abs_of_nonneg ha]
    exact le_add_of_nonneg_right (abs_nonneg _)
  · have hp : 0 ≤ a' / (a' + b') := div_nonneg ha' h'.le
    have hq : 0 ≤ b' / (a' + b') := div_nonneg hb' h'.le
    have hpq : a' / (a' + b') + b' / (a' + b') = 1 := by rw [← add_div, div_self h'.ne']
    have e : (a + b) * (a' / (a' + b') - a / (a + b)) =
        (a' - a) * (b' / (a' + b')) - (b' - b) * (a' / (a' + b')) := by
      field_simp; ring
    rw [← abs_of_pos h, ← abs_mul, abs_of_pos h, e]
    refine (abs_sub _ _).trans ?_
    rw [abs_mul, abs_mul, abs_of_nonneg hp, abs_of_nonneg hq]
    exact add_le_add (mul_le_of_le_one_right (abs_nonneg _) (by linarith))
      (mul_le_of_le_one_right (abs_nonneg _) (by linarith))

omit [Fintype N] [DecidableEq N] in
/-- The extra probability of a wrong orientation, weighted in the same way. -/
theorem wrong_sub_le {a b a' b' : K} (ha : 0 ≤ a) (hb : 0 ≤ b) (ha' : 0 ≤ a') (hb' : 0 ≤ b') :
    (a + b) * (wrong (a / (a + b)) (1 / 2 ≤ a' / (a' + b')) -
      wrong (a / (a + b)) (1 / 2 ≤ a / (a + b))) ≤ |a' - a| + |b' - b| := by
  have hR : 0 ≤ |a' - a| + |b' - b| := by positivity
  rcases (add_nonneg ha hb).eq_or_lt with h | h
  · rw [← h, zero_mul]; exact hR
  have h2 : ∀ {a b : K}, 0 < a + b → (1 / 2 ≤ a / (a + b) ↔ b ≤ a) := by
    intro a b h
    rw [le_div_iff₀ h]; constructor <;> intro h <;> linarith
  have e : (a + b) * (a / (a + b)) = a := mul_div_cancel₀ _ h.ne'
  have l1 := neg_abs_le (a' - a)
  have l2 := le_abs_self (a' - a)
  have l3 := neg_abs_le (b' - b)
  have l4 := le_abs_self (b' - b)
  unfold wrong
  rcases (add_nonneg ha' hb').eq_or_lt with h' | h'
  · have ha0 : a' = 0 := by linarith
    have hb0 : b' = 0 := by linarith
    subst ha0 hb0
    split_ifs <;> nlinarith
  · simp only [h2 h, h2 h']
    split_ifs <;> nlinarith

variable {s T ε w} (hp : Proper s T ε w)

include hp

theorem nonneg_run_id (g : ℕ → Option Genotype) (m : ℕ) : Nonneg (run id s T ε w g m) := by
  rw [← run_cap_eq s T ε w g (le_refl (2 ^ (hets g (m + 1) - 1)))]
  exact (nonneg_run hp _ g m).2

theorem nonneg_runBack_id (g : ℕ → Option Genotype) (j k : ℕ) :
    Nonneg (runBack id T ε w g j k) := by
  rw [← runBack_cap_eq T ε w g j k (le_refl (2 ^ (hetsAfter g j k - 1)))]
  exact nonneg_runBack hp _ g k j

omit hp in
/-- The two orientations together have twice the weight of the genotypes. -/
theorem aligned_add_opposed (g : ℕ → Option Genotype) (i k : ℕ) :
    aligned (mat (run id s T ε w g i)) (mat (runBack id T ε w g i k)) +
      opposed (mat (run id s T ε w g i)) (mat (runBack id T ε w g i k)) =
        2 * genoWeight s T ε w g (i + k) := by
  set F := mat (run id s T ε w g i)
  set e := fun j => genoEmission (ε j) (w j) (g j)
  set b := fun u v => bwd (pairTrans T) e i k (u, v)
  have hB := runBack_exact T ε w g i k
  have hF := run_exact s T ε w g i
  have hb : ∀ u v, b u v = b v u := fun u v => by
    have h1 := hB u v
    have h2 := hB v u
    simp only [b]; linarith
  have h1 : aligned F (mat (runBack id T ε w g i k)) + opposed F (mat (runBack id T ε w g i k)) =
      2 * ∑ u, ∑ v, F u v * b u v := by
    simp only [aligned, opposed, ← Finset.sum_add_distrib, Finset.mul_sum]
    exact Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => by
      rw [← mul_add, hB]; ring
  have h2 : ∑ u, ∑ v, F u v * b u v = ∑ u, ∑ v, F v u * b u v := by
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => by rw [hb]
  have h3 : 2 * ∑ u, ∑ v, F u v * b u v =
      2 * ∑ u, ∑ v, fwd (pairStart s) (pairTrans T) e i (u, v) * b u v := by
    rw [two_mul]
    nth_rw 2 [h2]
    simp only [← Finset.sum_add_distrib, Finset.mul_sum]
    exact Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => by
      rw [← add_mul, hF]; ring
  rw [h1, h3, genoWeight, ← sum_fwd, ← sum_fwd_mul_bwd, Fintype.sum_prod_type]

/-- The change in the two weights, for genotypes `g` up to site `i` and `g'` after it. -/
theorem weights_change_le (R : ℕ) (g g' : ℕ → Option Genotype) (i k : ℕ) :
    (|aligned (mat (run (cap R) s T ε w g i)) (mat (runBack (cap R) T ε w g' i k)) -
        aligned (mat (run id s T ε w g i)) (mat (runBack id T ε w g' i k))| +
      |opposed (mat (run (cap R) s T ε w g i)) (mat (runBack (cap R) T ε w g' i k)) -
        opposed (mat (run id s T ε w g i)) (mat (runBack id T ε w g' i k))|) / 2 ≤
    ∑ u, ∑ v, |fwdError s T ε w R g i u v| *
        bwd (pairTrans T) (fun j => genoEmission (ε j) (w j) (g' j)) i k (u, v) +
      ∑ u, ∑ v, |bwdError T ε w R g' i k u v| *
        fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) i (u, v) +
      (∑ u, ∑ v, |fwdError s T ε w R g i u v| *
        (|bwdError T ε w R g' i k u v| + |bwdError T ε w R g' i k v u|)) / 2 := by
  have h := change_le (F' := mat (run (cap R) s T ε w g i))
    (B' := mat (runBack (cap R) T ε w g' i k)) (mat_nonneg (nonneg_run_id hp g i))
    (mat_nonneg (nonneg_runBack_id hp g' i k))
  simp only [runBack_exact, run_exact] at h
  refine (div_le_div_of_nonneg_right h zero_le_two).trans (le_of_eq ?_)
  rw [add_div, add_div]
  refine congrArg₂ (· + ·) (congrArg₂ (· + ·) ?_ ?_) rfl
  · rw [div_eq_iff two_ne_zero]
    simp only [Finset.sum_mul, fwdError]
    exact Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => by ring
  · rw [div_eq_iff two_ne_zero]
    simp only [Finset.sum_mul, bwdError]
    exact Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => by ring

/-- The expected change in the two weights. -/
theorem sum_change_le {R : ℕ} (hR : 1 ≤ R) (i k : ℕ) :
    sumPrefix observed i (fun g => sumSuffix observed i k fun g' =>
      (|aligned (mat (run (cap R) s T ε w g i)) (mat (runBack (cap R) T ε w g' i k)) -
          aligned (mat (run id s T ε w g i)) (mat (runBack id T ε w g' i k))| +
        |opposed (mat (run (cap R) s T ε w g i)) (mat (runBack (cap R) T ε w g' i k)) -
          opposed (mat (run id s T ε w g i)) (mat (runBack id T ε w g' i k))|) / 2) ≤
      forwardLoss s T ε w observed R i + backwardLoss s T ε w observed R i k +
        interaction s T ε w observed R i k := by
  refine (sumOver_mono _ _ _ fun g => sumOver_mono _ _ _ fun g' =>
    weights_change_le hp R g g' i k).trans ?_
  simp only [sumOver_add]
  refine add_le_add (add_le_add ?_ ?_) le_rfl
  · refine le_trans (sumOver_mono _ _ _ fun g => ?_) (forward_bound observed hp hR i)
    simp only [sumOver_sum, sumOver_mul, size, one_mul]
    exact Finset.sum_le_sum fun u _ => Finset.sum_le_sum fun v _ =>
      mul_le_of_le_one_right (abs_nonneg _) (sumSuffix_bwd_le observed hp k i (u, v))
  · refine le_trans ?_ (backward_bound observed hp hR k i)
    have h1 : ∀ g : ℕ → Option Genotype, sumOver (possible observed) (fun _ => none) (after i k)
        (fun g' => ∑ u, ∑ v, |bwdError T ε w R g' i k u v| *
          fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) i (u, v)) =
        ∑ u, ∑ v, sumSuffix observed i k (fun g' => |bwdError T ε w R g' i k u v|) *
          fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) i (u, v) := by
      intro g
      simp only [mul_comm _ (fwd _ _ _ _ _), sumOver_sum, sumOver_mul]
      rfl
    simp only [h1, sumOver_sum, sumOver_mul, size, sumSuffix]
    refine Finset.sum_le_sum fun u _ => Finset.sum_le_sum fun v _ => ?_
    rw [mul_comm]
    exact mul_le_mul_of_nonneg_right (sumPrefix_fwd_le observed hp i u v)
      (sumOver_nonneg _ _ _ fun _ => abs_nonneg _)

omit hp in
theorem sameEstimate_join (limit : List (History N K) → List (History N K))
    (g g' : ℕ → Option Genotype) (i k : ℕ) :
    sameEstimate s T ε w limit (join i g g') i k =
      aligned (mat (run limit s T ε w g i)) (mat (runBack limit T ε w g' i k)) /
        (aligned (mat (run limit s T ε w g i)) (mat (runBack limit T ε w g' i k)) +
          opposed (mat (run limit s T ε w g i)) (mat (runBack limit T ε w g' i k))) := by
  rw [sameEstimate, run_congr s T ε w limit i (g := join i g g') (g' := g) fun j hj => ite_eq_left hj,
    runBack_congr T ε w limit k i (g := join i g g') (g' := g') fun j hj => ite_eq_right (not_le.2 hj)]

theorem weights_nonneg (R : ℕ) (g g' : ℕ → Option Genotype) (i k : ℕ) :
    (0 ≤ aligned (mat (run (cap R) s T ε w g i)) (mat (runBack (cap R) T ε w g' i k)) ∧
      0 ≤ opposed (mat (run (cap R) s T ε w g i)) (mat (runBack (cap R) T ε w g' i k))) ∧
    0 ≤ aligned (mat (run id s T ε w g i)) (mat (runBack id T ε w g' i k)) ∧
      0 ≤ opposed (mat (run id s T ε w g i)) (mat (runBack id T ε w g' i k)) := by
  have h : ∀ {F B : List (History N K)}, Nonneg F → Nonneg B →
      0 ≤ aligned (mat F) (mat B) ∧ 0 ≤ opposed (mat F) (mat B) := fun hF hB =>
    ⟨Finset.sum_nonneg fun u _ => Finset.sum_nonneg fun v _ =>
      mul_nonneg (mat_nonneg hF u v) (mat_nonneg hB u v),
     Finset.sum_nonneg fun u _ => Finset.sum_nonneg fun v _ =>
      mul_nonneg (mat_nonneg hF u v) (mat_nonneg hB v u)⟩
  exact ⟨h (nonneg_run hp R g i).2 (nonneg_runBack hp R g' k i),
    h (nonneg_run_id hp g i) (nonneg_runBack_id hp g' i k)⟩

omit hp in
theorem genoWeight_join (g g' : ℕ → Option Genotype) (i k : ℕ) :
    genoWeight s T ε w (join i g g') (i + k) =
      (aligned (mat (run id s T ε w g i)) (mat (runBack id T ε w g' i k)) +
        opposed (mat (run id s T ε w g i)) (mat (runBack id T ε w g' i k))) / 2 := by
  rw [eq_div_iff two_ne_zero, mul_comm, ← aligned_add_opposed,
    run_congr s T ε w id i (g := join i g g') (g' := g) fun j hj => ite_eq_left hj,
    runBack_congr T ε w id k i (g := join i g g') (g' := g') fun j hj => ite_eq_right (not_le.2 hj)]

theorem genoWeight_nonneg (g : ℕ → Option Genotype) (m : ℕ) : 0 ≤ genoWeight s T ε w g m := by
  rw [genoWeight, ← sum_fwd]
  exact Finset.sum_nonneg fun x _ => fwd_pair_nonneg hp g m x

theorem setWeight_nonneg (A : (ℕ → Option Genotype) → Prop) [DecidablePred A] (i k : ℕ) :
    0 ≤ setWeight s T ε w observed A i k :=
  sumOver_nonneg _ _ _ fun _ => sumOver_nonneg _ _ _ fun _ => by
    dsimp only
    split_ifs
    exacts [genoWeight_nonneg hp _ _, le_rfl]

/-- **The total error of a phase probability.** Over the sequences of genotypes in any set `A`, the
total error from limiting the rank, weighted by the weight of the sequence, is at most the total
losses of the two passes and their interaction. -/
theorem expected_error_le {R : ℕ} (hR : 1 ≤ R) (i k : ℕ)
    (A : (ℕ → Option Genotype) → Prop) [DecidablePred A] :
    sumGenotypes observed i k (fun g => if A g then genoWeight s T ε w g (i + k) *
        |sameEstimate s T ε w (cap R) g i k - sameEstimate s T ε w id g i k| else 0) ≤
      forwardLoss s T ε w observed R i + backwardLoss s T ε w observed R i k +
        interaction s T ε w observed R i k := by
  refine (sumOver_mono _ _ _ fun g => sumOver_mono _ _ _ fun g' => ?_).trans
    (sum_change_le observed hp hR i k)
  obtain ⟨⟨h1, h2⟩, h3, h4⟩ := weights_nonneg hp R g g' i k
  dsimp only
  split_ifs
  · rw [sameEstimate_join, sameEstimate_join, genoWeight_join, div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right (ratio_error_le h3 h4 h1 h2) zero_le_two
  · positivity

/-- **The total cost of phase decisions.** The same bound holds for the extra probability of a
switch error, when the one-half rule uses the approximate probability instead of the exact one. -/
theorem expected_switch_le {R : ℕ} (hR : 1 ≤ R) (i k : ℕ)
    (A : (ℕ → Option Genotype) → Prop) [DecidablePred A] :
    sumGenotypes observed i k (fun g => if A g then genoWeight s T ε w g (i + k) *
        (wrong (sameEstimate s T ε w id g i k) (1 / 2 ≤ sameEstimate s T ε w (cap R) g i k) -
          wrong (sameEstimate s T ε w id g i k) (1 / 2 ≤ sameEstimate s T ε w id g i k)) else 0) ≤
      forwardLoss s T ε w observed R i + backwardLoss s T ε w observed R i k +
        interaction s T ε w observed R i k := by
  refine (sumOver_mono _ _ _ fun g => sumOver_mono _ _ _ fun g' => ?_).trans
    (sum_change_le observed hp hR i k)
  obtain ⟨⟨h1, h2⟩, h3, h4⟩ := weights_nonneg hp R g g' i k
  by_cases hA : A (join i g g')
  · simp only [hA, ite_true, sameEstimate_join, genoWeight_join, div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right (wrong_sub_le h3 h4 h1 h2) zero_le_two
  · simp only [hA, ite_false]
    positivity

/-- **The mean error of a phase probability** over the sequences in `A`, such as those with a link to
phase, is at most the bound divided by the weight of `A`. -/
theorem mean_error_le {R : ℕ} (hR : 1 ≤ R) (i k : ℕ)
    (A : (ℕ → Option Genotype) → Prop) [DecidablePred A] :
    mean s T ε w observed A i k (fun g =>
        |sameEstimate s T ε w (cap R) g i k - sameEstimate s T ε w id g i k|) ≤
      (forwardLoss s T ε w observed R i + backwardLoss s T ε w observed R i k +
        interaction s T ε w observed R i k) / setWeight s T ε w observed A i k :=
  div_le_div_of_nonneg_right (expected_error_le observed hp hR i k A)
    (setWeight_nonneg observed hp A i k)

/-- **The mean cost of a phase decision** over the sequences in `A`. -/
theorem mean_switch_le {R : ℕ} (hR : 1 ≤ R) (i k : ℕ)
    (A : (ℕ → Option Genotype) → Prop) [DecidablePred A] :
    mean s T ε w observed A i k (fun g =>
        wrong (sameEstimate s T ε w id g i k) (1 / 2 ≤ sameEstimate s T ε w (cap R) g i k) -
          wrong (sameEstimate s T ε w id g i k) (1 / 2 ≤ sameEstimate s T ε w id g i k)) ≤
      (forwardLoss s T ε w observed R i + backwardLoss s T ε w observed R i k +
        interaction s T ε w observed R i k) / setWeight s T ε w observed A i k :=
  div_le_div_of_nonneg_right (expected_switch_le observed hp hR i k A)
    (setWeight_nonneg observed hp A i k)

/-! ### The total weight of the genotypes -/

theorem sum_geno_eq (j : ℕ) (x : N × N) :
    ∑ a ∈ possible observed j, genoEmission (ε j) (w j) a x =
      if observed j then 1 else w j ^ 2 := by
  unfold possible
  split_ifs
  · rw [Finset.sum_insert (by decide), Finset.sum_insert (by decide), Finset.sum_singleton]
    simp only [genoEmission]
    calc _ = (ε j false x.1 + ε j true x.1) * (ε j false x.2 + ε j true x.2) := by ring
      _ = 1 := by rw [hp.emit_sum, hp.emit_sum, one_mul]
  · rw [Finset.sum_singleton, genoEmission, sq]

theorem sumPrefix_fwd_eq (m : ℕ) (u v : N) :
    sumPrefix observed m (fun g => fwd (pairStart s) (pairTrans T)
      (fun j => genoEmission (ε j) (w j) (g j)) m (u, v)) =
      prior s T m u * prior s T m v * ∏ j ∈ range (m + 1), if observed j then 1 else w j ^ 2 := by
  induction m generalizing u v with
  | zero =>
    simp only [sumPrefix, upTo, sumOver, fwd, Function.update_self, ← Finset.mul_sum, prior, mul_one,
      sum_geno_eq observed hp, pairStart, zero_add, Finset.prod_range_one]
  | succ m ih =>
    simp only [sumPrefix, upTo, sumOver]
    have key : ∀ g : ℕ → Option Genotype, ∑ a ∈ possible observed (m + 1),
        fwd (pairStart s) (pairTrans T)
          (fun j => genoEmission (ε j) (w j) (Function.update g (m + 1) a j)) (m + 1) (u, v) =
        ∑ x, ∑ y, (T (m + 1) x u * T (m + 1) y v *
          if observed (m + 1) then 1 else w (m + 1) ^ 2) * fwd (pairStart s) (pairTrans T)
          (fun j => genoEmission (ε j) (w j) (g j)) m (x, y) := by
      intro g
      have h1 : ∀ a, fwd (pairStart s) (pairTrans T)
          (fun j => genoEmission (ε j) (w j) (Function.update g (m + 1) a j)) m =
          fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) m :=
        fun a => fwd_congr _ _ m fun j hj => by rw [Function.update_of_ne (by omega)]
      simp only [fwd_pair_succ, h1, Function.update_self, ← Finset.mul_sum,
        sum_geno_eq observed hp]
      simp only [Finset.sum_mul]
      exact Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => by ring
    simp only [key, sumOver_sum, sumOver_mul]
    rw [Finset.prod_range_succ]
    calc _ = ∑ x, ∑ y, (T (m + 1) x u * T (m + 1) y v *
          if observed (m + 1) then 1 else w (m + 1) ^ 2) * (prior s T m x * prior s T m y *
            ∏ j ∈ range (m + 1), if observed j then 1 else w j ^ 2) :=
          Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => by rw [← ih x y]; rfl
      _ = _ := by
        have e : ∀ v, prior s T (m + 1) v = ∑ x, prior s T m x * T (m + 1) x v := fun v => by
          simp only [prior, fwd, mul_one]
        rw [e, e, Finset.sum_mul_sum, Finset.sum_mul]
        exact Finset.sum_congr rfl fun x _ => by
          rw [Finset.sum_mul]
          exact Finset.sum_congr rfl fun y _ => by ring

theorem sumSuffix_bwd_eq (hT : ∀ j u, ∑ v, T j u v = 1) (k j : ℕ) (x : N × N) :
    sumSuffix observed j k (fun g => bwd (pairTrans T)
      (fun j => genoEmission (ε j) (w j) (g j)) j k x) =
      ∏ l ∈ range k, if observed (j + 1 + l) then 1 else w (j + 1 + l) ^ 2 := by
  induction k generalizing j x with
  | zero => rfl
  | succ k ih =>
    simp only [sumSuffix, after, sumOver]
    have key : ∀ g : ℕ → Option Genotype, ∑ a ∈ possible observed (j + 1), bwd (pairTrans T)
        (fun i => genoEmission (ε i) (w i) (Function.update g (j + 1) a i)) j (k + 1) x =
        ∑ y, (pairTrans T (j + 1) x y * if observed (j + 1) then 1 else w (j + 1) ^ 2) *
          bwd (pairTrans T) (fun i => genoEmission (ε i) (w i) (g i)) (j + 1) k y := by
      intro g
      have h1 : ∀ a, bwd (pairTrans T)
          (fun i => genoEmission (ε i) (w i) (Function.update g (j + 1) a i)) (j + 1) k =
          bwd (pairTrans T) (fun i => genoEmission (ε i) (w i) (g i)) (j + 1) k :=
        fun a => bwd_congr _ _ k fun i hi => by rw [Function.update_of_ne (by omega)]
      simp only [bwd, h1, Function.update_self]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun y _ => by
        rw [← Finset.sum_mul, ← Finset.mul_sum, sum_geno_eq observed hp]
    simp only [key, sumOver_sum, sumOver_mul]
    have h2 : ∀ y, sumOver (possible observed) (fun _ => none) (after (j + 1) k) (fun g =>
        bwd (pairTrans T) (fun i => genoEmission (ε i) (w i) (g i)) (j + 1) k y) =
        ∏ l ∈ range k, if observed (j + 1 + 1 + l) then 1 else w (j + 1 + 1 + l) ^ 2 :=
      fun y => ih (j + 1) y
    have h3 : ∑ y, pairTrans T (j + 1) x y = 1 := by
      simp only [pairTrans, Fintype.sum_prod_type, ← Finset.sum_mul_sum, hT, mul_one]
    simp only [h2, ← Finset.sum_mul, h3, one_mul]
    rw [Finset.prod_range_succ']
    refine (mul_comm _ _).trans (congrArg₂ (· * ·) (Finset.prod_congr rfl fun l _ => ?_) rfl)
    rw [show j + 1 + 1 + l = j + 1 + (l + 1) by omega]

/-- **The total weight of the genotypes.** When no weight is lost, the weights of all sequences sum
to one if every site is observed. Each unobserved site contributes a factor `w j ^ 2`. -/
theorem sum_genoWeight (hs : ∑ v, s v = 1) (hT : ∀ j u, ∑ v, T j u v = 1) (i k : ℕ) :
    sumGenotypes observed i k (fun g => genoWeight s T ε w g (i + k)) =
      ∏ j ∈ range (i + k + 1), if observed j then 1 else w j ^ 2 := by
  have h1 : ∀ g g' : ℕ → Option Genotype, genoWeight s T ε w (join i g g') (i + k) =
      ∑ x, fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) i x *
        bwd (pairTrans T) (fun j => genoEmission (ε j) (w j) (g' j)) i k x := by
    intro g g'
    rw [genoWeight, ← sum_fwd, ← sum_fwd_mul_bwd]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [fwd_congr (e' := fun j => genoEmission (ε j) (w j) (g j)) _ _ i fun j hj => by
        simp only [join, hj, ite_true],
      bwd_congr (e' := fun j => genoEmission (ε j) (w j) (g' j)) _ _ k fun j hj => by
        simp only [join, not_le.2 hj, ite_false]]
  have h2 : ∀ j, ∑ v, prior s T j v = 1 := by
    intro j
    induction j with
    | zero => simpa only [prior, fwd, mul_one] using hs
    | succ j ih =>
      unfold prior at ih
      simp only [prior, fwd, mul_one]
      rw [Finset.sum_comm]
      simpa only [← Finset.mul_sum, hT, mul_one] using ih
  have h3 := fun x => sumSuffix_bwd_eq observed hp hT k i x
  have h4 := fun u v => sumPrefix_fwd_eq observed hp i u v
  simp only [sumSuffix] at h3
  simp only [sumPrefix] at h4
  have h5 : ∀ g : ℕ → Option Genotype, sumSuffix observed i k (fun g' =>
      genoWeight s T ε w (join i g g') (i + k)) =
      ∑ x, (∏ l ∈ range k, if observed (i + 1 + l) then 1 else w (i + 1 + l) ^ 2) *
        fwd (pairStart s) (pairTrans T) (fun j => genoEmission (ε j) (w j) (g j)) i x := by
    intro g
    simp only [sumSuffix, h1, sumOver_sum, sumOver_mul, h3]
    exact Finset.sum_congr rfl fun x _ => mul_comm _ _
  unfold sumGenotypes
  simp only [h5, sumPrefix, sumOver_sum, sumOver_mul, Fintype.sum_prod_type, h4]
  simp only [← Finset.mul_sum, ← Finset.sum_mul, h2, one_mul]
  rw [show i + k + 1 = i + 1 + k by omega, Finset.prod_range_add _ (i + 1) k, mul_comm]

omit hp [Fintype N] [DecidableEq N] [LinearOrder K] [IsStrictOrderedRing K] [Field K] in
/-- A sequence has a link at site `i` when another heterozygote follows. -/
theorem hasLink_iff (i k : ℕ) (g : ℕ → Option Genotype) :
    HasLink i k g ↔ ∃ i' ≤ i + k, Consecutive g i i' := by
  have key : ∀ k j, 0 < hetsAfter g j k ↔
      ∃ i' ≤ j + k, j < i' ∧ g i' = some .het ∧ ∀ l, j < l → l < i' → g l ≠ some .het := by
    intro k
    induction k with
    | zero =>
      intro j
      simp only [hetsAfter, lt_irrefl, false_iff]
      rintro ⟨i', h1, h2, -⟩
      omega
    | succ k ih =>
      intro j
      by_cases h : g (j + 1) = some .het
      · simp only [hetsAfter, h, ite_true, Nat.succ_pos, true_iff]
        exact ⟨j + 1, by omega, by omega, h, fun l h1 h2 => by omega⟩
      · simp only [hetsAfter, h, ite_false, add_zero, ih (j + 1)]
        constructor
        · rintro ⟨i', h1, h2, h3, h4⟩
          refine ⟨i', by omega, by omega, h3, fun l h5 h6 => ?_⟩
          rcases (show l = j + 1 ∨ j + 1 < l by omega) with rfl | h7
          exacts [h, h4 l h7 h6]
        · rintro ⟨i', h1, h2, h3, h4⟩
          have : i' ≠ j + 1 := fun h5 => h (h5 ▸ h3)
          exact ⟨i', by omega, by omega, h3, fun l h5 h6 => h4 l (by omega) h6⟩
  constructor
  · rintro ⟨h, h'⟩
    obtain ⟨i', h1, h2, h3, h4⟩ := (key k i).1 h'
    exact ⟨i', h1, h2, h, h3, h4⟩
  · rintro ⟨i', h1, h2, h, h3, h4⟩
    exact ⟨h, (key k i).2 ⟨i', h1, h2, h3, h4⟩⟩

omit hp in
/-- Without a limit, the estimate is the posterior probability of the same orientation. -/
theorem sameEstimate_id (g : ℕ → Option Genotype) {m : ℕ} {i i' : Fin (m + 1)}
    (h : Consecutive g i i') :
    sameEstimate s T ε w id g i (m - i) = sameProb s T ε w g m i i' := by
  have h1 : aligned _ _ = _ := sum_aligned s T ε w g h
  have h2 : opposed _ _ = _ := sum_opposed s T ε w g h
  rw [sameEstimate, h1, h2, ← mul_add, mul_div_mul_left _ _ two_ne_zero, ← Finset.sum_add_distrib,
    sameProb]
  congr 1
  exact Finset.sum_congr rfl fun b _ => by split_ifs <;> simp

end Combine

/-! ## The copying models -/

namespace Genealogy

/-- The copying models meet the conditions of the bounds. -/
theorem proper (x : Genealogy N K) (M : Model) (hS : ∀ j, (x.S j).Nonempty)
    (h0 : ∀ j, 0 ≤ x.r j) (h1 : ∀ j, x.r j ≤ 1) (allele : ℕ → N → Bool) {μ : ℕ → K}
    (hμ0 : ∀ j, 0 ≤ μ j) (hμ1 : ∀ j, μ j ≤ 1) {w : ℕ → K} (hw0 : ∀ j, 0 ≤ w j)
    (hw1 : ∀ j, w j ≤ 1) :
    Proper (x.start M) (x.transIn M) (fun j => biallelic (allele j) (μ j)) w where
  start_nonneg := x.start_nonneg M
  trans_nonneg j u v := by
    unfold transIn; split_ifs
    exacts [x.trans_nonneg M (h0 j) (h1 j) u v, le_rfl]
  trans_sum j u := by
    unfold transIn; split_ifs
    · exact x.row_sum_le_one M (hS j) (h0 j) (h1 j) u
    · simp
  emit_nonneg j a u := by
    unfold biallelic; split_ifs
    exacts [sub_nonneg.2 (hμ1 j), hμ0 j]
  emit_sum j u := by cases h : allele j u <;> simp [biallelic, h]
  missing_nonneg := hw0
  missing_le := hw1

/-- The weights of the genotypes are those of the copying model. -/
theorem genoWeight_transIn (x : Genealogy N K) (M : Model) (ε : ℕ → Bool → N → K) (w : ℕ → K)
    (g : ℕ → Option Genotype) (m : ℕ) :
    genoWeight (x.start M) (x.transIn M) ε w g m = genoWeight (x.start M) (x.trans M) ε w g m := by
  simp only [genoWeight, total, pathWeight_pair_transIn]

/-- **The total weight of the genotypes in `conserving`** is one when every site is observed, and has
a factor `w j ^ 2` for each unobserved site. -/
theorem conserving_sum_genoWeight (x : Genealogy N K) (hS : ∀ j, (x.S j).Nonempty)
    (h0 : ∀ j, 0 ≤ x.r j) (h1 : ∀ j, x.r j ≤ 1) (allele : ℕ → N → Bool) {μ : ℕ → K}
    (hμ0 : ∀ j, 0 ≤ μ j) (hμ1 : ∀ j, μ j ≤ 1) {w : ℕ → K} (hw0 : ∀ j, 0 ≤ w j)
    (hw1 : ∀ j, w j ≤ 1) (observed : ℕ → Bool) (i k : ℕ) :
    sumGenotypes observed i k (fun g => genoWeight (x.start .conserving) (x.trans .conserving)
        (fun j => biallelic (allele j) (μ j)) w g (i + k)) =
      ∏ j ∈ range (i + k + 1), if observed j then 1 else w j ^ 2 :=
  have hp := x.proper .conserving hS h0 h1 allele hμ0 hμ1 hw0 hw1
  sum_genoWeight observed (T := x.trans .conserving)
    ⟨hp.start_nonneg, fun j => x.trans_nonneg _ (h0 j) (h1 j),
      fun j => x.row_sum_le_one _ (hS j) (h0 j) (h1 j), hp.emit_nonneg, hp.emit_sum, hw0, hw1⟩
    (x.start_sum (hS 0) (by simp)) (fun _ => x.conserving_row_sum (hS _)) i k

end Genealogy

end ArgLS
