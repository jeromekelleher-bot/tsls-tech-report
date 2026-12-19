import ArgLS.Phase

/-!
# The loss when histories are merged

The loss of a merge is the sum of the absolute changes in the matrix of pair weights. Transitions
do not increase such a sum. Nor do observations, when summed over the possible genotypes.
-/

open Finset

namespace ArgLS

/-! ## Sums over genotypes -/

section Over

variable {X K : Type*}

/-- The sum of `f` over the observations in `O i` at each site `i` of a list. Other sites keep the
observation `d i`. -/
def sumOver [AddCommMonoid K] (O : ℕ → Finset X) (d : ℕ → X) : List ℕ → ((ℕ → X) → K) → K
  | [], f => f d
  | i :: l, f => sumOver O d l fun g => ∑ a ∈ O i, f (Function.update g i a)

/-- The sites `m, …, 0`. -/
def upTo : ℕ → List ℕ
  | 0 => [0]
  | m + 1 => (m + 1) :: upTo m

/-- The sites `j + 1, …, j + k`. -/
def after : ℕ → ℕ → List ℕ
  | _, 0 => []
  | j, k + 1 => (j + 1) :: after (j + 1) k

theorem sumOver_add [AddCommMonoid K] (O : ℕ → Finset X) (d : ℕ → X) (l : List ℕ)
    (f f' : (ℕ → X) → K) : sumOver O d l (fun g => f g + f' g) = sumOver O d l f + sumOver O d l f' := by
  induction l generalizing f f' with
  | nil => rfl
  | cons i l ih => simp only [sumOver, Finset.sum_add_distrib, ih]

theorem sumOver_sum [AddCommMonoid K] {Y : Type*} (O : ℕ → Finset X) (d : ℕ → X) (l : List ℕ)
    (s : Finset Y) (f : Y → (ℕ → X) → K) :
    sumOver O d l (fun g => ∑ y ∈ s, f y g) = ∑ y ∈ s, sumOver O d l (f y) := by
  induction l generalizing f with
  | nil => rfl
  | cons i l ih => simp only [sumOver, ← ih]; congr 1; funext g; exact Finset.sum_comm

variable [Field K] [LinearOrder K] [IsStrictOrderedRing K]

theorem sumOver_mul (O : ℕ → Finset X) (d : ℕ → X) (l : List ℕ) (c : K) (f : (ℕ → X) → K) :
    sumOver O d l (fun g => c * f g) = c * sumOver O d l f := by
  induction l generalizing f with
  | nil => rfl
  | cons i l ih => simp only [sumOver, ← Finset.mul_sum, ih]

theorem sumOver_mono (O : ℕ → Finset X) (d : ℕ → X) (l : List ℕ) {f f' : (ℕ → X) → K}
    (h : ∀ g, f g ≤ f' g) : sumOver O d l f ≤ sumOver O d l f' := by
  induction l generalizing f f' with
  | nil => exact h d
  | cons i l ih => exact ih fun g => Finset.sum_le_sum fun a _ => h _

theorem sumOver_zero (O : ℕ → Finset X) (d : ℕ → X) (l : List ℕ) :
    sumOver O d l (fun _ => (0 : K)) = 0 := by
  have := sumOver_mul (K := K) O d l 0 fun _ => 0
  simpa only [zero_mul] using this

theorem sumOver_nonneg (O : ℕ → Finset X) (d : ℕ → X) (l : List ℕ) {f : (ℕ → X) → K}
    (h : ∀ g, 0 ≤ f g) : 0 ≤ sumOver O d l f := (sumOver_zero O d l).symm.le.trans (sumOver_mono O d l h)

end Over

/-- The possible observations at a site: every genotype, or only a missing one. -/
def possible (observed : ℕ → Bool) (j : ℕ) : Finset (Option Genotype) :=
  if observed j then {some (.hom false), some (.hom true), some .het} else {none}

/-! ## Weighted sums of absolute values -/

section Size

variable {N K : Type*} [Fintype N] [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- The sum of the absolute values of a matrix, with weight `ω u * ω v`. -/
def size (ω : N → K) (A : N → N → K) : K := ∑ u, ∑ v, ω u * ω v * |A u v|

variable {ω ω' : N → K}

theorem size_nonneg (hω : ∀ u, 0 ≤ ω u) (A : N → N → K) : 0 ≤ size ω A :=
  Finset.sum_nonneg fun u _ => Finset.sum_nonneg fun v _ =>
    mul_nonneg (mul_nonneg (hω u) (hω v)) (abs_nonneg _)

theorem size_add_le (hω : ∀ u, 0 ≤ ω u) (A B : N → N → K) :
    size ω (fun u v => A u v + B u v) ≤ size ω A + size ω B := by
  simp only [size, ← Finset.sum_add_distrib, ← mul_add]
  exact Finset.sum_le_sum fun u _ => Finset.sum_le_sum fun v _ =>
    mul_le_mul_of_nonneg_left (abs_add_le _ _) (mul_nonneg (hω u) (hω v))

/-- A transition does not increase the size, for weights that it carries from one side to the
other. -/
theorem size_trans_le (hω : ∀ u, 0 ≤ ω u) (hω' : ∀ u, 0 ≤ ω' u) {k : N → N → K}
    (hk : ∀ a u, 0 ≤ k a u) (h : ∀ a, ∑ u, k a u * ω u ≤ ω' a) (A : N → N → K) :
    size ω (fun u v => ∑ a, ∑ b, k a u * A a b * k b v) ≤ size ω' A := by
  have h1 : ∀ u v, ω u * ω v * |∑ a, ∑ b, k a u * A a b * k b v| ≤
      ∑ a, ∑ b, (k a u * ω u) * (k b v * ω v) * |A a b| := by
    intro u v
    have h2 : |∑ a, ∑ b, k a u * A a b * k b v| ≤ ∑ a, ∑ b, k a u * |A a b| * k b v := by
      refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun a _ => ?_)
      refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun b _ => ?_)
      rw [abs_mul, abs_mul, abs_of_nonneg (hk a u), abs_of_nonneg (hk b v)]
    refine (mul_le_mul_of_nonneg_left h2 (mul_nonneg (hω u) (hω v))).trans (le_of_eq ?_)
    simp only [Finset.mul_sum]
    exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
  calc size ω (fun u v => ∑ a, ∑ b, k a u * A a b * k b v)
      ≤ ∑ u, ∑ v, ∑ a, ∑ b, (k a u * ω u) * (k b v * ω v) * |A a b| :=
        Finset.sum_le_sum fun u _ => Finset.sum_le_sum fun v _ => h1 u v
    _ = ∑ a, ∑ b, (∑ u, k a u * ω u) * (∑ v, k b v * ω v) * |A a b| := by
        have h3 : ∀ a b, (∑ u, k a u * ω u) * (∑ v, k b v * ω v) * |A a b| =
            ∑ u, ∑ v, (k a u * ω u) * (k b v * ω v) * |A a b| := fun a b => by
          rw [Finset.sum_mul_sum, Finset.sum_mul]
          exact Finset.sum_congr rfl fun u _ => Finset.sum_mul _ _ _
        simp only [h3]
        rw [Finset.sum_congr rfl fun u _ => Finset.sum_comm, Finset.sum_comm]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.sum_congr rfl fun u _ => Finset.sum_comm, Finset.sum_comm]
    _ ≤ size ω' A := Finset.sum_le_sum fun a _ => Finset.sum_le_sum fun b _ =>
        mul_le_mul_of_nonneg_right (mul_le_mul (h a) (h b)
          (Finset.sum_nonneg fun v _ => mul_nonneg (hk b v) (hω v)) (hω' a)) (abs_nonneg _)

/-- An observation after the first heterozygote, as a map of matrices. -/
def obsMat (ε : Bool → N → K) (w : K) : Option Genotype → (N → N → K) → N → N → K
  | none, A, u, v => A u v * (w * w)
  | some (.hom a), A, u, v => A u v * (ε a u * ε a v)
  | some .het, A, u, v => (A u v + A v u) * (ε false u * ε true v)

/-- **Summed over the possible genotypes, an observation does not increase the size.** -/
theorem sum_size_obsMat_le (hω : ∀ u, 0 ≤ ω u) {ε : Bool → N → K} {w : K}
    (hε : ∀ a u, 0 ≤ ε a u) (h1 : ∀ u, ε false u + ε true u = 1) (hw0 : 0 ≤ w) (hw1 : w ≤ 1)
    (observed : ℕ → Bool) (j : ℕ) (A : N → N → K) :
    ∑ a ∈ possible observed j, size ω (obsMat ε w a A) ≤ size ω A := by
  unfold possible
  split_ifs
  · rw [Finset.sum_insert (by decide), Finset.sum_insert (by decide), Finset.sum_singleton]
    have hhet : size ω (obsMat ε w (some .het) A) ≤
        ∑ u, ∑ v, ω u * ω v * |A u v| * (ε false u * ε true v + ε true u * ε false v) := by
      have hsw : ∑ u, ∑ v, ω u * ω v * |A v u| * (ε false u * ε true v) =
          ∑ u, ∑ v, ω u * ω v * |A u v| * (ε true u * ε false v) := by
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => by ring
      simp only [mul_add, Finset.sum_add_distrib]
      rw [← hsw]
      simp only [size, ← Finset.sum_add_distrib]
      refine Finset.sum_le_sum fun u _ => Finset.sum_le_sum fun v _ => ?_
      have he := mul_nonneg (hε false u) (hε true v)
      rw [obsMat, abs_mul, abs_of_nonneg he]
      calc _ ≤ ω u * ω v * ((|A u v| + |A v u|) * (ε false u * ε true v)) :=
            mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right (abs_add_le _ _) he)
              (mul_nonneg (hω u) (hω v))
        _ = _ := by ring
    have hhom : ∀ a, size ω (obsMat ε w (some (.hom a)) A) =
        ∑ u, ∑ v, ω u * ω v * |A u v| * (ε a u * ε a v) := by
      intro a
      refine Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => ?_
      rw [obsMat, abs_mul, abs_of_nonneg (mul_nonneg (hε a u) (hε a v))]; ring
    rw [hhom, hhom]
    refine (add_le_add le_rfl (add_le_add le_rfl hhet)).trans (le_of_eq ?_)
    simp only [size, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => ?_
    calc _ = ω u * ω v * |A u v| * ((ε false u + ε true u) * (ε false v + ε true v)) := by ring
      _ = _ := by rw [h1, h1]; ring
  · rw [Finset.sum_singleton]
    refine Finset.sum_le_sum fun u _ => Finset.sum_le_sum fun v _ =>
      mul_le_mul_of_nonneg_left ?_ (mul_nonneg (hω u) (hω v))
    rw [obsMat, abs_mul, abs_of_nonneg (mul_nonneg hw0 hw0)]
    exact mul_le_of_le_one_right (abs_nonneg _) (by nlinarith)

theorem obsMat_sub (ε : Bool → N → K) (w : K) (g : Option Genotype) (A B : N → N → K) (u v : N) :
    obsMat ε w g A u v - obsMat ε w g B u v = obsMat ε w g (fun u v => A u v - B u v) u v := by
  rcases g with _ | a | _ <;> simp only [obsMat] <;> ring

theorem mat_observe_anchored (ε : Bool → N → K) (w : K) (g : Option Genotype) {anchored : Prop}
    [Decidable anchored] (ha : anchored) (H : List (History N K)) (u v : N) :
    mat (observe ε w g anchored H) u v = obsMat ε w g (mat H) u v := by
  classical
  unfold observe
  rw [mat_weigh]
  rcases g with _ | a | _
  · rfl
  · rfl
  · rw [ite_eq_left rfl, ite_eq_left ha, mat_append, mat_swap]; rfl

end Size

/-! ## The loss when histories are merged -/

section Loss

variable {N K : Type*} [Fintype N] [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- The loss of merging two histories with masses `c` and `d`: `c d / (c + d)` times the
difference between their distributions on each homologue. -/
def mergeLoss (ω : N → K) (h k : History N K) : K :=
  mass h * mass k / (mass h + mass k) *
    (∑ u, ω u * |h.2.1 u / ∑ a, h.2.1 a - k.2.1 u / ∑ a, k.2.1 a|) *
    ∑ v, ω v * |h.2.2 v / ∑ a, h.2.2 a - k.2.2 v / ∑ a, k.2.2 a|

/-- The loss of merging adjacent histories. -/
def pairsLoss (ω : N → K) : List (History N K) → K
  | h :: k :: H => mergeLoss ω h k + pairsLoss ω H
  | _ => 0

/-- The loss of limiting the number of histories. -/
def capLoss (ω : N → K) (R : ℕ) (H : List (History N K)) : K :=
  if R < H.length then pairsLoss ω H else 0

/-- Histories with nonnegative weights. -/
def Nonneg (H : List (History N K)) : Prop :=
  ∀ h ∈ H, 0 ≤ h.1 ∧ (∀ u, 0 ≤ h.2.1 u) ∧ ∀ v, 0 ≤ h.2.2 v

theorem mass_nonneg {h : History N K} (hh : 0 ≤ h.1 ∧ (∀ u, 0 ≤ h.2.1 u) ∧ ∀ v, 0 ≤ h.2.2 v) :
    0 ≤ mass h :=
  mul_nonneg (mul_nonneg hh.1 (Finset.sum_nonneg fun u _ => hh.2.1 u))
    (Finset.sum_nonneg fun v _ => hh.2.2 v)

theorem div_sum_mul {p : N → K} (hp : ∀ u, 0 ≤ p u) (u : N) : p u / (∑ a, p a) * ∑ a, p a = p u := by
  by_cases h : ∑ a, p a = 0
  · rw [h, mul_zero, (Finset.sum_eq_zero_iff_of_nonneg fun a _ => hp a).1 h u (Finset.mem_univ u)]
  · exact div_mul_cancel₀ _ h

/-- The change in the matrix is a product of differences, for any nonnegative histories. -/
theorem merge_sub {h k : History N K} (hh : 0 ≤ h.1 ∧ (∀ u, 0 ≤ h.2.1 u) ∧ ∀ v, 0 ≤ h.2.2 v)
    (hk : 0 ≤ k.1 ∧ (∀ u, 0 ≤ k.2.1 u) ∧ ∀ v, 0 ≤ k.2.2 v) (u v : N) :
    mat [merge h k] u v - mat [h, k] u v = -(mass h * mass k / (mass h + mass k) *
      (h.2.1 u / ∑ a, h.2.1 a - k.2.1 u / ∑ a, k.2.1 a) *
      (h.2.2 v / ∑ a, h.2.2 a - k.2.2 v / ∑ a, k.2.2 a)) := by
  have m1 := mass_nonneg hh
  have m2 := mass_nonneg hk
  have e1 : ∀ {h : History N K}, (0 ≤ h.1 ∧ (∀ u, 0 ≤ h.2.1 u) ∧ ∀ v, 0 ≤ h.2.2 v) →
      h.1 * h.2.1 u * (∑ a, h.2.2 a) = mass h * (h.2.1 u / ∑ a, h.2.1 a) ∧
      h.1 * (∑ a, h.2.1 a) * h.2.2 v = mass h * (h.2.2 v / ∑ a, h.2.2 a) ∧
      h.1 * h.2.1 u * h.2.2 v = mass h * (h.2.1 u / ∑ a, h.2.1 a) * (h.2.2 v / ∑ a, h.2.2 a) := by
    intro h hh
    have a := div_sum_mul hh.2.1 u
    have b := div_sum_mul hh.2.2 v
    unfold mass
    refine ⟨?_, ?_, ?_⟩
    · linear_combination (-(h.1 * ∑ a, h.2.2 a)) * a
    · linear_combination (-(h.1 * ∑ a, h.2.1 a)) * b
    · linear_combination (-(h.1 * h.2.2 v)) * a -
        (h.1 * (h.2.1 u / ∑ a, h.2.1 a) * ∑ a, h.2.1 a) * b
  obtain ⟨a1, b1, c1⟩ := e1 hh
  obtain ⟨a2, b2, c2⟩ := e1 hk
  simp only [mat, merge, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero]
  rw [a1, b1, c1, a2, b2, c2, show h.1 * (∑ u, h.2.1 u) * ∑ v, h.2.2 v = mass h from rfl,
    show k.1 * (∑ u, k.2.1 u) * ∑ v, k.2.2 v = mass k from rfl]
  by_cases hW : mass h + mass k = 0
  · have h0 : mass h = 0 := by linarith
    have k0 : mass k = 0 := by linarith
    simp [h0, k0]
  · field_simp
    ring

theorem size_merge {ω : N → K} {h k : History N K}
    (hh : 0 ≤ h.1 ∧ (∀ u, 0 ≤ h.2.1 u) ∧ ∀ v, 0 ≤ h.2.2 v)
    (hk : 0 ≤ k.1 ∧ (∀ u, 0 ≤ k.2.1 u) ∧ ∀ v, 0 ≤ k.2.2 v) :
    size ω (fun u v => mat [merge h k] u v - mat [h, k] u v) = mergeLoss ω h k := by
  have hc : 0 ≤ mass h * mass k / (mass h + mass k) :=
    div_nonneg (mul_nonneg (mass_nonneg hh) (mass_nonneg hk))
      (add_nonneg (mass_nonneg hh) (mass_nonneg hk))
  simp only [size, merge_sub hh hk, abs_neg, abs_mul _ (_ - _), abs_of_nonneg hc]
  rw [mergeLoss, mul_assoc, Finset.sum_mul_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun u _ => ?_
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun v _ => by ring

theorem size_mergePairs_le {ω : N → K} (hω : ∀ u, 0 ≤ ω u) (H : List (History N K))
    (hH : Nonneg H) :
    size ω (fun u v => mat (mergePairs H) u v - mat H u v) ≤ pairsLoss ω H := by
  induction H using mergePairs.induct with
  | case1 h k H ih =>
    have hh := hH h (by simp)
    have hk := hH k (by simp)
    rw [mergePairs, pairsLoss, ← size_merge hh hk]
    have : (fun u v => mat (merge h k :: mergePairs H) u v - mat (h :: k :: H) u v) = fun u v =>
        (mat [merge h k] u v - mat [h, k] u v) + (mat (mergePairs H) u v - mat H u v) := by
      funext u v
      simp only [mat, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]; ring
    rw [this]
    exact (size_add_le hω _ _).trans (add_le_add le_rfl
      (ih fun x hx => hH x (List.mem_cons_of_mem _ (List.mem_cons_of_mem _ hx))))
  | case2 H hne =>
    rcases H with _ | ⟨h, _ | ⟨k, H⟩⟩
    · simp [mergePairs, pairsLoss, size]
    · simp [mergePairs, pairsLoss, size]
    · exact absurd rfl (hne h k H)

theorem size_cap_le {ω : N → K} (hω : ∀ u, 0 ≤ ω u) (R : ℕ) {H : List (History N K)}
    (hH : Nonneg H) : size ω (fun u v => mat (cap R H) u v - mat H u v) ≤ capLoss ω R H := by
  unfold cap capLoss
  split_ifs
  · exact size_mergePairs_le hω H hH
  · simp [size]

/-! ### The recursions keep weights nonnegative -/

theorem nonneg_push {T : N → N → K} (hT : ∀ a b, 0 ≤ T a b) {H : List (History N K)}
    (hH : Nonneg H) : Nonneg (H.map fun h => (h.1, push T h.2.1, push T h.2.2)) := by
  intro x hx
  obtain ⟨h, hh, rfl⟩ := List.mem_map.1 hx
  obtain ⟨h1, h2, h3⟩ := hH h hh
  exact ⟨h1, fun u => Finset.sum_nonneg fun a _ => mul_nonneg (h2 a) (hT a u),
    fun v => Finset.sum_nonneg fun a _ => mul_nonneg (h3 a) (hT a v)⟩

theorem hapEmission_nonneg {ε : Bool → N → K} {w : K} (hε : ∀ a u, 0 ≤ ε a u) (hw : 0 ≤ w)
    (g : Option Genotype) (b : Bool) (u : N) : 0 ≤ hapEmission ε w g b u := by
  rcases g with _ | a | _
  exacts [hw, hε _ _, hε _ _]

theorem nonneg_observe {ε : Bool → N → K} {w : K} (hε : ∀ a u, 0 ≤ ε a u) (hw : 0 ≤ w)
    (g : Option Genotype) (anchored : Prop) [Decidable anchored] {H : List (History N K)}
    (hH : Nonneg H) : Nonneg (observe ε w g anchored H) := by
  intro x hx
  obtain ⟨h, hh, rfl⟩ := List.mem_map.1 hx
  have : 0 ≤ h.1 ∧ (∀ u, 0 ≤ h.2.1 u) ∧ ∀ v, 0 ≤ h.2.2 v := by
    split_ifs at hh
    · rcases List.mem_append.1 hh with hh | hh
      · exact hH h hh
      · obtain ⟨k, hk, rfl⟩ := List.mem_map.1 hh
        exact ⟨(hH k hk).1, (hH k hk).2.2, (hH k hk).2.1⟩
    · obtain ⟨k, hk, rfl⟩ := List.mem_map.1 hh
      exact ⟨mul_nonneg zero_le_two (hH k hk).1, (hH k hk).2⟩
    · exact hH h hh
  exact ⟨this.1, fun u => mul_nonneg (this.2.1 u) (hapEmission_nonneg hε hw _ _ _),
    fun v => mul_nonneg (this.2.2 v) (hapEmission_nonneg hε hw _ _ _)⟩

theorem nonneg_mergePairs (H : List (History N K)) (hH : Nonneg H) : Nonneg (mergePairs H) := by
  induction H using mergePairs.induct with
  | case1 h k H ih =>
    have hh := hH h (by simp)
    have hk := hH k (by simp)
    have sh := Finset.sum_nonneg fun u (_ : u ∈ univ) => hh.2.1 u
    have th := Finset.sum_nonneg fun u (_ : u ∈ univ) => hh.2.2 u
    have sk := Finset.sum_nonneg fun u (_ : u ∈ univ) => hk.2.1 u
    have tk := Finset.sum_nonneg fun u (_ : u ∈ univ) => hk.2.2 u
    intro x hx
    rw [mergePairs] at hx
    rcases List.mem_cons.1 hx with rfl | hx
    · exact ⟨inv_nonneg.2 (add_nonneg (mass_nonneg hh) (mass_nonneg hk)),
        fun u => add_nonneg (mul_nonneg (mul_nonneg hh.1 (hh.2.1 u)) th)
          (mul_nonneg (mul_nonneg hk.1 (hk.2.1 u)) tk),
        fun v => add_nonneg (mul_nonneg (mul_nonneg hh.1 sh) (hh.2.2 v))
          (mul_nonneg (mul_nonneg hk.1 sk) (hk.2.2 v))⟩
    · exact ih (fun y hy => hH y (List.mem_cons_of_mem _ (List.mem_cons_of_mem _ hy))) x hx
  | case2 H hne =>
    rcases H with _ | ⟨h, _ | ⟨k, H⟩⟩
    · exact hH
    · exact hH
    · exact absurd rfl (hne h k H)

theorem nonneg_cap (R : ℕ) {H : List (History N K)} (hH : Nonneg H) : Nonneg (cap R H) := by
  unfold cap
  split_ifs
  exacts [nonneg_mergePairs H hH, hH]

theorem mat_nonneg {H : List (History N K)} (hH : Nonneg H) (u v : N) : 0 ≤ mat H u v := by
  refine List.sum_nonneg fun x hx => ?_
  obtain ⟨h, hh, rfl⟩ := List.mem_map.1 hx
  exact mul_nonneg (mul_nonneg (hH h hh).1 ((hH h hh).2.1 u)) ((hH h hh).2.2 v)

end Loss

end ArgLS
