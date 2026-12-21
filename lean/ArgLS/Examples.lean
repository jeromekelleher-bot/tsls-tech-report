import ArgLS.Cost
import ArgLS.Density
import ArgLS.Sampling

/-!
# Small worked examples

Exact calculations with rational numbers. They show that the assumptions of the theorems can
hold together, and that the model distinctions and the approximation are real.
-/

open Finset

namespace ArgLS.Examples

/-- Three nodes, of which node 2 leaves the tree after the first site. -/
def departing : Genealogy (Fin 3) ℚ where
  S j := if j = 0 then univ else {0, 1}
  C j := if j = 0 then univ else {0, 1}
  C_subset _ := subset_rfl
  r _ := 1 / 10

/-- `tree_nodes` loses 9/10 of the weight of the node that leaves. -/
example : ∑ v, departing.trans .treeNodes 1 2 v = 1 / 10 := by decide +kernel

/-- `conserving` keeps all of it. -/
example : ∑ v, departing.trans .conserving 1 2 v = 1 := by decide +kernel

/-- `all_nodes` loses weight even from a node that persists. -/
example : ∑ v, departing.trans .allNodes 1 0 v = 29 / 30 := by decide +kernel

/-- Two donors that are in every tree. -/
def twoDonors : Genealogy (Fin 2) ℚ where
  S _ := univ
  C _ := univ
  C_subset _ := subset_rfl
  r _ := 1 / 10

/-- Donor 1 carries allele 1 at every site, and the mismatch probability is 1/10. -/
def ε (_ : ℕ) : Bool → Fin 2 → ℚ := biallelic (fun u => u = 1) (1 / 10)

/-- Every genotype is heterozygous. -/
def allHet (_ : ℕ) : Option Genotype := some .het

/-- The histories at site `m`, limited to rank `R`. -/
def histories (R : ℕ) : ℕ → List (History (Fin 2) ℚ) :=
  run (cap R) (twoDonors.start .conserving) (twoDonors.trans .conserving) ε 1 allHet

/-- The weight of each pair of donors in the exact model. -/
def exact : ℕ → Fin 2 × Fin 2 → ℚ :=
  fwd (pairStart (twoDonors.start .conserving)) (pairTrans (twoDonors.trans .conserving))
    fun j => genoEmission (ε j) 1 (allHet j)

/-- The limit in `rank_exact` is sharp at rank one: a second heterozygote changes the matrix. -/
example : mat (histories 1 1) 0 1 + mat (histories 1 1) 1 0 ≠ 2 * exact 1 (0, 1) := by
  decide +kernel

/-- A third heterozygote then changes the likelihood, which rank two still gets right. -/
example : ∑ u, ∑ v, mat (histories 1 2) u v ≠ ∑ x, exact 2 x := by decide +kernel

example : ∑ u, ∑ v, mat (histories 2 2) u v = ∑ x, exact 2 x := by decide +kernel

/-- The probability of the same orientation at the first two of three heterozygotes, computed from
the two passes at rank `R`. -/
def linkEstimate (R : ℕ) : ℚ :=
  let F := mat (histories R 0)
  let B := mat (runBack (cap R) (twoDonors.trans .conserving) ε 1 allHet 0 2)
  (∑ u, ∑ v, F u v * B u v) / (∑ u, ∑ v, F u v * B u v + ∑ u, ∑ v, F u v * B v u)

/-- The same probability in the exact model. -/
def linkExact : ℚ :=
  sameProb (twoDonors.start .conserving) (twoDonors.trans .conserving) ε 1 allHet 2 0 1

/-- Two heterozygotes follow the first, so rank two is exact and rank one is not. -/
example : linkEstimate 2 = linkExact ∧ linkEstimate 1 ≠ linkExact := by decide +kernel

/-! ### Merging can change a phase call -/

/-- Four donors that are in every tree, with more recombination before the third site. -/
def fourDonors : Genealogy (Fin 4) ℚ where
  S _ := univ
  C _ := univ
  C_subset _ := subset_rfl
  r j := if j = 2 then 1 / 2 else 1 / 100

/-- Six sites. The binary digits of each number are the alleles of the donors. -/
def sixSites (j : ℕ) : Bool → Fin 4 → ℚ :=
  biallelic (fun u => ([8, 2, 4, 9, 7, 3].getD j 0).testBit u) (1 / 10)

/-- The probability of the same orientation at the second and third of six heterozygotes, computed
from the two passes at rank `R`. -/
def callEstimate (R : ℕ) : ℚ :=
  let F := mat (run (cap R) (fourDonors.start .conserving) (fourDonors.trans .conserving)
    sixSites 1 allHet 1)
  let B := mat (runBack (cap R) (fourDonors.trans .conserving) sixSites 1 allHet 1 4)
  (∑ u, ∑ v, F u v * B u v) / (∑ u, ∑ v, F u v * B u v + ∑ u, ∑ v, F u v * B v u)

/-- Rank eight is exact here. -/
theorem callEstimate_eight : callEstimate 8 = sameProb (fourDonors.start .conserving)
    (fourDonors.trans .conserving) sixSites 1 allHet 5 1 2 :=
  link_posterior _ _ _ _ _ (b := 3) (m := 5) (i := 1) (i' := 2)
    ⟨by decide, rfl, rfl, fun l h1 h2 => absurd (show 1 < l from h1)
      (not_lt.2 (Nat.lt_succ_iff.1 (show l < 2 from h2)))⟩ (by decide) (by decide)

/-- The orientation is more likely to be the same, yet rank four finds the opposite. -/
theorem rank_four_reverses : 1 / 2 < sameProb (fourDonors.start .conserving) (fourDonors.trans .conserving)
    sixSites 1 allHet 5 1 2 ∧ callEstimate 4 < 1 / 2 := by
  rw [← callEstimate_eight]; decide +kernel

/-! ### Leaving out an unobserved site -/

/-- Only the first site is informative, and it favours donor 0. -/
def firstSite {n : ℕ} (j : ℕ) (u : Fin (n + 1)) : ℚ := if j = 0 ∧ u ≠ 0 then 1 / 3 else 1

/-- Two donors in every tree, and a node that is in no tree. -/
def absentNode : Genealogy (Fin 3) ℚ where
  S _ := {0, 1}
  C _ := {0, 1}
  C_subset _ := subset_rfl
  r _ := 1 / 2

/-- In `all_nodes` the probability of copying donor 0 at the last site depends on whether there is
an unobserved site before it. -/
example : posterior (absentNode.start .allNodes) (absentNode.trans .allNodes) firstSite 2
      (fun p => p 2 = 0) ≠
    posterior ((absentNode.drop 1).start .allNodes) ((absentNode.drop 1).trans .allNodes)
      firstSite 1 (fun p => p 1 = 0) := by decide +kernel

/-- Node 2 is missing from the tree at the second site only. -/
def returning : Genealogy (Fin 3) ℚ where
  S j := if j = 1 then {0, 1} else univ
  C _ := {0, 1}
  C_subset _ := by split_ifs; exacts [subset_rfl, Finset.subset_univ _]
  r _ := 1 / 10

/-- In `conserving` it also depends on an unobserved site whose tree differs from the others. -/
example : posterior (returning.start .conserving) (returning.trans .conserving) firstSite 2
      (fun p => p 2 = 0) ≠
    posterior ((returning.drop 1).start .conserving) ((returning.drop 1).trans .conserving)
      firstSite 1 (fun p => p 1 = 0) := by decide +kernel

/-- Donor 0 matches at the first site and donor 1 at the last, with mismatch odds 1/13. Nothing is
observed between them. -/
def endSites (j : ℕ) (u : Fin 2) : ℚ :=
  if j = 0 ∧ u = 1 ∨ j = 2 ∧ u = 0 then 1 / 13 else 1

/-- A Viterbi path can depend on an unobserved site even in one tree. With the site, no path is
better than copying donor 0 throughout. Without it, switching to donor 1 is better. -/
example : (∀ p, pathWeight (twoDonors.start .conserving) (twoDonors.trans .conserving)
      endSites 2 p ≤ pathWeight (twoDonors.start .conserving) (twoDonors.trans .conserving)
        endSites 2 ![0, 0, 0]) ∧
    pathWeight ((twoDonors.drop 1).start .conserving) ((twoDonors.drop 1).trans .conserving)
        (fun j => endSites (skip 1 j)) 1 ![0, 0] <
      pathWeight ((twoDonors.drop 1).start .conserving) ((twoDonors.drop 1).trans .conserving)
        (fun j => endSites (skip 1 j)) 1 ![0, 1] := by decide +kernel

/-! ### The least cost with the parameters of sc2ts -/

/-- With mismatch odds 1/76 and a factor of 1.1, the largest in sc2ts for a penalty of 2, 3 or 4,
`least_cost` applies to a path with up to 45 switches. -/
example : (∀ t ≤ 45, (11 / 10 : ℚ) ^ t * (1 / 76) < 1) ∧ ¬(11 / 10 : ℚ) ^ 46 * (1 / 76) < 1 := by
  decide +kernel

/-- The switch odds of sc2ts are at most 1.1 times `ε ^ k` for these penalties, with four alleles
(`ε = 1/77`) or five (`ε = 1/76`). -/
example : ∀ k ∈ ({2, 3, 4} : Finset ℕ), ∀ a ∈ ({4, 5} : Finset ℕ),
    (11 / 10 : ℚ) * ((1 / 80) ^ k / ((1 / 80) ^ k + (1 - (a - 1) / 80) ^ k)) ≤
      11 / 10 * (1 / (81 - a)) ^ k := by decide +kernel

/-! ### Distance after normalising -/

/-- Node 1 leaves the tree, and the recombination probability is 1/10. -/
def leaving : Genealogy (Fin 3) ℚ where
  S j := if j = 0 then {0, 1} else {0, 2}
  C j := if j = 0 then {0, 1} else {0}
  C_subset j := by split_ifs <;> decide
  r _ := 1 / 10

/-- Normalising after a step of `tree_nodes` can increase the distance between two distributions,
here from 1/50 to 9/109. -/
example :
    let p : Fin 3 → ℚ := ![1 / 100, 99 / 100, 0]
    let q : Fin 3 → ℚ := ![0, 1, 0]
    let p' := push (leaving.trans .treeNodes 1) p
    let q' := push (leaving.trans .treeNodes 1) q
    ∑ u, |p u - q u| = 1 / 50 ∧
      ∑ v, |p' v / ∑ u, p' u - q' v / ∑ u, q' u| = 9 / 109 := by decide +kernel

/-! ### Pruning with too small a budget -/

/-- Three sites, and a query with allele 1 at each. Donor 0 matches it at the first site only, and
donor 1 at the other two. -/
def pruningPanel : Panel (Fin 2) Bool ℚ where
  toGenealogy := twoDonors.withRate fun _ => 1 / 1000
  alleles _ := univ
  allele j u := if j = 0 then u = 0 else u = 1
  allele_mem _ _ := mem_univ _
  μ _ := 1 / 10

def query (_ : ℕ) : Option Bool := some true

/-- The weight of a path. -/
def weight (p : Fin 3 → Fin 2) : ℚ :=
  pathWeight (pruningPanel.start .allNodes) (pruningPanel.trans .allNodes)
    (pruningPanel.emit query) 2 p

/-- The values kept with a budget of `b`, for mismatch odds 1/9 and switch odds 1/1999. -/
def kept (b : ℕ) : ℕ → Fin 2 → ℚ :=
  prunedVit (dropBelow (budget (1 / 9) (1 / 1999) 3 b)) (pruningPanel.start .allNodes)
    (pruningPanel.trans .allNodes) (pruningPanel.emit query)

/-- With a budget of zero, traceback can return donor 0, at a cost of two. This is over the budget,
and donor 1 is a better path. -/
example : IsTraceback (kept 0) (pruningPanel.trans .allNodes) 2 ![0, 0, 0] ∧
    pruningPanel.cost query 3 (m := 2) ![0, 0, 0] = 2 ∧
    weight ![0, 0, 0] < weight ![1, 1, 1] := by
  unfold IsTraceback; decide +kernel

/-- With a budget of one, traceback returns donor 1, at a cost of one. -/
example : IsTraceback (kept 1) (pruningPanel.trans .allNodes) 2 ![1, 1, 1] ∧
    pruningPanel.cost query 3 (m := 2) ![1, 1, 1] = 1 := by
  unfold IsTraceback; decide +kernel

end ArgLS.Examples
