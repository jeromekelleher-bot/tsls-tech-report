import ArgLS.Phase
import ArgLS.Pruning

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
