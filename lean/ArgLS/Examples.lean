import ArgLS.Rank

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

end ArgLS.Examples
