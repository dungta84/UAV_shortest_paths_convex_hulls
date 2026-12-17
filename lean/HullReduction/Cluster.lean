/-
  Author: Tran Anh Dung (Trần Anh Dũng)
    Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
    and Industrial University of Ho Chi Minh City, Vietnam
    tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
  Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
-/
/-
  Proposition 2 of manuscript_cg.tex (hull-separated clustering), in an abstract form:
  the obstacles are arbitrary sets `O i` (`i : ι`) in a real vector space, a partition is a
  setoid on `ι`, and the hull of a block `A` is `convexHull ℝ (⋃ i ∈ A, O i)`.
-/
import Mathlib.Analysis.Convex.Hull
import Mathlib.Basic.Real.Basic
import Mathlib.Order.Setoid.Basic
import Mathlib.Logic.Relation
import Mathlib.Data.Fintype.Card

open Set Relation

namespace HullReduction

variable {V : Type*} [AddCommGroup V] [Module ℝ V] {ι : Type*} (O : ι → Set V)

/-- Hull of a block of obstacles. -/
def hull (A : Set ι) : Set V := convexHull ℝ (⋃ i ∈ A, O i)

/-- The block of `x` in the partition `P`. -/
def blk (P : Setoid ι) (x : ι) : Set ι := {y | P y x}

/-- `P` is hull-separated: the hulls of distinct blocks are disjoint. -/
def HullSep (P : Setoid ι) : Prop :=
  ∀ x y, ¬ P x y → Disjoint (hull O (blk P x)) (hull O (blk P y))

/-- One merge: join the blocks of `x` and `y`. -/
def merge (P : Setoid ι) (x y : ι) : Setoid ι :=
  EqvGen.setoid (fun a b => P a b ∨ (a ∈ blk P x ∧ b ∈ blk P y))

/-- Partitions reachable from the discrete partition by the merging procedure: at each step
two different blocks whose hulls meet are joined. -/
inductive Reach : Setoid ι → Prop
  | base : Reach ⊥
  | step {P : Setoid ι} (x y : ι) : Reach P → ¬ P x y →
      (hull O (blk P x) ∩ hull O (blk P y)).Nonempty → Reach (merge P x y)

variable {O}

theorem hull_mono {A B : Set ι} (h : A ⊆ B) : hull O A ⊆ hull O B :=
  convexHull_mono (biUnion_subset_biUnion_left h)

/-- **Key step of the proof of Proposition 2.**  If every block of `P` lies in a block of the
hull-separated partition `Q`, then so does every block after one merge. -/
theorem merge_le {P Q : Setoid ι} {x y : ι} (hPQ : P ≤ Q) (hQ : HullSep O Q)
    (hxy : (hull O (blk P x) ∩ hull O (blk P y)).Nonempty) : merge P x y ≤ Q := by
  -- the blocks of `x` and `y` in `P` lie in the blocks of `x` and `y` in `Q`
  have sx : blk P x ⊆ blk Q x := fun z hz => hPQ hz
  have sy : blk P y ⊆ blk Q y := fun z hz => hPQ hz
  have hQxy : Q x y := by
    by_contra h
    obtain ⟨z, hz1, hz2⟩ := hxy
    exact (hQ x y h).ne_of_mem (hull_mono sx hz1) (hull_mono sy hz2) rfl
  -- the generating relation lies in `Q`, hence so does the generated equivalence
  refine fun a b (hab : EqvGen _ a b) => ?_
  induction hab with
  | rel a b h =>
    rcases h with h | ⟨ha, hb⟩
    · exact hPQ h
    · exact Q.trans (hPQ ha) (Q.trans hQxy (Q.symm (hPQ hb)))
  | refl a => exact Q.refl a
  | symm a b _ ih => exact Q.symm ih
  | trans a b c _ _ ih1 ih2 => exact Q.trans ih1 ih2

/-- **Proposition 2, refinement claim.**  Every partition produced by the merging procedure
refines every hull-separated partition. -/
theorem Reach.le {P Q : Setoid ι} (hP : Reach O P) (hQ : HullSep O Q) : P ≤ Q := by
  induction hP with
  | base => exact bot_le
  | step x y _ _ hxy ih => exact merge_le ih hQ hxy

/-- The procedure stops exactly at hull-separated partitions: if `P` is not hull-separated,
a merge is possible. -/
theorem exists_merge_of_not_hullSep {P : Setoid ι} (h : ¬ HullSep O P) :
    ∃ x y, ¬ P x y ∧ (hull O (blk P x) ∩ hull O (blk P y)).Nonempty := by
  simp only [HullSep, not_forall, exists_prop] at h
  obtain ⟨x, y, hxy, hd⟩ := h
  exact ⟨x, y, hxy, not_disjoint_iff_nonempty_inter.1 hd⟩

/-- A merge strictly coarsens the partition, so on a finite index set the procedure stops. -/
theorem lt_merge {P : Setoid ι} {x y : ι} (hxy : ¬ P x y) : P < merge P x y := by
  refine lt_of_le_of_ne (fun a b h => EqvGen.rel _ _ (Or.inl h)) ?_
  intro h
  have : (merge P x y) x y := EqvGen.rel _ _ (Or.inr ⟨P.refl x, P.refl y⟩)
  rw [← h] at this
  exact hxy this

/-- **Proposition 2, uniqueness.**  A terminal output of the procedure (a reachable
hull-separated partition) is the finest hull-separated partition; in particular any two
terminal outputs coincide, whatever the order of the merges. -/
theorem Reach.unique {P P' : Setoid ι} (hP : Reach O P) (hPs : HullSep O P)
    (hP' : Reach O P') (hP's : HullSep O P') : P = P' :=
  le_antisymm (hP.le hP's) (hP'.le hPs)

theorem Reach.isLeast {P : Setoid ι} (hP : Reach O P) (hPs : HullSep O P) :
    IsLeast {Q | HullSep O Q} P :=
  ⟨hPs, fun _ hQ => hP.le hQ⟩

/-- **Proposition 2, termination.**  On a finite index set the merging procedure, started from
the singletons, reaches a hull-separated partition. -/
theorem exists_terminal [Finite ι] : ∃ P, Reach O P ∧ HullSep O P := by
  have : Finite (Setoid ι) :=
    Finite.of_injective (fun P : Setoid ι => (P : ι → ι → Prop)) (fun P Q h => Setoid.ext
      (fun a b => by simpa using congrFun (congrFun h a) b))
  have wf : WellFounded (fun P Q : Setoid ι => Q < P) :=
    Finite.wellFounded_of_trans_of_irrefl _
  suffices ∀ P, Reach O P → ∃ P', Reach O P' ∧ HullSep O P' from this ⊥ Reach.base
  intro P
  induction P using wf.induction with
  | _ P ih =>
    intro hP
    by_cases hs : HullSep O P
    · exact ⟨P, hP, hs⟩
    · obtain ⟨x, y, hxy, hne⟩ := exists_merge_of_not_hullSep hs
      exact ih _ (lt_merge hxy) (Reach.step x y hP hxy hne)

end HullReduction
