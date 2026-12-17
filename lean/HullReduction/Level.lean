/-
  Author: Tran Anh Dung (Trần Anh Dũng)
    Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
    and Industrial University of Ho Chi Minh City, Vietnam
    tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
  Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
-/
/-
  Lemma 6 (distance to a vertical prism) and Proposition 4(i) (planar free space ⊆ level
  free space) of manuscript_cg.tex.

  The map plane is a seminormed group `α` (in the paper `ℝ²`), the vertical axis is `ℝ`,
  and space is the L²-product `WithLp 2 (α × ℝ)`, whose distance is
  `√(|p - p'|² + (z - z')²)`.
-/
import Mathlib.Analysis.Normed.Lp.ProdLp
import Mathlib.Topology.MetricSpace.HausdorffDistance
import Mathlib.Analysis.Normed.Group.Pointwise

open Set Metric Filter Topology Pointwise

namespace HullReduction

section Prism

variable {α β : Type*} [SeminormedAddCommGroup α] [SeminormedAddCommGroup β]

/-- The product set `S × T` inside the L²-product. -/
def prodSet (S : Set α) (T : Set β) : Set (WithLp 2 (α × β)) := {y | y.fst ∈ S ∧ y.snd ∈ T}

/-- **Lemma 6 (general form).**  In the L²-product, the squared distance to a product set is
the sum of the squared distances of the components. -/
theorem infDist_prodSet_sq (x : WithLp 2 (α × β)) {S : Set α} {T : Set β}
    (hS : S.Nonempty) (hT : T.Nonempty) :
    infDist x (prodSet S T) ^ 2 = infDist x.fst S ^ 2 + infDist x.snd T ^ 2 := by
  set i1 := infDist x.fst S
  set i2 := infDist x.snd T
  have hi1 : 0 ≤ i1 := infDist_nonneg
  have hi2 : 0 ≤ i2 := infDist_nonneg
  have hne : (prodSet S T).Nonempty := by
    obtain ⟨s, hs⟩ := hS; obtain ⟨t, ht⟩ := hT
    exact ⟨WithLp.toLp 2 (s, t), by simpa [prodSet] using ⟨hs, ht⟩⟩
  apply le_antisymm
  · -- upper bound: approach `i1` and `i2` from above
    have key : ∀ ε > 0, infDist x (prodSet S T) ^ 2 ≤ (i1 + ε) ^ 2 + (i2 + ε) ^ 2 := by
      intro ε hε
      obtain ⟨s, hs, hds⟩ := (infDist_lt_iff hS).1 (lt_add_of_pos_right i1 hε)
      obtain ⟨t, ht, hdt⟩ := (infDist_lt_iff hT).1 (lt_add_of_pos_right i2 hε)
      have hmem : WithLp.toLp 2 (s, t) ∈ prodSet S T := by simpa [prodSet] using ⟨hs, ht⟩
      have h1 := infDist_le_dist_of_mem (x := x) hmem
      rw [WithLp.prod_dist_eq_of_L2] at h1
      simp only [WithLp.toLp_fst, WithLp.toLp_snd] at h1
      have h0 : 0 ≤ infDist x (prodSet S T) := infDist_nonneg
      calc infDist x (prodSet S T) ^ 2
          ≤ (√(dist x.fst s ^ 2 + dist x.snd t ^ 2)) ^ 2 := by gcongr
        _ = dist x.fst s ^ 2 + dist x.snd t ^ 2 := Real.sq_sqrt (by positivity)
        _ ≤ (i1 + ε) ^ 2 + (i2 + ε) ^ 2 :=
            add_le_add (pow_le_pow_left₀ dist_nonneg hds.le 2) (pow_le_pow_left₀ dist_nonneg hdt.le 2)
    have hlim : Tendsto (fun ε : ℝ => (i1 + ε) ^ 2 + (i2 + ε) ^ 2) (𝓝[>] 0)
        (𝓝 (i1 ^ 2 + i2 ^ 2)) := by
      have : Continuous (fun ε : ℝ => (i1 + ε) ^ 2 + (i2 + ε) ^ 2) := by fun_prop
      simpa using (this.tendsto 0).mono_left nhdsWithin_le_nhds
    exact ge_of_tendsto hlim (eventually_nhdsWithin_of_forall fun ε hε => key ε hε)
  · -- lower bound: every point of the product set is at least this far
    have : √(i1 ^ 2 + i2 ^ 2) ≤ infDist x (prodSet S T) := by
      rw [le_infDist hne]
      intro y hy
      rw [WithLp.prod_dist_eq_of_L2]
      gcongr
      · exact infDist_le_dist_of_mem hy.1
      · exact infDist_le_dist_of_mem hy.2
    calc i1 ^ 2 + i2 ^ 2 = (√(i1 ^ 2 + i2 ^ 2)) ^ 2 := (Real.sq_sqrt (by positivity)).symm
      _ ≤ infDist x (prodSet S T) ^ 2 := by gcongr

/-- Distance from a height `z ≥ 0` to the interval `[0, H]`. -/
theorem infDist_Icc_of_nonneg {z H : ℝ} (hH : 0 ≤ H) (hz : 0 ≤ z) :
    infDist z (Icc 0 H) = max (z - H) 0 := by
  rcases le_or_gt z H with h | h
  · rw [infDist_zero_of_mem (show z ∈ Icc (0 : ℝ) H from ⟨hz, h⟩), max_eq_right (by linarith)]
  · rw [max_eq_left (by linarith)]
    apply le_antisymm
    · calc infDist z (Icc 0 H) ≤ dist z H := infDist_le_dist_of_mem ⟨hH, le_rfl⟩
        _ = z - H := by rw [Real.dist_eq, abs_of_pos (by linarith)]
    · rw [le_infDist (nonempty_Icc.2 hH)]
      intro y hy
      rw [Real.dist_eq, abs_of_nonneg (by linarith [hy.2])]
      linarith [hy.2]

/-- **Lemma 6.**  Squared distance from `(p, z)`, `z ≥ 0`, to the prism `S × [0, H]`. -/
theorem infDist_prism_sq (x : WithLp 2 (α × ℝ)) {S : Set α} {H : ℝ} (hS : S.Nonempty)
    (hH : 0 ≤ H) (hz : 0 ≤ x.snd) :
    infDist x (prodSet S (Icc 0 H)) ^ 2 = infDist x.fst S ^ 2 + max (x.snd - H) 0 ^ 2 := by
  rw [infDist_prodSet_sq x hS (nonempty_Icc.2 hH), infDist_Icc_of_nonneg hH hz]

end Prism

section Level

variable {α : Type*} [SeminormedAddCommGroup α]

/-- **Proposition 4(i), planar step.**  If the ball of radius `r` about `0` lies in `D` and
`p` is not an interior point of `S + D` (the enlarged footprint), then `p` is at distance at
least `r` from every point of `S`.  (In the paper `D = Rᵢ Q_r` is a rotated square.) -/
theorem le_dist_of_not_mem_interior_add {S D : Set α} {p : α} {r : ℝ}
    (hD : ball 0 r ⊆ D) (hp : p ∉ interior (S + D)) : ∀ q ∈ S, r ≤ dist p q := by
  intro q hq
  by_contra hlt
  push Not at hlt
  apply hp
  have hsub : ball q r ⊆ S + D := by
    intro z hz
    refine ⟨q, hq, z - q, hD ?_, add_sub_cancel q z⟩
    rw [mem_ball, dist_zero_right, ← dist_eq_norm]; exact mem_ball.1 hz
  exact interior_maximal hsub isOpen_ball (mem_ball.2 hlt)

/-- **Proposition 4(i).**  A point `p` of the planar free space (not interior to the enlarged
footprint `S + D`, with `ball 0 r ⊆ D`) gives a point `(p, z₀)` at distance at least `r` from
the building `S × [0, H]`, for every height `H ≥ 0` and every altitude `z₀ ≥ 0`. -/
theorem le_infDist_prism {S D : Set α} {r H : ℝ} (x : WithLp 2 (α × ℝ))
    (hS : S.Nonempty) (hH : 0 ≤ H) (hz : 0 ≤ x.snd) (hr : 0 ≤ r)
    (hD : ball 0 r ⊆ D) (hp : x.fst ∉ interior (S + D)) :
    r ≤ infDist x (prodSet S (Icc 0 H)) := by
  have h1 : r ≤ infDist x.fst S :=
    (le_infDist hS).2 (le_dist_of_not_mem_interior_add hD hp)
  have h2 := infDist_prism_sq x hS hH hz
  have h0 : 0 ≤ infDist x (prodSet S (Icc 0 H)) := infDist_nonneg
  nlinarith [sq_nonneg (max (x.snd - H) 0)]

end Level

end HullReduction
