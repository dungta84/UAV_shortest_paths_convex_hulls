/-
  Author: Tran Anh Dung (Trần Anh Dũng)
    Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
    and Industrial University of Ho Chi Minh City, Vietnam
    tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
  Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
-/
/-
  Excursion lemma (Lemma 4 of manuscript_cg.tex), parts (i) and (ii), and the
  strict shortening step used in (ii) and (iii).

  Setting.  `E` is a strictly convex real normed space (the Euclidean plane is one).
  A path is a map `γ : ℝ → E` that is continuous on `[0,1]` and has finite length
  `eVariationOn γ (Icc 0 1)` (the length of a curve is its total variation).
  `F` is the free space, `W ⊆ F` the part to be removed, `F' = F \ W`.
-/
import Mathlib.Analysis.Convex.StrictConvexBetween
import Mathlib.Topology.EMetricSpace.BoundedVariation
import Mathlib.Topology.Connected.Clopen
import Mathlib.Topology.Order.IntermediateValue

open Set Metric ENNReal

namespace HullReduction

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-! ### Part (i): end points of an excursion lie in `cl W ∩ F'` -/

/-- **Lemma 4(i), first claim.**  If `t ∈ [0,1]` is a limit of parameters at which `γ` lies
in `W`, but `γ t ∉ W` (so `t` is an end point `aᵢ` or `bᵢ` of a component of `γ⁻¹(W)`),
then `γ t ∈ cl W ∩ F'`. -/
theorem excursion_endpoint_mem {F W : Set E} {γ : ℝ → E} {t : ℝ}
    (hγ : ContinuousOn γ (Icc 0 1)) (hF : MapsTo γ (Icc 0 1) F) (ht : t ∈ Icc (0 : ℝ) 1)
    (hcl : t ∈ closure {s | s ∈ Icc (0 : ℝ) 1 ∧ γ s ∈ W}) (hnot : γ t ∉ W) :
    γ t ∈ closure W ∩ (F \ W) := by
  refine ⟨?_, hF ht, hnot⟩
  have hc : ContinuousWithinAt γ {s | s ∈ Icc (0 : ℝ) 1 ∧ γ s ∈ W} t :=
    (hγ t ht).mono (fun s hs => hs.1)
  exact hc.mem_closure hcl (fun s hs => hs.2)

/-- **Lemma 4(i), case `k = 0`.**  If `cl W ∩ F' = ∅`, a path in `F` that starts in `F'`
never meets `W`.  (The manuscript states this for paths whose end points lie in `F'`;
only the start point is needed.) -/
theorem no_excursion {F W : Set E} {γ : ℝ → E}
    (hFc : IsClosed F) (hW : W ⊆ F) (hF'c : IsClosed (F \ W))
    (hγ : ContinuousOn γ (Icc 0 1)) (hF : MapsTo γ (Icc 0 1) F)
    (h0 : γ 0 ∉ W) (hk : closure W ∩ (F \ W) = ∅) :
    ∀ s ∈ Icc (0 : ℝ) 1, γ s ∉ W := by
  -- `W` is closed: its closure lies in `F` and misses `F \ W`.
  have hWc : IsClosed W := by
    refine closure_subset_iff_isClosed.1 (fun x hx => ?_)
    by_contra hxW
    have hxF : x ∈ F := closure_minimal hW hFc hx
    have : x ∈ closure W ∩ (F \ W) := ⟨hx, hxF, hxW⟩
    simp [hk] at this
  have hpre : IsPreconnected (γ '' Icc 0 1) := isPreconnected_Icc.image γ hγ
  have hcover : γ '' Icc 0 1 ⊆ (F \ W) ∪ W := by
    rintro _ ⟨s, hs, rfl⟩
    by_cases h : γ s ∈ W
    · exact Or.inr h
    · exact Or.inl ⟨hF hs, h⟩
  have hdisj : γ '' Icc 0 1 ∩ ((F \ W) ∩ W) = ∅ := by
    ext x; simp only [mem_inter_iff, mem_sdiff, mem_empty_iff_false, iff_false]
    tauto
  rcases isPreconnected_iff_subset_of_disjoint_closed.1 hpre (F \ W) W hF'c hWc hcover hdisj
    with h | h
  · intro s hs hsW
    exact (h ⟨s, hs, rfl⟩).2 hsW
  · exact absurd (h ⟨0, ⟨le_rfl, zero_le_one⟩, rfl⟩) h0

/-! ### The strict shortening step -/

variable [StrictConvexSpace ℝ E]

/-- The length of `γ` on `[a,b]` is at least `|γ a - γ t| + |γ t - γ b|` for `t ∈ [a,b]`. -/
theorem edist_add_edist_le_eVariationOn (γ : ℝ → E) {a b t : ℝ} (hat : a ≤ t) (htb : t ≤ b) :
    edist (γ a) (γ t) + edist (γ t) (γ b) ≤ eVariationOn γ (Icc a b) := by
  have h := eVariationOn.Icc_add_Icc γ (s := univ) hat htb (mem_univ t)
  simp only [univ_inter] at h
  rw [← h]
  gcongr
  · exact eVariationOn.edist_le γ (left_mem_Icc.2 hat) (right_mem_Icc.2 hat)
  · exact eVariationOn.edist_le γ (left_mem_Icc.2 htb) (right_mem_Icc.2 htb)

/-- **Strict shortening.**  If the curve `γ|[a,b]` passes through a point that is not on the
segment `[γ a, γ b]`, then its length is strictly larger than `|γ a - γ b|`.

This is the fact used in Lemma 4(ii) of the manuscript.  The manuscript justifies it by
"equality holds only if `γ([a,b])` is the segment itself", which is stated without proof;
here it follows from the equality case of the triangle inequality in a strictly convex space
(`dist_add_dist_eq_iff`), so no description of the equality case is needed. -/
theorem edist_lt_eVariationOn_of_not_mem_segment {γ : ℝ → E} {a b t : ℝ}
    (hat : a ≤ t) (htb : t ≤ b) (hseg : γ t ∉ segment ℝ (γ a) (γ b)) :
    edist (γ a) (γ b) < eVariationOn γ (Icc a b) := by
  refine lt_of_lt_of_le ?_ (edist_add_edist_le_eVariationOn γ hat htb)
  have hlt : dist (γ a) (γ b) < dist (γ a) (γ t) + dist (γ t) (γ b) := by
    rcases (dist_triangle (γ a) (γ t) (γ b)).lt_or_eq with h | h
    · exact h
    · exact absurd (mem_segment_iff_wbtw.2 (dist_add_dist_eq_iff.1 h.symm)) hseg
  rw [edist_dist, edist_dist, edist_dist, ← ENNReal.ofReal_add dist_nonneg dist_nonneg]
  exact (ENNReal.ofReal_lt_ofReal_iff (dist_nonneg.trans_lt hlt)).2 hlt

/-! ### Replacing one excursion by a segment -/

/-- The path that agrees with `γ` outside `(a,b)` and runs along `[γ a, γ b]` on `[a,b]`. -/
noncomputable def replaceBySegment (γ : ℝ → E) (a b : ℝ) : ℝ → E := fun s =>
  if s ∈ Ioo a b then AffineMap.lineMap (γ a) (γ b) ((s - a) / (b - a)) else γ s

theorem replaceBySegment_eqOn_Icc (γ : ℝ → E) {a b : ℝ} (hab : a < b) :
    EqOn (replaceBySegment γ a b) (fun s => AffineMap.lineMap (γ a) (γ b) ((s - a) / (b - a)))
      (Icc a b) := by
  intro s hs
  simp only [replaceBySegment]
  split_ifs with h
  · rfl
  · rcases eq_or_lt_of_le hs.1 with rfl | h1
    · simp
    rcases eq_or_lt_of_le hs.2 with rfl | h2
    · simp [div_self (sub_ne_zero.2 hab.ne')]
    · exact absurd ⟨h1, h2⟩ h

theorem replaceBySegment_eqOn_compl (γ : ℝ → E) (a b : ℝ) {s : Set ℝ} (hs : Disjoint s (Ioo a b)) :
    EqOn (replaceBySegment γ a b) γ s := by
  intro x hx
  simp only [replaceBySegment, if_neg (disjoint_left.1 hs hx)]

/-- The length of the segment piece is at most `|γ a - γ b|`. -/
theorem eVariationOn_replaceBySegment_Icc_le (γ : ℝ → E) {a b : ℝ} (hab : a < b) :
    eVariationOn (replaceBySegment γ a b) (Icc a b) ≤ edist (γ a) (γ b) := by
  rw [eVariationOn.eq_of_eqOn (replaceBySegment_eqOn_Icc γ hab)]
  set φ : ℝ → ℝ := fun s => (s - a) / (b - a)
  have hφ : MonotoneOn φ (Icc a b) := fun x _ y _ hxy => by
    simp only [φ]; gcongr
  have hL : LipschitzWith (nnDist (γ a) (γ b)) (AffineMap.lineMap (γ a) (γ b) : ℝ → E) :=
    LipschitzWith.of_dist_le_mul fun x y => by
      rw [dist_lineMap_lineMap, mul_comm, coe_nnDist]
  have h1 := (hL.lipschitzOnWith (s := univ)).comp_eVariationOn_le (g := φ) (s := Icc a b)
    (mapsTo_univ _ _)
  have h2 : eVariationOn φ (Icc a b) = ENNReal.ofReal (φ b - φ a) := by
    have := hφ.eVariationOn_eq (left_mem_Icc.2 hab.le) (right_mem_Icc.2 hab.le)
    simpa only [inter_self] using this
  have hφab : φ b - φ a = 1 := by
    simp only [φ, sub_self, zero_div, sub_zero, div_self (sub_ne_zero.2 hab.ne')]
  calc eVariationOn ((AffineMap.lineMap (γ a) (γ b) : ℝ → E) ∘ φ) (Icc a b)
      ≤ (nnDist (γ a) (γ b) : ℝ≥0∞) * eVariationOn φ (Icc a b) := h1
    _ = edist (γ a) (γ b) := by rw [h2, hφab, ENNReal.ofReal_one, mul_one, eDist_nnDist]

/-- The replaced map is again continuous on `[0,1]`. -/
theorem continuousOn_replaceBySegment {γ : ℝ → E} {a b : ℝ} (h0a : 0 ≤ a) (hab : a < b)
    (hb1 : b ≤ 1) (hγ : ContinuousOn γ (Icc 0 1)) :
    ContinuousOn (replaceBySegment γ a b) (Icc 0 1) := by
  have hseg : ContinuousOn (replaceBySegment γ a b) (Icc a b) := by
    refine ContinuousOn.congr ?_ (replaceBySegment_eqOn_Icc γ hab)
    exact ((AffineMap.lineMap_continuous (R := ℝ)).comp
      ((continuous_id.sub continuous_const).div_const _)).continuousOn
  have hleft : ContinuousOn (replaceBySegment γ a b) (Icc 0 a) := by
    refine ContinuousOn.congr (hγ.mono (Icc_subset_Icc le_rfl (hab.le.trans hb1))) ?_
    exact replaceBySegment_eqOn_compl γ a b
      (disjoint_left.2 fun x hx hx' => (not_lt.2 hx.2) hx'.1)
  have hright : ContinuousOn (replaceBySegment γ a b) (Icc b 1) := by
    refine ContinuousOn.congr (hγ.mono (Icc_subset_Icc (h0a.trans hab.le) le_rfl)) ?_
    exact replaceBySegment_eqOn_compl γ a b
      (disjoint_left.2 fun x hx hx' => (not_lt.2 hx.1) hx'.2)
  have hU : Icc (0 : ℝ) 1 = (Icc 0 a ∪ Icc a b) ∪ Icc b 1 := by
    rw [Icc_union_Icc_eq_Icc h0a hab.le, Icc_union_Icc_eq_Icc (h0a.trans hab.le) hb1]
  rw [hU]
  exact (hleft.union_of_isClosed hseg isClosed_Icc isClosed_Icc).union_of_isClosed hright
    (isClosed_Icc.union isClosed_Icc) isClosed_Icc

/-- Replacing the excursion on `(a,b)` by the segment strictly shortens a path of finite
length whenever some `γ t`, `t ∈ (a,b)`, lies off the segment `[γ a, γ b]`. -/
theorem eVariationOn_replaceBySegment_lt {γ : ℝ → E} {a b t : ℝ} (h0a : 0 ≤ a) (hab : a < b)
    (hb1 : b ≤ 1) (hfin : eVariationOn γ (Icc 0 1) ≠ ⊤) (hat : a ≤ t) (htb : t ≤ b)
    (hseg : γ t ∉ segment ℝ (γ a) (γ b)) :
    eVariationOn (replaceBySegment γ a b) (Icc 0 1) < eVariationOn γ (Icc 0 1) := by
  set γ' := replaceBySegment γ a b
  have split : ∀ f : ℝ → E, eVariationOn f (Icc 0 1) =
      eVariationOn f (Icc 0 a) + eVariationOn f (Icc a b) + eVariationOn f (Icc b 1) := by
    intro f
    have h1 := eVariationOn.Icc_add_Icc f (s := univ) h0a hab.le (mem_univ a)
    have h2 := eVariationOn.Icc_add_Icc f (s := univ) (h0a.trans hab.le) hb1 (mem_univ b)
    simp only [univ_inter] at h1 h2
    rw [← h2, ← h1]
  have hL : eVariationOn γ' (Icc 0 a) = eVariationOn γ (Icc 0 a) :=
    eVariationOn.eq_of_eqOn (replaceBySegment_eqOn_compl γ a b
      (disjoint_left.2 fun x hx hx' => (not_lt.2 hx.2) hx'.1))
  have hR : eVariationOn γ' (Icc b 1) = eVariationOn γ (Icc b 1) :=
    eVariationOn.eq_of_eqOn (replaceBySegment_eqOn_compl γ a b
      (disjoint_left.2 fun x hx hx' => (not_lt.2 hx.1) hx'.2))
  have hM : eVariationOn γ' (Icc a b) < eVariationOn γ (Icc a b) :=
    (eVariationOn_replaceBySegment_Icc_le γ hab).trans_lt
      (edist_lt_eVariationOn_of_not_mem_segment hat htb hseg)
  have hfinL : eVariationOn γ (Icc 0 a) ≠ ⊤ :=
    ne_top_of_le_ne_top hfin (eVariationOn.mono γ (Icc_subset_Icc le_rfl (hab.le.trans hb1)))
  have hfinR : eVariationOn γ (Icc b 1) ≠ ⊤ :=
    ne_top_of_le_ne_top hfin (eVariationOn.mono γ (Icc_subset_Icc (h0a.trans hab.le) le_rfl))
  rw [split γ', split γ, hL, hR]
  exact ENNReal.add_lt_add_right hfinR (ENNReal.add_lt_add_left hfinL hM)

/-! ### Part (ii) -/

/-- A path in `F` from `x` to `y`: continuous on `[0,1]`, finite length, values in `F`. -/
structure IsPathIn (F : Set E) (x y : E) (γ : ℝ → E) : Prop where
  cont : ContinuousOn γ (Icc 0 1)
  maps : MapsTo γ (Icc 0 1) F
  fin : eVariationOn γ (Icc 0 1) ≠ ⊤
  start : γ 0 = x
  stop : γ 1 = y

/-- A shortest path in `F`: no path in `F` with the same end points is shorter. -/
def IsShortestIn (F : Set E) (x y : E) (γ : ℝ → E) : Prop :=
  IsPathIn F x y γ ∧ ∀ δ, IsPathIn F x y δ → eVariationOn γ (Icc 0 1) ≤ eVariationOn δ (Icc 0 1)

/-- **Lemma 4(ii).**  Let `γ` be a shortest path in `F`, let `(a,b) ⊆ [0,1]` be a nonempty
interval on which `γ` lies in `W`, and suppose `γ a` and `γ b` lie in a convex set `g`
contained in `F \ W` (in the manuscript `g` is a closed segment `gₗ`).  This is impossible. -/
theorem shortest_no_excursion_between_same_segment {F W g : Set E} {x y : E} {γ : ℝ → E}
    {a b : ℝ} (hγ : IsShortestIn F x y γ) (h0a : 0 ≤ a) (hab : a < b) (hb1 : b ≤ 1)
    (hW : ∀ s ∈ Ioo a b, γ s ∈ W) (hg : Convex ℝ g) (hgF : g ⊆ F \ W)
    (ha : γ a ∈ g) (hb : γ b ∈ g) : False := by
  obtain ⟨hp, hmin⟩ := hγ
  set γ' := replaceBySegment γ a b
  -- the midpoint of `(a,b)` is mapped into `W`, hence off the segment
  set t := (a + b) / 2
  have hat : a < t := by simp only [t]; linarith
  have htb : t < b := by simp only [t]; linarith
  have hsegF : segment ℝ (γ a) (γ b) ⊆ F \ W := (hg.segment_subset ha hb).trans hgF
  have hoff : γ t ∉ segment ℝ (γ a) (γ b) := fun h => (hsegF h).2 (hW t ⟨hat, htb⟩)
  have hlt := eVariationOn_replaceBySegment_lt h0a hab hb1 hp.fin hat.le htb.le hoff
  -- `γ'` is a path in `F` with the same end points
  have hp' : IsPathIn F x y γ' := by
    refine ⟨continuousOn_replaceBySegment h0a hab hb1 hp.cont, ?_, ?_, ?_, ?_⟩
    · intro s hs
      by_cases h : s ∈ Ioo a b
      · have hmem : γ' s ∈ segment ℝ (γ a) (γ b) := by
          simp only [γ', replaceBySegment, if_pos h]
          rw [segment_eq_image_lineMap]
          refine ⟨(s - a) / (b - a), ⟨?_, ?_⟩, rfl⟩
          · exact div_nonneg (by linarith [h.1]) (by linarith)
          · exact (div_le_one (by linarith)).2 (by linarith [h.2])
        exact (hsegF hmem).1
      · simp only [γ', replaceBySegment, if_neg h]; exact hp.maps hs
    · exact ne_top_of_lt hlt
    · have : (0 : ℝ) ∉ Ioo a b := fun h => absurd h.1 (not_lt.2 h0a)
      simp only [γ', replaceBySegment, if_neg this]; exact hp.start
    · have : (1 : ℝ) ∉ Ioo a b := fun h => absurd h.2 (not_lt.2 hb1)
      simp only [γ', replaceBySegment, if_neg this]; exact hp.stop
  exact absurd (hmin γ' hp') (not_le.2 hlt)

/-! ### Corollary 1(ii) and (iii) for `k ≤ 1` -/

/-- **Corollary 1(ii) (`k ≤ 1`).**  Let `F' = F \ W` be closed and let `g` be a convex subset of
`F'` with `cl W ∩ F' ⊆ g` (`g` is the segment `g₁`; for `k = 0` take `g = ∅`).  Then a
shortest path in `F` between two points of `F'` never enters `W`.

Around a parameter `t₀` with `γ t₀ ∈ W` we take the component `(a,b)` of `γ⁻¹(W)` that
contains it; Lemma 4(i) puts `γ a` and `γ b` into `cl W ∩ F' ⊆ g`, and Lemma 4(ii) excludes
this. -/
theorem shortest_avoids {F W g : Set E} {x y : E} {γ : ℝ → E}
    (hF'c : IsClosed (F \ W)) (hg : Convex ℝ g) (hgF : g ⊆ F \ W)
    (hcl : closure W ∩ (F \ W) ⊆ g) (hx : x ∉ W) (hy : y ∉ W)
    (hγ : IsShortestIn F x y γ) : ∀ t ∈ Icc (0 : ℝ) 1, γ t ∉ W := by
  intro t0 ht0 hW0
  have hp := hγ.1
  set A : Set ℝ := Icc 0 1 ∩ γ ⁻¹' (F \ W) with hAdef
  have hAc : IsClosed A := hp.cont.preimage_isClosed_of_isClosed isClosed_Icc hF'c
  have hmemA : ∀ s ∈ Icc (0 : ℝ) 1, γ s ∉ W → s ∈ A := fun s hs h => ⟨hs, hp.maps hs, h⟩
  have h0A : (0 : ℝ) ∈ A := hmemA 0 ⟨le_rfl, zero_le_one⟩ (by rw [hp.start]; exact hx)
  have h1A : (1 : ℝ) ∈ A := hmemA 1 ⟨zero_le_one, le_rfl⟩ (by rw [hp.stop]; exact hy)
  -- left end point
  set L := A ∩ Icc 0 t0
  have haL : sSup L ∈ L :=
    (hAc.inter isClosed_Icc).csSup_mem ⟨0, h0A, le_rfl, ht0.1⟩ ⟨t0, fun s hs => hs.2.2⟩
  set a := sSup L
  have hat0 : a < t0 := by
    refine lt_of_le_of_ne haL.2.2 (fun h => haL.1.2.2 ?_)
    rw [h]; exact hW0
  -- right end point
  set R := A ∩ Icc t0 1
  have hbR : sInf R ∈ R :=
    (hAc.inter isClosed_Icc).csInf_mem ⟨1, h1A, ht0.2, le_rfl⟩ ⟨t0, fun s hs => hs.2.1⟩
  set b := sInf R
  have ht0b : t0 < b := by
    refine lt_of_le_of_ne hbR.2.1 (fun h => hbR.1.2.2 ?_)
    rw [← h]; exact hW0
  have hab : a < b := hat0.trans ht0b
  have h0a : 0 ≤ a := haL.1.1.1
  have hb1 : b ≤ 1 := hbR.1.1.2
  -- `γ` maps `(a,b)` into `W`
  have hWab : ∀ s ∈ Ioo a b, γ s ∈ W := by
    intro s hs
    by_contra hsW
    have hs01 : s ∈ Icc (0 : ℝ) 1 := ⟨h0a.trans hs.1.le, hs.2.le.trans hb1⟩
    have hsA := hmemA s hs01 hsW
    rcases le_total s t0 with h | h
    · have hbdd : BddAbove L := ⟨t0, fun u hu => hu.2.2⟩
      exact absurd (le_csSup hbdd (show s ∈ L from ⟨hsA, hs01.1, h⟩)) (not_le.2 hs.1)
    · have hbdd : BddBelow R := ⟨t0, fun u hu => hu.2.1⟩
      exact absurd (csInf_le hbdd (show s ∈ R from ⟨hsA, h, hs01.2⟩)) (not_le.2 hs.2)
  -- the end points lie in `cl W ∩ F' ⊆ g` (Lemma 4(i))
  have hsub : Ioo a b ⊆ {s | s ∈ Icc (0 : ℝ) 1 ∧ γ s ∈ W} := fun s hs =>
    ⟨⟨h0a.trans hs.1.le, hs.2.le.trans hb1⟩, hWab s hs⟩
  have hga : γ a ∈ g := hcl <| excursion_endpoint_mem hp.cont hp.maps haL.1.1
    (closure_mono hsub (by rw [closure_Ioo hab.ne]; exact left_mem_Icc.2 hab.le)) haL.1.2.2
  have hgb : γ b ∈ g := hcl <| excursion_endpoint_mem hp.cont hp.maps hbR.1.1
    (closure_mono hsub (by rw [closure_Ioo hab.ne]; exact right_mem_Icc.2 hab.le)) hbR.1.2.2
  exact shortest_no_excursion_between_same_segment hγ h0a hab hb1 hWab hg hgF hga hgb

/-- The length of the straight path `s ↦ p + s (q - p)` on `[0,1]` is at most `|p - q|`. -/
theorem eVariationOn_lineMap_le (p q : E) :
    eVariationOn (fun s : ℝ => AffineMap.lineMap p q s) (Icc 0 1) ≤ edist p q := by
  have hL : LipschitzWith (nnDist p q) (AffineMap.lineMap p q : ℝ → E) :=
    LipschitzWith.of_dist_le_mul fun x y => by
      rw [dist_lineMap_lineMap, mul_comm, coe_nnDist]
  have h1 := (hL.lipschitzOnWith (s := univ)).comp_eVariationOn_le (g := id) (s := Icc 0 1)
    (mapsTo_univ _ _)
  have h2 : eVariationOn (id : ℝ → ℝ) (Icc 0 1) = ENNReal.ofReal (1 - 0) := by
    have := (monotoneOn_id (s := Icc (0 : ℝ) 1)).eVariationOn_eq (left_mem_Icc.2 zero_le_one)
      (right_mem_Icc.2 zero_le_one)
    simpa only [inter_self, id] using this
  calc eVariationOn (fun s : ℝ => AffineMap.lineMap p q s) (Icc 0 1)
      = eVariationOn ((AffineMap.lineMap p q : ℝ → E) ∘ id) (Icc 0 1) := rfl
    _ ≤ (nnDist p q : ℝ≥0∞) * eVariationOn (id : ℝ → ℝ) (Icc 0 1) := h1
    _ = edist p q := by rw [h2, sub_zero, ENNReal.ofReal_one, mul_one, eDist_nnDist]

/-- A segment contained in `F` is a shortest path in `F`. -/
theorem segment_isShortestIn {F : Set E} {p q : E} (h : segment ℝ p q ⊆ F) :
    IsShortestIn F p q (fun s => AffineMap.lineMap p q s) := by
  refine ⟨⟨?_, ?_, ?_, ?_, ?_⟩, ?_⟩
  · exact (AffineMap.lineMap_continuous (R := ℝ)).continuousOn
  · intro s hs
    exact h (by rw [segment_eq_image_lineMap]; exact ⟨s, hs, rfl⟩)
  · exact ne_top_of_le_ne_top (edist_ne_top p q) (eVariationOn_lineMap_le p q)
  · simp
  · simp
  · intro δ hδ
    calc eVariationOn (fun s : ℝ => AffineMap.lineMap p q s) (Icc 0 1) ≤ edist p q :=
          eVariationOn_lineMap_le p q
      _ = edist (δ 0) (δ 1) := by rw [hδ.start, hδ.stop]
      _ ≤ eVariationOn δ (Icc 0 1) :=
          eVariationOn.edist_le δ (left_mem_Icc.2 zero_le_one) (right_mem_Icc.2 zero_le_one)

/-- **Corollary 1(iii) (`k ≤ 1`): visibility is preserved.**  If `p, q ∈ F'` and the segment
`[p,q]` lies in `F`, then it lies in `F'`; that is, `V_{F'}(p) = V_F(p) ∩ F'`. -/
theorem visibility_preserved {F W g : Set E} {p q : E}
    (hF'c : IsClosed (F \ W)) (hg : Convex ℝ g) (hgF : g ⊆ F \ W)
    (hcl : closure W ∩ (F \ W) ⊆ g) (hp : p ∈ F \ W) (hq : q ∈ F \ W)
    (hseg : segment ℝ p q ⊆ F) : segment ℝ p q ⊆ F \ W := by
  intro z hz
  rw [segment_eq_image_lineMap] at hz
  obtain ⟨s, hs, rfl⟩ := hz
  have hS := segment_isShortestIn hseg
  refine ⟨hS.1.maps hs, ?_⟩
  exact shortest_avoids hF'c hg hgF hcl hp.2 hq.2 hS s hs

end HullReduction
