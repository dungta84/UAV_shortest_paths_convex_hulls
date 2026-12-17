# Lean 4 formalization of parts of the proofs

Machine-checked versions of the statements of the paper (numbering of the computational-geometry version)
that current Mathlib can express. Lean 4.37.0, Mathlib commit `30995d2de8a8f7fcb6811441242d31b02a5edd3a`.
No `sorry`; `#print axioms` lists only `propext`, `Classical.choice`, `Quot.sound`.

| File | Lean theorems | Statement in the manuscript |
|---|---|---|
| `HullReduction/Cluster.lean` | `merge_le`, `Reach.le`, `Reach.unique`, `Reach.isLeast`, `exists_terminal` | Proposition 2 (finest hull-separated clustering), for arbitrary sets in a real vector space |
| `HullReduction/Level.lean` | `infDist_prodSet_sq`, `infDist_prism_sq` | Lemma 6 (distance to a vertical prism) |
| | `le_dist_of_not_mem_interior_add`, `le_infDist_prism` | Proposition 4(i) (planar free space gives admissible level flight) |
| `HullReduction/Excursion.lean` | `excursion_endpoint_mem`, `no_excursion` | Lemma 4(i) |
| | `edist_lt_eVariationOn_of_not_mem_segment` | strict shortening step of Lemma 4(ii) |
| | `shortest_no_excursion_between_same_segment` | Lemma 4(ii) |
| | `shortest_avoids`, `visibility_preserved` | Corollary 1(ii) and (iii), case k <= 1 |

Not formalized (Mathlib has no topology of polygonal regions, no visibility graphs and no
existence theorem for shortest paths among polygons): Lemma 4(iii), Corollary 1(i),
Lemmas 2, 3, 5, Theorems 1-3, Corollaries 2-3, Proposition 3. These were checked by hand.

Lengths of curves are total variations (`eVariationOn`); a path is a map `ℝ → E`, continuous on
`[0,1]`, with finite length; the plane is any strictly convex real normed space; space is the
L²-product `WithLp 2 (plane × ℝ)`.

```
cd lean
lake exe cache get      # prebuilt Mathlib (needs access to the Mathlib cache server)
lake build              # or, inside a Mathlib checkout at the commit above:
                        #   lake env lean HullReduction/Excursion.lean
```
