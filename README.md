# UAV shortest paths among buildings: exact visibility-graph reduction with convex hulls

Code and data for the papers

* **Convex hulls and exact visibility-graph reduction for Euclidean shortest paths among polygonal obstacles, with an application to UAV flight among buildings** (computational-geometry version), and
* **Shortest path planning for UAVs in urban environments by reducing obstacles with convex hulls**
  (Vietnamese title: *Lập đường bay ngắn nhất cho UAV trong môi trường đô thị thông qua rút gọn chướng ngại vật bằng bao lồi*).

Author: Trần Anh Dũng (Tran Anh Dung), Institute of Mathematical and Computational Sciences (IMACS) and Faculty of Applied Science, Ho Chi Minh City University of Technology (HCMUT); Vietnam National University Ho Chi Minh City; Industrial University of Ho Chi Minh City (IUH).
E-mail: tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn

A UAV that flies at a fixed altitude among buildings plans its route on the visibility graph of the enlarged building footprints. Replacing each footprint by its convex hull makes this graph smaller, but the hulls of neighbouring buildings overlap and can close an alley. The papers group the obstacles into clusters with pairwise disjoint hulls, split the gaps inside each cluster hull into pockets, and prove that every pocket whose gates lie on one hull edge can be filled without changing any shortest-path distance or visibility relation between points outside the filled pockets. Queries that start or end inside a filled pocket are answered with the vertices of that pocket.

## Repository layout

```
src/             planner and experiments
  minkowski.py       Minkowski sum used for the safety margin
  visgraph.py        visibility-graph construction (with the tangency rule) and Dijkstra queries
  pipeline.py        clustering, pockets and gates, hull reduction, experiments on the Go Vap district
  timing.py          running times of the VNU-HCM version
  benchmark.py       full visibility graph / convex-vertex graph / tangent graph / hull-reduced graph
  osm_dataset.py     building footprints from OpenStreetMap
  generalization.py  the benchmark on several urban areas
  stress_random.py   randomized check on 400 random scenes
  stress_u_pillar.py targeted check on 150 scenes with U-shaped buildings and pillars
figures/         scripts for the figures
video/           scripts for Supplementary Video S1
data/            building outlines (JSON) of the four test areas
results/         outputs used in the papers
lean/            Lean 4 / Mathlib formalization of part of the proofs (see lean/README.md)
supplementary/   Video S1
```

## Requirements

Python 3.13 with the packages in `requirements.txt`. The outputs in `results/` were produced with Shapely 2.2.0 (GEOS 3.14.1), NumPy 2.5.3, SciPy 1.18.1 and Matplotlib 3.11.2. The video needs `ffmpeg` on the path.

## Reproducing the results

```
pip install -r requirements.txt
cd src
python pipeline.py          # graph sizes and exactness check: 3 margins x 2 query sets x 300 queries
python timing.py            # running times (depend on the machine)
python benchmark.py         # four graphs on the Go Vap data, writes results/benchmark_govap.json
python stress_random.py     # 400 random scenes, 8000 queries
python stress_u_pillar.py   # 150 U-shaped scenes, 3000 queries
python osm_dataset.py unpack ../data/osm_q1_benthanh.txt   # OpenStreetMap data used in the paper (16 Dec 2026)
python osm_dataset.py unpack ../data/osm_thuduc.txt
python osm_dataset.py build q1_benthanh      # likewise td_linhtrung, td_thaodien
python generalization.py govap q1_benthanh td_linhtrung td_thaodien   # writes results/generalization.json
```

`pipeline.py` writes `results/cases.json` and `results/case_r3.pkl`. Graph sizes and the agreement with the full visibility graph do not depend on the machine; running times do. The stress scripts take the number of scenes as an optional argument (for example `python stress_random.py 10` for a quick test). `osm_dataset.py fetch NAME S W N E` downloads footprints for another box through the Overpass API.

Figures (outputs go to the current folder unless stated):

```
cd figures
python fig_flight_level.py  # buildings as prisms, flight level and projection
python figs_defs.py         # figures for the definitions
python figs_results.py      # figures for the propositions, lemmas and theorems
python figs_city.py         # Go Vap district (outlines only); needs results/case_r3.pkl, writes figures/out/
python figs_city.py cg      # the same with the labels of the computational-geometry version
python fig_graphs3.py       # full visibility graph, tangent graph and hull-reduced graph on one area
python fig_datasets.py      # hull reduction on the three OpenStreetMap areas
```

Video S1:

```
cd video
python prep.py              # selects the query and stores the scene in prep.pkl
python render.py video      # renders the scenes and joins them with ffmpeg
```

## Data

* `data/building_outlines_govap.json`: 51 building outlines of a residential district in Go Vap, Ho Chi Minh City, in image-pixel coordinates (0.746 m per pixel), with the angle of each outline's dominant edge, which defines the square used for the safety margin. The outlines were digitised from a satellite image by segmentation and manual correction. The image itself is not included; all figures show the outlines only.
* `data/building_outlines_q1_benthanh.json`, `building_outlines_td_linhtrung.json`, `building_outlines_td_thaodien.json`: building footprints from OpenStreetMap for boxes of 0.0045° × 0.0046° centred at (10.7725, 106.6980), (10.8700, 106.7750) and (10.8030, 106.7350), downloaded on 16 December 2026 through the OpenStreetMap API; `osm_*.txt` and `osm_*_raw.json` are the downloaded data. OpenStreetMap data © OpenStreetMap contributors, available under the Open Database License (ODbL).

## Licence

The code is released under the MIT License (see `LICENSE`). The OpenStreetMap-derived data remain under the ODbL.
