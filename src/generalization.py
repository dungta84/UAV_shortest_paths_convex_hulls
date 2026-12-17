# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
"""Generalization study: the benchmark of benchmark.py on several data sets.

  python generalization.py govap q1 thuduc ...     (data/building_outlines_<name>.json must exist)

Writes results/generalization.json. One run per case (no medians) to keep the full
visibility graph affordable on the larger data sets.
"""
import json, sys, numpy as np
import pipeline, benchmark
from pipeline import RESULTS, ROOT

def study(names, radii=(2.0, 3.0, 5.0), seed=1, npairs=300):
    rows = []
    for name in names:
        path = ROOT / 'data' / f'building_outlines_{name}.json'
        nb = pipeline.use_dataset(path)
        for r in radii:
            o = benchmark.one_case(r, seed, npairs)
            row = dict(dataset=name, buildings=nb, r_m=r, obstacles=o['n_obstacles'], vertices=o['n_vertices'],
                       clusters=o['n_clusters'], max_cluster=o['max_cluster'], pockets=o['regions'],
                       filled_area_m2=o['filled_area_m2'], kept_area_m2=o['through_area_m2'],
                       special_queries=o['special_queries'], infeasible=o['infeasible'])
            for key, n in (('full', 'full'), ('convex', 'convex_np'), ('tangent', 'convex'), ('proposed', 'hull')):
                c = o[n]
                row[key] = dict(nodes=c['nodes'], used_nodes=c['used_nodes'], edges=c['edges'], build_s=c['build_s'],
                                query_ms=1000 * c['query_s'] / npairs, same_feasibility=c.get('same_feasibility', True),
                                max_abs_diff_m=c.get('max_abs_diff_m', 0.0) if n != 'full' else 0.0)
            row['proposed']['pre_s'] = o['t_reduce'] + o['hull']['build_s'] + o['hull']['aug_s']
            t, p = row['tangent'], row['proposed']
            row['node_red_pct'] = 100 * (1 - p['nodes'] / t['nodes']); row['edge_red_pct'] = 100 * (1 - p['edges'] / t['edges'])
            row['query_speedup'] = t['query_ms'] / p['query_ms']
            rows.append(row)
            print(name, r, nb, o['n_obstacles'], o['n_clusters'], o['regions'],
                  'T', (t['nodes'], t['edges']), 'P', (p['nodes'], p['edges']),
                  'red %.1f/%.1f' % (row['node_red_pct'], row['edge_red_pct']), 'speed %.2f' % row['query_speedup'],
                  'exact', all(row[k]['same_feasibility'] for k in ('convex', 'tangent', 'proposed')),
                  max(row[k]['max_abs_diff_m'] for k in ('convex', 'tangent', 'proposed')), flush=True)
    return rows

if __name__ == '__main__':
    rows = study(sys.argv[1:])
    json.dump(rows, open(RESULTS / 'generalization.json', 'w'), indent=1)
