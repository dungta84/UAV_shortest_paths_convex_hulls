# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
"""Benchmark of four graphs on the same free space and the same queries.

  full     : visibility graph on all obstacle vertices, no edge pruning
  convex   : visibility graph on the convex vertices, no edge pruning
  tangent  : tangent graph (Liu and Arimoto 1994): convex vertices, edges that are
             common tangents or boundary edges (tangency rule of Lemma 3(b))
  proposed : tangent graph of the reduced free space F* plus the pocket nodes of
             Algorithms 1-2

The graphs full, tangent and proposed are built and queried by pipeline.run_case;
this script adds the graph `convex`, takes medians of three runs, and counts for
every graph also the nodes that carry at least one edge (Liu and Arimoto count
only tangent points as nodes).

Usage:  python benchmark.py [dataset.json]   (default: the Go Vap data of the paper)
"""
import json, sys, time, numpy as np
import pipeline
from pipeline import run_case, solve, RESULTS
from visgraph import build

def used_nodes(I, J):
    return int(len(np.unique(np.r_[I, J])))

def one_case(r_m, seed, npairs=300):
    out, data = run_case(r_m, seed, npairs=npairs, with_full=True)
    S_, T_, Lfull = data['S'], data['T'], data['L']['full']
    g = build(data['F'], 'convex', False)
    t0 = time.perf_counter()
    Lc = np.array([solve(g['P'], g['I'], g['J'], g['fb'], S_[i], T_[i]) for i in range(npairs)])
    tq = time.perf_counter() - t0
    fa, fb = np.isfinite(Lc), np.isfinite(Lfull)
    out['convex_np'] = dict(nodes=int(len(g['P'])), edges=int(len(g['I'])), build_s=g['t_build'], query_s=tq,
                            same_feasibility=bool((fa == fb).all()),
                            max_abs_diff_m=float(np.max(np.abs(Lc[fa & fb] - Lfull[fa & fb]))))
    for n in ('full', 'convex', 'hull'):
        G = data['G'][n]; out[n]['used_nodes'] = used_nodes(G['I'], G['J'])
    out['convex_np']['used_nodes'] = used_nodes(g['I'], g['J'])
    return out

def bench(radii=(2.0, 3.0, 5.0), seeds=(1, 2), reps=3, npairs=300, tag='govap'):
    rows = []
    for r in radii:
        for seed in seeds:
            runs = [one_case(r, seed, npairs) for _ in range(reps)]
            o = runs[0]; med = lambda f: float(np.median([f(c) for c in runs]))
            row = dict(dataset=tag, r_m=r, seed=seed, npairs=npairs, n_obstacles=o['n_obstacles'],
                       n_vertices=o['n_vertices'], n_clusters=o['n_clusters'], special_queries=o['special_queries'],
                       infeasible=o['infeasible'], median_L_m=o['median_L_m'])
            for key, n in (('full', 'full'), ('convex', 'convex_np'), ('tangent', 'convex'), ('proposed', 'hull')):
                c = o[n]
                row[key] = dict(nodes=c['nodes'], used_nodes=c['used_nodes'], edges=c['edges'],
                                build_s=med(lambda x: x[n]['build_s']),
                                query_ms=1000 * med(lambda x: x[n]['query_s']) / npairs,
                                same_feasibility=all(x[n]['same_feasibility'] for x in runs) if n != 'full' else True,
                                max_abs_diff_m=max(x[n]['max_abs_diff_m'] for x in runs) if n != 'full' else 0.0)
            p = row['proposed']
            p['reduce_s'] = med(lambda x: x['t_reduce']); p['aug_s'] = med(lambda x: x['hull']['aug_s'])
            p['aug_nodes'] = o['hull']['aug_nodes']; p['aug_edges'] = o['hull']['aug_edges']
            p['pre_s'] = med(lambda x: x['t_reduce'] + x['hull']['build_s'] + x['hull']['aug_s'])
            rows.append(row)
            print(json.dumps({k: v for k, v in row.items() if not isinstance(v, dict)}),
                  {k: (row[k]['nodes'], row[k]['used_nodes'], row[k]['edges'], round(row[k]['build_s'], 3),
                       round(row[k]['query_ms'], 2), row[k]['same_feasibility'], round(row[k]['max_abs_diff_m'], 6))
                   for k in ('full', 'convex', 'tangent', 'proposed')}, flush=True)
    return rows

if __name__ == '__main__':
    rows = bench()
    json.dump(rows, open(RESULTS / 'benchmark_govap.json', 'w'), indent=1)
