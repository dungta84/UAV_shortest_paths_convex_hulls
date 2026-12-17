# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import json, numpy as np
from pipeline import run_case, RESULTS
out={}
for r in (2.0,3.0,5.0):
    for seed in (1,2):
        reps=[run_case(r,seed,with_full=True)[0] for _ in range(3)]
        g=lambda f: float(np.median([f(c) for c in reps]))
        out[f'{r}_{seed}']=dict(full_b=g(lambda c:c['full']['build_s']),full_q=g(lambda c:c['full']['query_s']),
          conv_b=g(lambda c:c['convex']['build_s']),conv_q=g(lambda c:c['convex']['query_s']),
          hull_pre=g(lambda c:c['t_reduce']+c['hull']['build_s']+c['hull']['aug_s']),aug=g(lambda c:c['hull']['aug_s']),
          hull_b=g(lambda c:c['hull']['build_s']),hull_q=g(lambda c:c['hull']['query_s']),
          spread_conv_q=[round(c['convex']['query_s'],2) for c in reps],spread_hull_q=[round(c['hull']['query_s'],2) for c in reps])
        o=out[f'{r}_{seed}']; sv=(o['conv_q']-o['hull_q'])/300; o['BE']=(o['hull_pre']-o['conv_b'])/sv
        print(r,seed,{k:(round(v,3) if isinstance(v,float) else v) for k,v in o.items()},flush=True)
json.dump(out,open(RESULTS/'timing.json','w'),indent=1)
