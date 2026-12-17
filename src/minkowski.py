# Author: Anh-Dũng Tran
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Anh-Dũng Tran. Released under the MIT License (see LICENSE).
"""Minkowski sum of a polygon with a convex polygon given by its vertices."""
from shapely.geometry import Polygon
from shapely.ops import unary_union
from shapely import affinity


def mink(A, Kpts):
    K = Polygon(Kpts).convex_hull
    parts=[affinity.translate(A, *Kpts[0])]
    c=list(A.exterior.coords)
    for p,q in zip(c[:-1],c[1:]):
        pts=[(p[0]+k[0],p[1]+k[1]) for k in Kpts]+[(q[0]+k[0],q[1]+k[1]) for k in Kpts]
        parts.append(Polygon(pts).convex_hull)
    return unary_union(parts).buffer(0)
