# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
"""Building footprints from OpenStreetMap for the generalization study.

  python osm_dataset.py fetch  NAME  SOUTH WEST NORTH EAST   # download (needs access to overpass-api.de)
  python osm_dataset.py unpack FILE.txt                     # compact text saved from the browser (see unpack)
  python osm_dataset.py build  NAME                          # convert data/osm_NAME_raw.json -> data/building_outlines_NAME.json

The output has the format of data/building_outlines_govap.json, so pipeline.py runs on it unchanged.
Coordinates are a local equirectangular projection around the centre of the box, expressed in
the units of the Go Vap data (metres_per_unit = 50/67), so that the tolerances of the pipeline
(grid 0.01, buffer 0.02, ...) have the same size in metres for every data set.
Heights (tag `height`, or `building:levels` x 3 m) are recorded when present; the planar
experiments do not use them (Section 5 of the paper).
"""
import json, math, sys, urllib.request, urllib.parse
from pathlib import Path
import numpy as np, shapely
from shapely.geometry import Polygon, LineString, box, mapping
from shapely.ops import unary_union, linemerge, polygonize
ROOT = Path(__file__).resolve().parents[1]; DATA = ROOT / 'data'
MPU = 50 / 67.0          # metres per unit, as in the Go Vap data
R_EARTH = 6371008.8
OVERPASS = 'https://overpass-api.de/api/interpreter'

def fetch(name, s, w, n, e):
    q = f"""[out:json][timeout:180];
(way["building"]({s},{w},{n},{e}); relation["building"]["type"="multipolygon"]({s},{w},{n},{e}););
out tags geom;"""
    req = urllib.request.Request(OVERPASS, data=urllib.parse.urlencode({'data': q}).encode(),
                                 headers={'User-Agent': 'hull-reduction-research/1.0'})
    raw = json.load(urllib.request.urlopen(req, timeout=300))
    raw['bbox'] = [s, w, n, e]
    out = DATA / f'osm_{name}_raw.json'; json.dump(raw, open(out, 'w'))
    print(name, len(raw['elements']), 'elements ->', out)

def _proj(lat0, lon0):
    k = math.cos(math.radians(lat0))
    return lambda lat, lon: (math.radians(lon - lon0) * R_EARTH * k / MPU,
                             -math.radians(lat - lat0) * R_EARTH / MPU)   # y down, as in image coordinates

def _height(tags):
    try:
        if 'height' in tags: return float(str(tags['height']).split()[0].replace(',', '.'))
        if 'building:levels' in tags: return 3.0 * float(str(tags['building:levels']).replace(',', '.'))
    except ValueError:
        return None
    return None

def _theta(P):
    """dominant edge direction in degrees (mod 90), weighted by edge length"""
    c = np.asarray(P.exterior.coords); d = np.diff(c, axis=0); L = np.hypot(d[:, 0], d[:, 1])
    a = np.mod(np.degrees(np.arctan2(d[:, 1], d[:, 0])), 90.0)
    bins = np.zeros(90)
    for ang, w in zip(a, L): bins[int(ang) % 90] += w
    k = int(np.argmax(np.convolve(np.r_[bins[-2:], bins, bins[:2]], np.ones(5), 'valid')))
    sel = (np.abs(((a - k + 45) % 90) - 45) <= 2.5)
    return float(np.average(a[sel] if sel.any() else a, weights=L[sel] if sel.any() else L)) if len(L) else 0.0

def build(name, min_area_m2=20.0):
    raw = json.load(open(DATA / f'osm_{name}_raw.json'))
    s, w, n, e = raw['bbox']; P = _proj((s + n) / 2, (w + e) / 2)
    polys = []
    for el in raw['elements']:
        tags = el.get('tags', {})
        if el['type'] == 'way' and 'geometry' in el:
            pts = [P(g['lat'], g['lon']) for g in el['geometry']]
            if len(pts) >= 4 and pts[0] == pts[-1]: polys.append((Polygon(pts), tags, f"w{el['id']}"))
        elif el['type'] == 'relation':
            rings = {'outer': [], 'inner': []}
            for m in el.get('members', []):
                if m.get('type') == 'way' and 'geometry' in m and m.get('role') in rings:
                    rings[m['role']].append(LineString([P(g['lat'], g['lon']) for g in m['geometry']]))
            outer = list(polygonize(linemerge(rings['outer']))) if rings['outer'] else []
            inner = list(polygonize(linemerge(rings['inner']))) if rings['inner'] else []
            for o in outer:
                polys.append((o.difference(unary_union(inner)) if inner else o, tags, f"r{el['id']}"))
    out = []; area = box(*[c for c in (lambda a, b: (min(a[0], b[0]), min(a[1], b[1]), max(a[0], b[0]), max(a[1], b[1])))(P(s, w), P(n, e))])
    for g, tags, oid in polys:
        g = shapely.make_valid(g).intersection(area)
        for q in ([g] if g.geom_type == 'Polygon' else [x for x in getattr(g, 'geoms', []) if x.geom_type == 'Polygon']):
            q = shapely.set_precision(q.buffer(0), 0.01)
            if q.is_empty or q.geom_type != 'Polygon' or q.area * MPU ** 2 < min_area_m2: continue
            q = q.simplify(0.0)                       # removes repeated points only
            out.append(dict(id=f'{oid}_{len(out)}', exterior=[list(c) for c in q.exterior.coords],
                            interiors=[[list(c) for c in r.coords] for r in q.interiors],
                            theta_deg=_theta(q), height_m=_height(tags)))
    x0, y0, x1, y1 = area.bounds
    # query region: hull of the buildings widened by 20 m, inside the box (OSM coverage can be partial)
    roi = unary_union([Polygon(b['exterior']) for b in out]).convex_hull.buffer(20 / MPU, join_style=2).intersection(area)
    J = dict(source='OpenStreetMap contributors (ODbL), via the Overpass API', name=name, bbox_latlon=raw['bbox'],
             metres_per_pixel=MPU, units='local equirectangular projection, 1 unit = 50/67 m, y pointing south',
             roi=[list(c) for c in roi.exterior.coords], buildings=out)
    dst = DATA / f'building_outlines_{name}.json'; json.dump(J, open(dst, 'w'))
    nh = sum(b['height_m'] is not None for b in out)
    print(name, len(out), 'buildings,', nh, 'with height ->', dst)

def unpack(path):
    """Read the compact text written in the browser from api.openstreetmap.org/api/0.6/map.json
    (one building per line: W<id>|height|levels|dlat,dlon,... with coordinates in 1e-7 degrees,
    delta-encoded; relations R<id>|height|levels|o:...;i:...) and store data/osm_<name>_raw.json
    in the Overpass format used by build(). A file may hold several areas, each starting with '@@ name'."""
    blocks, cur = {}, None
    for line in open(path, encoding='utf-8'):
        line = line.rstrip('\n')
        if not line: continue
        if line.startswith('@@ '): cur = line[3:].strip(); blocks[cur] = []; continue
        if cur is None: cur = Path(path).stem.replace('osm_', ''); blocks[cur] = []
        blocks[cur].append(line)
    def dec(t):
        v = list(map(int, t.split(','))); a = o = 0; out = []
        for i in range(0, len(v), 2):
            a += v[i]; o += v[i + 1]; out.append(dict(lat=a / 1e7, lon=o / 1e7))
        return out
    for name, lines in blocks.items():
        els, bbox = [], None
        for line in lines:
            if line.startswith('#bbox'): bbox = list(map(float, line.split()[1:5])); continue
            if line.startswith('#'): continue
            kind, h, lv, rest = line.split('|', 3)
            tags = {'building': 'yes'}
            if h: tags['height'] = h
            if lv: tags['building:levels'] = lv
            if kind[0] == 'W':
                els.append(dict(type='way', id=int(kind[1:]), tags=tags, geometry=dec(rest)))
            else:
                mem = [dict(type='way', role={'o': 'outer', 'i': 'inner'}.get(q[0], 'outer'), geometry=dec(q[2:])) for q in rest.split(';')]
                els.append(dict(type='relation', id=int(kind[1:]), tags=tags, members=mem))
        json.dump(dict(elements=els, bbox=bbox, source='api.openstreetmap.org/api/0.6/map.json, (c) OpenStreetMap contributors, ODbL'),
                  open(DATA / f'osm_{name}_raw.json', 'w'))
        print(name, len(els), 'buildings, bbox', bbox)

if __name__ == '__main__':
    if sys.argv[1] == 'fetch': fetch(sys.argv[2], *map(float, sys.argv[3:7]))
    elif sys.argv[1] == 'unpack': unpack(sys.argv[2])
    else: build(sys.argv[2])
