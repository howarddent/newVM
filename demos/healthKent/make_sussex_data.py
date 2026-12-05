#!/usr/bin/env python3
# This file is part of newVM.
# Copyright (C) 2026 Howard Dent
# SPDX-License-Identifier: GPL-3.0-or-later
#
# newVM is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your
# option) any later version. It is distributed WITHOUT ANY WARRANTY; see
# the file LICENSE at the top of the repository for details.

# ---------------------------------------------------------------------------
# Generates sussexdata.inc for the healthKent demo: East Sussex (the
# ceremonial county: East Sussex County Council's five districts plus
# Brighton and Hove) as map context only. Nothing here enters any of the
# program's statistics, which stay Kent and Medway's.
#
#   - District boundaries: ONS LAD (Dec 2024) BFC, as make_kent_data.py.
#   - Towns: ONS built-up areas (2022) over SMALL_TOWN_MIN people, their
#     outlines (BUA 2022 boundaries) and a population summed from the
#     mid-2024 LSOA estimates via the LSOA21 -> BUA22 best-fit lookup, as
#     for Kent's towns. The label goes at ONS's BUA label point.
#
# Sources (into one directory), ONS services under
# https://services1.arcgis.com/ESMARspQHYMw9BZ9/arcgis/rest/services/
#   lad_bfc.geojson   Local_Authority_Districts_December_2024_Boundaries_UK_BFC/
#                     FeatureServer/0/query?where=LAD24CD IN (E06000043, E07000061..65)
#                     &outFields=LAD24CD,LAD24NM&outSR=27700&f=geojson
#   lsoa_bua22.json   LSOA21_BUA22_LAD22_RGN22_EW_LU_v2/FeatureServer/0/query, the same
#                     LAD22CDs, outFields=LSOA21CD,BUA22CD,BUA22NM,LAD22CD,LAD22NM, f=json
#   pop2024_lsoa.csv  as make_kent_data.py (Nomis NM_2014_1, both pages joined)
#   bua22.geojson     BUA_2022_GB/FeatureServer/0/query, the BUA22CDs this script
#                     prints as towns, outFields=BUA22CD,BUA22NM,BNG_E,BNG_N,
#                     outSR=27700, f=geojson
#
# Usage: python3 make_sussex_data.py <download dir>
# ---------------------------------------------------------------------------
import sys, os, json, csv, math, re

src = sys.argv[1]
here = os.path.dirname(os.path.abspath(__file__))
SIMPLIFY_M = 12.0
TOWN_MIN = 50000           # as make_kent_data.py: the two town layers
SMALL_TOWN_MIN = 10000

def P(name):
    return os.path.join(src, name)

# ---- geometry helpers (as make_kent_data.py) ----------------------------------
def dp(pts, tol):
    if len(pts) < 3:
        return pts
    keep = [False] * len(pts)
    keep[0] = keep[-1] = True
    stack = [(0, len(pts) - 1)]
    while stack:
        a, b = stack.pop()
        ax, ay = pts[a]
        bx, by = pts[b]
        dx, dy = bx - ax, by - ay
        L = math.hypot(dx, dy)
        dmax, imax = -1.0, -1
        for i in range(a + 1, b):
            px, py = pts[i]
            d = abs(dy * (px - ax) - dx * (py - ay)) / L if L > 0 else math.hypot(px - ax, py - ay)
            if d > dmax:
                dmax, imax = d, i
        if dmax > tol:
            keep[imax] = True
            stack += [(a, imax), (imax, b)]
    return [p for p, k in zip(pts, keep) if k]

def simplify_ring(r, tol):
    if len(r) < 8:
        return r
    x0, y0 = r[0]
    far = max(range(len(r)), key=lambda i: (r[i][0] - x0) ** 2 + (r[i][1] - y0) ** 2)
    a = dp(r[:far + 1], tol)
    b = dp(r[far:] + [r[0]], tol)
    out = a[:-1] + b[:-1]
    return out if len(out) >= 3 else r

def rings_of(geom):
    polys = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
    out = []
    for poly in polys:
        for ring in poly:
            out.append(ring[:-1] if ring[0] == ring[-1] else ring)
    return out

def ring_area(r):
    return 0.5 * abs(sum(r[i][0] * r[(i + 1) % len(r)][1] - r[(i + 1) % len(r)][0] * r[i][1]
                         for i in range(len(r))))

# ---- districts --------------------------------------------------------------------
lads = []
for f in json.load(open(P('lad_bfc.geojson')))['features']:
    rs = [simplify_ring(r, SIMPLIFY_M) for r in rings_of(f['geometry'])]
    lads.append((f['properties']['LAD24NM'], [r for r in rs if ring_area(r) > 2500]))
lads.sort()
assert len(lads) == 6

# ---- towns ------------------------------------------------------------------------
look = [f['attributes'] for f in json.load(open(P('lsoa_bua22.json')))['features']]
codes = {a['LSOA21CD'] for a in look}
pop = {}
with open(P('pop2024_lsoa.csv'), encoding='utf-8') as fh:
    for row in csv.DictReader(fh):
        if row['GEOGRAPHY_CODE'] in codes:
            pop[row['GEOGRAPHY_CODE']] = int(row['OBS_VALUE'])
            pop_year = row['DATE_NAME']
assert len(pop) == len(codes)
bua_pop = {}
for a in look:
    if a['BUA22CD']:
        bua_pop[a['BUA22CD']] = bua_pop.get(a['BUA22CD'], 0) + pop[a['LSOA21CD']]
want = {c for c, p in bua_pop.items() if p > SMALL_TOWN_MIN}
print('towns:', ', '.join("'%s'" % c for c in sorted(want)))

towns = []
for f in json.load(open(P('bua22.geojson')))['features']:
    p = f['properties']
    if p['BUA22CD'] not in want:
        continue
    rs = [simplify_ring(r, SIMPLIFY_M) for r in rings_of(f['geometry'])]
    rs = [r for r in rs if ring_area(r) > 2500]
    towns.append((re.sub(r' \(.*\)$', '', p['BUA22NM']), bua_pop[p['BUA22CD']], p['BNG_E'], p['BNG_N'], rs))
assert len(towns) == len(want), 'bua22.geojson lacks some of the towns printed above'
towns.sort(key=lambda t: -t[1])

# ---- write -------------------------------------------------------------------------
def pas(s):
    return "'" + s.replace("'", "''") + "'"

def arr(name, typ, vals, fmt, per=10):
    items = [fmt % v for v in vals]
    lines = [', '.join(items[i:i + per]) for i in range(0, len(items), per)]
    return '  %s: array[0..%d] of %s = (\n    %s\n  );\n' % (name, len(vals) - 1, typ, ',\n    '.join(lines))

def flatten(groups):
    first, start, e, n = [0], [0], [], []
    for rings in groups:
        for r in rings:
            for x, y in r:
                e.append(x); n.append(y)
            start.append(len(e))
        first.append(len(start) - 1)
    return first, start, e, n

df, ds, de, dn = flatten([r for _, r in lads])
tf, ts, te, tn = flatten([t[4] for t in towns])
total = sum(pop.values())

with open(os.path.join(here, 'sussexdata.inc'), 'w', encoding='utf-8') as fh:
    fh.write('// Generated by make_sussex_data.py - do not edit. East Sussex (with Brighton\n'
             '// and Hove), map context only: none of it enters the statistics. British\n'
             '// National Grid metres. Sources: see the script header and uKentData.pas.\n')
    fh.write('const\n  SussexDistrictCount = %d;\n  SussexDistrictRingCount = %d;\n'
             % (len(lads), len(ds) - 1))
    fh.write('  SussexPopulation = %d;    // mid-%s, all its LSOAs\n' % (total, pop_year))
    fh.write('  SussexTownCount = %d;\n  SussexTownRingCount = %d;\n' % (len(towns), len(ts) - 1))
    fh.write(arr('SussexDistrictName', 'string', [pas(n) for n, _ in lads], '%s', 4))
    fh.write(arr('SussexDistrictRingFirst', 'Integer', df, '%d', 12))
    fh.write(arr('SussexDistrictRingStart', 'Integer', ds, '%d', 12))
    fh.write(arr('SussexDistrictPtE', 'Single', de, '%.1f', 10))
    fh.write(arr('SussexDistrictPtN', 'Single', dn, '%.1f', 10))
    fh.write('  // towns by population, largest first; over TownMinPopulation they go with\n'
             '  // the Towns layer, the rest with the smaller towns\n')
    fh.write(arr('SussexTownName', 'string', [pas(t[0]) for t in towns], '%s', 4))
    fh.write(arr('SussexTownPop', 'Integer', [t[1] for t in towns], '%d', 10))
    fh.write(arr('SussexTownE', 'Single', [t[2] for t in towns], '%.0f', 10))
    fh.write(arr('SussexTownN', 'Single', [t[3] for t in towns], '%.0f', 10))
    fh.write(arr('SussexTownRingFirst', 'Integer', tf, '%d', 12))
    fh.write(arr('SussexTownRingStart', 'Integer', ts, '%d', 12))
    fh.write(arr('SussexTownPtE', 'Single', te, '%.1f', 10))
    fh.write(arr('SussexTownPtN', 'Single', tn, '%.1f', 10))

print('%d districts, %d rings, %d points; population mid-%s %d' % (len(lads), len(ds) - 1, len(de), pop_year, total))
print('%d towns, %d rings, %d points' % (len(towns), len(ts) - 1, len(te)))
for t in towns:
    print('  %-22s %7d' % (t[0], t[1]))
