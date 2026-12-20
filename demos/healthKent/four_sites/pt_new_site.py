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

# The QEQM / new site / K&C comparison (new_site.py) by bus and on foot, from
# pt_times.npz (pt_route.py, run with the new site).
#
# For each LSOA and departure time, the journey is to whichever A&E in the
# set is quickest. The LSOA's figure is the median over departures every
# 5 min from 07:00 to 10:00, a weekday morning. A median over 3 h, or none
# found, is capped at CAP minutes for the means and reported separately.
#
# Usage: python3 pt_new_site.py [<pt_times.npz>] > <name>_bus.txt
import sys, os, re, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..'))
import make_drive_data as M

CAP = 180
p = np.load(os.path.join(here, sys.argv[1] if len(sys.argv) > 1 else 'pt_times.npz'))
J, names = p['J'], list(p['names'])
SITE = names[-1]
pop = M.kent_arr('LsoaPop', 'Integer')
ev = np.loadtxt(os.path.expanduser('~/data/healthKent-src/cvd/lsoa_events.csv'), delimiter=',', skiprows=1, usecols=2)
dist = M.kent_arr('LsoaDistrict', 'Integer').astype(int)
s = open(os.path.join(here, '..', 'kentdata.inc')).read()
dn = re.findall(r"'([^']*)'", re.search(r'DistrictName: array\[0\.\.(\d+)\] of string = \((.*?)\);', s, re.S).group(2))

base = ['Darent Valley', 'Medway Maritime', 'Maidstone', 'Tunbridge Wells', 'William Harvey']
opts = [('QEQM (today)', base + ['QEQM']), ('site instead', base + [SITE]),
        ('K&C instead', base + ['Kent and Canterbury']), ('QEQM + K&C', base + ['QEQM', 'Kent and Canterbury'])]

def median_time(hs):
    t = J[[names.index(h) for h in hs]].min(axis=0)       # lsoa x departure
    return np.median(t, axis=1)

med = {lab: median_time(hs) for lab, hs in opts}
capd = {lab: np.minimum(m, CAP) for lab, m in med.items()}
print('New site: %s\n' % SITE)
print('Bus and walk, %s, departures 07:00-10:00 every 5 min; LSOA figure = median journey (min).' % p['date'])
print('Means cap a median at %d min.\n' % CAP)
for nm, w in (('population', pop), ('MI+stroke adm', ev)):
    for lab, _ in opts:
        m, c = med[lab], capd[lab]
        sh = lambda x: 100 * w[m > x].sum() / w.sum()
        print('  %-14s %-14s mean %5.1f  >30 %5.1f%%  >45 %5.1f%%  >60 %5.1f%%  >90 %5.1f%%  >%d %4.1f%%'
              % (nm, lab, w @ c / w.sum(), sh(30), sh(45), sh(60), sh(90), CAP, sh(CAP)))
    print()

tc, ts, tk = capd['QEQM (today)'], capd['site instead'], capd['K&C instead']
for lab, t in (('site', ts), ('K&C', tk)):
    d = t - tc
    print('%-6s vs today: worse %7d people (mean +%.1f min), better %7d (mean -%.1f min)'
          % (lab, pop[d > 0.05].sum(), (pop * d)[d > 0.05].sum() / max(pop[d > 0.05].sum(), 1),
             pop[d < -0.05].sum(), -(pop * d)[d < -0.05].sum() / max(pop[d < -0.05].sum(), 1)))

print('\n%-22s %8s %7s %7s %7s %8s %8s %16s' % ('district', 'pop', 'today', 'site', 'K&C', 'site-d', 'K&C-d', '>60 min t/S/K'))
for k in np.unique(dist):
    m_ = dist == k; w = pop[m_]
    a, b, c = (w @ x[m_] / w.sum() for x in (tc, ts, tk))
    if abs(b - a) < 0.05 and abs(c - a) < 0.05:
        continue
    o = [100 * w[med[lab][m_] > 60].sum() / w.sum() for lab in ('QEQM (today)', 'site instead', 'K&C instead')]
    print('%-22s %8d %7.1f %7.1f %7.1f %+8.1f %+8.1f   %4.0f/%4.0f/%4.0f%%' % ((dn[k], w.sum(), a, b, c, b - a, c - a) + tuple(o)))

th = dist == dn.index('Thanet')
for lab in ('QEQM (today)', 'site instead', 'K&C instead'):
    m = med[lab][th]
    print('Thanet %-14s longest LSOA median %.0f min; people over 45 min %d, over 60 min %d'
          % (lab, m.max(), pop[th][m > 45].sum(), pop[th][m > 60].sum()))

