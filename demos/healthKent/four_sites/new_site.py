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
# A&E moved from QEQM to a new site, against today,
# K&C instead, and QEQM + K&C. Needs T<sc>.npy and meta<sc>.npz from times.py.
# Usage: python3 new_site.py <name> <lat> <lon> > <name>.txt
#   e.g. python3 new_site.py "St Nicholas at Wade" 51.3562 1.2667   (A299/A28 roundabout)
import sys, os, re, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..'))
import make_drive_data as M
pop = M.kent_arr('LsoaPop', 'Integer')
ev = np.loadtxt(os.path.expanduser('~/data/healthKent-src/cvd/lsoa_events.csv'), delimiter=',', skiprows=1, usecols=2)
dist = M.kent_arr('LsoaDistrict', 'Integer').astype(int)
s = open(os.path.join(here, '..', 'kentdata.inc')).read()
dn = re.findall(r"'([^']*)'", re.search(r'DistrictName: array\[0\.\.(\d+)\] of string = \((.*?)\);', s, re.S).group(2))
NAME, LAT, LON = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
e, n = M.to_bng(LAT, LON)
sxy = np.load('meta0.npz')['sxy']
j = np.argmin(np.hypot(sxy[:,0]-e, sxy[:,1]-n))
print(NAME, 'BNG %.0f %.0f, site %.0f %.0f (%.0f m)' % (e, n, sxy[j,0], sxy[j,1], np.hypot(sxy[j,0]-e, sxy[j,1]-n)))
others = [0,1,2,3,4]
SC = ['free-flow','peak','blue light']
def stats(t, w): return (w@t/w.sum(), 100*w[t>20].sum()/w.sum(), 100*w[t>30].sum()/w.sum(), 100*w[t>45].sum()/w.sum(), t.max())
for sc in range(3):
    H = np.load('meta%d.npz' % sc)['hosp']
    ts = np.array(np.load('T%d.npy' % sc, mmap_mode='r')[:, j])
    base = H[others].min(0)
    opts = [('QEQM (today)', np.minimum(base, H[6])), ('new site instead', np.minimum(base, ts)),
            ('K&C instead', np.minimum(base, H[5])), ('QEQM + K&C', np.minimum(base, np.minimum(H[5], H[6])))]
    print('==', SC[sc])
    for nm, w in (('population', pop), ('MI+stroke adm', ev)):
        for lab, t in opts:
            print('  %-14s %-14s mean %5.1f  >20 %5.1f%%  >30 %5.1f%%  >45 %5.1f%%  max %5.1f' % ((nm, lab) + stats(t, w)))
    tc, tsr = opts[0][1], opts[1][1]; d = tsr - tc
    print('  pop worse %d (mean +%.1f), better %d (mean -%.1f)' % (pop[d>0.05].sum(), (pop*d)[d>0.05].sum()/pop[d>0.05].sum(), pop[d<-0.05].sum(), -(pop*d)[d<-0.05].sum()/pop[d<-0.05].sum()))
    eastw = np.isin(dist, [k for k,x in enumerate(dn) if x in ('Thanet','Canterbury','Dover','Swale','Ashford','Folkestone and Hythe')])
    print('  new site trip itself: Thanet LSOAs mean %.1f, Canterbury %.1f' % (pop[dist==dn.index('Thanet')]@ts[dist==dn.index('Thanet')]/pop[dist==dn.index('Thanet')].sum(), pop[dist==dn.index('Canterbury')]@ts[dist==dn.index('Canterbury')]/pop[dist==dn.index('Canterbury')].sum()))
    print('  %-22s %8s %6s %6s %6s %7s %10s' % ('district','pop','today','site','K&C','site-d','>30 t/S'))
    for k in np.unique(dist):
        m_ = dist == k; w = pop[m_]
        if abs(w@d[m_])/w.sum() < 0.05 and abs(w@(opts[2][1][m_]-tc[m_]))/w.sum() < 0.05: continue
        print('  %-22s %8d %6.1f %6.1f %6.1f %+7.1f  %4.1f/%4.1f' % (dn[k], w.sum(), w@tc[m_]/w.sum(), w@tsr[m_]/w.sum(), w@opts[2][1][m_]/w.sum(), w@d[m_]/w.sum(), 100*w[tc[m_]>30].sum()/w.sum(), 100*w[tsr[m_]>30].sum()/w.sum()))
    # Thanet towns detail: worst LSOA
    th = dist==dn.index('Thanet')
    print('  Thanet: today max %.1f, site max %.1f, Thanet pop >20 min today %d, site %d' % (tc[th].max(), tsr[th].max(), pop[th][tc[th]>20].sum(), pop[th][tsr[th]>20].sum()))
