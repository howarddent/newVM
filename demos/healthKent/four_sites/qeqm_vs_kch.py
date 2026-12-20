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
# A&E at QEQM (today) against A&E at Kent and Canterbury instead: drive time
# to the nearest of the six A&Es (all acute sites but K&C today), and with both.
# Needs meta<sc>.npz from times.py. Usage: python3 qeqm_vs_kch.py > qeqm_vs_kch.txt
import sys, os, re, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..'))
import make_drive_data as M
pop = M.kent_arr('LsoaPop', 'Integer')
ev = np.loadtxt(os.path.expanduser('~/data/healthKent-src/cvd/lsoa_events.csv'), delimiter=',', skiprows=1, usecols=2)
dist = M.kent_arr('LsoaDistrict', 'Integer').astype(int)
s = open(os.path.join(here, '..', 'kentdata.inc')).read()
m = re.search(r'DistrictName: array\[0\.\.(\d+)\] of string = \((.*?)\);', s, re.S)
dn = re.findall(r"'([^']*)'", m.group(2))
cur = [0,1,2,3,4,6]; alt = [0,1,2,3,4,5]; both=[0,1,2,3,4,5,6]
SC = ['free-flow','peak','blue light']
def stats(t, w):
    return (w@t/w.sum(), 100*w[t>30].sum()/w.sum(), 100*w[t>45].sum()/w.sum(), 100*w[t>60].sum()/w.sum(), t.max())
for sc in range(3):
    H = np.load('meta%d.npz' % sc)['hosp']
    tc, ta, tb = H[cur].min(0), H[alt].min(0), H[both].min(0)
    print('==', SC[sc])
    for nm, w in (('population', pop), ('MI+stroke adm', ev)):
        for lab, t in (('current (QEQM)', tc), ('K&C instead', ta), ('both', tb)):
            print('  %-14s %-15s mean %5.1f  >30 %5.1f%%  >45 %5.1f%%  >60 %5.1f%%  max %5.1f' % ((nm, lab) + stats(t, w)))
    # people affected
    d = ta - tc
    print('  pop worse %d (mean +%.1f), better %d (mean -%.1f)' % (pop[d>0.05].sum(), (pop*d)[d>0.05].sum()/pop[d>0.05].sum(), pop[d<-0.05].sum(), -(pop*d)[d<-0.05].sum()/pop[d<-0.05].sum()))
    if sc == 0 or sc == 2:
        print('  %-24s %8s %7s %7s %7s %7s' % ('district', 'pop', 'cur', 'K&C', 'diff', '>45 c/k'))
        for k in np.unique(dist):
            s_ = dist == k; w = pop[s_]
            if abs(w@(ta[s_]-tc[s_]))/w.sum() < 0.05: continue
            print('  %-24s %8d %7.1f %7.1f %+7.1f  %4.1f/%4.1f' % (dn[k], w.sum(), w@tc[s_]/w.sum(), w@ta[s_]/w.sum(), w@(ta[s_]-tc[s_])/w.sum(), 100*w[tc[s_]>45].sum()/w.sum(), 100*w[ta[s_]>45].sum()/w.sum()))
