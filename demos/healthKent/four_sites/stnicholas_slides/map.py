# Maps of the change in drive and bus time to the nearest A&E with St Nicholas at Wade
# in place of QEQM, for stnicholas_ae.pptx. Run after times.py (needs T<sc>.npy and meta<sc>.npz above).
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.collections import PatchCollection
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..'))
import make_drive_data as M
SD = os.path.join(HERE, '..') + os.sep   # T<sc>.npy, meta<sc>.npz from times.py
rf = M.kent_arr('LsoaRingFirst','Integer').astype(int); rs = M.kent_arr('LsoaRingStart','Integer').astype(int)
PE, PN = M.kent_arr('LsoaPtE'), M.kent_arr('LsoaPtN')
dfst = M.kent_arr('DistrictRingStart','Integer').astype(int); DE, DN = M.kent_arr('DistrictPtE'), M.kent_arr('DistrictPtN')
e, n = M.to_bng(51.3562, 1.2667)          # St Nicholas-at-Wade roundabout, A299/A28
sxy = np.load(SD+'meta0.npz')['sxy']; j = np.argmin(np.hypot(sxy[:,0]-e, sxy[:,1]-n))
for sc, tag in ((0, 'freeflow'), (1, 'peak')):
    H = np.load(SD+'meta%d.npz' % sc)['hosp']
    ts = np.array(np.load(SD+'T%d.npy' % sc, mmap_mode='r')[:, j])
    base = H[[0,1,2,3,4]].min(0); d = np.minimum(base, ts) - np.minimum(base, H[6])
    fig, ax = plt.subplots(figsize=(7.2, 5.6), dpi=200)
    pats, vals = [], []
    for i in range(len(rf)-1):
        for r in range(rf[i], rf[i+1]):
            a, b = rs[r], rs[r+1]
            pats.append(Polygon(np.c_[PE[a:b], PN[a:b]])); vals.append(d[i])
    cmap = LinearSegmentedColormap.from_list('gl', ['#1B7F5B', '#9FD3BE', '#F4F4F2', '#F2B39E', '#C8432B'])
    pc = PatchCollection(pats, cmap=cmap, norm=TwoSlopeNorm(0, -15, 15), edgecolor='white', linewidth=0.15)
    pc.set_array(np.array(vals)); ax.add_collection(pc)
    # land mask: districts drawn as outlines only
    for r in range(len(dfst)-1):
        a, b = dfst[r], dfst[r+1]; ax.plot(DE[a:b], DN[a:b], color='#5B6670', lw=0.6)
    pts = {'QEQM': M.to_bng(51.3778, 1.3907), 'K&C': M.to_bng(51.2672, 1.0856), 'William Harvey': M.to_bng(51.1418, 0.9175)}
    for nm, (x, y) in pts.items():
        ax.plot(x, y, 's', ms=7, color='#12303A', mec='white', mew=1)
        ax.annotate(nm, (x, y), xytext=((-14, -16) if nm=='QEQM' else (6, 5)), textcoords='offset points', fontsize=9, color='#12303A', weight='bold')
    ax.plot(sxy[j,0], sxy[j,1], '*', ms=17, color='#E8A33D', mec='#12303A', mew=1)
    ax.annotate('St Nicholas\nat Wade', (sxy[j,0], sxy[j,1]), xytext=(-12, -30), textcoords='offset points', fontsize=10, color='#12303A', weight='bold')
    for nm, (x, y) in {'Thanet': (631500, 171300), 'Canterbury': (612000, 158500), 'Dover': (630000, 147000), 'Swale': (594500, 163500)}.items():
        ax.text(x, y, nm, fontsize=9, color='#5B6670', style='italic', ha='center')
    ax.set_xlim(588000, 640500); ax.set_ylim(136000, 172500); ax.set_aspect('equal'); ax.axis('off')
    cb = fig.colorbar(pc, ax=ax, shrink=0.7, pad=0.01, extend='both')
    cb.set_label('Change in minutes to nearest A&E\n(negative = quicker)', fontsize=9); cb.ax.tick_params(labelsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, 'map_%s.png' % tag), facecolor='white', bbox_inches='tight', pad_inches=0.05); plt.close(fig)
    print(tag, d.min(), d.max())

# ---- bus: change in the median journey (pt_times.npz from pt_route.py) ----------------
p = np.load(os.path.join(HERE, '..', 'pt_times.npz')); J, names = p['J'], list(p['names'])
base = [names.index(h) for h in ('Darent Valley', 'Medway Maritime', 'Maidstone', 'Tunbridge Wells', 'William Harvey')]
med = lambda extra: np.minimum(np.median(J[base + [names.index(extra)]].min(0), axis=1), 180)
d = med('St Nicholas at Wade') - med('QEQM')
fig, ax = plt.subplots(figsize=(7.2, 5.6), dpi=200)
pats, vals = [], []
for i in range(len(rf) - 1):
    for r in range(rf[i], rf[i + 1]):
        a, b = rs[r], rs[r + 1]
        pats.append(Polygon(np.c_[PE[a:b], PN[a:b]])); vals.append(d[i])
cmap = LinearSegmentedColormap.from_list('gl', ['#1B7F5B', '#9FD3BE', '#F4F4F2', '#F2B39E', '#C8432B'])
pc = PatchCollection(pats, cmap=cmap, norm=TwoSlopeNorm(0, -60, 60), edgecolor='white', linewidth=0.15)
pc.set_array(np.array(vals)); ax.add_collection(pc)
for r in range(len(dfst) - 1):
    a, b = dfst[r], dfst[r + 1]; ax.plot(DE[a:b], DN[a:b], color='#5B6670', lw=0.6)
pts = {'QEQM': M.to_bng(51.3778, 1.3907), 'K&C': M.to_bng(51.2672, 1.0856), 'William Harvey': M.to_bng(51.1418, 0.9175)}
for nm, (x, y) in pts.items():
    ax.plot(x, y, 's', ms=7, color='#12303A', mec='white', mew=1)
    ax.annotate(nm, (x, y), xytext=((-14, -16) if nm == 'QEQM' else (6, 5)), textcoords='offset points', fontsize=9, color='#12303A', weight='bold')
ax.plot(sxy[j, 0], sxy[j, 1], '*', ms=17, color='#E8A33D', mec='#12303A', mew=1)
ax.annotate('St Nicholas\nat Wade', (sxy[j, 0], sxy[j, 1]), xytext=(-12, -30), textcoords='offset points', fontsize=10, color='#12303A', weight='bold')
for nm, (x, y) in {'Thanet': (631500, 171300), 'Canterbury': (612000, 158500), 'Dover': (630000, 147000), 'Swale': (594500, 163500)}.items():
    ax.text(x, y, nm, fontsize=9, color='#5B6670', style='italic', ha='center')
ax.set_xlim(588000, 640500); ax.set_ylim(136000, 172500); ax.set_aspect('equal'); ax.axis('off')
cb = fig.colorbar(pc, ax=ax, shrink=0.7, pad=0.01, extend='both')
cb.set_label('Change in median bus journey (min)\n(negative = quicker)', fontsize=9); cb.ax.tick_params(labelsize=8)
fig.tight_layout(); fig.savefig(os.path.join(HERE, 'map_bus.png'), facecolor='white', bbox_inches='tight', pad_inches=0.05); plt.close(fig)
print('bus', d.min(), d.max())
