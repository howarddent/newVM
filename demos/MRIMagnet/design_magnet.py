#!/usr/bin/env python3
"""Coil set for the "multi-coil, actively shielded" magnet of the MRIMagnet
demo: writes mricoils.inc.

Eight main coils (four pairs, inner radius 0.50 m) and two shield coils
(inner radius 0.95 m), mirror images in the mid plane, every coil with the
same current density (the shield's reversed), as coils wound from one
conductor in series have. Every coil is inside |z| <= 0.70 m, so that a
1.5 m cryostat holds them.

For given positions and axial widths of the coils, their five radial
thicknesses and the current density are solved (Newton) so that
  - the centre field is 3 T,
  - the axial field's terms in z^2, z^4 and z^6 vanish (uniformity),
  - the dipole moment and the next moment outside, the octupole, vanish
    (shielding).
An outer least-squares search over the positions and widths, from many
random starts, then makes the terms in z^8, z^10 and z^12 small, keeping
the thicknesses and the current density within what could be built.
It is a plausible layout, not any maker's design.

    python3 design_magnet.py          (numpy, scipy; a few minutes)
"""
import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.optimize import least_squares, root

MU0 = 4e-7 * np.pi
B0 = 3.0
R_MAIN, R_SHIELD = 0.50, 0.95
ZMAX = 0.70
R0 = 0.20                       # uniformity judged on a 40 cm sphere
NM = 4                          # main pairs
T_LO, T_HI = 0.012, 0.20        # thickness allowed, m
J_LO, J_HI = 90.0, 150.0        # current density allowed, A/mm2


def axis_field(z, r1, r2, z1, z2, j):
    """B_z on the axis at z of a coil r1..r2 by z1..z2, current density j."""
    def g(d):
        return d * np.log((r2 + np.hypot(r2, d)) / (r1 + np.hypot(r1, d)))
    return 0.5 * MU0 * j * (g(z2 - z) - g(z1 - z))


def coils_of(q, x):
    """q: centre and half width of each pair (shield last). x: thicknesses,
    then j (A/mm2). Rows r1, r2, z1, z2, j for z > 0."""
    j = x[-1] * 1e6
    rows = []
    for k in range(NM + 1):
        zc, hw = q[2 * k:2 * k + 2]
        r1 = R_SHIELD if k == NM else R_MAIN
        rows.append((r1, r1 + x[k], zc - hw, zc + hw, -j if k == NM else j))
    return rows


def total_axis(z, rows):
    b = 0
    for r1, r2, z1, z2, j in rows:
        b = b + axis_field(z, r1, r2, z1, z2, j) + axis_field(z, r1, r2, -z2, -z1, j)
    return b


ZC = R0 * np.cos(np.pi * (np.arange(40) + 0.5) / 40)


def harmonics(rows):
    """c_n R0^n of the axial field's series, n = 0, 2, .. 12."""
    c = C.cheb2poly(C.chebfit(ZC / R0, total_axis(ZC, rows), 14))
    return c[0:14:2]


def moment(rows):
    return sum(2 * j * np.pi * (z2 - z1) * (r2 ** 3 - r1 ** 3) / 3
               for r1, r2, z1, z2, j in rows)


def octupole(rows):
    # a loop of radius a at height z has a^2 (4 z^2 - a^2)
    return sum(2 * j * ((r2 ** 3 - r1 ** 3) / 3 * 4 * (z2 ** 3 - z1 ** 3) / 3
                        - (r2 ** 5 - r1 ** 5) / 5 * (z2 - z1))
               for r1, r2, z1, z2, j in rows)


def inner(q, x0):
    """thicknesses and j for the positions q"""
    def f(x):
        rows = coils_of(q, x)
        h = harmonics(rows)
        return np.array([(h[0] - B0) / B0 * 1e6, h[1] / B0 * 1e6, h[2] / B0 * 1e6,
                         h[3] / B0 * 1e6, moment(rows) / 10, octupole(rows) / 10])
    s = root(f, x0, method='hybr', tol=1e-12)
    return s.x, np.max(np.abs(f(s.x)))


X0 = np.array([0.04, 0.04, 0.04, 0.10, 0.06, 125.0])


def outer(q):
    x, err = inner(q, X0)
    if err > 1e-3 or np.any(x[:-1] <= 0.002):
        return np.full(12, 1e3)
    h = harmonics(coils_of(q, x))
    res = list(h[4:7] / B0 * 1e6)
    res += list(2e3 * np.minimum(x[:-1] - T_LO, 0))
    res += list(2e3 * np.maximum(x[:-1] - T_HI, 0))
    res.append(min(x[-1] - J_LO, 0) + max(x[-1] - J_HI, 0))
    # nine values so far; coils must not overlap
    edges = [0.0]
    for k in range(NM):
        edges += [q[2 * k] - q[2 * k + 1], q[2 * k] + q[2 * k + 1]]
    gaps = np.diff(edges)[::2]
    res.append(2e3 * min(np.min(gaps - 0.015), 0))
    res.append(2e3 * min(ZMAX - (q[2 * NM - 2] + q[2 * NM - 1]), 0))
    res.append(2e3 * min(ZMAX - (q[2 * NM] + q[2 * NM + 1]), 0))
    return np.array(res[:3] + [sum(res[3:8]), sum(res[8:13])] + res[13:]
                    + [0.0] * (12 - 5 - len(res[13:])))


if __name__ == '__main__':
    lo = np.array([0.02, 0.008, 0.10, 0.008, 0.22, 0.008, 0.45, 0.02, 0.25, 0.02])
    hi = np.array([0.15, 0.09, 0.32, 0.10, 0.50, 0.12, 0.68, 0.16, 0.68, 0.20])
    rng = np.random.default_rng(3)
    best = None
    for trial in range(150):
        q0 = lo + (hi - lo) * rng.random(10)
        if np.all(outer(q0) >= 999):
            continue
        try:
            s = least_squares(outer, q0, bounds=(lo, hi), x_scale='jac',
                              diff_step=1e-6, max_nfev=400)
        except Exception:
            continue
        if best is None or s.cost < best.cost:
            best = s
            print('trial', trial, 'cost', s.cost, flush=True)

    q = best.x
    x, err = inner(q, X0)
    rows = coils_of(q, x)
    h = harmonics(rows)
    print('inner error', err, 'J', x[-1], 'A/mm2')
    print('harmonics (ppm of B0 at %.3f m):' % R0, np.round(h[1:] / B0 * 1e6, 4))
    print('centre', h[0], 'moment', moment(rows), 'octupole', octupole(rows),
          'axis 3,4,5 m (mT):', total_axis(np.array([3.0, 4.0, 5.0]), rows) * 1e3)
    for r in rows:
        print('  r %.4f..%.4f  z %.4f..%.4f  %.3f MA-turns' %
              (r[0], r[1], r[2], r[3], r[4] * (r[1] - r[0]) * (r[3] - r[2]) * 1e-6))

    with open('mricoils.inc', 'w') as f:
        f.write("// Written by design_magnet.py: the coils with z > 0 of the multi-coil\n"
                "// magnet (each has a mirror image). r1, r2, z1, z2 in metres; the last\n"
                "// column is the sign of the current density (-1: shield coil).\n"
                "// Current density %.4f A/mm2 for 3 T.\n" % x[-1])
        f.write("const\n  MultiCoilCount = %d;\n"
                "  MultiCoils: array[0..%d, 0..4] of Double = (\n" % (NM + 1, NM))
        for k, r in enumerate(rows):
            f.write("    (%.7f, %.7f, %.7f, %.7f, %d)%s\n" %
                    (r[0], r[1], r[2], r[3], 1 if r[4] > 0 else -1,
                     "," if k < NM else ");"))
