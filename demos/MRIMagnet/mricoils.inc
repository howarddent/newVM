// Written by design_magnet.py: the coils with z > 0 of the multi-coil
// magnet (each has a mirror image). r1, r2, z1, z2 in metres; the last
// column is the sign of the current density (-1: shield coil).
// Current density 153.1130 A/mm2 for 3 T.
const
  MultiCoilCount = 5;
  MultiCoils: array[0..4, 0..4] of Double = (
    (0.5000000, 0.5268375, 0.0142526, 0.1008374, 1),
    (0.5000000, 0.5207493, 0.1298318, 0.1806196, 1),
    (0.5000000, 0.5274606, 0.1948491, 0.3447714, 1),
    (0.5000000, 0.5749308, 0.5206430, 0.7003757, 1),
    (0.9500000, 1.0221784, 0.6193469, 0.7029559, -1));
