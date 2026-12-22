"""Published 2D laminar backward-facing step benchmark values (ER = 2.0).

Geometry convention:
    Total channel height H = 1.0, step height h = 0.5, inlet height H_in = 0.5
    -> expansion ratio ER = H / H_in = 2.0, hydraulic diameter D_h = 2 H_in = H.
    Re = U_mean * H / nu = Re_Dh.

References:
    - D. K. Gartling (1990), "A test problem for outflow boundary conditions—
      flow over a backward-facing step," Int. J. Numer. Meth. Fluids, 11, 953-967.
      At Re = 800: x1/H = 6.10 (x1/h = 12.20), x2/H = 4.85, x3/H = 10.48.
    - E. Erturk (2008), "Numerical solutions of 2-D steady incompressible flow
      over a backward-facing step, Part I: High Reynolds number solutions,"
      Computers & Fluids, 37(6), 633-655.
      Primary lower-wall reattachment x1/h (ER = 2.0, long upstream channel).
    - Note: Armaly et al. (1983) used ER = 1.9423 and documented that physical
      flows become three-dimensional above Re ~ 400.
"""

from __future__ import annotations

# Erturk (2008) primary lower-wall reattachment length x1 / h (ER = 2.0)
ERTURK_2008_X1_OVER_H_STEP: dict[int, float] = {
    100: 2.922,
    200: 4.982,
    300: 6.751,
    400: 8.237,
    800: 11.834,
}

# Gartling (1990) benchmark separation/reattachment points normalized by H = 2h
GARTLING_1990_RE800 = {
    "x1_over_H": 6.10,   # Lower wall primary reattachment (x1 / h = 12.20)
    "x1_over_h": 12.20,
    "x2_over_H": 4.85,   # Upper wall separation point (x2 / h = 9.70)
    "x3_over_H": 10.48,  # Upper wall reattachment point (x3 / h = 20.96)
}
