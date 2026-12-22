"""Compare laminar vs. algebraic eddy-viscosity closures against published data.

Benchmarks tested honestly (showing both what improves and what degrades):
1. Plane channel flow (Re_m = 5600, ~Re_tau=180):
   - Laminar exact: Cf = 12 / Re_m
   - Turbulent correlation: Dean (1978) Cf = 0.073 * Re_m^(-0.25)
2. Lid-driven cavity (Re = 1000 vs Ghia 1982; coarse Re = 3200 stress test)
3. Backward-facing step (ER = 2.0, Re = 800 laminar benchmark vs. eddy viscosity)
   and high-Re BFS qualitative check vs. turbulent Driver & Seegmiller (1985)
   level (~6.3h, noting ER difference: 2.0 vs 1.125!).
"""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from fdm_flow import (
    SolverConfig,
    make_backward_facing_step_case,
    make_cavity_case,
    make_channel_case,
    make_prandtl_mixing_length,
    make_smagorinsky_2d,
    solve_flow,
)
from fdm_flow.boundary_layer import (
    extract_bfs_metrics,
    sample_centerline_u,
    wall_shear_along_horizontal_wall,
)
from validation.bfs_benchmarks import ERTURK_2008_X1_OVER_H_STEP
from validation.ghia_1982 import GHIA_U, GHIA_Y


def run_channel_comparison() -> None:
    re_m = 5600.0
    cf_lam = 12.0 / re_m
    cf_dean = 0.073 * (re_m ** -0.25)
    print(f"=== 1. Plane Channel (Re_m = {re_m:.0f}, ~Re_tau=180) ===")
    print(f"    Ref laminar Poiseuille Cf = {cf_lam:.5f} | Dean (1978) turbulent Cf = {cf_dean:.5f}")

    configs = [
        ("laminar", None, 0.025),
        ("smag_0.12", make_smagorinsky_2d(cs=0.12, wall_sides=("south", "north")), 0.020),
        ("smag_0.18", make_smagorinsky_2d(cs=0.18, wall_sides=("south", "north")), 0.015),
        ("prandtl", make_prandtl_mixing_length(wall_sides=("south", "north")), 0.008),
    ]
    for label, fn, dt in configs:
        case = make_channel_case(reynolds=re_m, nx=100, ny=48, channel_length=25.0)
        res = solve_flow(
            case,
            SolverConfig(advection="quick", dt=dt, max_steps=10000, tol=5e-5, check_every=200, eddy_viscosity=fn),
        )
        xs, _, cf_s = wall_shear_along_horizontal_wall(res, wall="south", j_wall=0)
        # Measure fully developed downstream region
        cf_dev = float(np.mean(cf_s[xs > 18.0]))
        nu_ratio = float(np.max(res.nu_eff) / (1.0 / re_m))
        err_dean = 100.0 * (cf_dev - cf_dean) / cf_dean
        # Centerline-to-mean velocity ratio (1.5 laminar Poiseuille, ~1.16-1.18 turbulent)
        uc, _ = res.cell_centered_velocity()
        u_max_over_um = float(np.max(uc[:, -3]))
        print(
            f"  {label:10s} | conv={str(res.converged):5s} | t={res.wall_time_s:5.2f}s | "
            f"Cf={cf_dev:.5f} ({err_dean:+6.1f}% vs Dean) | Umax/Um={u_max_over_um:.3f} | "
            f"max(nu_eff/nu)={nu_ratio:5.2f}"
        )


def run_cavity_comparison() -> None:
    print("\n=== 2. Cavity Re=1000 (64x64, QUICK) vs Ghia (1982) ===")
    for label, fn in (
        ("laminar", None),
        ("smag_0.10", make_smagorinsky_2d(cs=0.10)),
        ("smag_0.17", make_smagorinsky_2d(cs=0.17)),
    ):
        case = make_cavity_case(reynolds=1000, nx=64)
        res = solve_flow(
            case,
            SolverConfig(advection="quick", cfl=0.35, max_steps=15000, tol=1e-5, use_coarse_init=True, eddy_viscosity=fn),
        )
        y, up = sample_centerline_u(res, 0.5)
        rmse = float(np.sqrt(np.mean((np.interp(GHIA_Y, y, up) - GHIA_U[1000]) ** 2)))
        nu_ratio = float(np.max(res.nu_eff) / (1.0 / 1000.0))
        print(
            f"  {label:10s} | conv={str(res.converged):5s} | steps={res.steps:5d} | "
            f"t={res.wall_time_s:5.2f}s | u_RMSE={rmse:.5f} | max(nu_eff/nu)={nu_ratio:5.2f}"
        )


def run_bfs_comparison() -> None:
    print("\n=== 3. BFS Re=800 (ER=2.0, 240x40, QUICK) — laminar vs eddy viscosity ===")
    print(f"    Ref laminar Erturk (2008): x1/h = {ERTURK_2008_X1_OVER_H_STEP[800]:.3f}")
    for label, fn, dt in (
        ("laminar", None, 0.02),
        ("smag_0.12", make_smagorinsky_2d(cs=0.12, wall_sides=("south", "north")), 0.015),
        ("prandtl", make_prandtl_mixing_length(wall_sides=("south", "north")), 0.010),
    ):
        case = make_backward_facing_step_case(reynolds=800, nx=240, ny=40, downstream_length=30.0)
        res = solve_flow(
            case,
            SolverConfig(advection="quick", dt=dt, max_steps=12000, tol=1e-4, check_every=200, eddy_viscosity=fn),
        )
        m = extract_bfs_metrics(res)
        nu_ratio = float(np.max(res.nu_eff) / (1.0 / 800.0))
        x1h = f"{m['x1_over_h']:.3f}" if m["x1_over_h"] is not None else "n/a"
        x2h = f"{m['x2_over_H']:.3f}" if m["x2_over_H"] is not None else "n/a"
        x3h = f"{m['x3_over_H']:.3f}" if m["x3_over_H"] is not None else "n/a"
        print(
            f"  {label:10s} | conv={str(res.converged):5s} | t={res.wall_time_s:5.2f}s | "
            f"x1/h={x1h:>6s} | top=[{x2h}, {x3h}] | max(nu_eff/nu)={nu_ratio:5.2f}"
        )

    print("\n=== 4. High-Re BFS Re=10,000 (ER=2.0, 200x40, qualitative vs Driver & Seegmiller ~6.3h at ER=1.125) ===")
    for label, fn, dt in (
        ("laminar", None, 0.015),
        ("smag_0.15", make_smagorinsky_2d(cs=0.15, wall_sides=("south", "north")), 0.012),
        ("prandtl", make_prandtl_mixing_length(wall_sides=("south", "north")), 0.005),
    ):
        case = make_backward_facing_step_case(reynolds=10000, nx=200, ny=40, downstream_length=25.0)
        try:
            res = solve_flow(
                case,
                SolverConfig(advection="quick", dt=dt, max_steps=8000, tol=1e-4, check_every=200, eddy_viscosity=fn),
            )
            m = extract_bfs_metrics(res)
            nu_ratio = float(np.max(res.nu_eff) / (1.0 / 10000.0))
            x1h = f"{m['x1_over_h']:.3f}" if m["x1_over_h"] is not None else "n/a"
            print(
                f"  {label:10s} | conv={str(res.converged):5s} | t={res.wall_time_s:5.2f}s | "
                f"res={res.residual_linf:.2e} | x1/h={x1h:>6s} | max(nu_eff/nu)={nu_ratio:6.2f}"
            )
        except FloatingPointError as exc:
            print(f"  {label:10s} | DIVERGED: {exc}")


if __name__ == "__main__":
    run_channel_comparison()
    run_cavity_comparison()
    run_bfs_comparison()
