"""CLI validation runner for the 2D laminar backward-facing step (BFS)."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from fdm_flow import SolverConfig, make_backward_facing_step_case, solve_flow
from fdm_flow.boundary_layer import (
    compute_streamfunction,
    extract_bfs_metrics,
    wall_shear_along_horizontal_wall,
)
from validation.bfs_benchmarks import ERTURK_2008_X1_OVER_H_STEP, GARTLING_1990_RE800


def run_bfs_case(
    reynolds: int,
    nx: int,
    ny: int,
    downstream_length: float,
    inlet_length: float,
    scheme: str,
    dt: float,
    tol: float,
    max_steps: int,
):
    case = make_backward_facing_step_case(
        reynolds=reynolds,
        nx=nx,
        ny=ny,
        inlet_length=inlet_length,
        downstream_length=downstream_length,
    )
    cfg = SolverConfig(
        advection=scheme,  # type: ignore[arg-type]
        dt=dt,
        theta=0.5,
        max_steps=max_steps,
        tol=tol,
        check_every=100,
        min_steps=400,
        use_coarse_init=False,
    )
    res = solve_flow(case, cfg)
    metrics = extract_bfs_metrics(res)
    return res, metrics


def save_bfs_plot(pack: list[tuple], out_path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(pack)
    fig, axes = plt.subplots(n, 2, figsize=(14.5, 3.1 * n), gridspec_kw={"width_ratios": [2.2, 1.0]})
    if n == 1:
        axes = axes[np.newaxis, :]

    for row, (reynolds, res, m) in enumerate(pack):
        g = res.case.grid
        uc, vc = res.cell_centered_velocity()
        speed = np.hypot(uc, vc)
        x_step = float((res.case.metadata or {}).get("x_step", 0.0))

        ax_f = axes[row, 0]
        im = ax_f.contourf(g.xc - x_step, g.yc, speed, levels=24, cmap="viridis")
        psi = compute_streamfunction(res)
        xs = np.linspace(0.0, g.lx, g.nx + 1) - x_step
        ys = np.linspace(0.0, g.ly, g.ny + 1)
        # Negative psi marks lower recirculation; psi > q_in marks upper bubble
        q_in = float(m["q_in"] or 0.5)
        levels_neg = np.linspace(psi.min(), -1e-4, 6) if psi.min() < -1e-4 else []
        levels_main = np.linspace(0.02, q_in - 0.02, 10)
        levels_top = np.linspace(q_in + 1e-4, psi.max(), 6) if psi.max() > q_in + 1e-4 else []
        for lv in (levels_neg, levels_main, levels_top):
            if len(lv) > 0:
                ax_f.contour(xs, ys, psi, levels=lv, colors="white", linewidths=0.7, alpha=0.85)
        if np.any(g.solid_mask):
            ax_f.contourf(g.xc - x_step, g.yc, g.solid_mask.astype(float), levels=[0.5, 1.5], colors=["#343a40"])
        if m["x1_over_H"] is not None:
            ax_f.plot(m["x1_over_H"], 0.0, "ro", ms=6, clip_on=False, label=f"x1/H={m['x1_over_H']:.2f}")
        if m["x2_over_H"] is not None and m["x3_over_H"] is not None:
            ax_f.plot([m["x2_over_H"], m["x3_over_H"]], [1.0, 1.0], "c^", ms=6, clip_on=False,
                      label=f"sup: [{m['x2_over_H']:.2f}, {m['x3_over_H']:.2f}]")
        ax_f.set_xlim(-x_step, min(16.0, g.lx - x_step))
        ax_f.set_ylim(0.0, g.ly)
        ax_f.set_title(
            f"BFS Re={reynolds} (ER=2.0) | x1/h={m['x1_over_h']:.2f} "
            f"(Erturk={ERTURK_2008_X1_OVER_H_STEP[reynolds]:.2f}) | {res.wall_time_s:.1f}s"
        )
        ax_f.set_xlabel("(x - x_step) / H")
        ax_f.set_ylabel("y / H")
        ax_f.legend(loc="upper right", fontsize=8)
        fig.colorbar(im, ax=ax_f, fraction=0.025, pad=0.02)

        ax_t = axes[row, 1]
        xs_s, _, cf_s = wall_shear_along_horizontal_wall(res, wall="south", j_wall=0)
        xs_n, _, cf_n = wall_shear_along_horizontal_wall(res, wall="north", j_wall=g.ny - 1)
        ax_t.plot(xs_s - x_step, cf_s, color="#0f4c81", lw=1.4, label="Cf pared inf.")
        ax_t.plot(xs_n - x_step, cf_n, color="#d9480f", lw=1.4, label="Cf pared sup.")
        ax_t.axhline(0.0, color="k", lw=0.8, ls="--")
        ax_t.set_xlim(0.0, min(16.0, g.lx - x_step))
        ax_t.set_title(f"Re={reynolds} — Cf paredes (Pois RMSE={m['outlet_poiseuille_rmse']:.4f})")
        ax_t.set_xlabel("(x - x_step) / H")
        ax_t.set_ylabel("Cf = 2 τw*")
        ax_t.grid(True, alpha=0.3)
        ax_t.legend(fontsize=8)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate 2D laminar BFS vs. Gartling (1990) & Erturk (2008).")
    parser.add_argument("--re-list", type=int, nargs="+", default=[100, 200, 400, 800])
    parser.add_argument("--nx", type=int, default=240)
    parser.add_argument("--ny", type=int, default=40)
    parser.add_argument("--downstream", type=float, default=30.0)
    parser.add_argument("--inlet-length", type=float, default=0.0)
    parser.add_argument("--scheme", type=str, default="quick", choices=("central", "upwind1", "quick", "hybrid"))
    parser.add_argument("--dt", type=float, default=0.02)
    parser.add_argument("--tol", type=float, default=1e-5)
    parser.add_argument("--max-steps", type=int, default=18000)
    parser.add_argument("--plot", type=str, default="")
    args = parser.parse_args()

    print(
        f"=== Validación Backward-Facing Step (ER=2.0) | {args.nx}x{args.ny} | {args.scheme} | "
        f"L_in={args.inlet_length}, L_down={args.downstream} ==="
    )
    print(
        f"{'Re':>5} {'conv':>5} {'steps':>6} {'t(s)':>6} {'max_div':>9} {'mass_err':>9} "
        f"{'x1/H':>7} {'x1/h':>7} {'Erturk':>7} {'x2/H':>7} {'x3/H':>7} {'Pois_RMSE':>10}"
    )

    pack = []
    for reynolds in args.re_list:
        res, m = run_bfs_case(
            reynolds=reynolds,
            nx=args.nx,
            ny=args.ny,
            downstream_length=args.downstream,
            inlet_length=args.inlet_length,
            scheme=args.scheme,
            dt=args.dt,
            tol=args.tol,
            max_steps=args.max_steps,
        )
        fmt = lambda v: f"{v:>7.3f}" if v is not None else "    n/a"
        print(
            f"{reynolds:>5} {str(res.converged):>5} {res.steps:>6d} {res.wall_time_s:>6.2f} "
            f"{res.max_div:>9.2e} {m['mass_error_rel']:>9.2e} "
            f"{fmt(m['x1_over_H'])} {fmt(m['x1_over_h'])} "
            f"{ERTURK_2008_X1_OVER_H_STEP[reynolds]:>7.3f} "
            f"{fmt(m['x2_over_H'])} {fmt(m['x3_over_H'])} {m['outlet_poiseuille_rmse']:>10.5f}"
        )
        if reynolds == 800:
            print(
                f"      Ref Gartling (1990) Re=800: x1/H={GARTLING_1990_RE800['x1_over_H']:.2f}, "
                f"x2/H={GARTLING_1990_RE800['x2_over_H']:.2f}, x3/H={GARTLING_1990_RE800['x3_over_H']:.2f}"
            )
        pack.append((reynolds, res, m))

    if args.plot:
        out_path = Path(args.plot)
        save_bfs_plot(pack, out_path)
        print(f"\nFigura guardada en: {out_path}")


if __name__ == "__main__":
    main()
