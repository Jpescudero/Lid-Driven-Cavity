"""CLI validation runner for the 2D laminar forward-facing step (FFS)."""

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

from fdm_flow import SolverConfig, make_forward_facing_step_case, solve_flow
from fdm_flow.boundary_layer import (
    compute_streamfunction,
    extract_ffs_metrics,
    wall_shear_along_horizontal_wall,
)


def run_ffs_case(
    reynolds: int,
    nx: int,
    ny: int,
    upstream_length: float,
    downstream_length: float,
    scheme: str,
    dt: float,
    tol: float,
    max_steps: int,
):
    case = make_forward_facing_step_case(
        reynolds=reynolds,
        nx=nx,
        ny=ny,
        upstream_length=upstream_length,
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
    metrics = extract_ffs_metrics(res)
    return res, metrics


def save_ffs_plot(pack: list[tuple], out_path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(pack)
    fig, axes = plt.subplots(n, 2, figsize=(14.5, 3.2 * n), gridspec_kw={"width_ratios": [2.2, 1.0]})
    if n == 1:
        axes = axes[np.newaxis, :]

    for row, (reynolds, res, m) in enumerate(pack):
        g = res.case.grid
        meta = res.case.metadata or {}
        x_step = float(meta.get("x_step", 0.0))
        h_step = float(meta.get("step_height", 0.5))
        j_step = int(meta.get("j_step", 0))
        uc, vc = res.cell_centered_velocity()
        speed = np.hypot(uc, vc)

        ax_f = axes[row, 0]
        im = ax_f.contourf(g.xc - x_step, g.yc, speed, levels=24, cmap="viridis")
        psi = compute_streamfunction(res)
        xs = np.linspace(0.0, g.lx, g.nx + 1) - x_step
        ys = np.linspace(0.0, g.ly, g.ny + 1)
        q_in = float(m["q_in"] or 1.0)
        # Draw zero-contour to highlight both upstream & top-of-step recirculation bubbles
        if psi.min() < -1e-5:
            ax_f.contour(xs, ys, psi, levels=np.linspace(psi.min(), -1e-5, 5), colors="#ff922b", linewidths=0.9)
        ax_f.contour(xs, ys, psi, levels=np.linspace(0.0, q_in, 12), colors="white", linewidths=0.7, alpha=0.85)
        ax_f.contourf(g.xc - x_step, g.yc, g.solid_mask.astype(float), levels=[0.5, 1.5], colors=["#343a40"])

        if m["x_sep_upstream_over_h"] is not None:
            ax_f.plot(-m["x_sep_upstream_over_h"] * h_step, 0.0, "ro", ms=6, clip_on=False,
                      label=f"sep up={m['x_sep_upstream_over_h']:.2f}h")
        if m["x_reattach_top_over_h"] is not None:
            ax_f.plot(m["x_reattach_top_over_h"] * h_step, h_step, "c^", ms=6, clip_on=False,
                      label=f"reatt top={m['x_reattach_top_over_h']:.2f}h")

        ax_f.set_xlim(-min(3.5, x_step), min(8.0, g.lx - x_step))
        ax_f.set_ylim(0.0, g.ly)
        ax_f.set_title(f"FFS Re={reynolds} (CR=2.0) | {res.wall_time_s:.1f}s | Pois={m['outlet_poiseuille_rmse']:.4f}")
        ax_f.set_xlabel("(x - x_step) / H")
        ax_f.set_ylabel("y / H")
        ax_f.legend(loc="upper right", fontsize=8)
        fig.colorbar(im, ax=ax_f, fraction=0.025, pad=0.02)

        ax_t = axes[row, 1]
        x_up, _, cf_up = wall_shear_along_horizontal_wall(res, wall="south", j_wall=0)
        x_top, _, cf_top = wall_shear_along_horizontal_wall(res, wall="south", j_wall=j_step)
        ax_t.plot(x_up - x_step, cf_up, color="#0f4c81", lw=1.4, label="Cf antes (y=0)")
        ax_t.plot(x_top - x_step, cf_top, color="#d9480f", lw=1.4, label="Cf sobre escalón")
        ax_t.axhline(0.0, color="k", lw=0.8, ls="--")
        ax_t.set_xlim(-min(3.0, x_step), min(6.0, g.lx - x_step))
        ax_t.set_title(f"Re={reynolds} — Cf pared inferior / escalón")
        ax_t.set_xlabel("(x - x_step) / H")
        ax_t.set_ylabel("Cf = 2 τw*")
        ax_t.grid(True, alpha=0.3)
        ax_t.legend(fontsize=8)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate 2D laminar FFS (conservation, Poiseuille recovery, bubbles).")
    parser.add_argument("--re-list", type=int, nargs="+", default=[100, 200, 400])
    parser.add_argument("--nx", type=int, default=200)
    parser.add_argument("--ny", type=int, default=40)
    parser.add_argument("--upstream", type=float, default=6.0)
    parser.add_argument("--downstream", type=float, default=14.0)
    parser.add_argument("--scheme", type=str, default="quick", choices=("central", "upwind1", "quick", "hybrid"))
    parser.add_argument("--dt", type=float, default=0.004)
    parser.add_argument("--tol", type=float, default=1e-5)
    parser.add_argument("--max-steps", type=int, default=15000)
    parser.add_argument("--plot", type=str, default="")
    args = parser.parse_args()

    print(
        f"=== Validación Forward-Facing Step (CR=2.0) | {args.nx}x{args.ny} | {args.scheme} | "
        f"L_up={args.upstream}, L_down={args.downstream} ==="
    )
    print(
        f"{'Re':>5} {'conv':>5} {'steps':>6} {'t(s)':>6} {'max_div':>9} {'mass_err':>9} "
        f"{'x_sep/h':>8} {'y_step/h':>8} {'x_top/h':>8} {'Pois_RMSE':>10}"
    )

    pack = []
    for reynolds in args.re_list:
        res, m = run_ffs_case(
            reynolds=reynolds,
            nx=args.nx,
            ny=args.ny,
            upstream_length=args.upstream,
            downstream_length=args.downstream,
            scheme=args.scheme,
            dt=args.dt,
            tol=args.tol,
            max_steps=args.max_steps,
        )
        fmt = lambda v: f"{v:>8.3f}" if v is not None else "     n/a"
        print(
            f"{reynolds:>5} {str(res.converged):>5} {res.steps:>6d} {res.wall_time_s:>6.2f} "
            f"{res.max_div:>9.2e} {m['mass_error_rel']:>9.2e} "
            f"{fmt(m['x_sep_upstream_over_h'])} {fmt(m['y_reattach_step_over_h'])} "
            f"{fmt(m['x_reattach_top_over_h'])} {m['outlet_poiseuille_rmse']:>10.5f}"
        )
        pack.append((reynolds, res, m))

    if args.plot:
        out_path = Path(args.plot)
        save_ffs_plot(pack, out_path)
        print(f"\nFigura guardada en: {out_path}")


if __name__ == "__main__":
    main()
