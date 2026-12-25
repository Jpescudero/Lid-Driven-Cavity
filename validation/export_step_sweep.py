"""CLI exporter for multi-height BFS and FFS sweep JSON bundles."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from fdm_flow.sweeps import (
    DEFAULT_STEP_HEIGHTS,
    build_step_sweep_bundle,
    export_step_sweep_json,
    run_step_sweep,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run BFS & FFS step-height sweeps and export toggle/slider JSON."
    )
    parser.add_argument("--reynolds", type=float, default=400.0)
    parser.add_argument(
        "--step-heights", type=float, nargs="+", default=list(DEFAULT_STEP_HEIGHTS)
    )
    parser.add_argument("--top-bc", type=str, default="slip", choices=("slip", "wall"))
    parser.add_argument(
        "--inlet-profile",
        type=str,
        default=None,
        choices=("poiseuille", "half_poiseuille"),
    )
    parser.add_argument("--ny", type=int, default=40)
    parser.add_argument("--bfs-nx", type=int, default=240)
    parser.add_argument("--bfs-downstream", type=float, default=30.0)
    parser.add_argument("--ffs-nx", type=int, default=200)
    parser.add_argument("--ffs-upstream", type=float, default=6.0)
    parser.add_argument("--ffs-downstream", type=float, default=14.0)
    parser.add_argument("--tol", type=float, default=1e-5)
    parser.add_argument("--max-steps", type=int, default=20000)
    parser.add_argument("--stride-x", type=int, default=2)
    parser.add_argument("--round-digits", type=int, default=4)
    parser.add_argument(
        "--out", type=str, default="validation/outputs/step_sweep_bundle.json"
    )
    args = parser.parse_args()

    print(
        f"=== Running BFS & FFS step-height sweep | Re={args.reynolds:.0f} | "
        f"top_bc={args.top_bc} | heights={args.step_heights} ==="
    )
    bfs_entries = run_step_sweep(
        "backward_facing_step",
        reynolds=args.reynolds,
        step_heights=args.step_heights,
        top_bc=args.top_bc,  # type: ignore[arg-type]
        inlet_profile=args.inlet_profile,  # type: ignore[arg-type]
        nx=args.bfs_nx,
        ny=args.ny,
        downstream_length=args.bfs_downstream,
        tol=args.tol,
        max_steps=args.max_steps,
    )
    print("\nBFS summary:")
    print(f"{'h/H':>6} {'ER':>6} {'conv':>5} {'steps':>6} {'x1/h':>7} {'x1/H':>7} {'dp':>8} {'Pois_RMSE':>10}")
    for e in bfs_entries:
        m = e.metrics
        er = float((e.result.case.metadata or {})["expansion_ratio"])
        x1h = f"{m['x1_over_h']:.3f}" if m["x1_over_h"] is not None else "n/a"
        x1H = f"{m['x1_over_H']:.3f}" if m["x1_over_H"] is not None else "n/a"
        print(
            f"{(e.result.case.metadata or {})['step_height']:>6.2f} {er:>6.2f} "
            f"{str(e.result.converged):>5} {e.result.steps:>6d} {x1h:>7s} {x1H:>7s} "
            f"{m['pressure_drop']:>8.4f} {m['outlet_poiseuille_rmse']:>10.5f}"
        )

    ffs_entries = run_step_sweep(
        "forward_facing_step",
        reynolds=args.reynolds,
        step_heights=args.step_heights,
        top_bc=args.top_bc,  # type: ignore[arg-type]
        inlet_profile=args.inlet_profile,  # type: ignore[arg-type]
        nx=args.ffs_nx,
        ny=args.ny,
        upstream_length=args.ffs_upstream,
        downstream_length=args.ffs_downstream,
        tol=args.tol,
        max_steps=args.max_steps,
    )
    print("\nFFS summary:")
    print(f"{'h/H':>6} {'CR':>6} {'conv':>5} {'steps':>6} {'xsep/h':>7} {'xtop/h':>7} {'u_max':>7} {'dp':>8} {'Pois_RMSE':>10}")
    for e in ffs_entries:
        m = e.metrics
        cr = float((e.result.case.metadata or {})["contraction_ratio"])
        xs = f"{m['x_sep_upstream_over_h']:.3f}" if m["x_sep_upstream_over_h"] is not None else "n/a"
        xt = f"{m['x_reattach_top_over_h']:.3f}" if m["x_reattach_top_over_h"] is not None else "n/a"
        print(
            f"{(e.result.case.metadata or {})['step_height']:>6.2f} {cr:>6.2f} "
            f"{str(e.result.converged):>5} {e.result.steps:>6d} {xs:>7s} {xt:>7s} "
            f"{m['u_max']:>7.3f} {m['pressure_drop']:>8.4f} {m['outlet_poiseuille_rmse']:>10.5f}"
        )

    bundle = build_step_sweep_bundle(
        bfs_entries,
        ffs_entries,
        include_fields=True,
        stride_x=args.stride_x,
        round_digits=args.round_digits,
    )
    out_path = export_step_sweep_json(bundle, args.out)
    size_kb = out_path.stat().st_size / 1024.0
    print(f"\nExported web JSON bundle to {out_path} ({size_kb:.1f} KB)")


if __name__ == "__main__":
    main()
