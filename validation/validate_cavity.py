"""CLI validation runner for the 2D laminar lid-driven cavity vs. Ghia (1982)."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import numpy as np

# Ensure local src/ is importable when invoked directly as a script.
REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from fdm_flow import SolverConfig, make_cavity_case, solve_flow
from fdm_flow.boundary_layer import (
    cavity_bottom_boundary_layer,
    cavity_lid_boundary_layer,
    compute_streamfunction,
    find_primary_vortex,
    sample_centerline_u,
    sample_centerline_v,
)
from validation.ghia_1982 import (
    GHIA_PRIMARY_VORTEX,
    GHIA_U,
    GHIA_V,
    GHIA_V_TYPO_INDICES,
    GHIA_X,
    GHIA_Y,
)


def evaluate_vs_ghia(reynolds: int, nx: int, scheme: str, tol: float, max_steps: int):
    case = make_cavity_case(reynolds=reynolds, nx=nx)
    cfg = SolverConfig(
        advection=scheme,  # type: ignore[arg-type]
        cfl=0.35,
        theta=0.5,
        max_steps=max_steps,
        tol=tol,
        check_every=50,
        use_coarse_init=nx >= 64,
    )
    res = solve_flow(case, cfg)

    y, u_prof = sample_centerline_u(res, 0.5)
    x, v_prof = sample_centerline_v(res, 0.5)
    u_interp = np.interp(GHIA_Y, y, u_prof)
    v_interp = np.interp(GHIA_X, x, v_prof)

    u_ref = GHIA_U[reynolds]
    v_ref = GHIA_V[reynolds]
    u_err = u_interp - u_ref
    v_err = v_interp - v_ref

    mask_v = np.ones(v_ref.size, dtype=bool)
    for bad_i in GHIA_V_TYPO_INDICES.get(reynolds, ()):
        mask_v[bad_i] = False

    u_rmse = float(np.sqrt(np.mean(u_err * u_err)))
    u_max = float(np.max(np.abs(u_err)))
    v_rmse = float(np.sqrt(np.mean(v_err[mask_v] * v_err[mask_v])))
    v_max = float(np.max(np.abs(v_err[mask_v])))

    vortex = find_primary_vortex(res)
    bl_lid = cavity_lid_boundary_layer(res, 0.5)
    bl_bot = cavity_bottom_boundary_layer(res, 0.5)
    return res, (u_rmse, u_max, v_rmse, v_max), vortex, (bl_lid, bl_bot), (y, u_prof, x, v_prof)


def save_validation_plot(results_pack: list[tuple], out_path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n_re = len(results_pack)
    fig, axes = plt.subplots(n_re, 3, figsize=(13.5, 3.8 * n_re))
    if n_re == 1:
        axes = axes[np.newaxis, :]

    for row, (reynolds, res, metrics, vortex, bl_pair, profiles) in enumerate(results_pack):
        bl_lid, bl_bot = bl_pair
        y, u_prof, x, v_prof = profiles
        g = res.case.grid
        u_rmse, _, v_rmse, _ = metrics

        # Panel 1: u(0.5, y) vs Ghia
        ax_u = axes[row, 0]
        ax_u.plot(u_prof, y, color="#0f4c81", lw=1.8, label=f"MAC {g.nx}x{g.ny}")
        ax_u.scatter(GHIA_U[reynolds], GHIA_Y, color="#d9480f", s=22, zorder=4, label="Ghia (1982)")
        ax_u.set_title(f"Re={reynolds} — u(0.5, y) | RMSE={u_rmse:.4f}")
        ax_u.set_xlabel("u / U_lid")
        ax_u.set_ylabel("y / L")
        ax_u.grid(True, alpha=0.3)
        ax_u.legend(fontsize=8)

        # Panel 2: v(x, 0.5) vs Ghia
        ax_v = axes[row, 1]
        ax_v.plot(x, v_prof, color="#0f4c81", lw=1.8, label=f"MAC {g.nx}x{g.ny}")
        mask_v = np.ones(GHIA_X.size, dtype=bool)
        for bad_i in GHIA_V_TYPO_INDICES.get(reynolds, ()):
            mask_v[bad_i] = False
        ax_v.scatter(
            GHIA_X[mask_v], GHIA_V[reynolds][mask_v], color="#d9480f", s=22, zorder=4, label="Ghia (1982)"
        )
        if not np.all(mask_v):
            ax_v.scatter(
                GHIA_X[~mask_v],
                GHIA_V[reynolds][~mask_v],
                facecolors="none",
                edgecolors="#6c757d",
                s=34,
                zorder=4,
                label="Typo 1982",
            )
        ax_v.set_title(f"Re={reynolds} — v(x, 0.5) | RMSE={v_rmse:.4f}")
        ax_v.set_xlabel("x / L")
        ax_v.set_ylabel("v / U_lid")
        ax_v.grid(True, alpha=0.3)
        ax_v.legend(fontsize=8)

        # Panel 3: streamlines + speed magnitude
        ax_s = axes[row, 2]
        uc, vc = res.cell_centered_velocity()
        speed = np.hypot(uc, vc)
        cf = ax_s.contourf(g.xc, g.yc, speed, levels=24, cmap="viridis")
        psi = compute_streamfunction(res)
        xs = np.linspace(0.0, g.lx, g.nx + 1)
        ys = np.linspace(0.0, g.ly, g.ny + 1)
        levels = np.linspace(psi.min(), -1e-4, 14)
        ax_s.contour(xs, ys, psi, levels=levels, colors="white", linewidths=0.7, alpha=0.9)
        ax_s.plot(vortex.x, vortex.y, "r+", ms=8, mew=1.8, label="Centro vórtice")
        ax_s.set_aspect("equal")
        ax_s.set_title(
            f"Re={reynolds} — ψ ({res.wall_time_s:.2f}s, δ99_inf={bl_bot.delta_99:.2f}, {bl_bot.nodes_in_delta99} nodos)"
        )
        ax_s.set_xlabel("x / L")
        ax_s.set_ylabel("y / L")
        fig.colorbar(cf, ax=ax_s, fraction=0.046, pad=0.04)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def run_grid_convergence(reynolds: int = 400, scheme: str = "central") -> None:
    print(f"\n=== Convergencia de malla (Re={reynolds}, esquema={scheme}) ===")
    print(f"{'Malla':>9} {'u_RMSE':>10} {'v_RMSE':>10} {'max_div':>10} {'Pe_max':>8} {'t(s)':>7} {'steps':>7}")
    for nx in (32, 64, 128):
        res, (u_rmse, _, v_rmse, _), _, _, _ = evaluate_vs_ghia(
            reynolds=reynolds, nx=nx, scheme=scheme, tol=1e-6, max_steps=20000
        )
        print(
            f"{nx:>4}x{nx:<4} {u_rmse:>10.5f} {v_rmse:>10.5f} "
            f"{res.max_div:>10.2e} {res.pe_cell_max:>8.2f} {res.wall_time_s:>7.2f} {res.steps:>7d}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate MAC cavity solver vs. Ghia (1982).")
    parser.add_argument("--nx", type=int, default=96, help="Grid resolution nx=ny (default: 96)")
    parser.add_argument("--scheme", type=str, default="central", choices=("central", "upwind1", "quick", "hybrid"))
    parser.add_argument("--tol", type=float, default=1e-6)
    parser.add_argument("--max-steps", type=int, default=20000)
    parser.add_argument("--convergence", action="store_true", help="Also run 32/64/128 grid convergence at Re=400.")
    parser.add_argument("--plot", type=str, default="", help="Optional path to save validation PNG.")
    args = parser.parse_args()

    print(f"=== Validación Lid-Driven Cavity vs Ghia et al. (1982) | {args.nx}x{args.nx} | {args.scheme} ===")
    print(
        f"{'Re':>5} {'conv':>5} {'steps':>6} {'t(s)':>6} {'ms/it':>6} {'max_div':>9} "
        f"{'Pe_max':>7} {'u_RMSE':>8} {'v_RMSE':>8} {'u_max':>8} {'v_max':>8} "
        f"{'Cf_lid':>8} {'δ99_bot':>8} {'n_bot':>5}"
    )

    pack = []
    for reynolds in (100, 400, 1000):
        res, metrics, vortex, bl_pair, profiles = evaluate_vs_ghia(
            reynolds=reynolds, nx=args.nx, scheme=args.scheme, tol=args.tol, max_steps=args.max_steps
        )
        bl_lid, bl_bot = bl_pair
        u_rmse, u_max, v_rmse, v_max = metrics
        print(
            f"{reynolds:>5} {str(res.converged):>5} {res.steps:>6d} {res.wall_time_s:>6.2f} "
            f"{res.time_per_step_ms:>6.2f} {res.max_div:>9.2e} {res.pe_cell_max:>7.2f} "
            f"{u_rmse:>8.5f} {v_rmse:>8.5f} {u_max:>8.5f} {v_max:>8.5f} "
            f"{bl_lid.cf:>8.4f} {bl_bot.delta_99:>8.4f} {bl_bot.nodes_in_delta99:>5d}"
        )
        gx, gy, gpsi = GHIA_PRIMARY_VORTEX[reynolds]
        print(
            f"      Vórtice primario: ({vortex.x:.4f}, {vortex.y:.4f}), ψ_min={vortex.psi_min:.6f} "
            f"| Ghia: ({gx:.4f}, {gy:.4f}), ψ_min={gpsi:.6f}"
        )
        print(
            f"      BL pared inferior (x=0.5): δ99={bl_bot.delta_99:.4f}, δ*={bl_bot.delta_star:.4f}, "
            f"θ={bl_bot.theta:.4f}, H={bl_bot.shape_factor:.2f}, Cf={bl_bot.cf:.4f}, "
            f"resuelta={bl_bot.resolved}"
        )
        if reynolds in GHIA_V_TYPO_INDICES:
            _, _, x, v_prof = profiles
            idx = GHIA_V_TYPO_INDICES[reynolds][0]
            v_at_typo = float(np.interp(GHIA_X[idx], x, v_prof))
            print(
                f"      Nota Ghia Table II typo (Re={reynolds}, x={GHIA_X[idx]}): "
                f"publicado={GHIA_V[reynolds][idx]:.5f}, calculado={v_at_typo:.5f}"
            )
        pack.append((reynolds, res, metrics, vortex, bl_pair, profiles))

    if args.convergence:
        run_grid_convergence(reynolds=400, scheme=args.scheme)

    if args.plot:
        out_path = Path(args.plot)
        save_validation_plot(pack, out_path)
        print(f"\nFigura guardada en: {out_path}")


if __name__ == "__main__":
    main()
