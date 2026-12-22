"""2D incompressible finite-difference solver on a staggered MAC grid.

Pure vectorized NumPy + SciPy (no Cython or Numba) so the same source code
runs natively, in Pyodide, and exports clean arrays/scalars to JSON for
https://jpescudero.github.io.
"""

from .cases import (
    BoundaryCondition,
    CaseSpec,
    make_backward_facing_step_case,
    make_cavity_case,
    make_forward_facing_step_case,
)
from .grid import MACGrid
from .solver import FlowResult, SolverConfig, solve_flow

__all__ = [
    "BoundaryCondition",
    "CaseSpec",
    "FlowResult",
    "MACGrid",
    "SolverConfig",
    "make_backward_facing_step_case",
    "make_cavity_case",
    "make_forward_facing_step_case",
    "solve_flow",
]
