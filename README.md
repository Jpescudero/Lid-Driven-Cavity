# Lid-Driven Cavity, Backward-Facing Step & Forward-Facing Step (FDM 2D)

Solver en diferencias finitas **2D incompresible** sobre malla escalonada **MAC (*Marker-and-Cell*)**, escrito en **Python vectorizado (`numpy` + `scipy.sparse`)** sin Cython ni Numba — compatible con ejecución local, **Pyodide** y exportación JSON para [jpescudero.github.io](https://jpescudero.github.io/).

> **Origen del proyecto:** Nace de un trabajo de simulación de la universidad (**2014**) programado a mano en MATLAB (`PROBLEMA_DE_LA_CAVIDAD.m`, *Software Simulation Project*). En **2026**, apoyándome en **IA**, lo he depurado, corregido, reescrito con rigor y ampliado con geometrías de escalón para publicarlo bien documentado y validado.

---

## Alcance físico

- **Validado (laminar 2D incompresible):**
  - *Lid-Driven Cavity* ($\text{Re} = 100, 400, 1000$) frente a **Ghia, Ghia & Shin (1982)**.
  - *Backward-Facing Step* ($\text{ER} = 2.0$, $\text{Re} = 100, 200, 400, 800$) frente a **Erturk (2008)**, **Gartling (1990)** y recuperación analítica de Poiseuille.
  - *Forward-Facing Step* ($\text{CR} = 2.0$, $\text{Re} = 100, 200, 400$): doble burbuja de separación, conservación global de masa (`~0.00`) y recuperación analítica de Poiseuille contraído.
- **Límites explícitos:** No modela flujo compresible ni capa límite aeronáutica real a `M = 0.2 @ 22 000 ft` ($\text{Re}/m \approx 2.4\times 10^6$) o `M = 0.85` (eso corresponde a herramientas RANS/compresibles como OpenFOAM o SU2).

---

## Estructura del repositorio

```text
.
├── PROBLEMA_DE_LA_CAVIDAD.m  # Script histórico de 2014 en MATLAB (referencia ω-ψ)
├── src/fdm_flow/
│   ├── grid.py              # Malla escalonada MAC 2D y máscara de sólidos
│   ├── cases.py             # cavity, backward_facing_step, forward_facing_step
│   ├── solver.py            # Proyección incremental Van Kan (AB2 + Crank-Nicolson + splu)
│   └── boundary_layer.py    # ψ, ω, vórtices, τw, Cf, δ99/δ*/θ/H y métricas de separación
├── validation/              # Tablas de referencia y scripts CLI de validación
├── tests/                   # Suite pytest automatizada (11/11 tests)
├── notebooks/
│   └── 01_fdm_flow_walkthrough.ipynb  # Recorrido técnico paso a paso (ecuaciones → código → validación)
└── docs/
    └── NOTEBOOK_ARCHITECTURE.md
```

*(Los documentos históricos pesados de 2014 viven en local dentro de `Trabajos Anteriores/`, excluido en `.gitignore`.)*

---

## Uso rápido

```bash
# Instalar en modo editable (con matplotlib y pytest)
pip install -e ".[dev]"

# Ejecutar suite completa de validación
pytest -v

# Validaciones CLI con gráficas
python validation/validate_cavity.py --nx 64 --scheme quick --plot validation/outputs/cavity.png
python validation/validate_bfs.py --plot validation/outputs/bfs.png
python validation/validate_ffs.py --plot validation/outputs/ffs.png
```

---

## Hoja de ruta

- [x] **Fases 0–3:** Solver MAC 2D laminar validado en Cavidad, BFS y FFS + suite `pytest`.
- [x] **Notebook explicativo (laminar):** `notebooks/01_fdm_flow_walkthrough.ipynb` (sin widgets, enfoque didáctico, convergencia iterativa y de malla).
- [ ] **Fase 4:** Modelo algebraico de viscosidad turbulenta ($\nu_{\text{eff}} = \nu + \nu_t$: Smagorinsky 2D / Prandtl) comparado lado a lado con laminar puro dentro del mismo notebook.
- [ ] **Web interactiva:** Exportación JSON / Pyodide para *sliders* rápidos en [jpescudero.github.io](https://jpescudero.github.io/).
