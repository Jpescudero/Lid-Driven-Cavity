# Arquitectura del Jupyter Notebook (Opción A — FDM educativo validado)

> **Origen del proyecto:** Nace de un **proyecto de simulación de la universidad (2014)** escrito originalmente a mano en MATLAB (`PROBLEMA_DE_LA_CAVIDAD.m`, *Software Simulation Project*). Ahora, con ayuda de **IA**, se ha depurado, modernizado en Python puro (`numpy` + `scipy.sparse`, sin Cython/Numba) y validado frente a literatura publicada para publicarlo de forma limpia y reproducible en GitHub y conectarlo en el futuro con [Jpescudero.github.io](https://jpescudero.github.io/).

> **Alcance físico explícito:** Solver **2D incompresible** en diferencias finitas sobre malla estructurada MAC. Su dominio validado es **flujo laminar a Reynolds bajos/moderados** (con una comparativa posterior frente a viscosidad turbulenta algebraica $\nu_t$ en la Fase 4). **No** modela flujo compresible ni capa límite aeronáutica real a `M = 0.2 @ 22 000 ft` ($\text{Re}/m \approx 2.4 \times 10^6$, $y^+ = 1 \sim 10\,\mu\text{m}$) ni transónico `M = 0.85` (eso corresponde a un proyecto futuro con **OpenFOAM / SU2**).

---

## Principio de diseño
- **Sin toggles ni widgets ocultos** en el notebook principal: documento técnico lineal (**teoría → método numérico → código Python → validación → convergencia → capa límite**).
- **Dos vías comparables bajo la misma interfaz:** `SolverConfig(eddy_viscosity=None)` (laminar puro, ya cerrado) frente a `SolverConfig(eddy_viscosity=...)` (Fase 4, se añadirá **como apartado propio al final** una vez completado y revisado el bloque laminar).
- **Portabilidad web:** salidas listas vía `FlowResult.to_dict()` para JSON estático (`plotly-json` / `echarts-json`) o ejecución directa en `pyodide`.

---

## Índice de secciones (`notebooks/01_fdm_flow_walkthrough.ipynb`)

### 0. Origen universitario, modernización con IA y alcance físico
- Historia del proyecto de 2014 en MATLAB (`PROBLEMA_DE_LA_CAVIDAD.m`), aciertos y tabla con los 6 bugs exactos corregidos.
- Tabla de alcance físico (laminar 2D vs. transición 3D vs. aviación real `M = 0.2` / `M = 0.85` a `22 000 ft`).

### 1. Procedimiento de cálculo numérico
- Ecuaciones de Navier-Stokes incompresibles adimensionales (con $\nu_{\text{eff}} = \nu + \nu_t$ ya planteado para la comparación futura).
- Esquema visual y matemática de la **malla escalonada MAC** (`p`, `u`, `v`, `ω`, máscara de sólidos).
- **Proyección incremental (Van Kan / paso fraccionado)**:
  1. Predictor con advección **AB2** y difusión **Crank-Nicolson ($\theta = 0.5$)** prefactorizada con `splu(..., permc_spec="MMD_AT_PLUS_A")`.
  2. Ecuación de Poisson de corrección de presión $\nabla^2 \phi = \nabla \cdot \mathbf{u}^* / \Delta t$.
  3. Proyección de velocidad (incluyendo la cara de salida abierta) y actualización de $p$.
- Esquemas advectivos (`central`, `upwind1`, `quick`, `hybrid`), condición **CFL** y número de **Péclet de celda** ($\text{Pe}_{\text{celda}}$).

### 2. Caso 1 — *Lid-Driven Cavity* (Laminar)
- Ejecución (`Re = 100, 400, 1000`), validación contra **Ghia, Ghia & Shin (1982)** (documentando el *typo* de `Re = 400, x = 0.9063`).
- **Convergencia numérica:** residuo $L_\infty$ y divergencia $|\nabla \cdot \mathbf{u}|$ frente a iteración.
- **Comparativa de esquemas advectivos** (`upwind1`, `hybrid`, `central`, `quick`) a `Re = 1000`.
- **Convergencia de malla (log-log):** autoconvergencia en `Re = 100` y convergencia frente a Ghia en `Re = 400` (`16 → 32 → 64 → 96`, pendiente observada vs. $O(h^2)$).
- **Capa límite:** $C_{f,\text{lid}} \sim \text{Re}^{-1/2}$ y capa límite inferior ($\delta_{99}, \delta^*, \theta, H$, nodos resueltos).

### 3. Caso 2 — *Backward-Facing Step* (BFS laminar, `ER = 2.0`)
- Perfil parabólico Poiseuille, salida abierta con proyección consistente, validación frente a **Erturk (2008)** (`x1/h` vs. `Re`) y **Gartling (1990)** (`Re = 800`, ambas burbujas).
- Recuperación analítica de Poiseuille y meseta de $C_f = 6/\text{Re}$.
- Convergencia iterativa y variante con bloque sólido aguas arriba (`solid_mask`).
- Nota física sobre efectos 3D (**Armaly et al., 1983**, $\text{Re} > 400$).

### 4. Caso 3 — *Forward-Facing Step* (FFS laminar, `CR = 2.0`)
- Bloque sólido `x >= x_step, y < h`, aceleración ×2–3 y restricción CFL.
- Doble burbuja de separación (vórtice aguas arriba + burbuja sobre la arista superior), balance de masa global, $C_f = 48/\text{Re}$ sobre el escalón y convergencia iterativa.

### 5. Exportación de datos hacia `Jpescudero.github.io`
- Serialización limpia con `FlowResult.to_dict()` (campos y escalares listos para JSON o Pyodide).

### 6. *(Próximo apartado — Fase 4, tras cerrar este bloque laminar)* Modelo algebraico de viscosidad turbulenta ($\nu_t$)
- Implementación modular en `src/fdm_flow/turbulence.py` manteniendo intacto el camino laminar (`eddy_viscosity=None`).
- Comparativa directa **laminar vs. $\nu_t$** (Smagorinsky 2D / longitud de mezcla de Prandtl) en los mismos casos y a mayores `Re`: si realmente aporta mejora, hasta qué `Re`, contraste frente a Blasius y ley logarítmica/1/7, y límites físicos (2D vs. turbulencia 3D real, $y^+$ en el primer nodo).
