# Arquitectura propuesta del Jupyter Notebook (Opción A — FDM educativo validado)

> **Alcance físico explícito:** Este proyecto (`Lid-Driven-Cavity`) implementa y valida un solver en diferencias finitas **2D incompresible** sobre malla estructurada MAC (`numpy` + `scipy.sparse`, sin Cython/Numba, compatible con Pyodide y exportación JSON a `Jpescudero.github.io`).
> Su rango físico es **flujo laminar a Reynolds bajos/moderados** (más una extensión didáctica de viscosidad turbulenta algebraica $\nu_t$ en la Fase 4). **No** modela flujo compresible ni capa límite aeronáutica real a `M = 0.2 @ 22 000 ft` ($\text{Re}/m \approx 2.4 \times 10^6$, $y^+=1 \sim 10\,\mu\text{m}$) ni transónico `M = 0.85` (eso corresponde a un proyecto posterior con **OpenFOAM / SU2**).

---

## Principio de diseño del notebook
- **Sin toggles ni widgets ocultos** en el notebook principal: es un documento técnico lineal y reproducible (teoría → ecuaciones discretizadas → código Python paso a paso → validación contra literatura → análisis de capa límite).
- Reutiliza directamente el paquete `src/fdm_flow/` ya validado por `pytest`.
- Los *sliders* interactivos vivirán aparte en [Jpescudero.github.io](https://jpescudero.github.io/) consumiendo JSON precalculados (`plotly-json` / `echarts-json`) o `pyodide`.

---

## Índice propuesto de secciones (`notebooks/01_fdm_flow_walkthrough.ipynb`)

### 0. Introducción, legado MATLAB y alcance físico
- Breve puente desde el trabajo universitario original (`PROBLEMA_DE_LA_CAVIDAD.m`, formulación $\omega\text{–}\psi$): aciertos y bugs detectados (precedencia `1/2*Ax`, índices de contorno en `wcontN`/`wcontS`, `L` asimétrica, corrector AB3/AM2 y adimensionalización).
- Tabla de regímenes y límites de aplicación: laminar 2D vs. transición 3D vs. aviación real (`M = 0.2` y `M = 0.85` en ISA `22 000 ft`).

### 1. Ecuaciones de Navier-Stokes incompresibles y discretización MAC
- Forma adimensional en variables primitivas $(u, v, p)$:
  $$\nabla \cdot \mathbf{u} = 0, \qquad \frac{\partial \mathbf{u}}{\partial t} + \nabla \cdot (\mathbf{u}\otimes\mathbf{u}) = -\nabla p + \nabla \cdot \left[\nu_{\text{eff}} (\nabla \mathbf{u} + \nabla \mathbf{u}^T)\right]$$
- Diagrama de la **malla escalonada MAC** (`p` en centros, `u` en caras verticales, `v` en caras horizontales) y máscara de sólidos.
- Por qué MAC $(u,v,p)$ por **proyección incremental (Van Kan)** frente a $\omega\text{–}\psi$: 1 único Poisson con `splu`, presión física directa, soporte natural para $\nu_{\text{eff}}(x,y)$ y esquinas de escalón.
- Esquemas advectivos comparados (`central`, `upwind1`, `quick`, `hybrid`) y papel del **número de Péclet de celda** ($\text{Pe}_{\text{celda}} = |u|\Delta x / \nu_{\text{eff}}$).
- Recorrido guiado por las funciones clave de `src/fdm_flow/grid.py` y `src/fdm_flow/solver.py`.

### 2. Caso 1 — *Lid-Driven Cavity* (Laminar)
- Planteamiento del problema y condiciones de contorno ($\text{Re} = U_{\text{lid}} L / \nu$).
- Ejecución en Python (`Re = 100, 400, 1000`) mostrando residuo, $\max|\nabla\cdot\mathbf{u}|$ y tiempos.
- Comparativa directa de perfiles centrales $u(0.5, y)$ y $v(x, 0.5)$ frente a **Ghia, Ghia & Shin (1982)** (documentando el *typo* impreso en `Re = 400, x = 0.9063`).
- Estudio de **convergencia de malla** (`16 → 32 → 64 → 96`): autoconvergencia $O(h^2)$.
- Comparativa de esquemas advectivos (`upwind1` vs. `hybrid` vs. `central` vs. `quick`) a `Re = 1000`.
- **Capa límite:** $C_f$ en la tapa móvil ($\propto \text{Re}^{-1/2}$) y capa límite en la pared inferior ($\delta_{99}, \delta^*, \theta, H$, número de nodos dentro de $\delta_{99}$).

### 3. Caso 2 — *Backward-Facing Step* (BFS laminar)
- Geometría (`ER = 2.0`), perfil parabólico de Poiseuille en entrada, salida abierta con proyección consistente ($\max|\nabla\cdot\mathbf{u}| \sim 10^{-15}$) y convención exacta $\text{Re} = U_{\text{mean}} H / \nu = \text{Re}_{D_h}$.
- Ejecución en Python (`Re = 100, 200, 400, 800`).
- Validación cuantitativa:
  - Evolución de $x_1/h$ frente a **Erturk (2008)**.
  - Burbuja inferior + burbuja superior ($x_1/H, x_2/H, x_3/H$) a `Re = 800` frente a **Gartling (1990)**.
  - Recuperación analítica del perfil parabólico de **Poiseuille** a la salida.
  - Nota física sobre **Armaly et al. (1983)**: efectos 3D reales a partir de $\text{Re} \approx 400$.
- Distribución de $C_f(x)$ en pared inferior y superior localizando separación y reenganche.
- Variante con bloque sólido aguas arriba (`inlet_length > 0`) mostrando cómo actúa `solid_mask`.

### 4. Caso 3 — *Forward-Facing Step* (FFS laminar)
- Geometría (`CR = 2.0`), bloque sólido `x >= x_step, y < h` y física de la **esquina entrante**.
- Ejecución en Python (`Re = 100, 200, 400`).
- Topología de **doble separación**: vórtice aguas arriba ($x_{\text{sep}}/h$, altura de reenganche sobre la cara vertical $y_{\text{step}}/h$) y burbuja de separación sobre la arista superior ($x_{\text{top}}/h$).
- Balance de masa global ($|Q_{\text{out}} - Q_{\text{in}}|/Q_{\text{in}}$), recuperación Poiseuille sobre el escalón y evolución de $C_f(x)$ antes y encima del escalón.
- Diagnóstico de resolución en la esquina y convergencia de malla.

### 5. Extensión (Fase 4, posterior a validar laminar) — Viscosidad turbulenta algebraica $\nu_t$
- Cómo entra $\nu_{\text{eff}}(x,y) = \nu + \nu_t(x,y)$ en el tensor viscoso ya implementado (`_compute_variable_viscous_extra`).
- Modelo algebraico (Smagorinsky 2D con amortiguamiento cerca de pared / longitud de mezcla de Prandtl).
- Comparativa directa **laminar vs. $\nu_t$** en los 3 casos y contraste con curvas analíticas/empíricas clásicas (**Blasius** vs. **ley 1/7 / logarítmica**).
- Discusión honesta de límites: ausencia de *vortex stretching* 3D, $y^+$ del primer nodo y sesgo en $x_r/h$.

### 6. Exportación hacia `Jpescudero.github.io`
- Uso de `FlowResult.to_dict()` para generar JSON compacto compatible con el contrato `SimulationDataset` (`plotly-json` / `echarts-json`) o empaquetado de `src/fdm_flow/` para `pyodide`.
- Resumen final de conclusiones y enlace al futuro proyecto aeronáutico real (OpenFOAM / SU2 para `M = 0.2` y `M = 0.85`).
