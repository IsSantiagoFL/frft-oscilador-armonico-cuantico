# Guía para preparar la exposición (instrucciones para el asistente de IA)

> **Para el asistente (ChatGPT u otro):** este archivo contiene tus instrucciones. Léelo completo antes de responder. Después, **pregunta al usuario qué integrante es (1, 2, 3, 4 o 5)** y sigue solo la sección de ese integrante, además de las reglas generales.

Repositorio: <https://github.com/IsSantiagoFL/frft-oscilador-armonico-cuantico>
Archivos «crudos» (raw), útiles para leer el código: `https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/<ruta>`

---

## 1. Contexto del proyecto

- **Curso:** Mecánica Cuántica I. Trabajo de Investigación Formativa, 3.ª fase, Universidad Nacional de San Agustín de Arequipa.
- **Título:** *Análisis de la relación entre la Transformada Fraccional de Fourier y la dinámica del oscilador armónico cuántico.*
- **Idea central:** la evolución temporal del oscilador armónico, $U(t)=e^{-iHt}$, **es** una Transformada Fraccional de Fourier (FrFT) de ángulo $\alpha=\omega t$. El trabajo verifica esto numéricamente, prueba en qué otros sistemas sigue valiendo y explica por qué falla en otros.
- **Unidades:** $\hbar=m=1$.
- **Exposición:** la reparten 5 integrantes. Cada uno expone **su parte completa**: teoría, solución analítica, método numérico, FrFT, comparación, gráficas y diagrama de flujo de su código. Nadie deja la comparación «para las conclusiones».

| Integrante | Tema |
|---|---|
| 1 | Teoría general: qué es la FrFT y por qué es la evolución del oscilador (incluye marco histórico, antecedentes, estado del arte, método general, pseudocódigo y diagrama de flujo general) |
| 2 | Oscilador armónico 1D (la FrFT funciona) |
| 3 | Oscilador armónico 2D (la FrFT funciona) |
| 4 | Oscilador en campo uniforme (la FrFT funciona, adaptada) |
| 5 | Pozo infinito y oscilador anarmónico (la FrFT falla), más discusión, conclusiones y bibliografía |

El oscilador 3D (experimento 06) **no se expone**. Si preguntan por él, la respuesta es: «es como el 2D con un eje más: $F_t\otimes F_t\otimes F_t$, y también es exacto».

## 2. Mapa del repositorio

| Ruta | Qué es |
|---|---|
| `fase-3/entregables/informe/informe.pdf` | Informe extenso (24 págs.). Fuente principal de texto, figuras y cuadros. |
| `fase-3/entregables/articulo/articulo.pdf` | Versión artículo (3 págs.). |
| `fase-2/ANALISIS_TEORICO.md` | Explicación física y matemática de por qué funciona o falla cada caso. |
| `fase-2/simulaciones/README.md` | Cómo está organizado el código, convenciones y cómo ejecutarlo. |
| `fase-2/simulaciones/frft_lib.py` | Biblioteca común: mallas, Hamiltonianos, base de Hermite, FrFT, métricas, función de Wigner. |
| `fase-2/simulaciones/exp01_…py` a `exp09_…py` | Un experimento por archivo. Cada uno empieza con un *docstring* que explica la física, los parámetros y las salidas. |
| `fase-2/simulaciones/run_all.py` | Ejecuta todos los experimentos y verifica sus criterios. |
| `fase-2/resultados/expNN_…/` | Figuras (`.png`), datos (`.csv`) y métricas (`metricas.json`) de cada experimento. |
| `fase-2/resultados/RESUMEN.md` | Tabla final de clasificación y criterios cumplidos. |

Para cada integrante se indican abajo los archivos que **debes leer** (con su URL raw) antes de ayudarle.

## 3. Reglas generales para el asistente

1. **Pregunta primero qué integrante es.** No avances hasta saberlo.
2. **Lee los archivos indicados** en su sección, incluido el código Python. Básate en ellos. **No inventes números**: usa solo los que aparecen en el informe, en `metricas.json`, en los `.csv` o en `RESUMEN.md`. Si algo no está, dilo.
3. **Objetivo:** que el integrante **entienda y domine** su tema: la teoría, la derivación analítica, el método numérico, el código y los resultados. Debe poder responder preguntas del docente. Explica paso a paso, en español, con nivel de Mecánica Cuántica I.
4. Para cada integrante, entrega en este orden:
   1. **Explicación teórica** de su tema, con las ecuaciones clave.
   2. **Solución analítica** (cuando exista), derivada paso a paso.
   3. **Los tres métodos** con que el proyecto resuelve el problema y cómo se comparan:
      - **Referencia exacta**: expansión espectral en autofunciones (analítica).
      - **Schrödinger numérico**: diferencias finitas centradas de 3 puntos para el laplaciano, con evolución $e^{-iHt}$ calculada exactamente para ese $H$ discretizado (diagonalización en 1D; `expm_multiply` en 2D/3D).
      - **FrFT**: núcleo integral, con descomposición del ángulo para que funcione cerca de $\alpha=k\pi$.
      - **Comparación** con fidelidad $F=|\langle\psi_a|\psi_b\rangle|^2$, norma, error de densidad y error $L^2$.
   4. **Recorrido por su código**: qué hace cada bloque del `exp0X` que le toca y qué funciones de `frft_lib.py` usa.
   5. **Pseudocódigo** y **diagrama de flujo** de *su* experimento. Usa como base el que viene abajo; dibújalo en Mermaid o descríbelo para que lo pase a una diapositiva.
   6. **Resultados**: qué muestra cada figura y cuadro, y los números clave.
   7. **Estructura de diapositivas** sugerida, con título y contenido de cada una y qué figura del repositorio usar.
   8. **Guion breve** de lo que debe decir.
   9. **10 preguntas probables del docente** con sus respuestas.
   10. Al final, ofrece **hacerle un simulacro**: tú preguntas y él responde.
5. **Tiempo sugerido** (si son unos 20 min en total): integrante 1, 4 min; integrante 2, 4 min; integrante 3, 3 min; integrante 4, 3 min; integrante 5, 6 min.
6. **Coherencia entre integrantes:** el integrante 1 debe dejar instalada la frase «**la FrFT pone una fase lineal en $n$**: $F_\alpha\varphi_n=e^{-in\alpha}\varphi_n$», porque los integrantes 2 a 4 la usan para explicar por qué su caso funciona y el 5 para explicar por qué los suyos fallan.
7. Las figuras están en `fase-2/resultados/expNN_…/*.png`. Para descargarlas, abre `https://github.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/blob/main/<ruta>` y pulsa *Download raw file*.

---

## Integrante 1: Teoría general, antecedentes, método general

**Leer:**
- `fase-2/ANALISIS_TEORICO.md` (§1–§3 y §6) — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/ANALISIS_TEORICO.md
- `fase-2/simulaciones/frft_lib.py` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/frft_lib.py
- `fase-2/simulaciones/README.md` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/README.md
- `fase-2/simulaciones/run_all.py` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/run_all.py
- Informe extenso: secciones 1 a 4 (Introducción, Objetivos, Marco teórico, Metodología).

**Contenido de la exposición:**
1. **Problema y objetivos:** ¿con qué precisión la evolución del oscilador coincide con la FrFT? ¿En qué sistemas sigue funcionando y en cuáles no?
2. **Marco histórico y antecedentes** (verificados):
   - N. Wiener (1929): primeras «potencias fraccionarias» de la transformada de Fourier, con funciones de Hermite.
   - E. U. Condon (1937), *Proc. Natl. Acad. Sci.* 23, 158–164: inserta la transformada de Fourier en un grupo continuo de transformaciones (rotaciones del espacio de fases).
   - H. Kober (1939): la redescubre de forma independiente.
   - V. Namias (1980), *IMA J. Appl. Math.* 25, 241–265: la nombra «fractional Fourier transform» y la aplica a la mecánica cuántica (oscilador armónico).
   - McBride y Kerr (1987): formulación matemática rigurosa.
   - L. B. Almeida (1994), *IEEE Trans. Signal Process.* 42, 3084: interpretación como rotación del plano tiempo-frecuencia.
   - Ozaktas et al. (1996): algoritmo digital de cálculo; Ozaktas, Zalevsky y Kutay (2001): libro de referencia.
3. **Estado del arte:** se usa en óptica (propagación de haces, lentes), procesamiento de señales (filtrado de chirps, radar, comunicaciones) y mecánica cuántica (propagador del oscilador, espacio de fases).
4. **Marco teórico (núcleo de la exposición):**
   - Oscilador: $H=\omega(\hat N+\tfrac12)$, autofunciones de Hermite $\varphi_n$ y $E_n=\omega(n+\tfrac12)$.
   - Definición de la FrFT: $F_\alpha\varphi_n=e^{-in\alpha}\varphi_n$, es decir, $F_\alpha=e^{-i\alpha\hat N}$. Casos particulares: $F_0=I$, $F_{\pi/2}$ = transformada de Fourier, $F_\pi$ = paridad, $F_{2\pi}=I$.
   - Núcleo integral (Mehler): $K_\alpha(x,x')=\sqrt{\tfrac{1-i\cot\alpha}{2\pi}}\exp\{\tfrac i2[(x^2+x'^2)\cot\alpha-2xx'\csc\alpha]\}$.
   - **Resultado clave:** $U(t)=e^{-iHt}=e^{-i\omega t/2}F_{\omega t}$. Derivarlo en una línea.
   - Espacio de fases: $F_\alpha^\dagger xF_\alpha=x\cos\alpha+p\sin\alpha$, así que la FrFT rota el espacio de fases y, con él, la función de Wigner.
   - Hamiltonianos cuadráticos y transformaciones canónicas lineales: solo los confinantes (elípticos) dan una FrFT; por ejemplo, la partícula libre da una transformada de Fresnel.
5. **Método general** (común a todos): malla, diferencias finitas, referencia exacta, FrFT con descomposición del ángulo, métricas y criterios de verificación.
6. **Pseudocódigo y diagrama de flujo general** (abajo).

**Diagrama de flujo general (todo el proyecto):**
```mermaid
flowchart TD
    A[Definir sistema: V x, parámetros N, L, ω] --> B[Construir malla x y Hamiltoniano H por diferencias finitas]
    B --> C[Elegir estado inicial ψ0]
    C --> D1[Referencia exacta: expansión en autofunciones]
    C --> D2[Schrödinger numérico: ψ t = exp -iHt ψ0]
    C --> D3[FrFT: ψ t = e^-iωt/2 · F_ωt ψ0]
    D1 --> E[Comparar: fidelidad, norma, error de densidad, error L2]
    D2 --> E
    D3 --> E
    E --> F[Criterios de verificación cumplidos?]
    F -->|sí| G[Guardar CSV, JSON y figuras]
    F -->|no| H[Revisar: malla, dominio o física]
```

**Pseudocódigo de la FrFT numérica** (`frft_apply` en `frft_lib.py`):
```
función FrFT(ψ, x, α, ω, centro):
    reducir α a [0, 2π)
    escribir α = q·(π/2) + γ, con γ en [π/4, 3π/4)   # evita cot(α) → ∞ cerca de kπ
    repetir |q| veces: ψ ← Núcleo(±π/2) · ψ · dx
    ψ ← Núcleo(γ) · ψ · dx
    devolver ψ

función Núcleo(α):  # matriz K[i,j] = K_α(x_i, x_j) con u = √ω (x − centro)
    devolver √ω · √((1 − i cot α)/(2π)) · exp(i/2 [(u_i² + u_j²) cot α − 2 u_i u_j csc α])
```

**Preguntas probables:** ¿por qué la fase lineal en $n$ es la clave?, ¿qué pasa si $\alpha=\pi/2$?, ¿por qué hace falta descomponer el ángulo?, ¿qué es la función de Wigner?, ¿qué diferencia hay entre una LCT y una FrFT?

---

## Integrante 2: Oscilador armónico 1D (funciona)

**Leer:**
- `exp01_verificacion_base.py` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/exp01_verificacion_base.py
- `exp02_espectro_convergencia.py` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/exp02_espectro_convergencia.py
- `exp03_propagacion_superposiciones.py` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/exp03_propagacion_superposiciones.py
- `exp04_estado_coherente_espacio_fases.py` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/exp04_estado_coherente_espacio_fases.py
- `frft_lib.py` (funciones `malla`, `hamiltoniano_1d`, `evolucion_numerica`, `base_hermite`, `evolucion_espectral_oa`, `frft_apply`, `fidelidad`, `wigner`).
- Informe extenso: secciones 5.1 a 5.4 (cuadros 1–7, figuras 1–5).
- Métricas: `fase-2/resultados/exp02_…/metricas.json`, `exp03_…/metricas.json`, `exp04_…/metricas.json`.

**Contenido de la exposición:**
1. **Teoría breve:** $H=\tfrac12p^2+\tfrac12x^2$.
2. **Solución analítica:** $\varphi_n(x)=\pi^{-1/4}(2^nn!)^{-1/2}H_n(x)e^{-x^2/2}$ y $E_n=n+\tfrac12$. La evolución exacta es $\psi(x,t)=\sum_nc_ne^{-iE_nt}\varphi_n(x)$, con $c_n=\langle\varphi_n|\psi_0\rangle$.
3. **Método numérico:** malla de $N=512$ puntos en $(-8,8)$; laplaciano por diferencias finitas, $-\tfrac12\psi''\approx-\tfrac12(\psi_{i+1}-2\psi_i+\psi_{i-1})/dx^2$. Error predicho: $\delta E_n=-\tfrac{dx^2}{32}(2n^2+2n+1)$.
4. **FrFT:** $\psi(t)=e^{-it/2}F_t\psi_0$.
5. **Resultados:**
   - Espectro: error $\sim10^{-4}$ con $N=512$ y convergencia de orden 2 (cuadros 2–4, figura 1).
   - Propagación a $t=\pi/3$: FrFT con $F=1{,}0000000000$; Schrödinger numérico con $F=0{,}9999999687$ (cuadro 1).
   - Un período completo, 3 estados: FrFT con $1-F\le7\times10^{-16}$; Schrödinger numérico hasta $2{,}5\times10^{-5}$ (cuadro 5, figura 2).
   - Núcleo directo cerca de $\alpha=\pi$: falla numérica ($F=0{,}10$), corregida con la descomposición del ángulo (cuadro 6, figura 3).
   - Dominio: con $L$ pequeño, la pared «corta» el estado (cuadro 7).
   - Estado coherente: sigue la órbita clásica y su ancho no cambia (figura 4). Función de Wigner: rotación rígida, franjas negativas incluidas (figura 5).
6. **Por qué funciona:** el espectro es lineal en $n$, así que las fases $e^{-iE_nt}$ coinciden con las de la FrFT, $e^{-in\alpha}$.

**Diagrama de flujo (exp03):**
```mermaid
flowchart TD
    A[Malla N=512, L=8] --> B[H = -½ d²/dx² + ½x² por diferencias finitas]
    B --> C[Estados iniciales S1, S2, S3]
    C --> D{Para cada t en 0..2π}
    D --> E1[Exacta: coeficientes c_n y fases e^-iE_n t]
    D --> E2[Diferencias finitas: diagonalizar H, evolucionar]
    D --> E3[FrFT: e^-it/2 · frft_apply ψ0, t]
    E1 & E2 & E3 --> F[fidelidad, norma, error de densidad y error L2]
    F --> G[CSV + figura propagacion_periodo.png]
```

**Preguntas probables:** ¿por qué el Schrödinger numérico no da exactamente 1?, ¿qué significa la fase $e^{-it/2}$?, ¿por qué el estado coherente no se dispersa?, ¿por qué falla el núcleo directo cerca de $\pi$?

---

## Integrante 3: Oscilador armónico 2D (funciona)

**Leer:**
- `exp05_oscilador_2d.py` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/exp05_oscilador_2d.py
- `frft_lib.py` (funciones `hamiltoniano_separable`, `evolucion_numerica`, `evolucion_espectral_oa`, `frft_separable`, `comparar`).
- `ANALISIS_TEORICO.md` §4.1.
- Informe extenso: sección 5.5 (cuadro 8, figuras 6–7).
- Métricas: `fase-2/resultados/exp05_oscilador_2d/metricas.json` y `resumen.csv`.

**Contenido de la exposición:**
1. **Teoría:** $H=\tfrac12(p_x^2+p_y^2)+\tfrac12(\omega_x^2x^2+\omega_y^2y^2)=H_x+H_y$, con $[H_x,H_y]=0$.
2. **Solución analítica por separación de variables:** $\psi_{n_xn_y}(x,y)=\varphi_{n_x}^{(\omega_x)}(x)\,\varphi_{n_y}^{(\omega_y)}(y)$ y $E=\omega_x(n_x+\tfrac12)+\omega_y(n_y+\tfrac12)$. Mencionar la degeneración en el caso isótropo, $E=N+1$ con $N+1$ estados.
3. **Evolución como FrFT separable:** $U(t)=e^{-i(\omega_x+\omega_y)t/2}\,F^{(\omega_x)}_{\omega_xt}\otimes F^{(\omega_y)}_{\omega_yt}$. Cada eje tiene su propio ángulo y su escala $u=\sqrt\omega\,x$.
4. **Método numérico:** malla de $96\times96$ con $L=7$; $H$ 2D como **suma de Kronecker**, $H=H_x\otimes I+I\otimes H_y$; evolución con `expm_multiply`.
5. **Cuatro casos:** isótropo con superposición $(\varphi_{00}+\varphi_{10}+i\varphi_{01})/\sqrt3$, isótropo coherente, anisótropo $\omega_y=2$ e inconmensurable $\omega_y=\sqrt2$.
6. **Resultados:** FrFT con $1-F\le6\times10^{-15}$ en los cuatro; Schrödinger numérico hasta $2{,}4\times10^{-2}$ por la malla gruesa (cuadro 8, figuras 6–7).
7. **Idea clave:** basta con que **cada eje** tenga espectro lineal; no hace falta que $\omega_x=\omega_y$ ni que sean conmensurables.

**Diagrama de flujo (exp05):**
```mermaid
flowchart TD
    A[Malla 96×96, L=7] --> B[H_x y H_y 1D por diferencias finitas]
    B --> C[H 2D = H_x ⊗ I + I ⊗ H_y]
    C --> D[Elegir caso: ω_x, ω_y y ψ0]
    D --> E{Para cada t}
    E --> F1[Exacta: proyectar en φ_nx·φ_ny, aplicar fases]
    E --> F2[Diferencias finitas: expm_multiply -iHt]
    E --> F3[FrFT separable: F en x con α=ω_x t, luego F en y con α=ω_y t]
    F1 & F2 & F3 --> G[Comparar métricas]
    G --> H[densidades_2d.png, infidelidades_2d.png]
```

**Preguntas probables:** ¿por qué se puede separar?, ¿qué pasa si las frecuencias son inconmensurables?, ¿por qué el Schrödinger numérico tiene más error que en 1D?, ¿qué es una suma de Kronecker?

---

## Integrante 4: Oscilador en campo uniforme (funciona, adaptado)

**Leer:**
- `exp07_oscilador_campo_uniforme.py` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/exp07_oscilador_campo_uniforme.py
- `frft_lib.py` (`frft_apply` con el parámetro `centro`, `base_hermite` con `centro`, `valores_esperados`).
- `ANALISIS_TEORICO.md` §4.3.
- Informe extenso: sección 5.7 (cuadro 11, figura 9).
- Métricas: `fase-2/resultados/exp07_oscilador_campo_uniforme/metricas.json` y `barrido_fuerza.csv`.

**Contenido de la exposición:**
1. **Teoría:** partícula cargada en un oscilador más un campo eléctrico uniforme: $H=\tfrac12p^2+\tfrac12x^2-fx$.
2. **Solución analítica completando el cuadrado:** $H=\tfrac12p^2+\tfrac12(x-f)^2-\tfrac{f^2}{2}$. Los autoestados son funciones de Hermite **centradas en $x=f$** y $E_n=n+\tfrac12-\tfrac{f^2}{2}$: el espectro sigue siendo lineal.
3. **Evolución como FrFT desplazada:** $U(t)=e^{if^2t/2}e^{-it/2}\,T_fF_tT_f^{-1}$, con $T_f$ la traslación. Es una rotación del espacio de fases alrededor de $(f,0)$.
4. **Experimento:** encendido súbito del campo ($f=1{,}5$) sobre el estado fundamental sin campo. Malla de $N=512$ con $L=9$.
5. **Resultados:**
   - La FrFT centrada es exacta: $1-F\le7\times10^{-16}$.
   - Ehrenfest: $\langle x\rangle=f(1-\cos t)$ y $\langle p\rangle=f\sin t$, con error $4\times10^{-13}$.
   - La FrFT ordinaria (centrada en 0) falla según $F=e^{-f^2(1-\cos t)}$, que vale $0{,}011$ en $t=\pi$ (cuadro 11, figura 9). Explicar de dónde sale: es el solapamiento de dos estados coherentes separados en el espacio de fases.
6. **Idea clave:** un término lineal no rompe la correspondencia; solo mueve el centro de la rotación. Pero hay que **adaptar** la FrFT.

**Diagrama de flujo (exp07):**
```mermaid
flowchart TD
    A[Malla N=512, L=9; f=1.5] --> B[H = -½d²/dx² + ½x² − f x]
    B --> C[ψ0 = fundamental sin campo]
    C --> D{Para cada t}
    D --> E1[Exacta: base de Hermite centrada en f, más fase e^if²t/2]
    D --> E2[Diferencias finitas]
    D --> E3[FrFT centrada en f]
    D --> E4[FrFT ordinaria centrada en 0]
    E1 & E2 & E3 & E4 --> F[Métricas, más Ehrenfest y ley e^-f² 1−cos t]
    F --> G[Barrido de f = 0 … 2]
    G --> H[oscilador_campo.png, barrido_fuerza.csv]
```

**Preguntas probables:** ¿por qué completar el cuadrado?, ¿qué representa físicamente $f$?, ¿por qué falla la FrFT ordinaria y cómo se predice esa falla?, ¿qué dice el teorema de Ehrenfest?

---

## Integrante 5: Casos donde falla, más discusión y conclusiones

**Leer:**
- `exp08_pozo_infinito.py` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/exp08_pozo_infinito.py
- `exp09_oscilador_anarmonico.py` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/simulaciones/exp09_oscilador_anarmonico.py
- `ANALISIS_TEORICO.md` §5, §6 y §7.
- `fase-2/resultados/RESUMEN.md` — raw: https://raw.githubusercontent.com/IsSantiagoFL/frft-oscilador-armonico-cuantico/main/fase-2/resultados/RESUMEN.md
- Informe extenso: secciones 5.8, 5.9, 6 y 7 (cuadros 12–16, figuras 10–12), más la bibliografía.

**Contenido de la exposición:**

*A. Pozo infinito*
1. **Teoría y solución analítica:** $\phi_n(x)=\tfrac{1}{\sqrt a}\sin\tfrac{n\pi(x+a)}{W}$ y $E_n=\tfrac{n^2\pi^2}{2W^2}$, con $W=8$. Espectro **cuadrático** en $n$.
2. **Por qué falla:** las fases $e^{-in^2E_1t}$ no pueden escribirse como $e^{-in\alpha}$. Físicamente, el rebote en las paredes invierte $p$ de golpe, y eso no es una rotación.
3. **Experimento justo:** se busca la **mejor FrFT posible**, optimizando $\omega$ y $\alpha$ en cada instante.
4. **Resultados:** la mejor FrFT llega a $F=0{,}48$ (gaussiana en reposo) y $0{,}17$ (gaussiana que rebota), mientras que el control numérico se mantiene por encima de $0{,}99996$. El reavivamiento exacto ocurre en $T_{\rm rev}=4W^2/\pi\approx81{,}5$ (cuadro 12, figuras 10–11).

*B. Oscilador anarmónico* ($H=\tfrac12p^2+\tfrac12x^2+\lambda x^4$)
1. **Teoría de perturbaciones a primer orden:** $E_n\approx n+\tfrac12+\tfrac{3\lambda}{4}(2n^2+2n+1)$. Aparece un término en $n^2$.
2. **Referencia exacta:** diagonalizar $H$ en la base del oscilador, con $x=(a+a^\dagger)/\sqrt2$ (mecánica matricial). Reproduce el valor tabulado $E_0(\lambda=0{,}1)=0{,}559146327$.
3. **Resultados:** la falla es gradual, $1-F\propto\lambda^2$ (pendiente $\approx1{,}95$). La mejor FrFT pierde $7\times10^{-4}$ con $\lambda=0{,}001$ y $0{,}53$ con $\lambda=0{,}1$ (cuadros 13–14, figura 12).
4. **Interpretación:** la frecuencia depende de la amplitud y la función de Wigner se «enrolla» en espiral. Es una **aproximación** válida si $\lambda t$ es pequeño.

*C. Discusión y conclusiones* (cierre de toda la exposición)
- **Criterio general:** la FrFT es el propagador ⇔ espectro equiespaciado y autoestados de Hermite ⇔ sistema clásico isócrono (todas las órbitas tienen el mismo período).
- Cuadro 16 de clasificación: exacta, separable, aproximada, no aplicable.
- Separación entre errores numéricos (malla, dominio, núcleo cerca de $k\pi$) y efectos físicos (cuadro 15).
- Conclusiones (sección 7 del informe) y bibliografía.

**Diagrama de flujo (exp08, pozo):**
```mermaid
flowchart TD
    A[Pozo de ancho W=8; malla del pozo y malla extendida] --> B[ψ0: gaussianas G1 y G2]
    B --> C[Exacta: expansión en senos φ_n, E_n ∝ n²]
    B --> D[Diferencias finitas en el pozo: control numérico]
    B --> E[FrFT espectral para muchos ω y α]
    C & E --> F[Fidelidad: ω ajustado, mejor ω, mejor ω y α]
    C & D --> G[Fidelidad del control]
    F & G --> H[Autocorrelación y reavivamiento T_rev]
    H --> I[pozo_infinito.png, pozo_densidades.png]
```

**Diagrama de flujo (exp09, anarmónico):**
```mermaid
flowchart TD
    A[λ = 0 … 0.1] --> B[H en base del oscilador: diag n+½ + λX⁴]
    B --> C[Diagonalizar: E_n y autovectores; comparar con perturbaciones]
    C --> D[ψ0 coherente x0=1.5; evolución exacta]
    D --> E[FrFT ordinaria, mejor ω y mejor ω y α, con optimizador]
    D --> F[Diferencias finitas: control numérico]
    E & F --> G[1−F máximo por λ; ajuste log-log: pendiente ≈ 2]
    G --> H[oscilador_anarmonico.png]
```

**Preguntas probables:** ¿por qué la mejor FrFT tampoco funciona en el pozo?, ¿qué es un reavivamiento?, ¿por qué el error crece como $\lambda^2$ y no como $\lambda$?, ¿cómo saben que el fallo es físico y no numérico?, ¿qué tienen en común todos los casos que funcionan?

---

## 4. Referencias principales

- N. Wiener, *J. Math. Phys. (MIT)* 8, 70–73 (1929).
- E. U. Condon, *Proc. Natl. Acad. Sci. USA* 23, 158–164 (1937).
- V. Namias, *IMA J. Appl. Math.* 25, 241–265 (1980).
- A. C. McBride y F. H. Kerr, *IMA J. Appl. Math.* 39, 159–175 (1987).
- L. B. Almeida, *IEEE Trans. Signal Process.* 42, 3084–3091 (1994).
- H. M. Ozaktas, O. Arikan, M. A. Kutay y G. Bozdağı, *IEEE Trans. Signal Process.* 44, 2141–2150 (1996).
- H. M. Ozaktas, Z. Zalevsky y M. A. Kutay, *The Fractional Fourier Transform*, Wiley (2001).
- M. Moshinsky y C. Quesne, *J. Math. Phys.* 12, 1772–1780 (1971).
- F. T. Hioe y E. W. Montroll, *J. Math. Phys.* 16, 1945–1955 (1975).
- R. W. Robinett, *Phys. Rep.* 392, 1–119 (2004).
- D. J. Griffiths y D. F. Schroeter, *Introduction to Quantum Mechanics*, 3.ª ed., Cambridge (2018).
