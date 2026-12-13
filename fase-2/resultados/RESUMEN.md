# Resumen de resultados — Fase 2

Archivo generado automáticamente por `fase-2/simulaciones/run_all.py`. No editar a mano.

Entorno: Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, pandas 3.0.5, Matplotlib 3.11.2.  
Tiempo total: 90.7 s.  
Estado global: **todos los criterios se cumplen**.

## Clasificación final

| Sistema | Espectro | Relación con la FrFT | Categoría | 1 − F (FrFT) | 1 − F (control FD) | Exp. |
|---|---|---|---|---|---|---|
| Oscilador armónico 1D | E_n = n + 1/2 (lineal) | U(t) = e^{-it/2} F_t | **exacta** | 6.7e-16 | 2.5e-05 | 03, 04 |
| Oscilador armónico 2D (isótropo y anisótropo) | wx(nx+1/2) + wy(ny+1/2) | F_{wx t} (x) F_{wy t}, FrFT por eje | **separable (exacta)** | 6.0e-15 | 2.4e-02 | 05 |
| Oscilador armónico 3D isótropo | N + 3/2, degeneración (N+1)(N+2)/2 | F_t (x) F_t (x) F_t | **separable (exacta)** | 3.1e-14 | 3.6e-02 | 06 |
| Oscilador en campo uniforme | n + 1/2 - f²/2 (lineal) | FrFT centrada en x = f: T_f F_t T_f^-1 | **exacta (FrFT desplazada)** | 6.7e-16 | 5.4e-06 | 07 |
| Oscilador anarmónico (λ = 0.001) | ≈ n + 1/2 + (3λ/4)(2n²+2n+1) | mejor FrFT con 1 - F ∝ λ² | **aproximada** | 7.0e-04 | 4.7e-07 | 09 |
| Oscilador anarmónico (λ = 0.1) | no lineal (cuadrático en n) | ni la mejor FrFT sigue la evolución | **aproximada, fuera de su rango útil** | 5.3e-01 | 9.0e-05 | 09 |
| Pozo de potencial infinito | E_n ∝ n² (cuadrático) | ninguna FrFT reproduce la evolución | **no aplicable** | 8.3e-01 | 4.1e-05 | 08 |

1 − F (FrFT): máxima infidelidad de la FrFT (o de la mejor FrFT posible en los casos aproximado y no aplicable) frente a la evolución exacta. 1 − F (control FD): máxima infidelidad del Schrödinger numérico por diferencias finitas frente a la misma referencia; mide el error numérico, no el físico.

## Criterios de aceptación por experimento

### 01. Verificación de la versión base (1.3 s)

| Criterio | Valor | Umbral | Cumple |
|---|---|---|---|
| Resultados guardados reproducidos (máx. diferencia) | 2.167e-13 | ≤ 1e-10 | sí |
| Núcleo original: F_a phi_n = e^{-ina} phi_n (máx. error) | 1.766e-11 | ≤ 1e-06 | sí |

### 02. Espectro 1D: convergencia y dominio (0.4 s)

| Criterio | Valor | Umbral | Cumple |
|---|---|---|---|
| Orden de convergencia mínimo (esperado 2) | 2.001e+00 | ≥ 2e+00 | sí |
| Error FD = predicción dx²(2n²+2n+1)/32 (desv. relativa, N=512) | 5.816e-04 | ≤ 1e-02 | sí |

### 03. Propagación 1D: Schrödinger vs FrFT (3.3 s)

| Criterio | Valor | Umbral | Cumple |
|---|---|---|---|
| FrFT = evolución exacta en un período (1 - F máx.) | 6.661e-16 | ≤ 1e-10 | sí |
| Fase global exp(-it/2) correcta (error L2 máx.) | 1.227e-09 | ≤ 1e-06 | sí |
| Núcleo descompuesto estable cerca de π (F mín.) | 1.000e+00 | ≥ 1e+00 | sí |

### 04. Estado coherente y Wigner (0.8 s)

| Criterio | Valor | Umbral | Cumple |
|---|---|---|---|
| Centroide sigue la órbita clásica (desv. máx.) | 1.776e-15 | ≤ 1e-08 | sí |
| Sin dispersión: sigma = 1/sqrt2 (desv. máx.) | 8.382e-14 | ≤ 1e-08 | sí |
| W(t) = W(0) rotada (error relativo máx., incluye interpolación) | 6.636e-05 | ≤ 1e-03 | sí |
| Normalización: integral de W = 1 (desv.) | 1.344e-03 | ≤ 5e-03 | sí |

### 05. Oscilador 2D (2.6 s)

| Criterio | Valor | Umbral | Cumple |
|---|---|---|---|
| 2D: FrFT separable = exacta (1 - F máx., todos los casos) | 5.995e-15 | ≤ 1e-10 | sí |
| 2D: fase global exp(-i(wx+wy)t/2) (error L2 máx.) | 7.822e-08 | ≤ 1e-06 | sí |
| 2D: control numérico, Schrödinger FD cercano a la exacta (1 - F máx.) | 2.414e-02 | ≤ 5e-02 | sí |

### 06. Oscilador 3D (18.4 s)

| Criterio | Valor | Umbral | Cumple |
|---|---|---|---|
| 3D: H de la malla = suma de Kronecker (eigsh vs sumas 1D) | 2.709e-14 | ≤ 1e-08 | sí |
| 3D: niveles agrupados con degeneración 1, 3, 6, 10 (n.º de discrepancias) | 0.000e+00 | ≤ 0e+00 | sí |
| 3D: FrFT separable = exacta (1 - F máx.) | 3.098e-14 | ≤ 1e-10 | sí |
| 3D: fase global exp(-3it/2) (error L2 máx.) | 1.334e-07 | ≤ 1e-06 | sí |
| 3D: control numérico, Schrödinger FD (1 - F máx.) | 3.556e-02 | ≤ 5e-02 | sí |

### 07. Oscilador en campo uniforme (1.7 s)

| Criterio | Valor | Umbral | Cumple |
|---|---|---|---|
| Campo: FrFT centrada = exacta (1 - F máx.) | 6.661e-16 | ≤ 1e-10 | sí |
| Campo: fase exp(i f²t/2 - i t/2) (error L2 máx.) | 2.961e-09 | ≤ 1e-06 | sí |
| Campo: Ehrenfest (desv. máx.) | 4.134e-13 | ≤ 1e-08 | sí |
| Campo: FrFT ordinaria sigue 1 - e^{-f²(1-cos t)} (desv. máx.) | 4.441e-16 | ≤ 1e-08 | sí |

### 08. Pozo infinito (4.5 s)

| Criterio | Valor | Umbral | Cumple |
|---|---|---|---|
| Pozo: FrFT espectral = FrFT por núcleo (dif. de fidelidad) | 6.036e-12 | ≤ 1e-08 | sí |
| Pozo: control numérico FD (F mín.) | 1.000e+00 | ≥ 1e+00 | sí |
| Pozo: incluso la mejor FrFT (ω, α libres) pierde fidelidad (F mín.) | 4.754e-01 | ≤ 9e-01 | sí |
| Pozo: reavivamiento exacto en T_rev (autocorrelación) | 1.000e+00 | ≥ 1e+00 | sí |

### 09. Oscilador anarmónico (57.6 s)

| Criterio | Valor | Umbral | Cumple |
|---|---|---|---|
| Anarmónico: referencia convergida en la base (160 vs 260 niveles) | 1.267e-12 | ≤ 1e-09 | sí |
| Anarmónico: E_0(λ=0.1) = 0.559146327 (literatura) | 1.835e-10 | ≤ 1e-08 | sí |
| Anarmónico λ=0: FrFT ordinaria exacta (1 - F máx.) | 8.882e-16 | ≤ 1e-10 | sí |
| Anarmónico: 1 - F ∝ λ² con la mejor FrFT (|pendiente - 2|) | 4.530e-02 | ≤ 1e-01 | sí |
| Anarmónico λ=0.1: incluso la mejor FrFT falla (1 - F máx.) | 5.318e-01 | ≥ 5e-02 | sí |
| Espectro: corrección perturbativa de 1er orden (error relativo, λ ≤ 0.001) | 1.547e-02 | ≤ 5e-02 | sí |
