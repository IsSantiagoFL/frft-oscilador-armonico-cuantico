# FrFT y oscilador armónico cuántico

Proyecto de **Investigación Formativa de Mecánica Cuántica I**, organizado académicamente en **tres fases**, cada una con su propio entregable.

## Organización por fases

| Fase | Entregable | Estado |
|---|---|---|
| **Fase 1** | Plan de Trabajo de Investigación Formativa | Completada |
| **Fase 2** | Trabajo de Investigación Formativa 2da Fase: resultados experimentales computacionales y simulaciones | En desarrollo |
| **Fase 3** | Entregable de la tercera fase | Pendiente de definición exacta por el docente |

La descripción detallada está en **[FASES.md](FASES.md)**.

## Objetivo científico

Estudiar la relación entre la evolución temporal del oscilador armónico cuántico y la Transformada Fraccional de Fourier (FrFT), verificando numéricamente la equivalencia entre ambas formulaciones y analizando su interpretación como rotación en el espacio de fases.

## Estado actual de la Fase 2

La versión actual contiene:

- cálculo del espectro del oscilador armónico cuántico;
- análisis de convergencia de los niveles de energía;
- propagación de superposiciones por Schrödinger y por FrFT;
- fidelidad, norma y error de densidad;
- sensibilidad al truncamiento espacial;
- evolución de un estado coherente en el espacio de fases.

Los pendientes de ampliación están registrados en **[PENDIENTES.md](PENDIENTES.md)**.

## Estructura

- `fase-1/`: documentación de la primera fase.
- `fase-2/`: documentación de la segunda fase.
- `fase-3/`: documentación de la tercera fase.
- `src/`: simulaciones numéricas actualmente desarrolladas.
- `resultados/`: resultados numéricos de la versión base.

## Convenciones

Se utilizan unidades adimensionales con `hbar = m = omega = 1`, de modo que

`H = 1/2 (-d²/dx² + x²)`

y

`E_n = n + 1/2`.
