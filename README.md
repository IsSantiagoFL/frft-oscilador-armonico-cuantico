# FrFT y oscilador armónico cuántico

Proyecto de **Investigación Formativa de Mecánica Cuántica I**, organizado académicamente en **tres fases**, cada una con su propio entregable y continuidad científica.

## Organización por fases

| Fase | Entregable | Estado |
|---|---|---|
| **Fase 1** | Plan de Trabajo de Investigación Formativa | Completada |
| **Fase 2** | Trabajo de Investigación Formativa 2da Fase: resultados experimentales computacionales y simulaciones | Entregable base registrado |
| **Fase 3** | Ampliación y mejora científica del trabajo de Fase 2 | Pendiente de desarrollo |

La descripción detallada está en **[FASES.md](FASES.md)**.

## Objetivo científico

Estudiar la relación entre la evolución temporal del oscilador armónico cuántico y la Transformada Fraccional de Fourier (FrFT), verificando numéricamente la equivalencia entre ambas formulaciones y analizando su interpretación como rotación en el espacio de fases.

## Estado actual

La Fase 2 dejó establecida una versión base con:

- cálculo del espectro del oscilador armónico cuántico;
- análisis de convergencia de los niveles de energía;
- propagación de superposiciones por Schrödinger y por FrFT;
- fidelidad, norma y error de densidad;
- sensibilidad al truncamiento espacial;
- evolución de un estado coherente en el espacio de fases.

Las **mejoras, ampliaciones y nuevas simulaciones del documento de Fase 2 están registradas como trabajo de la Fase 3** en **[PENDIENTES.md](PENDIENTES.md)** y **[fase-3/README.md](fase-3/README.md)**.

## Estructura

- `fase-1/`: documentación de la primera fase.
- `fase-2/`: versión y documentación del entregable base de la segunda fase.
- `fase-3/`: mejoras, ampliaciones y nuevo entregable de la tercera fase.
- `src/`: simulaciones numéricas.
- `resultados/`: resultados numéricos.

## Convenciones

Se utilizan unidades adimensionales con `hbar = m = omega = 1`, de modo que

`H = 1/2 (-d²/dx² + x²)`

y

`E_n = n + 1/2`.
