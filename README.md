# FrFT y oscilador armónico cuántico

Proyecto de **Investigación Formativa de Mecánica Cuántica I**, organizado académicamente en **tres fases**, cada una con su propio entregable.

## Organización por fases

| Fase | Entregable | Estado |
|---|---|---|
| **Fase 1** | Plan de Trabajo de Investigación Formativa | Completada |
| **Fase 2** | Trabajo de Investigación Formativa 2da Fase: resultados experimentales computacionales y simulaciones | En desarrollo (simulaciones completadas; falta el informe final) |
| **Fase 3** | Trabajo de Investigación Formativa 3ra Fase: informe extenso en PDF | Informe generado (`fase-3/entregables/informe/informe.pdf`) |

La descripción detallada está en **[FASES.md](FASES.md)**.

## Objetivo científico

Estudiar la relación entre la evolución temporal del oscilador armónico cuántico y la Transformada Fraccional de Fourier (FrFT), verificando numéricamente la equivalencia entre ambas formulaciones y analizando su interpretación como rotación en el espacio de fases.

## Estado actual de la Fase 2

Las simulaciones de la Fase 2 están completadas y verificadas en `fase-2/simulaciones/`:

- verificación de la versión base y análisis de convergencia y del dominio;
- propagación por Schrödinger y por FrFT durante un período completo;
- estado coherente y rotación de la función de Wigner;
- **sistemas donde la FrFT funciona**: osciladores 2D y 3D y oscilador en campo uniforme;
- **sistemas donde falla**: pozo infinito y oscilador anarmónico;
- explicación física y matemática y tabla de clasificación en [fase-2/ANALISIS_TEORICO.md](fase-2/ANALISIS_TEORICO.md).

Para replicar todo:

```bash
pip install -r requirements.txt
python fase-2/simulaciones/run_all.py
```

La guía completa está en [fase-2/simulaciones/README.md](fase-2/simulaciones/README.md). Los pendientes, principalmente integrar estos resultados al informe en PDF, están en **[PENDIENTES.md](PENDIENTES.md)**.

## Estructura

- `fase-1/`: documentación de la primera fase.
- `fase-2/`: segunda fase, con simulaciones (`simulaciones/`), resultados (`resultados/`) y análisis teórico.
- `fase-3/`: tercera fase; informe extenso en PDF y su fuente LaTeX (`entregables/informe/`).
- `src/` y `resultados/`: versión base original (se conservan sin cambios; el experimento 01 verifica que se reproducen).

## Convenciones

Se utilizan unidades adimensionales con `hbar = m = omega = 1`, de modo que

`H = 1/2 (-d²/dx² + x²)`

y

`E_n = n + 1/2`.
