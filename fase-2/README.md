# Fase 2: resultados experimentales computacionales y simulaciones

**Estado:** entregable base registrado; simulaciones ampliadas completadas y verificadas.

La versión de Fase 2 (PDF en `entregables/`) se conserva como **base histórica del entregable de la Fase 2**. Las ampliaciones, correcciones y mejoras posteriores forman parte de la **Fase 3** (ver `../fase-3/README.md` y `../PENDIENTES.md`); las simulaciones que las sustentan están en esta carpeta.

## Entregable

**Trabajo de Investigación Formativa 2da Fase**

La fase estudia la relación entre la Transformada Fraccional de Fourier y la evolución temporal de sistemas cuánticos mediante experimentos computacionales y simulaciones numéricas.

## Contenido de esta carpeta

| Ruta | Contenido |
|---|---|
| [`ANALISIS_TEORICO.md`](ANALISIS_TEORICO.md) | Explicación física y matemática: por qué la FrFT funciona o falla en cada sistema, separación entre errores físicos y numéricos, y clasificación final. |
| [`simulaciones/`](simulaciones/) | Código documentado de los 9 experimentos y **guía de replicación** ([`simulaciones/README.md`](simulaciones/README.md)). |
| [`resultados/`](resultados/) | Datos (CSV/JSON) y figuras de cada experimento, más [`RESUMEN.md`](resultados/RESUMEN.md) y `clasificacion.csv`. |
| [`entregables/`](entregables/) | Versión del informe en PDF. |

## Replicación rápida

```bash
pip install -r requirements.txt
python fase-2/simulaciones/run_all.py
```

La corrida dura unos 90 s y termina con `TODOS LOS CRITERIOS SE CUMPLEN` si todo se reproduce.

## Experimentos

| N.º | Sistema o prueba | Resultado principal |
|---|---|---|
| 01 | Verificación de la versión base | Los resultados guardados se reproducen (diferencia < 10⁻¹²). |
| 02 | Espectro 1D: convergencia y dominio | Convergencia de orden 2, que coincide con la fórmula analítica del error. |
| 03 | Propagación 1D durante un período | La FrFT es exacta (1 − F < 10⁻¹⁵). El núcleo único del script original falla cerca de α = π por un problema de muestreo. |
| 04 | Estado coherente y función de Wigner | Rotación rígida del espacio de fases. |
| 05 | Oscilador 2D | Exacta con una FrFT separable, incluso con frecuencias distintas en cada eje. |
| 06 | Oscilador 3D | Exacta con una FrFT separable; degeneraciones 1, 3, 6, 10. |
| 07 | Oscilador en campo uniforme | Exacta con la FrFT desplazada al nuevo centro. |
| 08 | Pozo infinito | **No aplicable**: la mejor FrFT posible llega a F = 0.17. |
| 09 | Oscilador anarmónico λx⁴ | **Aproximada**: 1 − F ∝ λ². |

Los pendientes están registrados en [`../PENDIENTES.md`](../PENDIENTES.md).
