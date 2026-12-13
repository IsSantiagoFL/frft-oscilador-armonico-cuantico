# Estructura del proyecto por fases

El proyecto de **Investigación Formativa de Mecánica Cuántica I** está organizado en **tres fases**. Cada fase tiene un objetivo académico propio y un entregable independiente.

## Fase 1 — Plan de trabajo de Investigación Formativa

**Estado:** completada.

**Objetivo de la fase:** definir el problema de investigación, objetivos, antecedentes, estado del arte, marco teórico, metodología y cronograma de trabajo.

**Entregable principal:**
- Plan de Trabajo de Investigación Formativa.

**Contenido asociado:**
- planteamiento del problema;
- justificación;
- objetivo general y objetivos específicos;
- antecedentes y estado del arte;
- marco teórico;
- metodología;
- cronograma;
- bibliografía científica.

---

## Fase 2 — Resultados experimentales computacionales y simulaciones

**Estado:** en desarrollo. Las simulaciones están completadas y verificadas; falta integrarlas al informe.

**Objetivo de la fase:** presentar los resultados obtenidos mediante experimentos computacionales y simulaciones numéricas del problema estudiado.

**Entregable principal:**
- **Trabajo de Investigación Formativa 2da Fase**.

**Simulaciones completadas** (`fase-2/simulaciones/`, experimentos 01–09):
- verificación de la versión base del oscilador 1D;
- espectro numérico, convergencia y sensibilidad al dominio;
- evolución mediante Schrödinger y mediante FrFT, comparadas con fidelidad, norma, error de densidad y error L2;
- estado coherente y rotación de la función de Wigner;
- tres sistemas donde la FrFT funciona: osciladores 2D y 3D y oscilador en campo uniforme;
- dos sistemas donde deja de funcionar: pozo infinito y oscilador anarmónico;
- explicación física y matemática y tabla de clasificación (`fase-2/ANALISIS_TEORICO.md`).

**Pendiente dentro de esta fase:**
- integrar las nuevas simulaciones, tablas y figuras al informe;
- generar la versión final del entregable de la Fase 2.

---

## Fase 3 — Entregable final

**Estado:** informe generado.

**Entregable:** **Trabajo de Investigación Formativa 3ra Fase**. Es un informe extenso en PDF (`fase-3/entregables/informe/informe.pdf`) que reúne las simulaciones y el análisis de la Fase 2 ampliada; su carátula es la de la Fase 2 con «3RA FASE». Los pendientes de esta fase están registrados en `PENDIENTES.md`.

---

## Regla de organización

Todo archivo nuevo deberá identificarse con la fase a la que pertenece. La estructura prevista del repositorio será:

```text
fase-1/
    README.md
    entregables/

fase-2/
    README.md
    ANALISIS_TEORICO.md
    entregables/
    simulaciones/
    resultados/

fase-3/
    README.md
    entregables/
```

Los archivos generales que sean utilizados por más de una fase pueden permanecer en la raíz del repositorio.
