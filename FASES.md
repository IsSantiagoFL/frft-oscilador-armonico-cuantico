# Estructura del proyecto por fases

El proyecto de **Investigación Formativa de Mecánica Cuántica I** está organizado en **tres fases**. Cada fase tiene un objetivo académico propio y un entregable independiente, pero las tres pertenecen al mismo proyecto científico.

## Fase 1 — Plan de trabajo de Investigación Formativa

**Estado:** completada.

**Objetivo de la fase:** definir el problema de investigación, objetivos, antecedentes, estado del arte, marco teórico, metodología y cronograma de trabajo.

**Entregable principal:**
- Plan de Trabajo de Investigación Formativa.

---

## Fase 2 — Resultados experimentales computacionales y simulaciones

**Estado:** entregable base registrado.

**Objetivo de la fase:** presentar los primeros resultados obtenidos mediante experimentos computacionales y simulaciones numéricas del problema estudiado.

**Entregable principal:**
- **Trabajo de Investigación Formativa 2da Fase**.

**Contenido de la versión base:**
- oscilador armónico cuántico 1D;
- espectro numérico y análisis de convergencia;
- evolución temporal mediante Schrödinger;
- evolución mediante Transformada Fraccional de Fourier;
- comparación mediante fidelidad, norma y error de densidad;
- análisis del dominio espacial;
- estado coherente y rotación en espacio de fases.

La versión entregada en esta fase se conserva como registro histórico y no debe sobrescribirse.

---

## Fase 3 — Ampliación y mejora del trabajo de la Fase 2

**Estado:** pendiente de desarrollo.

**Objetivo de la fase:** ampliar y consolidar científicamente el trabajo presentado en la Fase 2, incorporando sistemas adicionales, contraejemplos, nuevas simulaciones y una explicación más completa del alcance y los límites de la correspondencia entre la FrFT y la evolución cuántica.

### Trabajo previsto

- añadir tres sistemas cuánticos adicionales donde la relación con la FrFT funcione;
- añadir dos sistemas donde la FrFT deje de funcionar como propagador exacto;
- explicar física y matemáticamente por qué ocurre esa diferencia;
- ampliar resultados, discusión y conclusiones;
- revisar notación, ecuaciones, referencias, figuras y consistencia global;
- generar un entregable independiente de Fase 3 construido a partir de la versión ampliada del trabajo previo.

La lista operativa completa está en `fase-3/README.md` y `PENDIENTES.md`.

---

## Regla de organización

Todo archivo nuevo deberá identificarse con la fase a la que pertenece.

```text
fase-1/
    README.md
    entregables/

fase-2/
    README.md
    entregables/

fase-3/
    README.md
    entregables/
    simulaciones/
    resultados/
```

Los archivos generales utilizados por más de una fase pueden permanecer en la raíz del repositorio. La Fase 2 debe conservarse como versión histórica; las modificaciones posteriores se registran bajo Fase 3.
