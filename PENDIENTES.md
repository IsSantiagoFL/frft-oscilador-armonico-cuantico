# Pendientes del proyecto

El proyecto está dividido en **tres fases**. Este archivo registra los pendientes de cada una.

## Fase 1 — Completada

- [x] Elaborar el Plan de Trabajo de Investigación Formativa.
- [x] Definir problema, objetivos, antecedentes, estado del arte, marco teórico, metodología y cronograma.

## Fase 2 — En desarrollo (simulaciones completadas; falta integrar al informe)

### Versión base completada

- [x] Simulación del oscilador armónico cuántico 1D.
- [x] Cálculo numérico del espectro de energías.
- [x] Análisis de convergencia del espectro (exp. 02: orden 2 verificado con la fórmula analítica del error).
- [x] Evolución temporal mediante la ecuación de Schrödinger.
- [x] Evolución mediante Transformada Fraccional de Fourier (FrFT).
- [x] Comparación mediante fidelidad, norma y error de densidad.
- [x] Análisis del efecto del tamaño del dominio espacial (exp. 02 y 03).
- [x] Simulación de un estado coherente y rotación en el espacio de fases (exp. 04, con función de Wigner).
- [x] Elaborar una primera versión del Trabajo de Investigación Formativa 2da Fase.
- [x] Verificar que los resultados guardados de la versión base se reproducen (exp. 01).

> Nota: el análisis de convergencia, la sensibilidad al dominio y el estado coherente figuraban como completados, pero no estaban en el código de `src/`. Ahora están implementados y verificados en `fase-2/simulaciones/` (experimentos 02–04).

### Ampliación: casos donde la FrFT funciona

- [x] Añadir tres sistemas cuánticos adicionales donde la estructura FrFT siga funcionando.
- [x] Incluir el oscilador armónico cuántico 2D (exp. 05: isótropo, anisótropo e inconmensurable).
- [x] Incluir el oscilador armónico cuántico 3D (exp. 06, con degeneraciones).
- [x] Seleccionar y justificar un tercer sistema cuadrático: oscilador en campo uniforme (exp. 07).
- [x] Derivar la relación Hamiltoniano–evolución–FrFT para cada caso (`fase-2/ANALISIS_TEORICO.md`, §4).
- [x] Ejecutar las simulaciones.
- [x] Calcular fidelidad, norma y error de densidad.
- [x] Generar figuras y tablas comparativas.

### Ampliación: casos donde la FrFT deja de funcionar

- [x] Analizar el pozo infinito 1D como primer contraejemplo (exp. 08).
- [x] Seleccionar un segundo sistema básico de Mecánica Cuántica I: oscilador anarmónico cuártico (exp. 09).
- [x] Simular la evolución temporal de ambos.
- [x] Comparar contra una FrFT ordinaria (y contra la mejor FrFT posible, optimizando ω y α).
- [x] Medir cuantitativamente la pérdida de fidelidad (pozo: F hasta 0.17; anarmónico: 1 − F ∝ λ²).

### Explicación física

- [x] Comparar `E_n ∝ n` del oscilador con espectros no lineales como `E_n ∝ n²` del pozo infinito.
- [x] Explicar por qué la FrFT introduce fases lineales en el índice de la base de Hermite.
- [x] Explicar el papel especial de los Hamiltonianos cuadráticos.
- [x] Separar fallos físicos de la correspondencia y errores numéricos.
- [x] Crear una tabla final: exacta / separable / aproximada / no aplicable (`fase-2/resultados/clasificacion.csv`).

### Entregable de la Fase 2

- [x] Integrar las cinco nuevas simulaciones en un informe: se hizo en el informe extenso de la 3ra fase (`fase-3/entregables/informe/informe.pdf`).
- [x] Colocar en `fase-2/entregables/` el PDF de la Fase 2 (SHA-256 `ac86452e…df1c59`, verificado).

## Fase 3 — Informe generado

- [x] Redactar el informe extenso en PDF (`fase-3/entregables/informe/informe.pdf`, 24 páginas), con la carátula de la Fase 2 cambiando «2DA FASE» por «3RA FASE».
- [ ] Confirmar con el docente que este informe corresponde exactamente al entregable solicitado para la Fase 3.
- [ ] Revisar la fecha de la carátula: se conservó «Noviembre de 2026», igual que en la Fase 2.
- [ ] Revisión final del texto por los integrantes antes de la entrega.

### Limitaciones técnicas registradas (no se incluyen en el informe)

- En el entorno donde se compiló no había patrones de silabeo del español para LaTeX, así que el informe no corta palabras al final de línea. Si se instala `texlive-lang-spanish`, puede activarse el silabeo quitando la línea `\hyphenpenalty=10000` de `informe.tex`.
- Experimento 09: en instantes con máximos exactamente empatados, la `omega_optimo` reportada puede variar entre máquinas. Las fidelidades coinciden hasta 1e-12.
