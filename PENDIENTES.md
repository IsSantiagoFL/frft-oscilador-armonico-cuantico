# Pendientes del proyecto

Este archivo registra el trabajo que falta realizar en el proyecto **FrFT y oscilador armónico cuántico**.

## Estado actual

La versión base del proyecto ya contiene:

- [x] Simulación del oscilador armónico cuántico 1D.
- [x] Cálculo numérico del espectro de energías.
- [x] Análisis de convergencia del espectro.
- [x] Evolución temporal mediante la ecuación de Schrödinger.
- [x] Evolución mediante Transformada Fraccional de Fourier (FrFT).
- [x] Comparación cuantitativa mediante fidelidad, norma y error de densidad.
- [x] Análisis del efecto del tamaño del dominio espacial.
- [x] Simulación de un estado coherente y rotación en el espacio de fases.
- [x] Informe de resultados correspondiente a la segunda fase.

## Pendientes principales

### 1. Ampliar el estudio a tres sistemas donde la estructura FrFT siga funcionando

- [ ] Seleccionar y justificar **tres sistemas cuánticos adicionales** en los que la evolución pueda seguir expresándose exactamente o de manera natural mediante una FrFT o una transformación fraccional separable.
- [ ] Incluir como candidato principal el **oscilador armónico cuántico 2D**.
- [ ] Incluir como candidato principal el **oscilador armónico cuántico 3D**.
- [ ] Seleccionar un tercer sistema cuadrático apropiado y justificar matemáticamente su elección.
- [ ] Derivar para cada sistema la relación entre su Hamiltoniano, el operador de evolución y la FrFT.
- [ ] Realizar las simulaciones numéricas correspondientes.
- [ ] Medir fidelidad, conservación de la norma y error de densidad para cada caso.
- [ ] Generar figuras comparativas y tablas de resultados.

### 2. Añadir dos sistemas donde la FrFT ordinaria deje de reproducir la evolución

- [ ] Analizar el **pozo infinito unidimensional** como primer contraejemplo.
- [ ] Seleccionar un segundo sistema básico de Mecánica Cuántica I donde la correspondencia FrFT deje de ser exacta.
- [ ] Simular la evolución temporal de ambos sistemas.
- [ ] Aplicar la FrFT ordinaria bajo condiciones comparables.
- [ ] Medir cuantitativamente la pérdida de fidelidad.

### 3. Explicar físicamente por qué deja de funcionar

- [ ] Comparar la estructura espectral del oscilador armónico,
  `E_n \propto n`,
  con la del pozo infinito,
  `E_n \propto n^2`.
- [ ] Mostrar que la FrFT genera fases lineales en el índice de la base de Hermite, mientras que sistemas con espectros no lineales producen fases que no pueden representarse mediante una FrFT ordinaria.
- [ ] Explicar el papel especial de los **Hamiltonianos cuadráticos**.
- [ ] Diferenciar claramente entre:
  - fallos físicos de la correspondencia;
  - errores puramente numéricos por discretización o truncamiento.
- [ ] Elaborar una tabla comparativa que indique para cada sistema si la FrFT es exacta, separable, aproximada o no aplicable como propagador.

### 4. Integrar los nuevos resultados en el trabajo

- [ ] Añadir una sección titulada **Extensión a otros sistemas cuánticos**.
- [ ] Incorporar las cinco nuevas simulaciones al análisis de resultados.
- [ ] Añadir las nuevas figuras y tablas al informe.
- [ ] Actualizar la discusión para explicar por qué la equivalencia no es universal.
- [ ] Reformular las conclusiones a partir de la comparación entre sistemas.
- [ ] Generar una nueva versión del PDF del **Trabajo de Investigación Formativa 2da Fase**.

### 5. Revisión final

- [ ] Verificar todas las ecuaciones y convenciones de la FrFT.
- [ ] Comprobar nuevamente todos los resultados numéricos desde cero.
- [ ] Revisar que figuras, tablas y texto empleen la misma notación.
- [ ] Documentar claramente los parámetros utilizados en cada simulación.
- [ ] Revisar que las conclusiones estén respaldadas únicamente por los resultados obtenidos.

## Idea física que debe quedar demostrada al finalizar

El objetivo de la ampliación será determinar **cuándo la Transformada Fraccional de Fourier representa realmente la evolución temporal de un sistema cuántico y cuándo deja de hacerlo**.

La comparación debe permitir distinguir la situación especial de los Hamiltonianos cuadráticos de sistemas con espectros de energía no lineales, mostrando que la correspondencia FrFT–evolución cuántica depende de la estructura del Hamiltoniano y no es una propiedad universal de todos los sistemas cuánticos.
