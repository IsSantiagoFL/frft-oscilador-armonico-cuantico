# FrFT y oscilador armónico cuántico

Proyecto de Investigación Formativa de **Mecánica Cuántica I**.

## Objetivo

Estudiar la relación entre la evolución temporal del oscilador armónico cuántico y la Transformada Fraccional de Fourier (FrFT), verificando numéricamente la equivalencia entre ambas formulaciones y analizando su interpretación como rotación en el espacio de fases.

## Estado actual

La versión base contiene:

- cálculo del espectro del oscilador armónico cuántico;
- análisis de convergencia de los niveles de energía;
- propagación de superposiciones por Schrödinger y por FrFT;
- fidelidad, norma y error de densidad;
- sensibilidad al truncamiento espacial;
- evolución de un estado coherente en el espacio de fases;
- informe de resultados de la segunda fase.

## Estructura

- `src/`: simulaciones numéricas.
- `informe/`: informe actual en PDF y logo institucional.
- `resultados/`: tablas y figuras generadas.

## Convenciones

Se utilizan unidades adimensionales

[
\hbar=m=\omega=1,
]

de modo que

[
\hat H=\frac12\left(-\frac{d^2}{dx^2}+x^2\right),\qquad E_n=n+\frac12.
]

## Próxima ampliación

Después de consolidar esta versión base se incorporarán cinco sistemas cuánticos adicionales: tres casos donde la estructura FrFT conserva la correspondencia de forma exacta o natural, y dos contraejemplos donde deja de ser el propagador adecuado, explicando la razón física y matemática.
