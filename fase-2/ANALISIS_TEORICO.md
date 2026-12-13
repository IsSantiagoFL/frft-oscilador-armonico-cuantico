# Fase 2: análisis físico y matemático de la correspondencia FrFT–evolución temporal

Este documento explica **por qué** la Transformada Fraccional de Fourier (FrFT) es el propagador exacto de algunos sistemas cuánticos y deja de serlo en otros. También interpreta los resultados numéricos de los experimentos 01 a 09. Las cifras citadas provienen de [`resultados/RESUMEN.md`](resultados/RESUMEN.md), que se regenera en cada corrida; la guía de replicación está en [`simulaciones/README.md`](simulaciones/README.md).

Convenciones: ħ = m = 1. Para el oscilador de frecuencia ω se usan $a = (\sqrt{\omega}\,x + i p/\sqrt{\omega})/\sqrt2$ y $\hat N = a^\dagger a$.

---

## 1. La FrFT es una función del operador número

La FrFT de ángulo α se define por su acción sobre las funciones de Hermite $\varphi_n$:

$$F_\alpha \varphi_n = e^{-in\alpha}\varphi_n \quad\Longleftrightarrow\quad F_\alpha = e^{-i\alpha \hat N}.$$

En la representación de posición, su núcleo es el de Mehler (Namias, 1980):

$$K_\alpha(x,x') = \sqrt{\frac{1-i\cot\alpha}{2\pi}}\;\exp\!\Big[\tfrac{i}{2}\big((x^2+x'^2)\cot\alpha - 2xx'\csc\alpha\big)\Big].$$

De esta definición se siguen tres propiedades que explican todos los resultados:

1. **Aditividad**: $F_\alpha F_\beta = F_{\alpha+\beta}$, con $F_0 = I$, $F_{\pi/2}$ igual a la transformada de Fourier ordinaria, $F_\pi$ igual a la paridad y $F_{2\pi} = I$.
2. **Fases lineales en n**: la fase que adquiere $\varphi_n$ es **lineal** en el índice n. Esta es la propiedad decisiva.
3. **Rotación en el espacio de fases**: como $F_\alpha^\dagger\, x\, F_\alpha = x\cos\alpha + p\sin\alpha$ y $F_\alpha^\dagger\, p\, F_\alpha = p\cos\alpha - x\sin\alpha$, la FrFT rota rígidamente la función de Wigner un ángulo α.

## 2. Relación Hamiltoniano–evolución–FrFT para el oscilador

Para $H = \omega(\hat N + \tfrac12)$:

$$U(t) = e^{-itH} = e^{-i\omega t/2}\, e^{-i\omega t \hat N} = e^{-i\omega t/2}\, F_{\omega t}.$$

La evolución durante un tiempo t **es** la FrFT de ángulo α = ωt, salvo una fase global. Si ω ≠ 1, la FrFT actúa sobre la coordenada reescalada $u = \sqrt{\omega}\,x$. La identidad no es una aproximación: es una igualdad entre operadores. Los experimentos lo confirman a nivel de redondeo de máquina:

| Prueba | Resultado |
|---|---|
| 3 estados durante un período completo (exp. 03) | 1 − F ≤ 7·10⁻¹⁶; error L2 con fase incluida ≤ 1.2·10⁻⁹ |
| Estado coherente (exp. 04) | ⟨x⟩ y ⟨p⟩ siguen la órbita clásica con un error de 2·10⁻¹⁵; σ_x = σ_p = 1/√2 constantes |
| Función de Wigner (exp. 04) | W(t) es W(0) rotada un ángulo t, con un error relativo ≤ 7·10⁻⁵ (limitado por la interpolación), incluidas las franjas negativas (W_min = −0.31) |

### Criterio general

La correspondencia exige dos condiciones:

**(i) un espectro equiespaciado**, $E_n = E_0 + n\Omega$, y
**(ii) autoestados que sean funciones de Hermite**, salvo una operación simple de coordenadas (reescalado o traslación).

Si se cumple (i) pero no (ii), $U(t)$ es una «FrFT en otra base», pero no la FrFT ordinaria. Si falla (i), no existe ninguna FrFT que reproduzca la evolución.

**Equivalente clásico.** Por la correspondencia semiclásica $E_{n+1} - E_n \approx \hbar\,\omega_{\rm cl}(E)$, un espectro equiespaciado equivale a un sistema **isócrono**, en el que todas las órbitas tienen el mismo período. Solo en ese caso el flujo en el espacio de fases es una rotación rígida, y la FrFT es precisamente esa rotación.

## 3. Por qué son especiales los Hamiltonianos cuadráticos

Si H es un polinomio de grado ≤ 2 en (x, p), las ecuaciones de Heisenberg son **lineales**:

$$\frac{d}{dt}\begin{pmatrix}x\\p\end{pmatrix} = M\begin{pmatrix}x\\p\end{pmatrix} + \mathbf b.$$

Su solución es una transformación afín y simpléctica del espacio de fases. Los operadores cuánticos que implementan estas transformaciones forman la familia de las **transformaciones canónicas lineales** (LCT; Moshinsky y Quesne, 1971; Wolf, 1979). La FrFT es el caso particular en que la matriz es una **rotación**:

| Hamiltoniano cuadrático | Flujo clásico | Propagador cuántico |
|---|---|---|
| Oscilador, p²/2 + ω²x²/2 | rotación (elíptico) | FrFT con u = √ω x |
| Oscilador con término lineal, −f x | rotación alrededor de (f, 0) | FrFT desplazada |
| Partícula libre, p²/2 | cizalla x → x + pt | transformada de Fresnel (LCT, **no** FrFT) |
| Oscilador invertido, p²/2 − x²/2 | compresión hiperbólica | LCT hiperbólica (**no** FrFT) |

Por lo tanto, un Hamiltoniano cuadrático garantiza una LCT, pero solo los de tipo **elíptico** (confinantes) dan una FrFT. En un sistema separable, cada coordenada elíptica aporta una FrFT propia.

## 4. Casos donde la FrFT funciona

### 4.1 Oscilador 2D (experimento 05): separable

$H = H_x + H_y$ con $[H_x, H_y] = 0$, de modo que

$$U(t) = e^{-i(\omega_x+\omega_y)t/2}\; F^{(\omega_x)}_{\omega_x t} \otimes F^{(\omega_y)}_{\omega_y t}.$$

Se probaron un caso isótropo, uno anisótropo (ω_y = 2) y uno inconmensurable (ω_y = √2), en el que la órbita clásica no se cierra. En los tres la FrFT separable coincide con la evolución exacta (1 − F ≤ 6·10⁻¹⁵). Lo que importa es que **cada eje** tenga un espectro lineal, no que los ejes tengan la misma frecuencia.

### 4.2 Oscilador 3D isótropo (experimento 06): separable con degeneración

$E = N + 3/2$, con $N = n_x + n_y + n_z$ y degeneración $(N+1)(N+2)/2$, es decir, 1, 3, 6, 10… Todos los estados de un nivel reciben la misma fase $e^{-iNt}$, así que la degeneración no perjudica la correspondencia: $U(t) = e^{-3it/2} F_t \otimes F_t \otimes F_t$, con 1 − F ≤ 3·10⁻¹⁴.

**Observación numérica.** En la malla, la degeneración se rompe ligeramente: (3,0,0), (2,1,0) y (1,1,1) se separan 0.027. Esto ocurre porque el error de diferencias finitas de cada eje, $-dx^2(2n^2+2n+1)/32$, **no es lineal en n**. El Hamiltoniano discretizado es, en rigor, un oscilador «ligeramente anarmónico», y por eso el Schrödinger por diferencias finitas acumula hasta 1 − F ≈ 4·10⁻² con dx = 0.26, mientras que la FrFT sigue siendo exacta. Es un efecto del método, no de la física, y desaparece como dx².

### 4.3 Oscilador en un campo uniforme (experimento 07): FrFT desplazada

Completando el cuadrado:

$$H = \tfrac12 p^2 + \tfrac12 x^2 - f x = \tfrac12 p^2 + \tfrac12 (x-f)^2 - \tfrac{f^2}{2},$$

así que el espectro sigue siendo lineal ($E_n = n + \tfrac12 - f^2/2$) y los autoestados son funciones de Hermite centradas en $x = f$. Con $T_f$ el operador de traslación:

$$U(t) = e^{i f^2 t/2}\, e^{-it/2}\; T_f\, F_t\, T_f^{-1}.$$

La FrFT **centrada en x = f** reproduce la evolución exacta, con 1 − F ≤ 7·10⁻¹⁶ y ⟨x⟩ = f(1 − cos t), ⟨p⟩ = f sin t (Ehrenfest). En cambio, la FrFT ordinaria, centrada en 0, aplicada al fundamental sin campo lo deja inmóvil. Su fidelidad es el solapamiento de dos estados coherentes cuyos centros, en el espacio de fases, están separados una distancia f√(2(1 − cos t)):

$$F_{\rm ordinaria}(t) = e^{-f^2(1-\cos t)},$$

que cae a $e^{-2f^2} = 0.011$ en t = π para f = 1.5. Esta predicción se cumple hasta 4·10⁻¹⁶. La lección es que la correspondencia sobrevive, pero la FrFT tiene que **adaptarse** al sistema.

## 5. Casos donde la FrFT deja de funcionar

### 5.1 Pozo de potencial infinito (experimento 08): no aplicable

$E_n = n^2\pi^2/(2W^2)$. Las fases $e^{-in^2E_1t}$ son **cuadráticas** en n. Ninguna elección de ω y α puede convertirlas en $e^{-in\alpha}$, porque además los autoestados son senos y no funciones de Hermite.

Para que la conclusión no dependa de una mala elección de parámetros, se comparó el estado exacto con la **mejor FrFT posible**, maximizando la fidelidad sobre ω (de 0.05 a 40) **y** sobre α (cualquier ángulo) en cada instante:

| Estado inicial | Mejor FrFT con α = ωt | Mejor FrFT con (ω, α) libres | Cae bajo 0.99 en | Control numérico por diferencias finitas |
|---|---|---|---|---|
| G1: gaussiana en reposo | F_min = 0.41 | F_min = 0.48 | t ≈ 1.1 | F ≥ 0.9999996 |
| G2: gaussiana que rebota (p0 = 3) | F_min = 0.15 | F_min = 0.17 | t ≈ 0.8 | F ≥ 0.99996 |

**Interpretación física.** Mientras el paquete no toca las paredes, se mueve como una partícula libre. Su ensanchamiento es una cizalla en el espacio de fases, que una FrFT solo imita durante un tiempo corto. Al llegar a la pared, la reflexión invierte p de forma brusca, y ninguna rotación produce eso. Clásicamente, el período $T = 2W/v$ depende de la energía: el pozo **no es isócrono**.

**Lo que sí ocurre.** Como $E_n \propto n^2$ con n entero, en $T_{\rm rev} = 4W^2/\pi$ todas las fases valen $e^{-i2\pi n^2} = 1$ y el estado se reconstruye exactamente: la autocorrelación vuelve a 1 − 2·10⁻¹⁵ en T_rev = 81.5. En tiempos intermedios hay reavivamientos fraccionarios (Robinett, 2004). La FrFT, en cambio, vuelve a su estado inicial cada 2π/ω. Los dos patrones de recurrencias son distintos, lo que confirma que la diferencia es estructural y no un detalle numérico.

### 5.2 Oscilador anarmónico cuártico (experimento 09): aproximada

$H = \tfrac12 p^2 + \tfrac12 x^2 + \lambda x^4$. A primer orden en teoría de perturbaciones:

$$E_n \approx n + \tfrac12 + \tfrac{3\lambda}{4}(2n^2+2n+1), \qquad E_{n+1}-E_n \approx 1 + 3\lambda(n+1).$$

El espectro adquiere un término cuadrático proporcional a λ. La referencia exacta se obtuvo diagonalizando H en la base del oscilador, con 260 niveles, y converge a ~10⁻¹². Reproduce el valor tabulado $E_0(\lambda = 0.1) = 0.559146327$, que corresponde a 1.118292654/2 en la convención $p^2 + x^2 + g x^4$ con g = 0.2 de Hioe y Montroll (1975). La predicción perturbativa se cumple con un error relativo del 1.5 % para λ ≤ 0.001.

| λ | 1 − F, FrFT ordinaria | 1 − F, mejor (ω, α) | Control numérico por diferencias finitas |
|---|---|---|---|
| 0 | 9·10⁻¹⁶ | 0 | 4·10⁻⁷ |
| 0.001 | 8·10⁻³ | 7·10⁻⁴ | 5·10⁻⁷ |
| 0.01 | 0.39 | 0.07 | 1·10⁻⁶ |
| 0.1 | 0.98 | 0.53 | 9·10⁻⁵ |

(Estado coherente con x0 = 1.5, máximo sobre t ∈ [0, 4π].)

**Ley de escala.** Para λ ≤ 0.003, 1 − F crece como $\lambda^{1.95}$ con la mejor FrFT y como $\lambda^{1.97}$ con la ordinaria. El exponente 2 tiene una explicación sencilla: F(λ) es una función suave con máximo F = 1 en λ = 0, así que su primera derivada se anula allí y la pérdida de fidelidad empieza en orden λ². Por eso la FrFT es una **aproximación controlada** cuando λt es pequeño, a diferencia del pozo, donde la pérdida es de orden 1 desde muy pronto.

**Interpretación clásica.** La frecuencia depende de la amplitud, $\omega(A) \approx 1 + \tfrac32\lambda A^2$. Las partes externas de la función de Wigner giran más rápido que las internas, y la distribución se «enrolla» en espiral, algo que una rotación rígida no puede reproducir. Optimizar ω solo compensa el desplazamiento medio de la frecuencia (de ahí la gran mejora frente a la FrFT ordinaria), pero no su dispersión.

## 6. Separación entre fallos físicos y errores numéricos

Cada experimento distingue entre **el efecto que se estudia** y **el error del método**. Para eso, la referencia exacta nunca es el mismo Schrödinger numérico que se evalúa:

| Fuente de error | Tipo | Cómo se detecta y controla | Magnitud típica |
|---|---|---|---|
| Discretización del laplaciano | numérico | Fórmula analítica $-dx^2(2n^2+2n+1)/32$; orden 2 verificado (pendiente 2.00–2.01) | 1 − F ≈ 10⁻⁵ en 1D; hasta 4·10⁻² en 3D con malla gruesa |
| Truncamiento del dominio | numérico | Barrido de L: el error es despreciable si L supera el punto de retorno en ~3 unidades | Con L = 4, un estado de amplitud 3 baja a F = 0.60 (diferencias finitas) y F = 0.92 (FrFT) |
| Muestreo del núcleo cerca de α = kπ | numérico | Criterio de Nyquist $L\lvert\cot\alpha\rvert < \pi/dx$; se resuelve con la descomposición del ángulo | Núcleo único: F = 0.10 en α ≈ 3.1; descompuesto: 1 − F < 10⁻¹⁵ |
| Rotura de la degeneración en 3D | numérico | Desaparece como dx² | 0.027 en E con dx = 0.26 |
| Rejilla de optimización de ω y α | numérico | Refinamiento continuo (scipy.optimize) | Antes del refinamiento, limitaba 1 − F a ~10⁻³ |
| Espectro no lineal (pozo, anarmónico) | **físico** | Persiste al refinar la malla y la base; supera con mucho el control numérico | 1 − F de 7·10⁻⁴ a 0.83 |
| FrFT no adaptada (campo sin desplazar) | **físico/modelado** | Sigue exactamente la ley $e^{-f^2(1-\cos t)}$ | F = 0.011 en t = π |

**Hallazgo sobre la versión base.** El núcleo FrFT del script original es correcto: sus autovalores son $e^{-in\alpha}$ con un error de 10⁻⁸, y los resultados guardados se reproducen hasta 10⁻¹³. Su única limitación es numérica: con un único núcleo falla cerca de α = kπ. El caso publicado, t = π/3, estaba lejos de esa zona, así que su resultado (F = 1) es válido.

## 7. Clasificación final

| Sistema | Espectro | Relación con la FrFT | Categoría |
|---|---|---|---|
| Oscilador 1D | lineal | $U = e^{-it/2}F_t$ | **exacta** |
| Oscilador 2D (iso-, aniso-, inconmensurable) | lineal por eje | $F_{\omega_x t}\otimes F_{\omega_y t}$ | **separable (exacta)** |
| Oscilador 3D isótropo | lineal, degenerado | $F_t\otimes F_t\otimes F_t$ | **separable (exacta)** |
| Oscilador en campo uniforme | lineal, desplazado | $T_f F_t T_f^{-1}$ | **exacta** (FrFT desplazada) |
| Oscilador anarmónico, λ pequeño | cuadrático, ∝ λ | 1 − F ∝ λ² | **aproximada** |
| Pozo infinito | ∝ n² | ninguna FrFT | **no aplicable** |

Las cifras de cada fila se regeneran en `resultados/clasificacion.csv` y `resultados/RESUMEN.md`.

**Conclusión.** La FrFT es el propagador exacto, siempre que se adapte con un reescalado, una traslación o un producto tensorial, de los sistemas cuyo espectro es lineal en los números cuánticos y cuyos autoestados son funciones de Hermite. En términos clásicos, son los sistemas isócronos con flujo elíptico: los Hamiltonianos cuadráticos confinantes. Si el espectro tiene una componente no lineal, la correspondencia se degrada: de forma gradual (∝ λ²) cuando la no linealidad es una perturbación pequeña, y de forma total cuando es la estructura dominante, como en el pozo infinito.

## Referencias

- Namias, V. (1980). The fractional order Fourier transform and its application to quantum mechanics. *IMA Journal of Applied Mathematics*, 25(3), 241–265.
- McBride, A. C. y Kerr, F. H. (1987). On Namias's fractional Fourier transforms. *IMA Journal of Applied Mathematics*, 39(2), 159–175.
- Almeida, L. B. (1994). The fractional Fourier transform and time-frequency representations. *IEEE Transactions on Signal Processing*, 42(11), 3084–3091.
- Ozaktas, H. M., Arikan, O., Kutay, M. A. y Bozdağı, G. (1996). Digital computation of the fractional Fourier transform. *IEEE Transactions on Signal Processing*, 44(9), 2141–2150.
- Ozaktas, H. M., Zalevsky, Z. y Kutay, M. A. (2001). *The Fractional Fourier Transform with Applications in Optics and Signal Processing*. Wiley.
- Moshinsky, M. y Quesne, C. (1971). Linear canonical transformations and their unitary representation. *Journal of Mathematical Physics*, 12(8), 1772–1780.
- Wolf, K. B. (1979). *Integral Transforms in Science and Engineering*. Plenum.
- Hioe, F. T. y Montroll, E. W. (1975). Quantum theory of anharmonic oscillators. I. Energy levels of oscillators with positive quartic anharmonicity. *Journal of Mathematical Physics*, 16(9), 1945–1955.
- Robinett, R. W. (2004). Quantum wave packet revivals. *Physics Reports*, 392(1–2), 1–119.
- Griffiths, D. J. y Schroeter, D. F. (2018). *Introduction to Quantum Mechanics* (3.ª ed.). Cambridge University Press.
