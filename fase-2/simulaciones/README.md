# Simulaciones de la Fase 2: guía de replicación

Esta carpeta contiene todo el código de los experimentos computacionales de la Fase 2. Las instrucciones de este archivo permiten reproducir cada resultado, figura y tabla desde cero, y comprobar automáticamente que coinciden con los reportados.

La explicación física y matemática de los resultados está en [`../ANALISIS_TEORICO.md`](../ANALISIS_TEORICO.md). Las cifras de la última corrida están en [`../resultados/RESUMEN.md`](../resultados/RESUMEN.md).

---

## 1. Requisitos

- Python 3.10 o posterior.
- Las librerías de [`requirements.txt`](../../requirements.txt): NumPy, SciPy, pandas y Matplotlib.
- No se necesita GPU. Una corrida completa tarda unos **90 segundos** en una máquina de 2 núcleos.

Versiones con las que se generaron los resultados publicados: Python 3.13, NumPy 2.5, SciPy 1.18, pandas 3.0 y Matplotlib 3.11. Con otras versiones recientes los valores pueden diferir en la última cifra decimal (~1e-14), pero todos los criterios deben seguir cumpliéndose.

## 2. Replicación paso a paso

Desde la raíz del repositorio:

```bash
# 1. Entorno aislado (recomendado)
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate

# 2. Dependencias
pip install -r requirements.txt

# 3. Ejecutar todos los experimentos y verificar sus criterios
python fase-2/simulaciones/run_all.py
```

La corrida termina con uno de estos dos mensajes:

- `TODOS LOS CRITERIOS SE CUMPLEN`: la replicación es correcta.
- `HAY CRITERIOS QUE NO SE CUMPLEN`: el código de salida es 1, y `fase-2/resultados/RESUMEN.md` indica qué criterio falló.

Para ejecutar solo algunos experimentos:

```bash
python fase-2/simulaciones/run_all.py 03 07          # vía el script maestro
cd fase-2/simulaciones && python exp08_pozo_infinito.py   # o uno suelto
```

Cada experimento es independiente y escribe en su propia carpeta `fase-2/resultados/expNN_.../`. Solo la corrida completa regenera `resumen.json`, `RESUMEN.md` y `clasificacion.csv`.

## 3. Convenciones comunes

| Elemento | Convención |
|---|---|
| Unidades | Adimensionales, ħ = m = 1. Oscilador de frecuencia ω: `H = p²/2 + ω²x²/2`, `E_n = ω(n + 1/2)`. |
| FrFT | `F_α φ_n = e^{-inα} φ_n`. Por lo tanto, la evolución del oscilador es `U(t) = e^{-iωt/2} F_{ωt}`. |
| Malla | N puntos interiores de (−L, L), `dx = 2L/(N+1)`, con ψ = 0 en ±L (Dirichlet), igual que en la versión base. |
| Laplaciano | Diferencias finitas centradas de 3 puntos; error O(dx²). |
| Referencia exacta | Descomposición espectral analítica cuando existe (osciladores, pozo). En el anarmónico, mecánica matricial en la base del oscilador. **Nunca** es el mismo Schrödinger numérico que se está evaluando. |
| Fidelidad | `F = |⟨a|b⟩|² / (⟨a|a⟩⟨b|b⟩)`; vale 1 si los estados coinciden salvo una fase global. |
| Error de densidad | `max |ρ_a − ρ_b|` y `∫ |ρ_a − ρ_b| dx`, con ρ = |ψ|². |
| Error L2 | `‖ψ_a − ψ_b‖`; a diferencia de la fidelidad, también detecta errores en la fase global. |

## 4. Archivos

| Archivo | Contenido |
|---|---|
| `frft_lib.py` | Biblioteca común: mallas, Hamiltonianos, base de Hermite, FrFT, métricas, función de Wigner y escritura de resultados. Todas las funciones están documentadas. |
| `exp01_…` a `exp09_…` | Un experimento por archivo. Su docstring explica el objetivo, la física, los parámetros y las salidas. |
| `run_all.py` | Ejecuta todo, verifica los criterios y genera el resumen y la tabla de clasificación. |

### La FrFT numérica: un detalle importante

El núcleo integral de la FrFT contiene el factor `exp(i x² cot α / 2)`, que oscila cada vez más rápido cuando α se acerca a un múltiplo de π. En la malla deja de estar bien muestreado cuando `L |cot α| > π / dx` (criterio de Nyquist). El script original usaba un único núcleo, y por eso falla cerca de α = π: con N = 512 y L = 8, la fidelidad cae a 0.10 para α ≈ 3.1. Es un fallo **numérico**, no físico.

`frft_lib.frft_apply` lo resuelve descomponiendo el ángulo como `α = q·π/2 + γ`, con `γ ∈ [π/4, 3π/4)`, y aplicando `F_γ (F_{π/2})^q`. Cada núcleo tiene |cot| ≤ 1, de modo que la FrFT es precisa para cualquier α. Esta es la estrategia estándar de Ozaktas et al. (1996). El modo `metodo="directo"` conserva el núcleo original para poder mostrar el fallo (experimento 03, parte B).

## 5. Experimentos

Los tiempos son aproximados, para una máquina de 2 núcleos.

| N.º | Archivo | Qué verifica | Parámetros principales | Tiempo |
|---|---|---|---|---|
| 01 | `exp01_verificacion_base.py` | Reproduce los resultados guardados de la versión base (`src/`, `resultados/`) y prueba su núcleo FrFT. | N = 512, L = 8, t = π/3 | 2 s |
| 02 | `exp02_espectro_convergencia.py` | Convergencia de E_n (orden 2, con la fórmula analítica del error) y efecto del tamaño del dominio. | N = 64…2048; L = 2…10 | 1 s |
| 03 | `exp03_propagacion_superposiciones.py` | Muestra que `e^{-itH} = e^{-it/2} F_t` durante un período completo, para tres estados; analiza el fallo del núcleo directo cerca de π y la sensibilidad al dominio. | N = 512, L = 8, 25 tiempos | 4 s |
| 04 | `exp04_estado_coherente_espacio_fases.py` | Órbita clásica del estado coherente, ausencia de dispersión y rotación rígida de la función de Wigner (incluidas las franjas negativas). | x0 = 2, p0 = 1; superposición de dos estados coherentes | 1 s |
| 05 | `exp05_oscilador_2d.py` | FrFT 2D separable: casos isótropo, anisótropo (ωy = 2) e incommensurable (ωy = √2). | N = 96², L = 7 | 3 s |
| 06 | `exp06_oscilador_3d.py` | FrFT 3D separable, espectro y degeneraciones 1, 3, 6, 10. | N = 52³, L = 7 | 20 s |
| 07 | `exp07_oscilador_campo_uniforme.py` | Oscilador en un campo uniforme: la FrFT centrada en x = f es exacta y la ordinaria falla según una ley predicha. Incluye Ehrenfest. | f = 1.5, N = 512, L = 9 | 2 s |
| 08 | `exp08_pozo_infinito.py` | Contraejemplo: ninguna FrFT, ni siquiera optimizando ω y α, reproduce la evolución en el pozo. Reavivamiento exacto en T_rev = 4W²/π. | W = 8, gaussianas con σ = 0.4 | 5 s |
| 09 | `exp09_oscilador_anarmonico.py` | Contraejemplo gradual: H = p²/2 + x²/2 + λx⁴. Espectro perturbativo y 1 − F ∝ λ². | λ = 0…0.1, base de 260 niveles | 55 s |

### Salidas de cada experimento

Cada carpeta `fase-2/resultados/expNN_.../` contiene:

- `metricas.json`: valores clave y la lista `criterios`, con valor, umbral y resultado;
- archivos `.csv` con todos los datos numéricos de las figuras, para rehacer cualquier gráfico o tabla;
- figuras `.png`.

## 6. Criterios de aceptación

Cada experimento declara criterios cuantitativos, por ejemplo «la FrFT coincide con la evolución exacta con 1 − F ≤ 1e-10». `run_all.py` los reúne en `RESUMEN.md`. Hay dos tipos:

- **Criterios físicos**: lo que se quiere demostrar. Por ejemplo, la FrFT es exacta en los osciladores, falla en el pozo y su error escala como λ² en el anarmónico.
- **Controles numéricos**: miden el error del método y sirven para comprobar que no se confunde con el efecto físico. Por ejemplo, el error del Schrödinger por diferencias finitas, la convergencia de la base o la coincidencia entre la FrFT espectral y la de núcleo.

## 7. Cómo modificar un experimento

Los parámetros están como constantes al inicio de cada archivo (`N`, `L`, `LAMBDAS`, `FUERZA`, etc.). Tras modificarlos, basta con volver a ejecutar el experimento. Algunas recomendaciones:

- Si se reduce `L`, conviene revisar la parte C del experimento 03: el estado debe caber en el dominio con un margen de unas 3 unidades más allá del punto de retorno clásico.
- Si se aumenta `dx`, el control de diferencias finitas empeora como dx². La FrFT y la referencia espectral no se ven afectadas mientras la función esté bien muestreada.
- En el experimento 09, el umbral de convergencia de la base fija cuántos niveles hacen falta. Con λ mayor o estados más excitados puede ser necesario aumentar `NB`.

## 8. Notas de reproducibilidad

- No se usan números aleatorios. La única fuente de variación entre corridas es el vector inicial aleatorio de ARPACK (`eigsh`), que solo afecta a los autovalores en ~1e-14. Por eso el experimento 01 compara con tolerancia 1e-10.
- Las figuras se generan con el backend `Agg`, así que no se necesita pantalla.
- `resumen.json` registra las versiones exactas de Python y de cada librería usadas en la corrida.
