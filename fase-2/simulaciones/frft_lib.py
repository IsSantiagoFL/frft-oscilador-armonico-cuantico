"""Biblioteca común de las simulaciones de la Fase 2.

Proyecto: Transformada Fraccional de Fourier (FrFT) y oscilador armónico cuántico.
Curso: Investigación Formativa — Mecánica Cuántica I.

Todas las simulaciones usan unidades adimensionales con hbar = m = 1. Para el
oscilador de frecuencia omega:

    H = 1/2 p^2 + 1/2 omega^2 x^2,      E_n = omega (n + 1/2).

Este módulo reúne, en un solo lugar, todo lo que los experimentos comparten:

1. Mallas espaciales y Hamiltonianos de diferencias finitas (1D, 2D y 3D).
2. Funciones propias del oscilador (funciones de Hermite) calculadas por
   recurrencia estable, y evolución "exacta" por descomposición espectral.
3. La FrFT discreta por núcleo integral, con frecuencia omega y centro
   arbitrarios, aplicable a lo largo de cualquier eje de un arreglo nD.
4. Métricas de comparación: fidelidad, norma, error de densidad y error L2.
5. Función de Wigner y utilidades de escritura de resultados.

Convención de la FrFT
---------------------
Se usa la FrFT cuyas autofunciones son las funciones de Hermite phi_n con
autovalores exp(-i n alpha):

    F_alpha phi_n = exp(-i n alpha) phi_n.

Por lo tanto, la evolución del oscilador (omega = 1) durante un tiempo t es

    U(t) = exp(-i t H) = exp(-i t / 2) F_t,

es decir, la FrFT de ángulo alpha = t multiplicada por una fase global.

Cómo se evita el error numérico del núcleo cerca de alpha = k*pi
----------------------------------------------------------------
El núcleo contiene el "chirp" exp(i x^2 cot(alpha) / 2). Cuando alpha se
acerca a un múltiplo de pi, cot(alpha) diverge y el chirp deja de estar bien
muestreado por la malla: la suma de Riemann falla aunque la física sea exacta.
Para evitarlo, `frft_apply` descompone el ángulo como

    alpha = q * (pi/2) + gamma,   con gamma en [pi/4, 3pi/4),

y aplica q veces F_{+-pi/2} (cot = 0) seguido de F_gamma (|cot| <= 1). Como
F_a F_b = F_{a+b}, el resultado es el mismo operador, pero cada núcleo está
bien muestreado. El modo `metodo="directo"` conserva el núcleo único del
script original para poder mostrar ese fallo numérico (experimento 03).
"""

from __future__ import annotations

import json
import platform
from pathlib import Path

import numpy as np
from scipy.sparse import diags, identity, kron
from scipy.sparse.linalg import expm_multiply

# Carpeta donde se guardan todos los resultados de la Fase 2.
RESULTADOS = Path(__file__).resolve().parents[1] / "resultados"


# ---------------------------------------------------------------------------
# Mallas y Hamiltonianos de diferencias finitas
# ---------------------------------------------------------------------------

def malla(N: int, L: float):
    """Malla uniforme de N puntos interiores en (-L, L).

    Los extremos +-L no se incluyen: allí la función de onda se anula
    (condición de Dirichlet), como en el script original de la versión base.
    Devuelve (x, dx).
    """
    dx = 2 * L / (N + 1)
    x = -L + dx * np.arange(1, N + 1)
    return x, dx


def laplaciano_1d(N: int, dx: float):
    """Matriz dispersa de -1/2 d^2/dx^2 con el esquema centrado de 3 puntos.

    El error de truncamiento del esquema es O(dx^2): por eso, en el
    experimento 02, el error de los niveles de energía cae como dx^2.
    """
    main = np.full(N, 1.0 / dx**2)
    off = np.full(N - 1, -0.5 / dx**2)
    return diags([off, main, off], [-1, 0, 1], format="csr")


def hamiltoniano_1d(x, dx, V):
    """H = -1/2 d^2/dx^2 + V(x) en la malla x (matriz dispersa N x N)."""
    return (laplaciano_1d(len(x), dx) + diags(V(x), 0)).tocsr()


def hamiltoniano_separable(mallas, potenciales):
    """Hamiltoniano nD separable H = sum_k [-1/2 d^2/dx_k^2 + V_k(x_k)].

    Se construye como suma de Kronecker de los Hamiltonianos 1D:
    H = H_1 (x) I (x) I + I (x) H_2 (x) I + ...  El orden de los ejes coincide
    con el de un arreglo numpy psi[i, j, k] aplanado en orden C.
    """
    Hs = [hamiltoniano_1d(x, dx, V) for (x, dx), V in zip(mallas, potenciales)]
    dims = [len(x) for x, _ in mallas]
    H = None
    for k, Hk in enumerate(Hs):
        termino = None
        for j, n in enumerate(dims):
            factor = Hk if j == k else identity(n, format="csr")
            termino = factor if termino is None else kron(termino, factor, format="csr")
        H = termino if H is None else H + termino
    return H.tocsr()


def evolucion_numerica(H, psi0, tiempos):
    """Resuelve i d/dt psi = H psi en la malla (Schrödinger numérico).

    Si la malla tiene <= 3000 puntos (casos 1D), H se diagonaliza una sola vez
    (H = V diag(E) V^T) y psi(t) = V exp(-i E t) V^T psi0. Si es mayor (2D y
    3D), se usa expm_multiply (acción de la exponencial de una matriz
    dispersa sobre un vector). En ambos casos la evolución temporal es exacta
    para el H discretizado: el único error relevante es el de la
    discretización espacial. `psi0` puede ser nD: se aplana y se devuelve con
    la misma forma. Devuelve una lista de estados, uno por tiempo.
    """
    forma = np.shape(psi0)
    v = np.asarray(psi0, dtype=complex).ravel()
    if v.size <= 3000:
        E, V = np.linalg.eigh(H.toarray())
        c = V.T @ v
        return [(V @ (np.exp(-1j * E * t) * c)).reshape(forma) for t in np.atleast_1d(tiempos)]
    tiempos = np.atleast_1d(tiempos).astype(float)
    pasos = np.diff(tiempos)
    if tiempos.size > 2 and tiempos[0] == 0 and np.allclose(pasos, pasos[0]):
        # Tiempos equiespaciados desde 0: expm_multiply avanza paso a paso.
        estados = expm_multiply(-1j * H, v, start=0.0, stop=tiempos[-1],
                                num=tiempos.size, endpoint=True)
        return [e.reshape(forma) for e in estados]
    salida = []
    for t in tiempos:
        if t == 0:
            salida.append(v.reshape(forma).copy())
        else:
            salida.append(expm_multiply((-1j * t) * H, v).reshape(forma))
    return salida


# ---------------------------------------------------------------------------
# Oscilador armónico: base de Hermite y evolución exacta
# ---------------------------------------------------------------------------

def base_hermite(nmax: int, x, omega: float = 1.0, centro: float = 0.0):
    """Funciones propias phi_0 ... phi_nmax del oscilador de frecuencia omega.

    Se usa la recurrencia estable de las funciones de Hermite normalizadas
    (evita los desbordamientos de H_n(x) para n grande):

        phi_0 = (omega/pi)^(1/4) exp(-u^2/2),     u = sqrt(omega) (x - centro)
        phi_1 = sqrt(2) u phi_0
        phi_{n+1} = sqrt(2/(n+1)) u phi_n - sqrt(n/(n+1)) phi_{n-1}

    Devuelve una matriz de forma (nmax+1, len(x)).
    """
    u = np.sqrt(omega) * (np.asarray(x) - centro)
    B = np.zeros((nmax + 1, u.size))
    B[0] = (omega / np.pi) ** 0.25 * np.exp(-u * u / 2)
    if nmax >= 1:
        B[1] = np.sqrt(2.0) * u * B[0]
    for n in range(1, nmax):
        B[n + 1] = np.sqrt(2.0 / (n + 1)) * u * B[n] - np.sqrt(n / (n + 1)) * B[n - 1]
    return B


def coeficientes_separables(psi0, mallas, bases):
    """Proyecta psi0 (nD) sobre un producto tensorial de bases 1D.

    c[n1, n2, ...] = integral psi0 * phi_n1(x1) phi_n2(x2) ... dx1 dx2 ...
    (las bases de Hermite son reales).
    """
    c = np.asarray(psi0, dtype=complex)
    for eje, ((_, dx), B) in enumerate(zip(mallas, bases)):
        c = np.moveaxis(np.tensordot(B, c, axes=([1], [eje])) * dx, 0, eje)
    return c


def reconstruir_separable(c, bases):
    """Operación inversa de `coeficientes_separables`."""
    psi = np.asarray(c, dtype=complex)
    for eje, B in enumerate(bases):
        psi = np.moveaxis(np.tensordot(B.T, psi, axes=([1], [eje])), 0, eje)
    return psi


def evolucion_espectral_oa(psi0, mallas, omegas, t, nmax=60, centros=None):
    """Evolución EXACTA de un oscilador separable por descomposición espectral.

    psi(t) = sum_n c_n exp(-i E_n t) phi_n,   E_n = sum_k omega_k (n_k + 1/2).

    Es la referencia analítica: no depende de la discretización de H. Solo
    requiere que psi0 quede bien representado con n <= nmax (se verifica
    con `norma_capturada`). Devuelve (psi_t, norma_capturada).
    """
    centros = centros or [0.0] * len(mallas)
    bases = [base_hermite(nmax, x, w, c) for (x, _), w, c in zip(mallas, omegas, centros)]
    c = coeficientes_separables(psi0, mallas, bases)
    norma_capturada = float(np.sum(np.abs(c) ** 2))
    fase = np.ones(c.shape, dtype=complex)
    n = np.arange(nmax + 1)
    for eje, w in enumerate(omegas):
        forma = [1] * c.ndim
        forma[eje] = nmax + 1
        fase = fase * np.exp(-1j * w * (n + 0.5) * t).reshape(forma)
    return reconstruir_separable(c * fase, bases), norma_capturada


def estado_coherente(x, x0, p0, omega: float = 1.0):
    """Paquete gaussiano mínimo (estado coherente) centrado en (x0, p0)."""
    return (omega / np.pi) ** 0.25 * np.exp(-omega * (x - x0) ** 2 / 2 + 1j * p0 * x)


def coherente_exacto(x, t, x0, p0):
    """Solución analítica del estado coherente en el oscilador (omega = 1).

    psi(x,t) = pi^(-1/4) exp[-(x - x_t)^2/2 + i p_t x - i t/2 - i (x_t p_t - x0 p0)/2],
    con (x_t, p_t) la trayectoria clásica (rotación horaria en el espacio de fases):
        x_t = x0 cos t + p0 sin t,     p_t = p0 cos t - x0 sin t.
    Verificada contra la evolución espectral con 90 niveles (diferencia ~1e-15).
    """
    xt = x0 * np.cos(t) + p0 * np.sin(t)
    pt = p0 * np.cos(t) - x0 * np.sin(t)
    return np.pi ** -0.25 * np.exp(-(x - xt) ** 2 / 2 + 1j * pt * x - 1j * t / 2
                                   - 1j * (xt * pt - x0 * p0) / 2)


# ---------------------------------------------------------------------------
# Transformada Fraccional de Fourier
# ---------------------------------------------------------------------------

def nucleo_frft(x, alpha, omega: float = 1.0, centro: float = 0.0):
    """Matriz K tal que (F_alpha psi)(x_i) ~= sum_j K_ij psi_j.

    Núcleo integral de la FrFT (Namias 1980; Ozaktas et al. 2001) para un
    oscilador de frecuencia omega centrado en `centro`:

        K(x, x') = sqrt(omega) * sqrt((1 - i cot a) / (2 pi))
                   * exp( i/2 [ (u^2 + u'^2) cot a - 2 u u' csc a ] ),
        u = sqrt(omega) (x - centro).

    Incluye el factor dx de la cuadratura (regla del rectángulo). Es el mismo
    núcleo del script original de la versión base, generalizado a omega y
    centro arbitrarios. Para alpha múltiplo de pi el núcleo es singular y
    debe usarse `frft_apply`.
    """
    x = np.asarray(x)
    dx = x[1] - x[0]
    s, c = np.sin(alpha), np.cos(alpha)
    if abs(s) < 1e-12:
        raise ValueError("alpha múltiplo de pi: use frft_apply (descomposición)")
    cot, csc = c / s, 1.0 / s
    u = np.sqrt(omega) * (x - centro)
    pref = np.sqrt(omega) * np.sqrt((1 - 1j * cot) / (2 * np.pi))
    return pref * np.exp(0.5j * ((u[:, None] ** 2 + u[None, :] ** 2) * cot
                                 - 2 * u[:, None] * u[None, :] * csc)) * dx


def _aplicar_matriz(K, psi, eje):
    return np.moveaxis(np.tensordot(K, psi, axes=([1], [eje])), 0, eje)


def descomponer_angulo(alpha):
    """alpha = q*(pi/2) + gamma con gamma en [pi/4, 3pi/4); devuelve (q, gamma)."""
    a = np.mod(alpha, 2 * np.pi)
    q = int(np.floor((a - np.pi / 4) / (np.pi / 2)))
    return q, a - q * np.pi / 2


def frft_apply(psi, x, alpha, omega: float = 1.0, centro: float = 0.0,
               eje: int = 0, metodo: str = "descompuesto"):
    """Aplica F_alpha a lo largo del eje `eje` de psi (1D, 2D o 3D).

    metodo = "descompuesto" (recomendado): F_alpha = F_gamma (F_{pi/2})^q,
             cada núcleo con |cot| <= 1, bien muestreado para cualquier alpha.
    metodo = "directo": un único núcleo de ángulo alpha (como el script
             original); falla numéricamente cerca de alpha = k*pi.
    """
    psi = np.asarray(psi, dtype=complex)
    if metodo == "directo":
        return _aplicar_matriz(nucleo_frft(x, alpha, omega, centro), psi, eje)
    q, gamma = descomponer_angulo(alpha)
    if q:
        Kq = nucleo_frft(x, np.sign(q) * np.pi / 2, omega, centro)
        for _ in range(abs(q)):
            psi = _aplicar_matriz(Kq, psi, eje)
    return _aplicar_matriz(nucleo_frft(x, gamma, omega, centro), psi, eje)


def frft_separable(psi, xs, alphas, omegas=None, centros=None):
    """FrFT nD separable: F_{a1} (x) F_{a2} (x) ... aplicada eje por eje."""
    omegas = omegas or [1.0] * len(xs)
    centros = centros or [0.0] * len(xs)
    for eje, (x, a, w, c) in enumerate(zip(xs, alphas, omegas, centros)):
        psi = frft_apply(psi, x, a, w, c, eje=eje)
    return psi


def frft_espectral(c, alpha):
    """FrFT en la base de Hermite: multiplica c_n por exp(-i n alpha).

    Es la definición espectral (exacta) de la FrFT. Se usa cuando hay que
    evaluarla miles de veces (barridos de omega en el experimento 08).
    """
    n = np.arange(len(c))
    return c * np.exp(-1j * n * alpha)


# ---------------------------------------------------------------------------
# Métricas
# ---------------------------------------------------------------------------

def _dV(dxs):
    return float(np.prod(np.atleast_1d(dxs)))


def norma(psi, dxs):
    """Norma ||psi||^2 = integral |psi|^2 (debe ser 1 si la evolución es unitaria)."""
    return float(np.sum(np.abs(psi) ** 2) * _dV(dxs))


def normalizar(psi, dxs):
    return psi / np.sqrt(norma(psi, dxs))


def fidelidad(a, b, dxs):
    """F = |<a|b>|^2 / (<a|a><b|b>). Vale 1 si los estados coinciden salvo fase global."""
    dV = _dV(dxs)
    ov = np.vdot(a, b) * dV
    return float(abs(ov) ** 2 / (norma(a, dxs) * norma(b, dxs)))


def errores_densidad(a, b, dxs):
    """Errores entre densidades de probabilidad rho = |psi|^2.

    max: max |rho_a - rho_b|.
    L1:  integral |rho_a - rho_b|; vale entre 0 y 2, y la mitad es la máxima
         diferencia de probabilidad que se puede observar midiendo la posición.
    """
    d = np.abs(np.abs(a) ** 2 - np.abs(b) ** 2)
    return float(d.max()), float(d.sum() * _dV(dxs))


def error_l2(a, b, dxs):
    """||a - b||: compara funciones de onda INCLUYENDO la fase global."""
    return float(np.sqrt(np.sum(np.abs(a - b) ** 2) * _dV(dxs)))


def comparar(ref, prueba, dxs, prefijo):
    """Diccionario con todas las métricas de `prueba` frente a `ref`."""
    emax, el1 = errores_densidad(ref, prueba, dxs)
    return {
        f"{prefijo}_fidelidad": fidelidad(ref, prueba, dxs),
        f"{prefijo}_infidelidad": 1 - fidelidad(ref, prueba, dxs),
        f"{prefijo}_norma": norma(prueba, dxs),
        f"{prefijo}_err_densidad_max": emax,
        f"{prefijo}_err_densidad_L1": el1,
        f"{prefijo}_error_L2": error_l2(ref, prueba, dxs),
    }


def valores_esperados(psi, x, dx):
    """<x>, <p>, sigma_x y sigma_p en 1D.

    La derivada dpsi/dx se calcula espectralmente (FFT), que es exacta para
    funciones suaves y localizadas; con diferencias finitas el error sería
    O(dx^2) ~ 1e-3 para paquetes con momento |p| ~ 2.
    """
    rho = np.abs(psi) ** 2 * dx
    mx = float(np.sum(x * rho))
    sx = float(np.sqrt(np.sum((x - mx) ** 2 * rho)))
    k = 2 * np.pi * np.fft.fftfreq(len(x), d=dx)
    dpsi = np.fft.ifft(1j * k * np.fft.fft(psi))
    mp = float(np.real(np.sum(np.conj(psi) * (-1j) * dpsi) * dx))
    p2 = float(np.real(np.sum(np.abs(dpsi) ** 2) * dx))
    return mx, mp, sx, float(np.sqrt(max(p2 - mp**2, 0.0)))


# ---------------------------------------------------------------------------
# Función de Wigner (espacio de fases)
# ---------------------------------------------------------------------------

def wigner(psi, x, xs_eval, ps_eval):
    """W(x, p) = 1/pi integral psi*(x+y) psi(x-y) exp(2 i p y) dy.

    Se evalúa en los puntos de malla más cercanos a `xs_eval` y en los
    momentos `ps_eval`, con y = k dx (k entero), de modo que x +- y caen
    exactamente sobre la malla. Devuelve una matriz (len(ps), len(xs)).
    """
    dx = x[1] - x[0]
    N = len(x)
    idx = np.clip(np.searchsorted(x, xs_eval), 0, N - 1)
    k = np.arange(-(N - 1), N)
    ip, im = idx[:, None] + k[None, :], idx[:, None] - k[None, :]
    valido = (ip >= 0) & (ip < N) & (im >= 0) & (im < N)
    prod = np.where(valido, np.conj(psi[np.clip(ip, 0, N - 1)]) * psi[np.clip(im, 0, N - 1)], 0)
    fase = np.exp(2j * np.outer(k * dx, ps_eval))
    return (np.real(prod @ fase) * dx / np.pi).T


# ---------------------------------------------------------------------------
# Escritura de resultados
# ---------------------------------------------------------------------------

def carpeta(nombre: str) -> Path:
    """Crea (si no existe) y devuelve fase-2/resultados/<nombre>/."""
    p = RESULTADOS / nombre
    p.mkdir(parents=True, exist_ok=True)
    return p


def _a_json(v):
    if isinstance(v, (np.floating, np.integer)):
        return v.item()
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, np.ndarray):
        return v.tolist()
    raise TypeError(type(v))


def guardar_json(datos, ruta: Path):
    ruta.write_text(json.dumps(datos, indent=2, ensure_ascii=False, default=_a_json) + "\n",
                    encoding="utf-8")


def entorno():
    """Versiones de Python y librerías, para registrar con cada corrida."""
    import matplotlib
    import pandas
    import scipy
    return {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "pandas": pandas.__version__,
        "matplotlib": matplotlib.__version__,
        "sistema": platform.platform(),
    }


def criterio(nombre, valor, umbral, tipo="<="):
    """Registro de un criterio de aceptación (se agrega en run_all.py)."""
    ok = valor <= umbral if tipo == "<=" else valor >= umbral
    return {"criterio": nombre, "valor": float(valor), "umbral": float(umbral),
            "tipo": tipo, "cumple": bool(ok)}


def estilo_graficos():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 160, "font.size": 10,
        "axes.grid": True, "grid.alpha": 0.3, "axes.spines.top": False,
        "axes.spines.right": False, "legend.frameon": False,
    })
    return plt
