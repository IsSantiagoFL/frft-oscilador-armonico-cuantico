"""Experimento 07 — Oscilador en un campo uniforme (tercer sistema cuadrático).

Sistema
-------
Partícula cargada en un oscilador armónico sometida además a un campo
eléctrico uniforme (fuerza constante f):

    H = 1/2 p^2 + 1/2 x^2 - f x  =  1/2 p^2 + 1/2 (x - f)^2 - f^2/2.

Es el ejemplo más simple de Hamiltoniano cuadrático con término lineal. Se
elige porque es un problema estándar de Mecánica Cuántica I (se resuelve
completando el cuadrado) y porque muestra que la correspondencia sobrevive,
pero solo si la FrFT se adapta al sistema.

Relación Hamiltoniano–evolución–FrFT
------------------------------------
El campo solo desplaza el centro del oscilador a x = f y baja todas las
energías en f^2/2:   E_n = n + 1/2 - f^2/2   (espectro AÚN lineal en n).
Con T_f el operador de traslación (T_f psi)(x) = psi(x - f):

    exp(-i t H) = exp(+i f^2 t / 2) exp(-i t / 2)  T_f F_t T_f^{-1},

es decir, una FrFT CENTRADA en x = f (rotación del espacio de fases
alrededor del punto (f, 0) en lugar del origen). En el código, esto es
`frft_apply(..., centro=f)`.

Partes
------
A. Encendido súbito del campo: el estado inicial es el fundamental del
   oscilador sin campo (centrado en 0). Se compara con la evolución exacta:
   - FrFT centrada en f (la correspondencia correcta);
   - FrFT ordinaria centrada en 0 (la correspondencia ingenua, que falla);
   - Schrödinger FD (control numérico).
B. Teorema de Ehrenfest: d<x>/dt = <p>, d<p>/dt = -<x> + f, con <x>(0) = <p>(0) = 0
   => <x>(t) = f (1 - cos t), <p>(t) = f sin t.
C. Barrido de f: la FrFT centrada es exacta para todo f; la ordinaria
   pierde fidelidad como 1 - exp(-f^2 (1 - cos t)) (solapamiento de dos
   gaussianas separadas por la distancia entre las dos órbitas).

Parámetros: N = 512, L = 9, f = 1.5, t en [0, 2 pi].
Salidas: fase-2/resultados/exp07_oscilador_campo_uniforme/
"""

import numpy as np
import pandas as pd

import frft_lib as F

N, L, FUERZA = 512, 9.0, 1.5


def evolucion_exacta(psi0, x, dx, t, f):
    """Evolución espectral en la base de Hermite centrada en x = f."""
    psi, capt = F.evolucion_espectral_oa(psi0, [(x, dx)], [1.0], t, nmax=80, centros=[f])
    return np.exp(0.5j * f**2 * t) * psi, capt


def main():
    out = F.carpeta("exp07_oscilador_campo_uniforme")
    plt = F.estilo_graficos()
    x, dx = F.malla(N, L)
    f = FUERZA
    H = F.hamiltoniano_1d(x, dx, lambda x: 0.5 * x**2 - f * x)
    psi0 = F.estado_coherente(x, 0.0, 0.0)          # fundamental sin campo
    tiempos = np.linspace(0, 2 * np.pi, 49)

    # --- A y B --------------------------------------------------------------
    filas = []
    for t, fd in zip(tiempos, F.evolucion_numerica(H, psi0, tiempos)):
        exacto, capt = evolucion_exacta(psi0, x, dx, t, f)
        centrada = np.exp(0.5j * f**2 * t - 0.5j * t) * F.frft_apply(psi0, x, t, centro=f)
        ordinaria = np.exp(-0.5j * t) * F.frft_apply(psi0, x, t)
        mx, mp, _, _ = F.valores_esperados(centrada, x, dx)
        fila = {"t": t, "norma_capturada_base": capt, "x_medio": mx, "p_medio": mp,
                "x_ehrenfest": f * (1 - np.cos(t)), "p_ehrenfest": f * np.sin(t)}
        fila.update(F.comparar(exacto, centrada, dx, "frft_centrada"))
        fila.update(F.comparar(exacto, ordinaria, dx, "frft_ordinaria"))
        fila.update(F.comparar(exacto, fd, dx, "schrodinger_fd"))
        filas.append(fila)
    A = pd.DataFrame(filas)
    A["fidelidad_ordinaria_predicha"] = np.exp(-f**2 * (1 - np.cos(A.t)))
    A.to_csv(out / "evolucion_campo.csv", index=False)

    # --- C. Barrido de la fuerza --------------------------------------------
    filas = []
    for fs in [0.0, 0.25, 0.5, 1.0, 1.5, 2.0]:
        for t in [np.pi / 2, np.pi]:
            exacto, _ = evolucion_exacta(psi0, x, dx, t, fs)
            cen = F.frft_apply(psi0, x, t, centro=fs)
            ordi = F.frft_apply(psi0, x, t)
            filas.append({"f": fs, "t": t, "fidelidad_centrada": F.fidelidad(exacto, cen, dx),
                          "fidelidad_ordinaria": F.fidelidad(exacto, ordi, dx),
                          "fidelidad_ordinaria_predicha": np.exp(-fs**2 * (1 - np.cos(t)))})
    C = pd.DataFrame(filas)
    C.to_csv(out / "barrido_fuerza.csv", index=False)

    # Figura -----------------------------------------------------------------
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for t, c in zip([np.pi / 2, np.pi], ["C0", "C1"]):
        exacto, _ = evolucion_exacta(psi0, x, dx, t, f)
        ax[0].plot(x, np.abs(exacto) ** 2, color=c, lw=2.5, alpha=0.35, label=f"exacta, t = {t:.2f}")
        ax[0].plot(x, np.abs(F.frft_apply(psi0, x, t, centro=f)) ** 2, "--", color=c, lw=1,
                   label="FrFT centrada en f")
        ax[0].plot(x, np.abs(F.frft_apply(psi0, x, t)) ** 2, ":", color=c, lw=1.2,
                   label="FrFT ordinaria (centro 0)")
    ax[0].axvline(f, color="k", lw=0.6)
    ax[0].set_xlim(-3, 6)
    ax[0].set_xlabel("x")
    ax[0].set_ylabel("|ψ|²")
    ax[0].set_title(f"Campo uniforme f = {f}: densidades")
    ax[0].legend(fontsize=7)
    ax[1].plot(A.t, A.x_ehrenfest, "k-", lw=1, label="Ehrenfest f(1 - cos t)")
    ax[1].plot(A.t, A.x_medio, "o", ms=3, label="<x> por FrFT centrada")
    ax[1].plot(A.t, A.p_ehrenfest, "k--", lw=1, label="Ehrenfest f sin t")
    ax[1].plot(A.t, A.p_medio, "s", ms=3, label="<p> por FrFT centrada")
    ax[1].set_xlabel("t")
    ax[1].set_title("Valores esperados")
    ax[1].legend(fontsize=7)
    ax[2].semilogy(A.t, A.frft_centrada_infidelidad + 1e-17, "o-", ms=3, label="FrFT centrada")
    ax[2].semilogy(A.t, A.frft_ordinaria_infidelidad + 1e-17, "s-", ms=3, label="FrFT ordinaria")
    ax[2].semilogy(A.t, 1 - A.fidelidad_ordinaria_predicha + 1e-17, "k:", label="predicción 1 - e^{-f²(1-cos t)}")
    ax[2].semilogy(A.t, A.schrodinger_fd_infidelidad + 1e-17, "^--", ms=3, label="Schrödinger FD")
    ax[2].set_xlabel("t")
    ax[2].set_ylabel("1 - fidelidad")
    ax[2].set_title("Frente a la evolución exacta")
    ax[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "oscilador_campo.png")
    plt.close(fig)

    metricas = {
        "infidelidad_max_frft_centrada": float(A.frft_centrada_infidelidad.max()),
        "error_L2_max_frft_centrada": float(A.frft_centrada_error_L2.max()),
        "fidelidad_min_frft_ordinaria": float(A.frft_ordinaria_fidelidad.min()),
        "infidelidad_max_fd": float(A.schrodinger_fd_infidelidad.max()),
        "desviacion_max_ehrenfest": float(max(np.abs(A.x_medio - A.x_ehrenfest).max(),
                                              np.abs(A.p_medio - A.p_ehrenfest).max())),
        "desviacion_max_ordinaria_vs_prediccion": float(np.abs(A.frft_ordinaria_fidelidad
                                                               - A.fidelidad_ordinaria_predicha).max()),
        "barrido_fuerza": C.to_dict(orient="records"),
    }
    metricas["criterios"] = [
        F.criterio("Campo: FrFT centrada = exacta (1 - F máx.)", metricas["infidelidad_max_frft_centrada"], 1e-10),
        F.criterio("Campo: fase exp(i f²t/2 - i t/2) (error L2 máx.)", metricas["error_L2_max_frft_centrada"], 1e-6),
        F.criterio("Campo: Ehrenfest (desv. máx.)", metricas["desviacion_max_ehrenfest"], 1e-8),
        F.criterio("Campo: FrFT ordinaria sigue 1 - e^{-f²(1-cos t)} (desv. máx.)",
                   metricas["desviacion_max_ordinaria_vs_prediccion"], 1e-8),
    ]
    F.guardar_json(metricas, out / "metricas.json")
    print({k: v for k, v in metricas.items() if k not in ("barrido_fuerza", "criterios")})
    print(C.to_string(index=False))
    return metricas


if __name__ == "__main__":
    main()
