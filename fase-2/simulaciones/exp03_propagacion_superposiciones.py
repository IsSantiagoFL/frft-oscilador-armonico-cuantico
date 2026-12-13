"""Experimento 03 — Propagación en el oscilador 1D: Schrödinger frente a FrFT.

Objetivo
--------
Verificar, a lo largo de un período completo t en [0, 2 pi], la identidad

    exp(-i t H) psi0 = exp(-i t/2) F_t psi0          (oscilador, omega = 1)

y no solo en t = pi/3 como en la versión base. Se compara cada estado contra
la evolución EXACTA (descomposición espectral) con cuatro métricas: fidelidad,
norma, errores de densidad y error L2 (este último incluye la fase global, así
que también verifica el factor exp(-i t/2)).

Partes
------
A. Tres estados iniciales durante un período:
   S1 = (phi_0 + phi_1)/sqrt(2)                (el estado de la versión base)
   S2 = (phi_0 + i phi_2 + phi_5)/sqrt(3)
   S3 = estado coherente con x0 = 2, p0 = 1
B. Error numérico del núcleo único ("directo", el del script original) cerca
   de t = pi, comparado con el núcleo descompuesto. Muestra que ese fallo es
   de muestreo (numérico) y no de la física.
C. Sensibilidad de la propagación al tamaño del dominio: estado coherente de
   amplitud 3, dx = 0.03 fijo, L = 4 ... 10.

Parámetros: N = 512, L = 8 (la malla de la versión base), 25 tiempos.
Salidas: fase-2/resultados/exp03_propagacion_superposiciones/
"""

import numpy as np
import pandas as pd

import frft_lib as F

N, L = 512, 8.0


def estados_iniciales(x, dx):
    B = F.base_hermite(10, x)
    return {
        "S1: (phi0+phi1)/sqrt2": (B[0] + B[1]) / np.sqrt(2),
        "S2: (phi0+i phi2+phi5)/sqrt3": (B[0] + 1j * B[2] + B[5]) / np.sqrt(3),
        "S3: coherente x0=2, p0=1": F.estado_coherente(x, 2.0, 1.0),
    }


def main():
    out = F.carpeta("exp03_propagacion_superposiciones")
    plt = F.estilo_graficos()
    x, dx = F.malla(N, L)
    H = F.hamiltoniano_1d(x, dx, lambda x: 0.5 * x**2)
    tiempos = np.linspace(0, 2 * np.pi, 25)

    # --- A. Un período completo ---------------------------------------------
    filas = []
    for nombre, psi0 in estados_iniciales(x, dx).items():
        numericos = F.evolucion_numerica(H, psi0, tiempos)
        for t, fd in zip(tiempos, numericos):
            exacto, capt = F.evolucion_espectral_oa(psi0, [(x, dx)], [1.0], t, nmax=60)
            frft = np.exp(-1j * t / 2) * F.frft_apply(psi0, x, t)
            fila = {"estado": nombre, "t": t, "norma_capturada_base": capt}
            fila.update(F.comparar(exacto, frft, dx, "frft"))
            fila.update(F.comparar(exacto, fd, dx, "schrodinger_fd"))
            filas.append(fila)
    A = pd.DataFrame(filas)
    A.to_csv(out / "periodo_completo.csv", index=False)

    # Figura: S2 en tres instantes + infidelidad en el tiempo
    psi0 = estados_iniciales(x, dx)["S2: (phi0+i phi2+phi5)/sqrt3"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for t, c in zip([np.pi / 3, np.pi, 5 * np.pi / 3], ["C0", "C1", "C2"]):
        ex, _ = F.evolucion_espectral_oa(psi0, [(x, dx)], [1.0], t)
        fr = np.exp(-1j * t / 2) * F.frft_apply(psi0, x, t)
        ax[0].plot(x, np.abs(ex) ** 2, color=c, lw=2.5, alpha=0.35, label=f"exacta t = {t:.2f}")
        ax[0].plot(x, np.abs(fr) ** 2, "--", color=c, lw=1, label=f"FrFT α = {t:.2f}")
    ax[0].set_xlim(-5, 5)
    ax[0].set_xlabel("x")
    ax[0].set_ylabel("|ψ(x,t)|²")
    ax[0].set_title("S2: densidad exacta (gruesa) y por FrFT (trazos)")
    ax[0].legend(fontsize=7)
    for nombre, g in A.groupby("estado"):
        ax[1].semilogy(g.t, g.frft_infidelidad + 1e-17, "o-", ms=3, label=f"FrFT — {nombre[:2]}")
        ax[1].semilogy(g.t, g.schrodinger_fd_infidelidad + 1e-17, "s--", ms=3,
                       label=f"Schrödinger FD — {nombre[:2]}")
    ax[1].set_xlabel("t")
    ax[1].set_ylabel("1 - fidelidad (frente a la exacta)")
    ax[1].set_title("Infidelidad durante un período")
    ax[1].legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(out / "propagacion_periodo.png")
    plt.close(fig)

    # --- B. Núcleo directo frente a descompuesto cerca de t = pi -------------
    psi0 = estados_iniciales(x, dx)["S2: (phi0+i phi2+phi5)/sqrt3"]
    filas = []
    for t in np.linspace(2.4, 3.9, 61):
        ex, _ = F.evolucion_espectral_oa(psi0, [(x, dx)], [1.0], t)
        fila = {"t": t, "cot_t": np.cos(t) / np.sin(t)}
        for metodo in ["directo", "descompuesto"]:
            fr = np.exp(-1j * t / 2) * F.frft_apply(psi0, x, t, metodo=metodo)
            fila[f"{metodo}_fidelidad"] = F.fidelidad(ex, fr, dx)
            fila[f"{metodo}_norma"] = F.norma(fr, dx)
        filas.append(fila)
    B = pd.DataFrame(filas)
    B.to_csv(out / "nucleo_directo_vs_descompuesto.csv", index=False)
    # Criterio de Nyquist del chirp exp(i x^2 cot/2): frecuencia local L|cot| < pi/dx
    t_nyq = np.arctan(L * dx / np.pi)            # |cot t| = pi/(L dx)

    fig, ax = plt.subplots(figsize=(6, 3.8))
    ax.plot(B.t, B.directo_fidelidad, label="núcleo directo (script original)")
    ax.plot(B.t, B.descompuesto_fidelidad, "--", label="núcleo descompuesto")
    for s in (-1, 1):
        ax.axvline(np.pi + s * t_nyq, color="gray", ls=":", lw=0.8)
    ax.set_xlabel("t = α")
    ax.set_ylabel("fidelidad frente a la exacta")
    ax.set_title("Fallo numérico del núcleo directo cerca de α = π\n(punteado: límite de Nyquist del chirp)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "nucleo_cerca_de_pi.png")
    plt.close(fig)

    # --- C. Sensibilidad al dominio -----------------------------------------
    filas = []
    for Ld in [4.0, 4.5, 5.0, 5.5, 6.0, 7.0, 8.0, 10.0]:
        Nd = int(round(2 * Ld / 0.03)) - 1
        xd, dxd = F.malla(Nd, Ld)
        psi0 = F.estado_coherente(xd, 3.0, 0.0)
        Hd = F.hamiltoniano_1d(xd, dxd, lambda x: 0.5 * x**2)
        tt = np.linspace(0, 2 * np.pi, 17)
        fds = F.evolucion_numerica(Hd, psi0, tt)
        peor_fr, peor_fd = 1.0, 1.0
        for t, fd in zip(tt, fds):
            ex = F.coherente_exacto(xd, t, 3.0, 0.0)
            peor_fr = min(peor_fr, F.fidelidad(ex, F.frft_apply(psi0, xd, t), dxd))
            peor_fd = min(peor_fd, F.fidelidad(ex, fd, dxd))
        filas.append({"L": Ld, "N": Nd, "fidelidad_min_frft": peor_fr,
                      "fidelidad_min_schrodinger_fd": peor_fd,
                      "norma_inicial_fuera_de_dominio": 1 - F.norma(psi0, dxd)})
    C = pd.DataFrame(filas)
    C.to_csv(out / "sensibilidad_dominio_propagacion.csv", index=False)

    metricas = {
        "A_infidelidad_max_frft": float(A.frft_infidelidad.max()),
        "A_infidelidad_max_schrodinger_fd": float(A.schrodinger_fd_infidelidad.max()),
        "A_error_L2_max_frft_incluye_fase": float(A.frft_error_L2.max()),
        "A_desviacion_max_norma_frft": float(np.abs(A.frft_norma - 1).max()),
        "A_desviacion_max_norma_fd": float(np.abs(A.schrodinger_fd_norma - 1).max()),
        "B_fidelidad_min_directo": float(B.directo_fidelidad.min()),
        "B_fidelidad_min_descompuesto": float(B.descompuesto_fidelidad.min()),
        "B_ventana_nyquist_alrededor_de_pi": float(t_nyq),
        "C_tabla": C.to_dict(orient="records"),
    }
    metricas["criterios"] = [
        F.criterio("FrFT = evolución exacta en un período (1 - F máx.)",
                   metricas["A_infidelidad_max_frft"], 1e-10),
        F.criterio("Fase global exp(-it/2) correcta (error L2 máx.)",
                   metricas["A_error_L2_max_frft_incluye_fase"], 1e-6),
        F.criterio("Núcleo descompuesto estable cerca de π (F mín.)",
                   metricas["B_fidelidad_min_descompuesto"], 1 - 1e-10, ">="),
    ]
    F.guardar_json(metricas, out / "metricas.json")
    print({k: v for k, v in metricas.items() if not k.startswith("C_")})
    print(C.to_string(index=False))
    return metricas


if __name__ == "__main__":
    main()
