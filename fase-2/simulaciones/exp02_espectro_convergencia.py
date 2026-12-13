"""Experimento 02 — Espectro del oscilador 1D: convergencia y tamaño del dominio.

Objetivo
--------
Verificar que el espectro numérico converge a E_n = n + 1/2 y separar las dos
fuentes de error numérico:

(a) Discretización (paso dx). El esquema de 3 puntos aproxima
        -1/2 psi'' ~= -1/2 [psi'' + (dx^2/12) psi'''' + ...],
    así que H_FD = H - (dx^2/24) p^4 + O(dx^4). A primer orden en dx^2,
        dE_n = -(dx^2/24) <n|p^4|n> = -(dx^2/32) (2n^2 + 2n + 1),
    porque <n|p^4|n> = (3/4)(2n^2 + 2n + 1) en el oscilador. Se espera
    convergencia de orden 2 (pendiente 2 en escala log-log).

(b) Truncamiento del dominio (-L, L). El estado n vive hasta el punto de
    retorno clásico x_n = sqrt(2n + 1). Si L no supera x_n con margen, la
    pared de Dirichlet "aprieta" el estado y eleva su energía.

Parámetros
----------
Convergencia: L = 8 fijo, N = 64 ... 2048 (dx de 0.25 a 0.0078), n = 0..9.
Dominio:      dx = 0.02 fijo, L = 2 ... 10, n = 0..9.

Salidas: fase-2/resultados/exp02_espectro_convergencia/
"""

import numpy as np
import pandas as pd
from scipy.sparse.linalg import eigsh

import frft_lib as F

NIVELES = 10


def niveles(N, L, k=NIVELES):
    x, dx = F.malla(N, L)
    H = F.hamiltoniano_1d(x, dx, lambda x: 0.5 * x**2)
    return np.sort(eigsh(H, k=k, sigma=0, which="LM")[0]), dx


def main():
    out = F.carpeta("exp02_espectro_convergencia")
    plt = F.estilo_graficos()
    n = np.arange(NIVELES)
    exacta = n + 0.5

    # (a) Convergencia con dx ----------------------------------------------
    filas = []
    for N in [64, 128, 256, 512, 1024, 2048]:
        E, dx = niveles(N, 8.0)
        for k in n:
            filas.append({"N": N, "dx": dx, "n": k, "E_numerica": E[k], "E_exacta": exacta[k],
                          "error": E[k] - exacta[k],
                          "error_predicho": -(dx**2 / 32) * (2 * k * k + 2 * k + 1)})
    conv = pd.DataFrame(filas)
    conv.to_csv(out / "convergencia_dx.csv", index=False)

    pendientes = {}
    for k in n:
        d = conv[conv.n == k]
        pendientes[int(k)] = float(np.polyfit(np.log(d.dx), np.log(np.abs(d.error)), 1)[0])
    d512 = conv[conv.N == 512]
    concordancia = float(np.max(np.abs(d512.error / d512.error_predicho - 1)))

    # (b) Tamaño del dominio ------------------------------------------------
    filas = []
    for L in [2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0]:
        N = int(round(2 * L / 0.02)) - 1
        E, dx = niveles(N, L)
        for k in n:
            filas.append({"L": L, "N": N, "n": k, "punto_retorno": np.sqrt(2 * k + 1),
                          "E_numerica": E[k], "error_relativo": abs(E[k] - exacta[k]) / exacta[k]})
    dom = pd.DataFrame(filas)
    dom.to_csv(out / "sensibilidad_dominio.csv", index=False)

    # Figuras ---------------------------------------------------------------
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for k in [0, 3, 6, 9]:
        d = conv[conv.n == k]
        ax[0].loglog(d.dx, np.abs(d.error), "o", label=f"n = {k} (pend. {pendientes[k]:.2f})")
        ax[0].loglog(d.dx, np.abs(d.error_predicho), "-", color=ax[0].lines[-1].get_color(), lw=0.8)
    ax[0].set_xlabel("dx")
    ax[0].set_ylabel("|E_num - E_exacta|")
    ax[0].set_title("Convergencia (puntos: numérico, línea: dx²(2n²+2n+1)/32)")
    ax[0].legend(fontsize=8)
    for k in [0, 3, 6, 9]:
        d = dom[dom.n == k]
        ax[1].semilogy(d.L, d.error_relativo + 1e-16, "o-", label=f"n = {k}")
        ax[1].axvline(np.sqrt(2 * k + 1), color=ax[1].lines[-1].get_color(), ls=":", lw=0.8)
    ax[1].set_xlabel("semiancho del dominio L")
    ax[1].set_ylabel("error relativo de E_n")
    ax[1].set_title("Truncamiento del dominio (punteado: punto de retorno)")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "convergencia_y_dominio.png")
    plt.close(fig)

    # L mínimo para error relativo < 1e-6 en n = 9 (con dx = 0.02 el piso es ~1e-4,
    # así que se mide contra el valor con L = 10 para aislar el efecto del dominio).
    ref10 = dom[dom.L == 10.0].set_index("n").E_numerica
    dom["error_vs_L10"] = [abs(r.E_numerica - ref10[r.n]) for r in dom.itertuples()]
    dom.to_csv(out / "sensibilidad_dominio.csv", index=False)
    L_min = {int(k): float(dom[(dom.n == k) & (dom.error_vs_L10 < 1e-10)].L.min()) for k in n}

    metricas = {
        "pendiente_convergencia_por_n": pendientes,
        "max_desviacion_relativa_vs_prediccion_N512": concordancia,
        "error_relativo_N2048_n0": float(abs(conv[(conv.N == 2048) & (conv.n == 0)].error.iloc[0]) / 0.5),
        "L_minimo_para_error_dominio_1e-10": L_min,
        "nota": "El error de dominio es despreciable si L >~ punto de retorno + 3.",
    }
    metricas["criterios"] = [
        F.criterio("Orden de convergencia mínimo (esperado 2)", min(pendientes.values()), 1.95, ">="),
        F.criterio("Error FD = predicción dx²(2n²+2n+1)/32 (desv. relativa, N=512)", concordancia, 0.01),
    ]
    F.guardar_json(metricas, out / "metricas.json")
    print("pendientes:", {k: round(v, 3) for k, v in pendientes.items()})
    print("concordancia con predicción:", concordancia)
    print("L mínimo:", L_min)
    return metricas


if __name__ == "__main__":
    main()
