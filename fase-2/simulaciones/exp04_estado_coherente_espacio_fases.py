"""Experimento 04 — Estado coherente y rotación en el espacio de fases.

Objetivo
--------
Mostrar la interpretación geométrica de la correspondencia: la FrFT de ángulo
alpha ROTA rígidamente la función de Wigner en un ángulo alpha (en sentido
horario en el plano x–p),

    W_{F_alpha psi}(x, p) = W_psi(x cos a - p sin a,  x sin a + p cos a),

y la evolución del oscilador durante un tiempo t es esa rotación con alpha = t.

Partes
------
A. Estado coherente (x0 = 2, p0 = 1) propagado con la FrFT: los valores
   esperados <x>, <p> siguen la trayectoria clásica x0 cos t + p0 sin t,
   p0 cos t - x0 sin t, y los anchos permanecen constantes (sigma_x =
   sigma_p = 1/sqrt 2: el paquete no se dispersa).
B. Superposición de dos estados coherentes (centros (3, 0) y (0, 2.5)),
   cuya función de Wigner tiene franjas de interferencia con valores
   negativos. Se verifica numéricamente que W(t) es W(0) rotada, punto por
   punto, incluyendo las franjas.

Parámetros: N = 512, L = 8. Wigner en una cuadrícula de ~107 x 107 sobre
[-5, 5]^2 (un punto de malla de cada tres).
Salidas: fase-2/resultados/exp04_estado_coherente_espacio_fases/
"""

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

import frft_lib as F

N, L = 512, 8.0


def main():
    out = F.carpeta("exp04_estado_coherente_espacio_fases")
    plt = F.estilo_graficos()
    x, dx = F.malla(N, L)

    # --- A. Estado coherente ----------------------------------------------
    x0, p0 = 2.0, 1.0
    psi0 = F.estado_coherente(x, x0, p0)
    filas = []
    for t in np.linspace(0, 2 * np.pi, 49):
        psi = np.exp(-1j * t / 2) * F.frft_apply(psi0, x, t)
        mx, mp, sx, sp = F.valores_esperados(psi, x, dx)
        filas.append({"t": t, "x_medio": mx, "p_medio": mp, "sigma_x": sx, "sigma_p": sp,
                      "x_clasico": x0 * np.cos(t) + p0 * np.sin(t),
                      "p_clasico": p0 * np.cos(t) - x0 * np.sin(t),
                      "fidelidad_vs_analitica": F.fidelidad(F.coherente_exacto(x, t, x0, p0), psi, dx)})
    A = pd.DataFrame(filas)
    A.to_csv(out / "estado_coherente_trayectoria.csv", index=False)

    # --- B. Rotación rígida de la función de Wigner -------------------------
    # Cuadrícula de Wigner: un punto de malla de cada 3 en [-5, 5] (paso 3 dx),
    # igual en x y en p, para que la rotación se compare sin desfases.
    eje = x[(np.abs(x) <= 5.0)][::3]
    gato = F.normalizar(F.estado_coherente(x, 3.0, 0.0) + F.estado_coherente(x, 0.0, 2.5), dx)
    W0 = F.wigner(gato, x, eje, eje)               # W0[i_p, i_x]
    x_mallado = eje
    # Interpolación cúbica de W(0) para evaluarla en los puntos rotados.
    interp = RegularGridInterpolator((eje, eje), W0, method="cubic",
                                     bounds_error=False, fill_value=0.0)
    instantes = [0, np.pi / 4, np.pi / 2, 3 * np.pi / 4]
    Ws, errores = [], []
    XX, PP = np.meshgrid(x_mallado, eje)
    for t in instantes:
        Wt = F.wigner(F.frft_apply(gato, x, t), x, eje, eje)
        rot = interp(np.stack([XX * np.sin(t) + PP * np.cos(t),
                               XX * np.cos(t) - PP * np.sin(t)], axis=-1))
        interior = XX**2 + PP**2 < 4.5**2          # se excluye el borde de la cuadrícula
        errores.append(float(np.max(np.abs(Wt - rot)[interior]) / np.max(np.abs(W0))))
        Ws.append(Wt)
    integral_W = float(W0.sum() * (eje[1] - eje[0]) ** 2)

    # Figuras ----------------------------------------------------------------
    fig, ax = plt.subplots(1, 4, figsize=(14, 3.6), sharey=True)
    vmax = np.max(np.abs(W0))
    for a, Wt, t in zip(ax, Ws, instantes):
        im = a.pcolormesh(x_mallado, eje, Wt, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
        a.set_title(f"W(x,p) en α = t = {t:.2f}")
        a.set_xlabel("x")
        a.set_aspect("equal")
        a.grid(False)
        th = np.linspace(0, t, 50)
        for (cx, cp) in [(3.0, 0.0), (0.0, 2.5)]:
            a.plot(cx * np.cos(th) + cp * np.sin(th), cp * np.cos(th) - cx * np.sin(th), "k:", lw=0.8)
    ax[0].set_ylabel("p")
    fig.colorbar(im, ax=ax, shrink=0.8, label="W")
    fig.suptitle("La FrFT rota rígidamente la función de Wigner (franjas negativas incluidas)")
    fig.savefig(out / "wigner_rotacion.png", bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].plot(A.x_clasico, A.p_clasico, "k-", lw=1, label="órbita clásica")
    ax[0].plot(A.x_medio, A.p_medio, "o", ms=3, label="<x>, <p> por FrFT")
    ax[0].set_aspect("equal")
    ax[0].set_xlabel("<x>")
    ax[0].set_ylabel("<p>")
    ax[0].legend(fontsize=8)
    ax[0].set_title("Estado coherente: centroide")
    ax[1].plot(A.t, A.sigma_x, label="σ_x")
    ax[1].plot(A.t, A.sigma_p, "--", label="σ_p")
    ax[1].axhline(1 / np.sqrt(2), color="k", lw=0.6)
    ax[1].set_ylim(0.6, 0.8)
    ax[1].set_xlabel("t")
    ax[1].set_title("Anchos constantes (1/√2): sin dispersión")
    ax[1].legend()
    fig.tight_layout()
    fig.savefig(out / "estado_coherente.png")
    plt.close(fig)

    metricas = {
        "A_desviacion_max_trayectoria_clasica": float(max(np.abs(A.x_medio - A.x_clasico).max(),
                                                          np.abs(A.p_medio - A.p_clasico).max())),
        "A_desviacion_max_anchos": float(max(np.abs(A.sigma_x - 2**-0.5).max(),
                                             np.abs(A.sigma_p - 2**-0.5).max())),
        "A_infidelidad_max_vs_analitica": float(1 - A.fidelidad_vs_analitica.min()),
        "B_error_relativo_rotacion_wigner_por_instante": errores,
        "B_integral_W0": integral_W,
        "B_minimo_W0_(negatividad)": float(W0.min()),
    }
    metricas["criterios"] = [
        F.criterio("Centroide sigue la órbita clásica (desv. máx.)",
                   metricas["A_desviacion_max_trayectoria_clasica"], 1e-8),
        F.criterio("Sin dispersión: sigma = 1/sqrt2 (desv. máx.)", metricas["A_desviacion_max_anchos"], 1e-8),
        F.criterio("W(t) = W(0) rotada (error relativo máx., incluye interpolación)",
                   max(errores), 1e-3),
        F.criterio("Normalización: integral de W = 1 (desv.)", abs(integral_W - 1), 5e-3),
    ]
    F.guardar_json(metricas, out / "metricas.json")
    print(metricas)
    return metricas


if __name__ == "__main__":
    main()
