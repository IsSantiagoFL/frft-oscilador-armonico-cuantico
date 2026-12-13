"""Experimento 05 — Oscilador armónico 2D (caso separable donde la FrFT funciona).

Relación Hamiltoniano–evolución–FrFT
------------------------------------
    H = 1/2 (p_x^2 + p_y^2) + 1/2 (wx^2 x^2 + wy^2 y^2) = H_x + H_y,   [H_x, H_y] = 0
    => exp(-i t H) = exp(-i t H_x) exp(-i t H_y)
                   = exp(-i (wx + wy) t / 2)  F^{(wx)}_{wx t} (x) F^{(wy)}_{wy t}

Es decir, una FrFT 2D separable: una FrFT por eje, con ángulo alpha_k = w_k t
y la escala de coordenadas propia de cada frecuencia (u_k = sqrt(w_k) x_k).
Si wx != wy los ángulos son distintos en cada eje (FrFT 2D "anisótropa").

Casos
-----
1. Isótropo (wx = wy = 1), superposición psi = (phi_00 + phi_10 + i phi_01)/sqrt3.
   (phi_10 + i phi_01 sola es un "vórtice" estacionario, porque es autoestado de
   H; al sumarle phi_00 la densidad gira alrededor del origen con período 2 pi.)
2. Isótropo, estado coherente 2D con x0 = (1.5, 0), p0 = (0, 1.5): órbita circular.
   (En los anisótropos p0_y = 1.5 sqrt(wy): misma amplitud 1.5 en la coordenada
   adimensional u_y = sqrt(wy) y.)
3. Anisótropo commensurable (wx = 1, wy = 2), estado coherente.
4. Anisótropo incommensurable (wx = 1, wy = sqrt 2), estado coherente
   (la órbita no se cierra, pero la FrFT separable sigue siendo exacta).

Cada estado se compara con la evolución exacta (espectral) mediante la FrFT
separable y mediante Schrödinger por diferencias finitas en la malla 2D.

Parámetros: N = 96 por eje, L = 7 (dx = 0.144), tiempos t en [0, 2 pi].
Salidas: fase-2/resultados/exp05_oscilador_2d/
"""

import numpy as np
import pandas as pd

import frft_lib as F

N, L = 96, 7.0


def casos(X, Y):
    B = F.base_hermite(3, X[:, 0])
    giro = (np.outer(B[0], B[0]) + np.outer(B[1], B[0]) + 1j * np.outer(B[0], B[1])) / np.sqrt(3)

    def coh(wx, wy):
        return (F.estado_coherente(X, 1.5, 0.0, wx) * F.estado_coherente(Y, 0.0, 1.5 * np.sqrt(wy), wy))
    return [
        ("isótropo, (phi00+phi10+i phi01)/sqrt3", 1.0, 1.0, giro),
        ("isótropo, coherente", 1.0, 1.0, coh(1.0, 1.0)),
        ("anisótropo wy = 2, coherente", 1.0, 2.0, coh(1.0, 2.0)),
        ("anisótropo wy = sqrt2, coherente", 1.0, np.sqrt(2), coh(1.0, np.sqrt(2))),
    ]


def main():
    out = F.carpeta("exp05_oscilador_2d")
    plt = F.estilo_graficos()
    x, dx = F.malla(N, L)
    X, Y = np.meshgrid(x, x, indexing="ij")          # psi[i, j] = psi(x_i, y_j)
    dxs = (dx, dx)
    tiempos = np.linspace(0, 2 * np.pi, 9)

    filas, instantaneas = [], {}
    for nombre, wx, wy, psi0 in casos(X, Y):
        psi0 = F.normalizar(psi0, dxs)
        H = F.hamiltoniano_separable([(x, dx), (x, dx)],
                                     [lambda s, w=wx: 0.5 * w**2 * s**2,
                                      lambda s, w=wy: 0.5 * w**2 * s**2])
        numericos = F.evolucion_numerica(H, psi0, tiempos)
        for t, fd in zip(tiempos, numericos):
            exacto, capt = F.evolucion_espectral_oa(psi0, [(x, dx), (x, dx)], [wx, wy], t, nmax=40)
            frft = np.exp(-1j * (wx + wy) * t / 2) * F.frft_separable(psi0, [x, x], [wx * t, wy * t], [wx, wy])
            fila = {"caso": nombre, "wx": wx, "wy": wy, "t": t, "norma_capturada_base": capt}
            fila.update(F.comparar(exacto, frft, dxs, "frft"))
            fila.update(F.comparar(exacto, fd, dxs, "schrodinger_fd"))
            rho = np.abs(frft) ** 2
            fila["x_medio"] = float(np.sum(X * rho) * dx * dx)
            fila["y_medio"] = float(np.sum(Y * rho) * dx * dx)
            filas.append(fila)
            instantaneas[(nombre, round(t, 6))] = rho
    T = pd.DataFrame(filas)
    T.to_csv(out / "metricas_por_tiempo.csv", index=False)

    resumen = T.groupby("caso").agg(
        infidelidad_max_frft=("frft_infidelidad", "max"),
        infidelidad_max_fd=("schrodinger_fd_infidelidad", "max"),
        error_L2_max_frft=("frft_error_L2", "max"),
        desv_norma_max_frft=("frft_norma", lambda s: float(np.abs(s - 1).max())),
        err_densidad_L1_max_frft=("frft_err_densidad_L1", "max"),
    ).reset_index()
    resumen.to_csv(out / "resumen.csv", index=False)

    # Figura: densidades del vórtice y del caso anisótropo en varios t
    nombres = [casos(X, Y)[0][0], casos(X, Y)[2][0]]
    ts = tiempos[[0, 1, 2, 3]]
    fig, ax = plt.subplots(2, 4, figsize=(12, 6), sharex=True, sharey=True)
    for i, nombre in enumerate(nombres):
        for j, t in enumerate(ts):
            a = ax[i, j]
            a.pcolormesh(x, x, instantaneas[(nombre, round(t, 6))].T, cmap="magma", shading="auto")
            a.set_xlim(-4, 4)
            a.set_ylim(-4, 4)
            a.set_aspect("equal")
            a.grid(False)
            a.set_title(f"t = {t:.2f}", fontsize=9)
        ax[i, 0].set_ylabel(f"{['isótropo, superposición', 'anisótropo, wy = 2'][i]}\ny")
    for a in ax[1]:
        a.set_xlabel("x")
    fig.suptitle("Oscilador 2D: |ψ(x,y,t)|² obtenida con la FrFT separable")
    fig.tight_layout()
    fig.savefig(out / "densidades_2d.png")
    plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for nombre, g in T.groupby("caso"):
        ax[0].semilogy(g.t, g.frft_infidelidad + 1e-17, "o-", ms=3, label=f"FrFT — {nombre}")
        ax[1].semilogy(g.t, g.schrodinger_fd_infidelidad + 1e-17, "s--", ms=3, label=f"FD — {nombre}")
    ax[0].set_title("FrFT separable frente a la exacta")
    ax[1].set_title("Schrödinger FD frente a la exacta (error numérico)")
    for a in ax:
        a.set_xlabel("t")
        a.set_ylabel("1 - fidelidad")
        a.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "infidelidades_2d.png")
    plt.close(fig)

    metricas = {
        "resumen_por_caso": resumen.to_dict(orient="records"),
        "parametros": {"N_por_eje": N, "L": L, "dx": dx, "tiempos": tiempos},
    }
    metricas["criterios"] = [
        F.criterio("2D: FrFT separable = exacta (1 - F máx., todos los casos)",
                   float(T.frft_infidelidad.max()), 1e-10),
        F.criterio("2D: fase global exp(-i(wx+wy)t/2) (error L2 máx.)",
                   float(T.frft_error_L2.max()), 1e-6),
        # Control numérico: con dx = 0.144 el esquema de 3 puntos acumula un error
        # de fase ~ p^4 dx^2 t; es mayor para wy = 2 (momentos más altos).
        F.criterio("2D: control numérico, Schrödinger FD cercano a la exacta (1 - F máx.)",
                   float(T.schrodinger_fd_infidelidad.max()), 5e-2),
    ]
    F.guardar_json(metricas, out / "metricas.json")
    print(resumen.to_string(index=False))
    return metricas


if __name__ == "__main__":
    main()
