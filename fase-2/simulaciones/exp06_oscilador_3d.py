"""Experimento 06 — Oscilador armónico 3D isótropo (caso separable).

Relación Hamiltoniano–evolución–FrFT
------------------------------------
    H = H_x + H_y + H_z,   H_k = 1/2 p_k^2 + 1/2 x_k^2,   E = n_x + n_y + n_z + 3/2
    => exp(-i t H) = exp(-3 i t / 2) F_t (x) F_t (x) F_t

La evolución es una FrFT 3D separable con el MISMO ángulo alpha = t en los
tres ejes (caso isótropo). El espectro E_N = N + 3/2 sigue siendo lineal en
el número cuántico total N = n_x + n_y + n_z, pero ahora degenerado: el
nivel N tiene g_N = (N+1)(N+2)/2 estados. La degeneración no afecta a la
correspondencia, porque todos los estados de un mismo nivel reciben la misma
fase exp(-i N t).

Partes
------
A. Espectro numérico de la malla 3D: valores y degeneraciones 1, 3, 6, 10.
   Observación: la discretización rompe ligeramente la degeneración (p. ej.
   (3,0,0), (2,1,0) y (1,1,1) se separan ~0.03 con dx = 0.264), porque el
   error de diferencias finitas de cada eje, -dx^2 (2n^2+2n+1)/32, NO es
   lineal en n. Es un efecto numérico: desaparece como dx^2.
B. Propagación de dos estados en t en [0, 2 pi]:
   - superposición (phi_000 + phi_100 + phi_011)/sqrt3;
   - estado coherente con x0 = (1.5, 0, 0), p0 = (0, 1.5, 0.75).
   Comparación de la FrFT separable y de Schrödinger FD contra la exacta.

Parámetros: N = 52 por eje (140 608 puntos), L = 7, dx = 0.264. Con L = 6 la cola
del estado coherente desplazado (~4e-5 en la pared) limitaba la precisión a 1e-5.
Salidas: fase-2/resultados/exp06_oscilador_3d/
"""

import numpy as np
import pandas as pd
from scipy.sparse.linalg import eigsh

import frft_lib as F

N, L = 52, 7.0


def main():
    out = F.carpeta("exp06_oscilador_3d")
    plt = F.estilo_graficos()
    x, dx = F.malla(N, L)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    dxs = (dx, dx, dx)
    mallas = [(x, dx)] * 3
    V = lambda s: 0.5 * s**2   # noqa: E731
    H = F.hamiltoniano_separable(mallas, [V, V, V])

    # --- A. Espectro y degeneraciones -----------------------------------------
    # H es una suma de Kronecker, así que sus autovalores son EXACTAMENTE las
    # sumas e_a + e_b + e_c de los autovalores 1D de diferencias finitas.
    # (1) Se verifica que los 10 niveles más bajos de la matriz 3D (eigsh)
    #     coinciden con esas sumas: comprueba que H 3D está bien construida.
    # (2) Las degeneraciones se cuentan a partir de las sumas, porque Lanczos
    #     (eigsh) puede omitir copias de autovalores degenerados.
    e1d = np.linalg.eigvalsh(F.hamiltoniano_1d(x, dx, V).toarray())[:5]
    sumas = sorted((e1d[a] + e1d[b] + e1d[c], a + b + c, (a, b, c))
                   for a in range(5) for b in range(5) for c in range(5))
    E3d = np.sort(eigsh(H, k=10, which="SA", tol=1e-12)[0])
    dif_eigsh = float(np.max(np.abs(E3d - np.array([s_[0] for s_ in sumas[:10]]))))
    niveles = []
    for Nt in range(4):
        sel = [s_ for s_ in sumas if s_[1] == Nt]
        Es = np.array([s_[0] for s_ in sel])
        niveles.append({"N_total": Nt, "E_exacta": Nt + 1.5,
                        "degeneracion_exacta": (Nt + 1) * (Nt + 2) // 2,
                        "degeneracion_numerica": len(sel), "E_numerica_media": float(Es.mean()),
                        "desdoblamiento_por_discretizacion": float(Es.max() - Es.min()),
                        "subniveles": "; ".join(f"{s_[2]}: {s_[0]:.5f}" for s_ in sel
                                                if s_[2][0] >= s_[2][1] >= s_[2][2])})
    espectro = pd.DataFrame(niveles)
    espectro.to_csv(out / "espectro_degeneraciones.csv", index=False)

    # --- B. Propagación ------------------------------------------------------
    B = F.base_hermite(2, x)
    sup = (np.einsum("i,j,k->ijk", B[0], B[0], B[0]) + np.einsum("i,j,k->ijk", B[1], B[0], B[0])
           + np.einsum("i,j,k->ijk", B[0], B[1], B[1])) / np.sqrt(3)
    coh = (F.estado_coherente(X, 1.5, 0.0) * F.estado_coherente(Y, 0.0, 1.5)
           * F.estado_coherente(Z, 0.0, 0.75))
    estados = {"superposición (phi000+phi100+phi011)/sqrt3": sup, "coherente 3D": coh}
    tiempos = np.linspace(0, 2 * np.pi, 9)
    filas, trayectoria = [], []
    for nombre, psi0 in estados.items():
        psi0 = F.normalizar(psi0, dxs)
        for t, fd in zip(tiempos, F.evolucion_numerica(H, psi0, tiempos)):
            exacto, capt = F.evolucion_espectral_oa(psi0, mallas, [1.0] * 3, t, nmax=20)
            frft = np.exp(-1.5j * t) * F.frft_separable(psi0, [x, x, x], [t, t, t])
            fila = {"estado": nombre, "t": t, "norma_capturada_base": capt}
            fila.update(F.comparar(exacto, frft, dxs, "frft"))
            fila.update(F.comparar(exacto, fd, dxs, "schrodinger_fd"))
            filas.append(fila)
            if nombre == "coherente 3D":
                rho = np.abs(frft) ** 2 * dx**3
                trayectoria.append([t, np.sum(X * rho), np.sum(Y * rho), np.sum(Z * rho)])
    T = pd.DataFrame(filas)
    T.to_csv(out / "metricas_por_tiempo.csv", index=False)
    tr = np.array(trayectoria)

    fig = plt.figure(figsize=(11, 4))
    a1 = fig.add_subplot(1, 2, 1, projection="3d")
    s = np.linspace(0, 2 * np.pi, 200)
    a1.plot(1.5 * np.cos(s), 1.5 * np.sin(s), 0.75 * np.sin(s), "k-", lw=0.8, label="órbita clásica")
    a1.plot(tr[:, 1], tr[:, 2], tr[:, 3], "o", color="C1", label="<r> por FrFT 3D")
    a1.set_xlabel("x")
    a1.set_ylabel("y")
    a1.set_zlabel("z")
    a1.set_title("Estado coherente 3D")
    a1.legend(fontsize=8)
    a2 = fig.add_subplot(1, 2, 2)
    for nombre, g in T.groupby("estado"):
        a2.semilogy(g.t, g.frft_infidelidad + 1e-17, "o-", ms=3, label=f"FrFT — {nombre[:14]}")
        a2.semilogy(g.t, g.schrodinger_fd_infidelidad + 1e-17, "s--", ms=3, label=f"FD — {nombre[:14]}")
    a2.set_xlabel("t")
    a2.set_ylabel("1 - fidelidad")
    a2.set_title("Frente a la evolución exacta")
    a2.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "oscilador_3d.png")
    plt.close(fig)

    desv_tray = float(np.max(np.abs(tr[:, 1:] - np.c_[1.5 * np.cos(tr[:, 0]), 1.5 * np.sin(tr[:, 0]),
                                                      0.75 * np.sin(tr[:, 0])])))
    metricas = {
        "espectro": espectro.to_dict(orient="records"),
        "diferencia_eigsh_3d_vs_sumas_1d": dif_eigsh,
        "infidelidad_max_frft": float(T.frft_infidelidad.max()),
        "infidelidad_max_fd": float(T.schrodinger_fd_infidelidad.max()),
        "error_L2_max_frft": float(T.frft_error_L2.max()),
        "desviacion_max_trayectoria_clasica": desv_tray,
        "parametros": {"N_por_eje": N, "L": L, "dx": dx, "puntos": N**3},
    }
    metricas["criterios"] = [
        F.criterio("3D: H de la malla = suma de Kronecker (eigsh vs sumas 1D)", dif_eigsh, 1e-8),
        F.criterio("3D: niveles agrupados con degeneración 1, 3, 6, 10 (n.º de discrepancias)",
                   int((espectro.degeneracion_numerica != espectro.degeneracion_exacta).sum()), 0),
        F.criterio("3D: FrFT separable = exacta (1 - F máx.)", metricas["infidelidad_max_frft"], 1e-10),
        F.criterio("3D: fase global exp(-3it/2) (error L2 máx.)", metricas["error_L2_max_frft"], 1e-6),
        F.criterio("3D: control numérico, Schrödinger FD (1 - F máx.)", metricas["infidelidad_max_fd"], 5e-2),
    ]
    F.guardar_json(metricas, out / "metricas.json")
    print(espectro.to_string(index=False))
    print({k: v for k, v in metricas.items() if k not in ("espectro", "criterios")})
    return metricas


if __name__ == "__main__":
    main()
