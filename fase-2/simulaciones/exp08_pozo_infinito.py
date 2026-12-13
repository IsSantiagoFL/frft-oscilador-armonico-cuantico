"""Experimento 08 — Pozo de potencial infinito 1D (primer contraejemplo).

Sistema
-------
Partícula libre en (-a, a) con paredes impenetrables (ancho W = 2a = 8):

    phi_n(x) = (1/sqrt a) sin(n pi (x + a) / (2a)),   E_n = n^2 pi^2 / (2 W^2),   n = 1, 2, ...

Por qué la FrFT deja de ser el propagador
-----------------------------------------
La FrFT actúa en la base de Hermite con fases LINEALES en el índice,
exp(-i n alpha). Cualquier FrFT (de cualquier frecuencia omega y ángulo
alpha) es, por lo tanto, la evolución de un Hamiltoniano con espectro
equiespaciado. El pozo tiene E_n proporcional a n^2: las fases
exp(-i n^2 E_1 t) son cuadráticas en n y no pueden reproducirse con
exp(-i n alpha), salvo en t = 0 y en los "reavivamientos" (revivals)
t = k T_rev, T_rev = 4 W^2 / pi, que la FrFT además coloca en sitios
equivocados (su período es 2 pi / omega).

Prueba numérica (lo más justa posible con la FrFT)
--------------------------------------------------
Para cada tiempo t se compara el estado exacto del pozo con:
  (a) la FrFT "ajustada": omega elegido para el estado inicial y alpha = omega t;
  (b) la MEJOR FrFT con alpha = omega t, optimizando omega en cada t;
  (c) la MEJOR FrFT de CUALQUIER ángulo y frecuencia: max sobre (omega, alpha).
Si incluso (c) pierde fidelidad, no existe FrFT ordinaria que haga de
propagador. Las FrFT se evalúan en su forma espectral (exacta) sobre una malla
extendida (-12, 12), de modo que la FrFT no queda recortada por las paredes;
el estado del pozo vale 0 fuera de (-a, a). Se verifica que la FrFT espectral
coincide con la de núcleo.

Estados iniciales (gaussianas con desviación estándar sigma = 0.4, a más de
7 sigma de las paredes para que el corte en x = +-a sea despreciable, ~1e-6):
  G1: en reposo en x0 = 0  (omega ajustado = 1/(2 sigma^2) = 3.125, el
      oscilador cuyo estado fundamental es exactamente esta gaussiana).
  G2: x0 = -1, p0 = 3, rebota en las paredes (omega ajustado = frecuencia
      clásica de rebote 2 pi / T_cl, T_cl = 2W / p0).

Control numérico: Schrödinger FD en la malla del pozo frente a la exacta.
Salidas: fase-2/resultados/exp08_pozo_infinito/
"""

import numpy as np
import pandas as pd

import frft_lib as F

A_POZO = 4.0                    # semiancho; W = 2a = 8
W = 2 * A_POZO
SIGMA = 0.4                     # desviación estándar de |psi|^2 de la gaussiana inicial
NMAX_POZO = 300                 # niveles del pozo en la referencia exacta
NMAX_HERMITE = 160              # niveles de Hermite en la FrFT espectral
OMEGAS = np.geomspace(0.05, 40.0, 141)
ALPHAS = np.linspace(0, 2 * np.pi, 145)[:-1]


def base_pozo(x, nmax=NMAX_POZO):
    n = np.arange(1, nmax + 1)
    dentro = np.abs(x) < A_POZO
    B = np.sin(np.outer(n, x + A_POZO) * np.pi / W) / np.sqrt(A_POZO) * dentro
    return n, n**2 * np.pi**2 / (2 * W**2), B


def gaussiana(x, x0, p0):
    return np.exp(-(x - x0) ** 2 / (4 * SIGMA**2) + 1j * p0 * x) * (np.abs(x) < A_POZO)


def main():
    out = F.carpeta("exp08_pozo_infinito")
    plt = F.estilo_graficos()

    xp, dxp = F.malla(799, A_POZO)              # malla del pozo, dx = 0.01
    xe, dxe = F.malla(2399, 12.0)               # malla extendida, mismo dx
    Hp = F.hamiltoniano_1d(xp, dxp, lambda x: 0 * x)

    estados = {
        "G1 (reposo, x0=0)": (0.0, 0.0, 1 / (2 * SIGMA**2)),
        "G2 (x0=-1, p0=3, rebota)": (-1.0, 3.0, 2 * np.pi / (2 * W / 3.0)),
    }
    tiempos = np.linspace(0, 6, 61)
    filas, mapas = [], {}
    for nombre, (x0, p0, w_aj) in estados.items():
        # Evolución exacta del pozo en la malla extendida (vale 0 fuera del pozo)
        n, En, Be = base_pozo(xe)
        psi0e = F.normalizar(gaussiana(xe, x0, p0), dxe)
        c = Be @ psi0e * dxe
        Psi = (Be.T @ (c[:, None] * np.exp(-1j * np.outer(En, tiempos)))).T   # (T, Nx)
        # Control numérico en la malla del pozo
        psi0p = F.normalizar(gaussiana(xp, x0, p0), dxp)
        fds = F.evolucion_numerica(Hp, psi0p, tiempos)
        _, _, Bp = base_pozo(xp)
        cp = Bp @ psi0p * dxp

        # Fidelidad de todas las FrFT espectrales: overlap(t, omega, alpha)
        F_aw = np.zeros((len(tiempos), len(OMEGAS)))      # alpha = omega t
        F_best = np.zeros((len(tiempos), len(OMEGAS)))    # máximo sobre alpha
        norma_cap = []
        k = np.arange(NMAX_HERMITE + 1)
        for j, w in enumerate(OMEGAS):
            Bh = F.base_hermite(NMAX_HERMITE, xe, w)
            ch = Bh @ psi0e * dxe                         # coeficientes de psi0
            Dh = Psi @ Bh.T * dxe                         # <phi_k | psi_exacto(t)>* conj
            norma_cap.append(np.sum(np.abs(ch) ** 2))
            fases_aw = np.exp(-1j * np.outer(w * tiempos, k))
            F_aw[:, j] = np.abs(np.sum(np.conj(Dh) * ch * fases_aw, axis=1)) ** 2
            fases_a = np.exp(-1j * np.outer(ALPHAS, k))   # (A, K)
            F_best[:, j] = np.max(np.abs(np.conj(Dh) * ch @ fases_a.T) ** 2, axis=1)
        norma_cap = np.array(norma_cap)
        validos = norma_cap > 1 - 1e-8                    # omegas bien representados por la base
        j_aj = int(np.argmin(np.abs(OMEGAS - w_aj)))
        for i, t in enumerate(tiempos):
            ex_p = Bp.T @ (cp * np.exp(-1j * En * t))
            filas.append({
                "estado": nombre, "t": t,
                "fidelidad_frft_omega_ajustado": F_aw[i, j_aj],
                "omega_ajustado": OMEGAS[j_aj],
                "fidelidad_mejor_frft_alpha_igual_omega_t": F_aw[i, validos].max(),
                "omega_optimo": OMEGAS[validos][np.argmax(F_aw[i, validos])],
                "fidelidad_mejor_frft_cualquier_alpha": F_best[i, validos].max(),
                "fidelidad_schrodinger_fd": F.fidelidad(ex_p, fds[i], dxp),
                "autocorrelacion_exacta": abs(np.vdot(psi0e, Psi[i]) * dxe) ** 2,
            })
        mapas[nombre] = (F_aw, validos)

        # Verificación: FrFT espectral = FrFT por núcleo (omega ajustado, t = 1.2)
        i_chk = int(np.argmin(np.abs(tiempos - 1.2)))
        nuc = F.frft_apply(psi0e, xe, OMEGAS[j_aj] * tiempos[i_chk], omega=OMEGAS[j_aj])
        filas[-1 - (len(tiempos) - 1 - i_chk)]["fidelidad_frft_nucleo_chequeo"] = F.fidelidad(Psi[i_chk], nuc, dxe)

    T = pd.DataFrame(filas)
    T.to_csv(out / "fidelidades.csv", index=False)

    # Reavivamientos: autocorrelación exacta del pozo frente a la de la FrFT
    T_rev = 4 * W**2 / np.pi
    tt = np.linspace(0, 1.05 * T_rev, 4000)
    n, En, Be = base_pozo(xe)
    psi0e = F.normalizar(gaussiana(xe, -1.0, 3.0), dxe)
    c = Be @ psi0e * dxe
    auto_pozo = np.abs(np.sum(np.abs(c[:, None]) ** 2 * np.exp(-1j * np.outer(En, tt)), axis=0)) ** 2
    w_aj = estados["G2 (x0=-1, p0=3, rebota)"][2]
    ch = F.base_hermite(NMAX_HERMITE, xe, w_aj) @ psi0e * dxe
    k = np.arange(NMAX_HERMITE + 1)
    auto_frft = np.abs(np.sum(np.abs(ch[:, None]) ** 2 * np.exp(-1j * np.outer(k * w_aj, tt)), axis=0)) ** 2
    pd.DataFrame({"t": tt, "autocorrelacion_pozo": auto_pozo, "autocorrelacion_frft": auto_frft}) \
        .to_csv(out / "reavivamientos.csv", index=False)

    # Figuras ----------------------------------------------------------------
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    nn = np.arange(1, 16)
    ax[0].plot(nn, nn**2 * np.pi**2 / (2 * W**2), "o-", label="pozo: E_n ∝ n²")
    ax[0].plot(nn, (nn - 1 + 0.5) * 0.4, "s-", label="oscilador: E_n ∝ n (ω = 0.4)")
    ax[0].set_xlabel("índice del nivel")
    ax[0].set_ylabel("E_n")
    ax[0].set_title("Espectros: cuadrático frente a lineal")
    ax[0].legend()
    for nombre, g in T.groupby("estado"):
        tag = nombre[:2]
        ax[1].plot(g.t, g.fidelidad_frft_omega_ajustado, "-", label=f"{tag}: FrFT ω ajustado")
        ax[1].plot(g.t, g.fidelidad_mejor_frft_alpha_igual_omega_t, "--", color=ax[1].lines[-1].get_color(),
                   label=f"{tag}: mejor ω (α = ωt)")
        ax[1].plot(g.t, g.fidelidad_mejor_frft_cualquier_alpha, ":", lw=2, color=ax[1].lines[-1].get_color(),
                   label=f"{tag}: mejor (ω, α)")
    ax[1].set_xlabel("t")
    ax[1].set_ylabel("fidelidad con el estado exacto")
    ax[1].set_ylim(0, 1.02)
    ax[1].set_title("Ninguna FrFT reproduce la evolución en el pozo")
    ax[1].legend(fontsize=7)
    ax[2].plot(tt, auto_pozo, lw=0.8, label="pozo (exacta)")
    ax[2].plot(tt, auto_frft, lw=0.8, alpha=0.7, label=f"FrFT, ω = {w_aj:.2f}")
    ax[2].axvline(T_rev, color="k", ls=":", lw=0.8)
    ax[2].text(T_rev, 1.02, " T_rev = 4W²/π", fontsize=8)
    ax[2].set_xlabel("t")
    ax[2].set_ylabel("|<ψ(0)|ψ(t)>|²")
    ax[2].set_title("G2: autocorrelación y reavivamiento")
    ax[2].legend(fontsize=8, loc="center right")
    fig.tight_layout()
    fig.savefig(out / "pozo_infinito.png")
    plt.close(fig)

    # Densidades exacta y de la mejor FrFT para G2 en t = 1, 2, 3
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.4), sharey=True)
    n, En, Be = base_pozo(xe)
    psi0e = F.normalizar(gaussiana(xe, -1.0, 3.0), dxe)
    c = Be @ psi0e * dxe
    g2 = T[T.estado.str.startswith("G2")].set_index("t")
    for a, t in zip(ax, [1.0, 2.0, 3.0]):
        fila = g2.iloc[int(np.argmin(np.abs(g2.index - t)))]
        w = fila.omega_optimo
        ex = Be.T @ (c * np.exp(-1j * En * t))
        fr = F.frft_apply(psi0e, xe, w * t, omega=w)
        a.plot(xe, np.abs(ex) ** 2, lw=2.5, alpha=0.4, label="pozo (exacta)")
        a.plot(xe, np.abs(fr) ** 2, "--", label="mejor FrFT con α = ωt")
        a.axvspan(-12, -A_POZO, color="gray", alpha=0.2)
        a.axvspan(A_POZO, 12, color="gray", alpha=0.2)
        a.set_xlim(-6, 6)
        a.set_title(f"t = {t:.1f}: ω óptimo = {w:.2f}, F = {fila.fidelidad_mejor_frft_alpha_igual_omega_t:.3f}",
                    fontsize=9)
        a.set_xlabel("x")
    ax[0].set_ylabel("|ψ|²")
    ax[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "pozo_densidades.png")
    plt.close(fig)

    def t_umbral(g, col, umbral=0.99):
        bajo = g[g[col] < umbral]
        return float(bajo.t.min()) if len(bajo) else float("nan")

    resumen = {}
    for nombre, g in T.groupby("estado"):
        resumen[nombre] = {
            "fidelidad_min_frft_omega_ajustado": float(g.fidelidad_frft_omega_ajustado.min()),
            "fidelidad_min_mejor_frft_alpha_igual_omega_t": float(g.fidelidad_mejor_frft_alpha_igual_omega_t.min()),
            "fidelidad_min_mejor_frft_cualquier_alpha": float(g.fidelidad_mejor_frft_cualquier_alpha.min()),
            "t_en_que_la_mejor_frft_cae_bajo_0.99": t_umbral(g, "fidelidad_mejor_frft_alpha_igual_omega_t"),
            "fidelidad_min_schrodinger_fd": float(g.fidelidad_schrodinger_fd.min()),
            "chequeo_nucleo_vs_espectral": float(g.fidelidad_frft_nucleo_chequeo.dropna().iloc[0]),
        }
    metricas = {"por_estado": resumen, "T_rev": T_rev,
                # En t = T_rev todas las fases valen exp(-i 2 pi n^2) = 1: reavivamiento exacto.
                "autocorrelacion_pozo_en_T_rev": float(np.abs(np.sum(np.abs(c) ** 2
                                                                     * np.exp(-1j * En * T_rev))) ** 2),
                "omegas_explorados": [float(OMEGAS[0]), float(OMEGAS[-1]), len(OMEGAS)]}
    peor_fd = min(r["fidelidad_min_schrodinger_fd"] for r in resumen.values())
    mejor_frft = max(r["fidelidad_min_mejor_frft_cualquier_alpha"] for r in resumen.values())
    dif_chequeo = max(abs(r["chequeo_nucleo_vs_espectral"]
                          - T[(T.estado == e) & np.isclose(T.t, 1.2)].fidelidad_frft_omega_ajustado.iloc[0])
                      for e, r in resumen.items())
    metricas["diferencia_frft_nucleo_vs_espectral"] = float(dif_chequeo)
    metricas["criterios"] = [
        F.criterio("Pozo: FrFT espectral = FrFT por núcleo (dif. de fidelidad)", dif_chequeo, 1e-8),
        F.criterio("Pozo: control numérico FD (F mín.)", peor_fd, 1 - 1e-4, ">="),
        F.criterio("Pozo: incluso la mejor FrFT (ω, α libres) pierde fidelidad (F mín.)", mejor_frft, 0.9),
        F.criterio("Pozo: reavivamiento exacto en T_rev (autocorrelación)",
                   metricas["autocorrelacion_pozo_en_T_rev"], 1 - 1e-6, ">="),
    ]
    F.guardar_json(metricas, out / "metricas.json")
    print(pd.DataFrame(resumen).T.to_string())
    return metricas


if __name__ == "__main__":
    main()
