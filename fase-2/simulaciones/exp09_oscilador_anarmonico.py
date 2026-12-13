"""Experimento 09 — Oscilador anarmónico cuártico (segundo contraejemplo).

Sistema
-------
    H = 1/2 p^2 + 1/2 x^2 + lambda x^4,     lambda >= 0.

Es el ejemplo clásico de teoría de perturbaciones de Mecánica Cuántica I.
A primer orden,

    E_n ~= n + 1/2 + (3 lambda / 4) (2 n^2 + 2 n + 1),

así que el espectro adquiere un término CUADRÁTICO en n y los espaciamientos
E_{n+1} - E_n ~= 1 + 3 lambda (n + 1) dejan de ser constantes. Además, los
autoestados ya no son funciones de Hermite.

Qué se espera
-------------
Para lambda = 0 la FrFT es exacta. Para lambda > 0 deja de ser el propagador,
pero el fallo es GRADUAL: la infidelidad crece como lambda^2, así que la FrFT
es una buena aproximación mientras lambda t sea pequeño. Por eso este sistema
se clasifica como "aproximado", a diferencia del pozo infinito ("no aplicable").

Referencia exacta (mecánica matricial)
--------------------------------------
H se diagonaliza en la base del oscilador armónico, con
x = (a + a^dagger)/sqrt 2, de modo que la matriz de x^4 se obtiene
multiplicando matrices de x (se usa una base 4 niveles mayor y luego se
trunca, para que los elementos de x^4 sean exactos). Con 260 niveles los
autovalores convergen a ~1e-12 (control: 160 frente a 260 niveles). Esta
referencia NO depende de una malla espacial; por ejemplo da E_0 = 0.5591463
para lambda = 0.1 (valor tabulado en la literatura: 0.559146327).
Como control adicional se resuelve Schrödinger por diferencias finitas
(N = 1200, L = 8) y se compara con la referencia.

Pruebas
-------
A. Espectro: E_n frente a la predicción perturbativa; espaciamientos.
B. Estado coherente (x0 = 1.5, p0 = 0) durante dos períodos (t en [0, 4 pi]),
   comparado con:
   (a) la FrFT ordinaria (omega = 1, alpha = t);
   (b) la mejor FrFT con alpha = omega t (omega optimizado en cada t);
   (c) la mejor FrFT de cualquier (omega, alpha).
   Las optimizaciones se hacen primero en una rejilla y luego se refinan con
   un optimizador continuo (scipy.optimize), para que la discretización de
   la rejilla no limite el resultado.
C. Ley de escala: 1 - F crece como lambda^2 (pendiente 2 en log-log).

Salidas: fase-2/resultados/exp09_oscilador_anarmonico/
"""

import numpy as np
import pandas as pd
from scipy.optimize import minimize, minimize_scalar

import frft_lib as F

N, L = 1200, 8.0
LAMBDAS = [0.0, 0.0003, 0.001, 0.003, 0.01, 0.03, 0.1]
X0 = 1.5
NB = 260                 # niveles de la base del oscilador para la referencia
NMAX_FRFT = 80           # niveles de Hermite en la FrFT espectral
OMEGAS = np.linspace(0.85, 1.6, 76)
ALPHAS = np.linspace(0, 2 * np.pi, 145)[:-1]


def hamiltoniano_base(nb, lam):
    """Matriz de H en la base {|n>} del oscilador: diag(n + 1/2) + lambda X^4."""
    m = nb + 4
    s = np.sqrt(np.arange(1, m))
    X = (np.diag(s, 1) + np.diag(s, -1)) / np.sqrt(2)
    X4 = np.linalg.matrix_power(X, 4)[:nb, :nb]
    return np.diag(np.arange(nb) + 0.5) + lam * X4


def main():
    out = F.carpeta("exp09_oscilador_anarmonico")
    plt = F.estilo_graficos()
    x, dx = F.malla(N, L)
    Bx = F.base_hermite(NB - 1, x)                      # |n> en la malla, n < NB
    psi0 = F.estado_coherente(x, X0, 0.0)
    c0 = Bx @ psi0 * dx                                  # coeficientes en la base
    tiempos = np.linspace(0, 4 * np.pi, 41)
    k = np.arange(NMAX_FRFT + 1)
    bases_w = {w: F.base_hermite(NMAX_FRFT, x, w) for w in OMEGAS}

    def fidelidades_frft(psi_t, w, alphas):
        Bh = bases_w[w] if w in bases_w else F.base_hermite(NMAX_FRFT, x, w)
        prod = np.conj(Bh @ psi_t * dx) * (Bh @ psi0 * dx)
        return np.abs(np.exp(-1j * np.outer(np.atleast_1d(alphas), k)) @ prod) ** 2

    espectro, filas, resumen = [], [], []
    for lam in LAMBDAS:
        Hb = hamiltoniano_base(NB, lam)
        E, U = np.linalg.eigh(Hb)
        E_chk = np.linalg.eigvalsh(hamiltoniano_base(160, lam))[:20]
        conv_base = float(np.max(np.abs(E[:20] - E_chk)))
        for n in range(12):
            espectro.append({"lambda": lam, "n": n, "E_exacta_base": E[n],
                             "E_perturbativa_1er_orden": n + 0.5 + 0.75 * lam * (2 * n * n + 2 * n + 1),
                             "espaciamiento": E[n + 1] - E[n]})
        a0 = U.T @ c0
        H_fd = F.hamiltoniano_1d(x, dx, lambda s: 0.5 * s**2 + lam * s**4)
        fds = F.evolucion_numerica(H_fd, psi0, tiempos)

        for i, t in enumerate(tiempos):
            psi_t = Bx.T @ (U @ (np.exp(-1j * E * t) * a0))          # referencia exacta
            ordinaria = np.exp(-0.5j * t) * F.frft_apply(psi0, x, t)
            # (b) alpha = omega t: rejilla y refinamiento continuo de omega
            # Puede haber varios máximos casi empatados (p. ej. en t = 4 pi, omega = 1
            # y omega = 1.5 dan ángulos equivalentes módulo 2 pi). Para que el
            # resultado no dependa del redondeo, se refinan los 3 mejores máximos
            # locales de la rejilla y se toma el mayor.
            f_aw = np.array([fidelidades_frft(psi_t, w, w * t)[0] for w in OMEGAS])
            relleno = np.r_[-np.inf, f_aw, -np.inf]
            maximos = [j for j in range(len(OMEGAS)) if relleno[j + 1] >= relleno[j] and relleno[j + 1] >= relleno[j + 2]]
            f_best_aw, w_opt = -1.0, 1.0
            for j in sorted(maximos, key=lambda j: -f_aw[j])[:3]:
                lo, hi = OMEGAS[max(j - 1, 0)], OMEGAS[min(j + 1, len(OMEGAS) - 1)]
                r = minimize_scalar(lambda w: -fidelidades_frft(psi_t, w, w * t)[0],
                                    bounds=(lo, hi), method="bounded", options={"xatol": 1e-10})
                for f_c, w_c in ((-r.fun, r.x), (f_aw[j], OMEGAS[j])):
                    if f_c > f_best_aw + 1e-13 or (abs(f_c - f_best_aw) <= 1e-13 and w_c < w_opt):
                        f_best_aw, w_opt = f_c, w_c
            # (c) cualquier (omega, alpha): rejilla y Nelder–Mead
            mejor = (-1.0, 1.0, 0.0)
            for w in OMEGAS[::3]:
                fa = fidelidades_frft(psi_t, w, ALPHAS)
                ja = int(np.argmax(fa))
                if fa[ja] > mejor[0]:
                    mejor = (fa[ja], w, ALPHAS[ja])
            r2 = minimize(lambda v: -fidelidades_frft(psi_t, v[0], v[1])[0], x0=[mejor[1], mejor[2]],
                          method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-14, "maxiter": 200})
            f_best_any = max(-r2.fun, mejor[0], f_best_aw)
            filas.append({"lambda": lam, "t": t,
                          "fidelidad_frft_ordinaria": F.fidelidad(psi_t, ordinaria, dx),
                          "fidelidad_mejor_frft_alpha_igual_omega_t": f_best_aw,
                          "omega_optimo": w_opt,
                          "fidelidad_mejor_frft_cualquier_alpha": f_best_any,
                          "fidelidad_schrodinger_fd": F.fidelidad(psi_t, fds[i], dx),
                          "norma_referencia": F.norma(psi_t, dx)})
        g = pd.DataFrame([f for f in filas if f["lambda"] == lam])
        resumen.append({"lambda": lam,
                        "infidelidad_max_frft_ordinaria": 1 - g.fidelidad_frft_ordinaria.min(),
                        "infidelidad_max_mejor_frft_alpha_omega_t": 1 - g.fidelidad_mejor_frft_alpha_igual_omega_t.min(),
                        "infidelidad_max_mejor_frft_cualquier_alpha": 1 - g.fidelidad_mejor_frft_cualquier_alpha.min(),
                        "infidelidad_max_schrodinger_fd": 1 - g.fidelidad_schrodinger_fd.min(),
                        "convergencia_base_160_vs_260": conv_base,
                        "E1_menos_E0": E[1] - E[0]})
        print(resumen[-1])
    esp = pd.DataFrame(espectro)
    esp.to_csv(out / "espectro.csv", index=False)
    T = pd.DataFrame(filas)
    T.to_csv(out / "fidelidades.csv", index=False)
    R = pd.DataFrame(resumen)
    R.to_csv(out / "resumen_por_lambda.csv", index=False)

    # --- C. Ley de escala (régimen perturbativo, lambda <= 0.003) ---
    sel = R[(R["lambda"] > 0) & (R["lambda"] <= 0.003)]
    ajuste = lambda col: float(np.polyfit(np.log(sel["lambda"]), np.log(sel[col]), 1)[0])  # noqa: E731
    pend_ord = ajuste("infidelidad_max_frft_ordinaria")
    pend_aw = ajuste("infidelidad_max_mejor_frft_alpha_omega_t")
    pend_any = ajuste("infidelidad_max_mejor_frft_cualquier_alpha")
    pert = esp[(esp["lambda"] > 0) & (esp["lambda"] <= 0.001) & (esp.n <= 5)]
    err_pert = float(np.max(np.abs(pert.E_exacta_base - pert.E_perturbativa_1er_orden)
                            / (0.75 * pert["lambda"] * (2 * pert.n**2 + 2 * pert.n + 1))))

    # Figuras ---------------------------------------------------------------
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    for lam in [0.0, 0.01, 0.03, 0.1]:
        g = esp[esp["lambda"] == lam]
        ax[0].plot(g.n, g.espaciamiento, "o-", ms=3, label=f"λ = {lam}")
    ax[0].set_xlabel("n")
    ax[0].set_ylabel("E_{n+1} - E_n")
    ax[0].set_title("Espaciamientos: constantes solo si λ = 0")
    ax[0].legend(fontsize=8)
    for lam in [0.003, 0.03, 0.1]:
        g = T[T["lambda"] == lam]
        ax[1].plot(g.t, g.fidelidad_frft_ordinaria, "-", label=f"λ = {lam}: FrFT ordinaria")
        ax[1].plot(g.t, g.fidelidad_mejor_frft_cualquier_alpha, "--", color=ax[1].lines[-1].get_color(),
                   label=f"λ = {lam}: mejor (ω, α)")
    ax[1].set_xlabel("t")
    ax[1].set_ylabel("fidelidad con la evolución exacta")
    ax[1].set_title("Estado coherente x0 = 1.5")
    ax[1].legend(fontsize=7)
    s = R[R["lambda"] > 0]
    ax[2].loglog(s["lambda"], s.infidelidad_max_frft_ordinaria, "o-", label="FrFT ordinaria")
    ax[2].loglog(s["lambda"], s.infidelidad_max_mejor_frft_alpha_omega_t, "s-", label="mejor ω (α = ωt)")
    ax[2].loglog(s["lambda"], s.infidelidad_max_mejor_frft_cualquier_alpha, "^-", label="mejor (ω, α)")
    ax[2].loglog(s["lambda"], s.infidelidad_max_schrodinger_fd, "x:", label="Schrödinger FD (error numérico)")
    lam_ref = np.array([3e-4, 3e-3])
    ax[2].loglog(lam_ref, s.infidelidad_max_mejor_frft_alpha_omega_t.iloc[0] * (lam_ref / 3e-4) ** 2,
                 "k:", lw=0.8, label="pendiente 2")
    ax[2].set_xlabel("λ")
    ax[2].set_ylabel("1 - F (máximo en t ≤ 4π)")
    ax[2].set_title("Ley de escala de la pérdida de fidelidad")
    ax[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "oscilador_anarmonico.png")
    plt.close(fig)

    metricas = {
        "resumen_por_lambda": R.to_dict(orient="records"),
        "pendientes_log_infidelidad_vs_lambda": {"frft_ordinaria": pend_ord,
                                                 "mejor_omega_alpha_omega_t": pend_aw,
                                                 "mejor_omega_alpha_libres": pend_any},
        "error_relativo_max_correccion_perturbativa": err_pert,
        "E0_lambda_0.1": float(esp[(esp["lambda"] == 0.1) & (esp.n == 0)].E_exacta_base.iloc[0]),
    }
    r0 = R[R["lambda"] == 0].iloc[0]
    metricas["criterios"] = [
        F.criterio("Anarmónico: referencia convergida en la base (160 vs 260 niveles)",
                   float(R.convergencia_base_160_vs_260.max()), 1e-9),
        F.criterio("Anarmónico: E_0(λ=0.1) = 0.559146327 (literatura)",
                   abs(metricas["E0_lambda_0.1"] - 0.559146327), 1e-8),
        F.criterio("Anarmónico λ=0: FrFT ordinaria exacta (1 - F máx.)", r0.infidelidad_max_frft_ordinaria, 1e-10),
        F.criterio("Anarmónico: 1 - F ∝ λ² con la mejor FrFT (|pendiente - 2|)", abs(pend_any - 2), 0.1),
        F.criterio("Anarmónico λ=0.1: incluso la mejor FrFT falla (1 - F máx.)",
                   float(R[R["lambda"] == 0.1].infidelidad_max_mejor_frft_cualquier_alpha.iloc[0]), 0.05, ">="),
        F.criterio("Espectro: corrección perturbativa de 1er orden (error relativo, λ ≤ 0.001)", err_pert, 0.05),
    ]
    F.guardar_json(metricas, out / "metricas.json")
    print(R.to_string(index=False))
    print("pendientes:", metricas["pendientes_log_infidelidad_vs_lambda"], "pert:", err_pert)
    return metricas


if __name__ == "__main__":
    main()
