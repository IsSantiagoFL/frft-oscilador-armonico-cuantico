"""Experimento 01 — Verificación de la versión base (src/simulaciones_frft_oscilador.py).

Objetivo
--------
Comprobar que los resultados guardados en `resultados/` (raíz del repositorio)
se reproducen al volver a ejecutar el script original, y verificar de forma
independiente su núcleo de FrFT.

Procedimiento
-------------
1. Se importan las funciones del script original SIN ejecutar `run()` (para
   no sobrescribir los resultados guardados).
2. Se repite exactamente el mismo cálculo: malla N = 512, L = 8, 6 niveles,
   superposición (phi_0 + phi_1)/sqrt(2) evolucionada hasta t = pi/3.
3. Se comparan con `resultados/espectro.csv` y `resultados/metricas.json`.
4. Prueba independiente del núcleo: para alpha en (0, 2 pi) y n = 0..5 se
   verifica que F_alpha phi_n = exp(-i n alpha) phi_n.

Nota: eigsh (ARPACK) arranca de un vector aleatorio, de modo que los
autovalores pueden diferir en ~1e-14 entre corridas. Por eso la comparación
usa tolerancia 1e-10 en lugar de igualdad exacta.

Salidas: fase-2/resultados/exp01_verificacion_base/
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse.linalg import eigsh, expm_multiply

import frft_lib as F

RAIZ = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(RAIZ / "src"))
import simulaciones_frft_oscilador as base  # noqa: E402  (script original)


def main():
    out = F.carpeta("exp01_verificacion_base")
    guardado_esp = pd.read_csv(RAIZ / "resultados" / "espectro.csv")
    guardado_met = __import__("json").loads((RAIZ / "resultados" / "metricas.json").read_text())

    # --- Repetición exacta del cálculo original ---------------------------
    x, dx, H = base.build_hamiltonian()                 # N = 512, L = 8
    vals = np.sort(eigsh(H, k=6, which="SM")[0])
    psi0 = base.normalize((base.ho_phi(0, x) + base.ho_phi(1, x)) / np.sqrt(2), dx)
    t = np.pi / 3
    ref = base.normalize(base.exact_superposition(x, t, (0, 1), np.ones(2) / np.sqrt(2)), dx)
    frft = np.exp(-1j * t / 2) * base.frft_kernel_apply(psi0, x, t)
    fd = expm_multiply((-1j * t) * H, psi0)
    recalculado = {
        "fidelidad_frft": base.fidelity(ref, frft, dx),
        "fidelidad_schrodinger_numerico": base.fidelity(ref, fd, dx),
        "norma_frft": float(np.sum(np.abs(frft) ** 2) * dx),
        "norma_fd": float(np.sum(np.abs(fd) ** 2) * dx),
    }

    filas = []
    for k, v in recalculado.items():
        filas.append({"magnitud": k, "guardado": guardado_met[k], "recalculado": v,
                      "diferencia": abs(v - guardado_met[k])})
    for n in range(6):
        g = guardado_esp.loc[n, "E_numerica"]
        filas.append({"magnitud": f"E_{n}", "guardado": g, "recalculado": vals[n],
                      "diferencia": abs(vals[n] - g)})
    tabla = pd.DataFrame(filas)
    tabla.to_csv(out / "comparacion_guardado_vs_recalculado.csv", index=False)

    # --- Prueba independiente del núcleo original --------------------------
    alphas = np.linspace(0.2, 2 * np.pi - 0.2, 30)
    alphas = alphas[np.abs(np.sin(alphas)) > 0.3]       # lejos de k*pi (ver exp03)
    peor = 0.0
    for a in alphas:
        for n in range(6):
            phi = base.ho_phi(n, x)
            peor = max(peor, np.max(np.abs(base.frft_kernel_apply(phi, x, a)
                                           - np.exp(-1j * n * a) * phi)))

    # Error físico del Schrödinger numérico: la diferencia E_num - E_exacta
    # coincide con la predicción de primer orden del esquema de 3 puntos,
    # dE_n ~= -(dx^2/24) <phi_n| d^4/dx^4 |phi_n> (ver exp02).
    max_dif = float(tabla["diferencia"].max())
    metricas = {
        "recalculado": recalculado,
        "max_diferencia_guardado_vs_recalculado": max_dif,
        "nucleo_original_max_error_autovalores": float(peor),
        "conclusion": ("Los resultados guardados se reproducen; el núcleo FrFT del "
                       "script original tiene los autovalores exp(-i n alpha) correctos "
                       "lejos de alpha = k*pi."),
    }
    criterios = [
        F.criterio("Resultados guardados reproducidos (máx. diferencia)", max_dif, 1e-10),
        F.criterio("Núcleo original: F_a phi_n = e^{-ina} phi_n (máx. error)", peor, 1e-6),
    ]
    metricas["criterios"] = criterios
    F.guardar_json(metricas, out / "metricas.json")
    print(tabla.to_string(index=False))
    return metricas


if __name__ == "__main__":
    main()
