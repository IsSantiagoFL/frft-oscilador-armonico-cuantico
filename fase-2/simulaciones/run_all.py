"""Ejecuta todos los experimentos de la Fase 2 y verifica sus criterios.

Uso (desde la raíz del repositorio):

    python fase-2/simulaciones/run_all.py              # todos los experimentos
    python fase-2/simulaciones/run_all.py 03 07        # solo algunos

Qué hace
--------
1. Ejecuta cada experimento expNN_*.py en orden (son independientes entre sí).
2. Reúne los criterios de aceptación que cada uno declara (valor, umbral y
   si se cumple) y mide su tiempo de ejecución.
3. Escribe en fase-2/resultados/:
   - resumen.json       criterios, tiempos y versiones de las librerías;
   - RESUMEN.md         el mismo resumen en tablas legibles;
   - clasificacion.csv  tabla final exacta / separable / aproximada / no aplicable.
4. Termina con código de salida 1 si algún criterio no se cumple, para que
   la replicación pueda comprobarse automáticamente.

Tiempo total aproximado: ~2 minutos en un portátil de 2 núcleos.
"""

import importlib
import json
import sys
import time
from pathlib import Path

import pandas as pd

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
import frft_lib as F  # noqa: E402

EXPERIMENTOS = [
    ("01", "exp01_verificacion_base", "Verificación de la versión base"),
    ("02", "exp02_espectro_convergencia", "Espectro 1D: convergencia y dominio"),
    ("03", "exp03_propagacion_superposiciones", "Propagación 1D: Schrödinger vs FrFT"),
    ("04", "exp04_estado_coherente_espacio_fases", "Estado coherente y Wigner"),
    ("05", "exp05_oscilador_2d", "Oscilador 2D"),
    ("06", "exp06_oscilador_3d", "Oscilador 3D"),
    ("07", "exp07_oscilador_campo_uniforme", "Oscilador en campo uniforme"),
    ("08", "exp08_pozo_infinito", "Pozo infinito"),
    ("09", "exp09_oscilador_anarmonico", "Oscilador anarmónico"),
]


def leer(nombre):
    return json.loads((F.RESULTADOS / nombre / "metricas.json").read_text(encoding="utf-8"))


def clasificacion():
    """Tabla final a partir de las métricas guardadas por cada experimento."""
    e3, e5, e6 = leer(EXPERIMENTOS[2][1]), leer(EXPERIMENTOS[4][1]), leer(EXPERIMENTOS[5][1])
    e7, e8, e9 = leer(EXPERIMENTOS[6][1]), leer(EXPERIMENTOS[7][1]), leer(EXPERIMENTOS[8][1])
    r5 = pd.DataFrame(e5["resumen_por_caso"])
    r9 = pd.DataFrame(e9["resumen_por_lambda"]).set_index("lambda")
    pozo = e8["por_estado"]
    peor_pozo = min(v["fidelidad_min_mejor_frft_cualquier_alpha"] for v in pozo.values())
    filas = [
        {"sistema": "Oscilador armónico 1D", "espectro": "E_n = n + 1/2 (lineal)",
         "relacion_con_FrFT": "U(t) = e^{-it/2} F_t", "categoria": "exacta",
         "infidelidad_max_FrFT": e3["A_infidelidad_max_frft"],
         "infidelidad_max_control_FD": e3["A_infidelidad_max_schrodinger_fd"], "experimento": "03, 04"},
        {"sistema": "Oscilador armónico 2D (isótropo y anisótropo)", "espectro": "wx(nx+1/2) + wy(ny+1/2)",
         "relacion_con_FrFT": "F_{wx t} (x) F_{wy t}, FrFT por eje", "categoria": "separable (exacta)",
         "infidelidad_max_FrFT": float(r5.infidelidad_max_frft.max()),
         "infidelidad_max_control_FD": float(r5.infidelidad_max_fd.max()), "experimento": "05"},
        {"sistema": "Oscilador armónico 3D isótropo", "espectro": "N + 3/2, degeneración (N+1)(N+2)/2",
         "relacion_con_FrFT": "F_t (x) F_t (x) F_t", "categoria": "separable (exacta)",
         "infidelidad_max_FrFT": e6["infidelidad_max_frft"],
         "infidelidad_max_control_FD": e6["infidelidad_max_fd"], "experimento": "06"},
        {"sistema": "Oscilador en campo uniforme", "espectro": "n + 1/2 - f²/2 (lineal)",
         "relacion_con_FrFT": "FrFT centrada en x = f: T_f F_t T_f^-1", "categoria": "exacta (FrFT desplazada)",
         "infidelidad_max_FrFT": e7["infidelidad_max_frft_centrada"],
         "infidelidad_max_control_FD": e7["infidelidad_max_fd"], "experimento": "07"},
        {"sistema": "Oscilador anarmónico (λ = 0.001)", "espectro": "≈ n + 1/2 + (3λ/4)(2n²+2n+1)",
         "relacion_con_FrFT": "mejor FrFT con 1 - F ∝ λ²", "categoria": "aproximada",
         "infidelidad_max_FrFT": float(r9.loc[0.001, "infidelidad_max_mejor_frft_cualquier_alpha"]),
         "infidelidad_max_control_FD": float(r9.loc[0.001, "infidelidad_max_schrodinger_fd"]), "experimento": "09"},
        {"sistema": "Oscilador anarmónico (λ = 0.1)", "espectro": "no lineal (cuadrático en n)",
         "relacion_con_FrFT": "ni la mejor FrFT sigue la evolución",
         "categoria": "aproximada, fuera de su rango útil",
         "infidelidad_max_FrFT": float(r9.loc[0.1, "infidelidad_max_mejor_frft_cualquier_alpha"]),
         "infidelidad_max_control_FD": float(r9.loc[0.1, "infidelidad_max_schrodinger_fd"]), "experimento": "09"},
        {"sistema": "Pozo de potencial infinito", "espectro": "E_n ∝ n² (cuadrático)",
         "relacion_con_FrFT": "ninguna FrFT reproduce la evolución", "categoria": "no aplicable",
         "infidelidad_max_FrFT": 1 - peor_pozo,
         "infidelidad_max_control_FD": 1 - min(v["fidelidad_min_schrodinger_fd"] for v in pozo.values()),
         "experimento": "08"},
    ]
    return pd.DataFrame(filas)


def main(seleccion):
    resumen = {"entorno": F.entorno(), "experimentos": {}}
    todos_ok = True
    t_total = time.time()
    for num, modulo, titulo in EXPERIMENTOS:
        if seleccion and num not in seleccion:
            continue
        print(f"\n=== Experimento {num}: {titulo} ===", flush=True)
        t0 = time.time()
        metricas = importlib.import_module(modulo).main()
        dur = time.time() - t0
        crit = metricas.get("criterios", [])
        ok = all(c["cumple"] for c in crit)
        todos_ok &= ok
        resumen["experimentos"][num] = {"modulo": modulo, "titulo": titulo, "segundos": round(dur, 1),
                                        "todos_los_criterios_cumplen": ok, "criterios": crit}
        print(f"--> {'OK' if ok else 'FALLA'} ({dur:.1f} s)", flush=True)
    resumen["segundos_totales"] = round(time.time() - t_total, 1)
    resumen["todos_los_criterios_cumplen"] = todos_ok

    if not seleccion:
        F.guardar_json(resumen, F.RESULTADOS / "resumen.json")
        tabla = clasificacion()
        tabla.to_csv(F.RESULTADOS / "clasificacion.csv", index=False)
        escribir_markdown(resumen, tabla)

    print("\n" + ("TODOS LOS CRITERIOS SE CUMPLEN" if todos_ok else "HAY CRITERIOS QUE NO SE CUMPLEN"))
    return 0 if todos_ok else 1


def escribir_markdown(resumen, tabla):
    e = resumen["entorno"]
    lin = ["# Resumen de resultados — Fase 2", "",
           "Archivo generado automáticamente por `fase-2/simulaciones/run_all.py`. No editar a mano.", "",
           f"Entorno: Python {e['python']}, NumPy {e['numpy']}, SciPy {e['scipy']}, "
           f"pandas {e['pandas']}, Matplotlib {e['matplotlib']}.  ",
           f"Tiempo total: {resumen['segundos_totales']} s.  ",
           f"Estado global: **{'todos los criterios se cumplen' if resumen['todos_los_criterios_cumplen'] else 'HAY CRITERIOS QUE NO SE CUMPLEN'}**.",
           "", "## Clasificación final", "",
           "| Sistema | Espectro | Relación con la FrFT | Categoría | 1 − F (FrFT) | 1 − F (control FD) | Exp. |",
           "|---|---|---|---|---|---|---|"]
    for r in tabla.itertuples():
        lin.append(f"| {r.sistema} | {r.espectro} | {r.relacion_con_FrFT} | **{r.categoria}** | "
                   f"{r.infidelidad_max_FrFT:.1e} | {r.infidelidad_max_control_FD:.1e} | {r.experimento} |")
    lin += ["", "1 − F (FrFT): máxima infidelidad de la FrFT (o de la mejor FrFT posible en los casos aproximado "
            "y no aplicable) frente a la evolución exacta. 1 − F (control FD): máxima infidelidad del Schrödinger "
            "numérico por diferencias finitas frente a la misma referencia; mide el error numérico, no el físico.",
            "", "## Criterios de aceptación por experimento", ""]
    for num, d in resumen["experimentos"].items():
        lin += [f"### {num}. {d['titulo']} ({d['segundos']} s)", "",
                "| Criterio | Valor | Umbral | Cumple |", "|---|---|---|---|"]
        for c in d["criterios"]:
            signo = "≤" if c["tipo"] == "<=" else "≥"
            lin.append(f"| {c['criterio']} | {c['valor']:.3e} | {signo} {c['umbral']:.0e} | "
                       f"{'sí' if c['cumple'] else '**NO**'} |")
        lin.append("")
    (F.RESULTADOS / "RESUMEN.md").write_text("\n".join(lin), encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
