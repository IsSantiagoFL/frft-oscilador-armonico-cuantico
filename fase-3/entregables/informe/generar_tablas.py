"""Genera las tablas LaTeX del informe a partir de fase-2/resultados/.

Uso (desde la raíz del repositorio, después de run_all.py):
    python fase-3/entregables/informe/generar_tablas.py
    cd fase-3/entregables/informe && latexmk -pdf informe.tex

Así, todas las cifras del informe provienen directamente de los archivos de
resultados y no se copian a mano.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

AQUI = Path(__file__).resolve().parent
RES = AQUI.parents[2] / "fase-2" / "resultados"
OUT = AQUI / "tablas"
OUT.mkdir(exist_ok=True)


def num(v, d=2):
    """Número en notación científica con coma decimal: 6,08 x 10^{-5}."""
    v = float(v)
    if v == 0 or abs(v) < 1e-300:
        return "$0$"
    if 1e-3 <= abs(v) < 1e4:
        s = f"{v:.{d + 2}g}" if abs(v) < 1 else f"{v:.{d + 3}g}"
        return "$" + s.replace(".", "{,}") + "$"
    m, e = f"{v:.{d}e}".split("e")
    return "$" + m.replace(".", "{,}") + r"\times10^{" + str(int(e)) + "}$"


def fijo(v, d=6):
    return "$" + f"{float(v):.{d}f}".replace(".", "{,}") + "$"


def guardar(nombre, cuerpo):
    (OUT / f"{nombre}.tex").write_text(cuerpo, encoding="utf-8")


def leer_json(exp):
    return json.loads((RES / exp / "metricas.json").read_text(encoding="utf-8"))


# 1. Verificación de la versión base
t = pd.read_csv(RES / "exp01_verificacion_base" / "comparacion_guardado_vs_recalculado.csv")
nombres = {"fidelidad_frft": "Fidelidad FrFT", "fidelidad_schrodinger_numerico": "Fidelidad Schrödinger numérico",
           "norma_frft": "Norma FrFT", "norma_fd": "Norma Schrödinger numérico"}
filas = [f"{nombres.get(r.magnitud, '$E_' + r.magnitud[2:] + '$')} & {fijo(r.guardado, 10)} & "
         f"{fijo(r.recalculado, 10)} & {num(r.diferencia)} \\\\" for r in t.itertuples()]
guardar("t01_verificacion", "\n".join(filas))

# 2. Convergencia
c = pd.read_csv(RES / "exp02_espectro_convergencia" / "convergencia_dx.csv")
filas = []
for N in sorted(c.N.unique()):
    d = c[c.N == N]
    fila = [str(N), fijo(d.dx.iloc[0], 4)]
    for n in (0, 3, 6, 9):
        r = d[d.n == n].iloc[0]
        fila.append(num(abs(r.error)))
    filas.append(" & ".join(fila) + r" \\")
guardar("t02_convergencia", "\n".join(filas))
m2 = leer_json("exp02_espectro_convergencia")
d512 = c[c.N == 512]
filas = [f"{int(r.n)} & {fijo(r.E_exacta, 1)} & {fijo(r.E_numerica, 6)} & {num(r.error)} & {num(r.error_predicho)} & "
         f"{fijo(m2['pendiente_convergencia_por_n'][str(int(r.n))], 3)} \\\\" for r in d512.itertuples()]
guardar("t02b_espectro512", "\n".join(filas))

dom = pd.read_csv(RES / "exp02_espectro_convergencia" / "sensibilidad_dominio.csv")
filas = []
for L in sorted(dom.L.unique()):
    d = dom[dom.L == L]
    filas.append(" & ".join([fijo(L, 1)] + [num(d[d.n == n].error_relativo.iloc[0]) for n in (0, 3, 6, 9)]) + r" \\")
guardar("t02c_dominio", "\n".join(filas))

# 3. Propagación
p = pd.read_csv(RES / "exp03_propagacion_superposiciones" / "periodo_completo.csv")
filas = []
for est, g in p.groupby("estado", sort=False):
    etiqueta = {"S1": r"$S_1=(\varphi_0+\varphi_1)/\sqrt2$", "S2": r"$S_2=(\varphi_0+i\varphi_2+\varphi_5)/\sqrt3$",
                "S3": r"$S_3$: coherente $(2,1)$"}[est[:2]]
    filas.append(f"{etiqueta} & {num(g.frft_infidelidad.max())} & {num(g.frft_error_L2.max())} & "
                 f"{num(abs(g.frft_norma - 1).max())} & {num(g.schrodinger_fd_infidelidad.max())} & "
                 f"{num(g.schrodinger_fd_err_densidad_L1.max())} \\\\")
guardar("t03_periodo", "\n".join(filas))
sd = pd.read_csv(RES / "exp03_propagacion_superposiciones" / "sensibilidad_dominio_propagacion.csv")
filas = [f"{fijo(r.L, 1)} & {int(r.N)} & {num(r.norma_inicial_fuera_de_dominio)} & {fijo(r.fidelidad_min_frft, 6)} & "
         f"{fijo(r.fidelidad_min_schrodinger_fd, 6)} \\\\" for r in sd.itertuples()]
guardar("t03b_dominio", "\n".join(filas))
nb = pd.read_csv(RES / "exp03_propagacion_superposiciones" / "nucleo_directo_vs_descompuesto.csv")
filas = []
for tt in [2.6, 2.9, 3.0, 3.05, 3.1, 3.125, 3.2, 3.3, 3.6]:
    r = nb.iloc[int(np.argmin(np.abs(nb.t - tt)))]
    filas.append(f"{fijo(r.t, 3)} & {fijo(r.cot_t, 2)} & {fijo(r.directo_fidelidad, 6)} & {fijo(r.descompuesto_fidelidad, 12)} \\\\")
guardar("t03c_nucleo", "\n".join(filas))

# 5. 2D
r5 = pd.read_csv(RES / "exp05_oscilador_2d" / "resumen.csv")
ETIQ_2D = {"anisótropo wy = 2, coherente": r"Anisótropo $\omega_y=2$, coherente",
           "anisótropo wy = sqrt2, coherente": r"Anisótropo $\omega_y=\sqrt2$, coherente",
           "isótropo, (phi00+phi10+i phi01)/sqrt3": r"Isótropo, $(\varphi_{00}+\varphi_{10}+i\varphi_{01})/\sqrt3$",
           "isótropo, coherente": "Isótropo, coherente"}
filas = [f"{ETIQ_2D[r.caso]} & {num(r.infidelidad_max_frft)} & "
         f"{num(r.error_L2_max_frft)} & {num(r.desv_norma_max_frft)} & {num(r.err_densidad_L1_max_frft)} & "
         f"{num(r.infidelidad_max_fd)} \\\\" for r in r5.itertuples()]
guardar("t05_2d", "\n".join(filas))

# 6. 3D
e6 = pd.read_csv(RES / "exp06_oscilador_3d" / "espectro_degeneraciones.csv")
filas = [f"{int(r.N_total)} & {fijo(r.E_exacta, 1)} & {int(r.degeneracion_exacta)} & {int(r.degeneracion_numerica)} & "
         f"{fijo(r.E_numerica_media, 5)} & {num(r.desdoblamiento_por_discretizacion)} \\\\" for r in e6.itertuples()]
guardar("t06_3d", "\n".join(filas))
m6 = leer_json("exp06_oscilador_3d")
p6 = pd.read_csv(RES / "exp06_oscilador_3d" / "metricas_por_tiempo.csv")
filas = []
for est, g in p6.groupby("estado", sort=False):
    et = r"$(\varphi_{000}+\varphi_{100}+\varphi_{011})/\sqrt3$" if est.startswith("sup") else "coherente 3D"
    filas.append(f"{et} & {num(g.frft_infidelidad.max())} & {num(g.frft_error_L2.max())} & "
                 f"{num(g.schrodinger_fd_infidelidad.max())} \\\\")
guardar("t06b_3d", "\n".join(filas))

# 7. Campo
b7 = pd.read_csv(RES / "exp07_oscilador_campo_uniforme" / "barrido_fuerza.csv")
filas = [f"{fijo(r.f, 2)} & {'$\\pi/2$' if r.t < 2 else '$\\pi$'} & {fijo(r.fidelidad_centrada, 10)} & "
         f"{fijo(r.fidelidad_ordinaria, 6)} & {fijo(r.fidelidad_ordinaria_predicha, 6)} \\\\" for r in b7.itertuples()]
guardar("t07_campo", "\n".join(filas))

# 8. Pozo
m8 = leer_json("exp08_pozo_infinito")
filas = []
for est, v in m8["por_estado"].items():
    filas.append(f"{est.split(' ')[0]} & {fijo(v['fidelidad_min_frft_omega_ajustado'], 4)} & "
                 f"{fijo(v['fidelidad_min_mejor_frft_alpha_igual_omega_t'], 4)} & "
                 f"{fijo(v['fidelidad_min_mejor_frft_cualquier_alpha'], 4)} & "
                 f"{fijo(v['t_en_que_la_mejor_frft_cae_bajo_0.99'], 1)} & {fijo(v['fidelidad_min_schrodinger_fd'], 6)} \\\\")
guardar("t08_pozo", "\n".join(filas))

# 9. Anarmónico
r9 = pd.read_csv(RES / "exp09_oscilador_anarmonico" / "resumen_por_lambda.csv")
filas = [f"{fijo(r[1], 4)} & {fijo(r.E1_menos_E0, 6)} & {num(max(r.infidelidad_max_frft_ordinaria, 0))} & "
         f"{num(max(r.infidelidad_max_mejor_frft_alpha_omega_t, 0))} & {num(max(r.infidelidad_max_mejor_frft_cualquier_alpha, 0))} & "
         f"{num(r.infidelidad_max_schrodinger_fd)} \\\\" for r in r9.itertuples()]
guardar("t09_anarmonico", "\n".join(filas))
e9 = pd.read_csv(RES / "exp09_oscilador_anarmonico" / "espectro.csv")
filas = []
for n in range(6):
    fila = [str(n)]
    for lam in (0.001, 0.01, 0.1):
        r = e9[(e9["lambda"] == lam) & (e9.n == n)].iloc[0]
        fila += [fijo(r.E_exacta_base, 6), fijo(r.E_perturbativa_1er_orden, 6)]
    filas.append(" & ".join(fila) + r" \\")
guardar("t09b_espectro", "\n".join(filas))

# Clasificación
cl = pd.read_csv(RES / "clasificacion.csv")
filas = [f"{r.sistema} & {r.categoria} & {num(r.infidelidad_max_FrFT)} & {num(r.infidelidad_max_control_FD)} \\\\"
         for r in cl.itertuples()]
guardar("t10_clasificacion", "\n".join(filas).replace("λ", r"$\lambda$").replace("²", "$^2$"))

# Criterios (anexo)
CRIT_TEX = {
    "Núcleo original: F_a phi_n = e^{-ina} phi_n (máx. error)":
        r"Núcleo original: $F_\alpha\varphi_n=e^{-in\alpha}\varphi_n$ (máx. error)",
    "Fase global exp(-it/2) correcta (error L2 máx.)": r"Fase global $e^{-it/2}$ correcta (error L2 máx.)",
    "2D: fase global exp(-i(wx+wy)t/2) (error L2 máx.)": r"2D: fase global $e^{-i(\omega_x+\omega_y)t/2}$ (error L2 máx.)",
    "3D: fase global exp(-3it/2) (error L2 máx.)": r"3D: fase global $e^{-3it/2}$ (error L2 máx.)",
    "Campo: fase exp(i f²t/2 - i t/2) (error L2 máx.)": r"Campo: fase $e^{if^2t/2-it/2}$ (error L2 máx.)",
    "Campo: FrFT ordinaria sigue 1 - e^{-f²(1-cos t)} (desv. máx.)":
        r"Campo: FrFT ordinaria sigue $1-e^{-f^2(1-\cos t)}$ (desv. máx.)",
    "Error FD = predicción dx²(2n²+2n+1)/32 (desv. relativa, N=512)":
        r"Error FD $=dx^2(2n^2+2n+1)/32$ (desv. relativa, $N=512$)",
}
res = json.loads((RES / "resumen.json").read_text(encoding="utf-8"))
filas = []
for k, e in res["experimentos"].items():
    for c_ in e["criterios"]:
        txt = CRIT_TEX.get(c_["criterio"], c_["criterio"])
        for u, v in [("_", r"\_"), ("²", "$^2$"), ("λ", r"$\lambda$"), ("π", r"$\pi$"), ("ω", r"$\omega$"),
                     ("α", r"$\alpha$"), ("∝", r"$\propto$"), ("≤", r"$\le$"), ("|", r"$|$"),
                     ("sigma", r"$\sigma$"), ("1/sqrt2", r"$1/\sqrt2$"), ("1 - F", r"$1-F$")]:
            if c_["criterio"] not in CRIT_TEX:
                txt = txt.replace(u, v)
        signo = r"$\le$" if c_["tipo"] == "<=" else r"$\ge$"
        filas.append(f"{k} & {txt} & {num(c_['valor'])} & {signo} {num(c_['umbral'], 0)} & "
                     f"{'sí' if c_['cumple'] else 'NO'} \\\\")
guardar("t11_criterios", "\n".join(filas))
guardar("entorno", f"Python {res['entorno']['python']}, NumPy {res['entorno']['numpy']}, "
                   f"SciPy {res['entorno']['scipy']}, pandas {res['entorno']['pandas']} y "
                   f"Matplotlib {res['entorno']['matplotlib']}; tiempo total {str(res['segundos_totales']).replace('.', ',')}~s")
print("tablas generadas en", OUT)
