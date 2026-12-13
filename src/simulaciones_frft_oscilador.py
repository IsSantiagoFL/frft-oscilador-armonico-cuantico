"""Simulaciones base del proyecto FrFT–oscilador armónico cuántico.

Unidades adimensionales: hbar = m = omega = 1.
"""

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.special import eval_hermite, gammaln
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh, expm_multiply

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "resultados"
OUT.mkdir(exist_ok=True)


def ho_phi(n, x):
    lognorm = -0.25*np.log(np.pi) - 0.5*(n*np.log(2) + gammaln(n+1))
    return np.exp(lognorm) * eval_hermite(n, x) * np.exp(-x*x/2)


def normalize(psi, dx):
    return psi / np.sqrt(np.sum(np.abs(psi)**2) * dx)


def build_hamiltonian(N=512, L=8.0):
    dx = 2*L/(N+1)
    x = -L + dx*np.arange(1, N+1)
    main = np.full(N, 1/dx**2) + 0.5*x**2
    off = np.full(N-1, -0.5/dx**2)
    H = diags([off, main, off], [-1, 0, 1], format="csr")
    return x, dx, H


def frft_kernel_apply(psi, x, alpha):
    s, c = np.sin(alpha), np.cos(alpha)
    if abs(s) < 1e-10:
        return psi.copy()
    cot, csc = c/s, 1/s
    pref = np.sqrt((1 - 1j*cot)/(2*np.pi))
    u = x[:, None]
    xx = x[None, :]
    K = pref * np.exp(0.5j*((u*u + xx*xx)*cot - 2*u*xx*csc))
    return K @ psi * (x[1]-x[0])


def fidelity(a, b, dx):
    na = np.sqrt(np.sum(np.abs(a)**2)*dx)
    nb = np.sqrt(np.sum(np.abs(b)**2)*dx)
    return abs(np.vdot(a, b)*dx/(na*nb))**2


def exact_superposition(x, t, ns, coeffs=None):
    if coeffs is None:
        coeffs = np.ones(len(ns), dtype=complex)/np.sqrt(len(ns))
    psi = np.zeros_like(x, dtype=complex)
    for c, n in zip(coeffs, ns):
        psi += c*ho_phi(n, x)*np.exp(-1j*(n+0.5)*t)
    return psi


def run():
    x, dx, H = build_hamiltonian()

    vals, _ = eigsh(H, k=6, which="SM")
    ns = np.arange(6)
    exact = ns + 0.5
    spectrum = pd.DataFrame({
        "n": ns,
        "E_exacta": exact,
        "E_numerica": vals,
        "error_relativo": np.abs(vals-exact)/exact,
    })
    spectrum.to_csv(OUT / "espectro.csv", index=False)

    psi0 = normalize((ho_phi(0, x)+ho_phi(1, x))/np.sqrt(2), dx)
    t = np.pi/3
    ref = normalize(exact_superposition(x, t, (0, 1), np.ones(2)/np.sqrt(2)), dx)
    frft = np.exp(-1j*t/2) * frft_kernel_apply(psi0, x, t)
    fd = expm_multiply((-1j*t)*H, psi0)

    metrics = {
        "fidelidad_frft": float(fidelity(ref, frft, dx)),
        "fidelidad_schrodinger_numerico": float(fidelity(ref, fd, dx)),
        "norma_frft": float(np.sum(np.abs(frft)**2)*dx),
        "norma_fd": float(np.sum(np.abs(fd)**2)*dx),
    }
    (OUT / "metricas.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    plt.figure(figsize=(7, 4.5))
    plt.plot(x, np.abs(ref)**2, label="Espectral")
    plt.plot(x, np.abs(fd)**2, "--", label="Schrödinger numérico")
    plt.plot(x, np.abs(frft)**2, ":", label="FrFT")
    plt.xlim(-4.5, 4.5)
    plt.xlabel("x")
    plt.ylabel(r"$|\psi(x,t)|^2$")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT / "propagacion_comparada.png", dpi=200)
    plt.close()

    print("Simulaciones base completadas.")


if __name__ == "__main__":
    run()
