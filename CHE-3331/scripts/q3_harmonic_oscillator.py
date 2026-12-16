"""
q3_harmonic_oscillator.py: course script for the notebook "The Quantum Harmonic Oscillator".
Loaded in the notebook with:  %run q3_harmonic_oscillator.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

from math import factorial
from scipy.special import eval_hermite
from scipy.integrate import quad
import pandas as pd
c_cm = 2.99792458e10     # speed of light in cm/s
amu = 1.66053907e-27     # kg

def _psi_v(v, q):
    N = 1 / np.sqrt(2**v * factorial(v) * np.sqrt(np.pi))
    return N * eval_hermite(v, q) * np.exp(-q**2 / 2)

def _P_outside(v):
    qt = np.sqrt(2 * v + 1)
    inside = quad(lambda q: _psi_v(v, q) ** 2, -qt, qt, limit=200)[0]
    return 1 - inside

def _wavenumber(k, m1, m2):
    mu = m1 * m2 / (m1 + m2) * amu
    return np.sqrt(k / mu) / (2 * np.pi * c_cm)


# ---- explore_qho() ----
_CODE_explore_qho = r'''
def _explore_qho_plot(vmax=5, probability=False):
    q = np.linspace(-5, 5, 600)
    fig, ax = plt.subplots(figsize=(9, 8))
    ax.plot(q, q**2 / 2, "k", lw=2)
    for v in range(vmax + 1):
        E = v + 0.5
        y = _psi_v(v, q) ** 2 if probability else _psi_v(v, q)
        ax.plot(q, 0.7 * y + E, lw=2)
        ax.axhline(E, color="gray", lw=0.5, ls=":")
        qt = np.sqrt(2 * v + 1)
        ax.plot([-qt, qt], [E, E], "o", color="gray", ms=4)
        ax.text(5.1, E, f"$v$ = {v}", va="center", fontsize=12)
    ax.set_ylim(0, vmax + 2.3); ax.set_xlabel(r"$q$"); ax.set_ylabel(r"$E$ (units of $\hbar\omega$)")
    plot_note(ax, r"$|\psi_v(q)|^2$" if probability else r"$\psi_v(q)$", loc="upper center")
    plt.show()

interact(_explore_qho_plot, vmax=IntSlider(value=5, min=0, max=10), probability=Checkbox(value=False, description="show |ψ|²"));
'''

def explore_qho():
    _run_in_notebook(_CODE_explore_qho)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("psi_v", psi_v, _psi_v, [(0, 0.3), (3, -1.2), (6, 2.0)], rtol=1e-6)
check_value("normalization of ψ4", norm4, 1.0, rtol=1e-6)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
if not (P_out is ...):
    plt.figure(figsize=(8, 6)); plt.plot(vs, P_out, "o-")
    plt.xlabel(r"$v$"); plt.ylabel(r"$P$(outside turning points)"); plt.show()
check_value("P_outside for v = 0..10", P_out, [_P_outside(v) for v in vs], rtol=1e-4)
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_classical() ----
_CODE_explore_classical = r'''
def _explore_classical_plot(v=0):
    qt = np.sqrt(2 * v + 1)
    q = np.linspace(-qt - 2, qt + 2, 2000)
    qc = np.linspace(-qt * 0.999, qt * 0.999, 1000)
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(q, _psi_v(v, q) ** 2, lw=1.8, label=rf"quantum $|\psi_{{{v}}}|^2$")
    ax.plot(qc, 1 / (np.pi * np.sqrt(qt**2 - qc**2)), "k--", lw=2, label="classical")
    ax.axvspan(q[0], -qt, color="red", alpha=0.08); ax.axvspan(qt, q[-1], color="red", alpha=0.08)
    ax.set_ylim(0, 0.8); ax.set_xlabel(r"$q$"); ax.set_ylabel("probability density")
    plot_note(ax, "shaded =\nclassically\nforbidden", loc="upper left"); ax.legend(loc="upper right")
    plt.show()

interact(_explore_classical_plot, v=IntSlider(value=0, min=0, max=30));
'''

def explore_classical():
    _run_in_notebook(_CODE_explore_classical)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
display(mols.round(3))
check_function("wavenumber", wavenumber, _wavenumber, [(516, 1.008, 34.969), (1902, 12.0, 15.995)], rtol=1e-5)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)
