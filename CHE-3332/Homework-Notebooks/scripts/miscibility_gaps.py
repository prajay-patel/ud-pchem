"""
miscibility_gaps.py: course script for Notebook 06, "Mixing and Miscibility Gaps".
Loaded in the notebook with:  %run miscibility_gaps.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
from scipy.optimize import brentq

R_GAS = 8.314462618         # J mol^-1 K^-1


def _dG(x, T, Omega):
    return R_GAS * T * (x * np.log(x) + (1 - x) * np.log(1 - x)) + Omega * x * (1 - x)


def _binodal_T(x, Omega):
    return Omega * (2 * x - 1) / (R_GAS * np.log(x / (1 - x)))


def phase_x(T, Omega):
    """Composition (x_B) of the A-rich phase at temperature T, below the critical temperature."""
    return brentq(lambda x: _binodal_T(x, Omega) - T, 1e-12, 0.5 - 1e-6)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("dG_mix", dG_mix, _dG, [(0.5, 300.0, 0.0), (0.2, 800.0, 20e3), (0.9, 1500.0, -10e3)], hint="Use np.log and keep everything in J/mol.")
check_plot(ax, lines=3)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_dG() ----
_CODE_explore_dG = r'''
def _explore_dG_plot(T=900, Omega_kJ=20):
    Om, x = Omega_kJ * 1e3, np.linspace(1e-4, 1 - 1e-4, 1000)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(x, _dG(x, T, Om) / 1e3, lw=2.5, label=r"$\Delta G_{mix}$")
    note = "one phase"
    if Om > 2 * R_GAS * T * 1.0001:
        xa = phase_x(T, Om)
        ax.plot([xa, 1 - xa], [_dG(xa, T, Om) / 1e3] * 2, "C3-o", lw=2, ms=9, label="two phases (common tangent)")
        xs = 0.5 - 0.5 * np.sqrt(1 - 2 * R_GAS * T / Om)
        ax.axvspan(xs, 1 - xs, color="C1", alpha=0.15, label="unstable (spinodal)")
        note = f"splits into x = {xa:.2f} and {1 - xa:.2f}"
    ax.set_xlabel("$x_B$"); ax.set_ylabel(r"$\Delta G_{mix}$ (kJ/mol)"); ax.legend(loc="lower center")
    plot_note(ax, note, loc="upper center"); plt.show()

interact(_explore_dG_plot, T=IntSlider(value=900, min=300, max=2000, step=50, description="T (K)"),
         Omega_kJ=IntSlider(value=20, min=-20, max=40, step=5, description="Ω (kJ/mol)"));
'''

def explore_dG():
    _run_in_notebook(_CODE_explore_dG)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_xa = np.array([phase_x(T, 20e3) for T in table["T (K)"]])
check_value("Tc (K)", Tc, 20e3 / (2 * R_GAS), rtol=2e-3)
check_column(table, "x A-rich", _xa, rtol=5e-3)
check_column(table, "x B-rich", 1 - _xa, rtol=5e-3, hint="The gap is symmetric around x = 0.5.")
check_column(table, "fraction B-rich", (0.30 - _xa) / (1 - 2 * _xa), rtol=1e-2, hint="Use the lever rule with the overall composition 0.30.")
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- explore_unmixing() ----
def _cahn_hilliard(x_mean, N=96, dt=0.1, snapshots=(0, 100, 400, 2000)):
    """Cahn-Hilliard equation for phi = 2x - 1 (semi-implicit spectral method)."""
    phi = (2 * x_mean - 1) + 0.05 * np.random.default_rng(1).standard_normal((N, N))
    k = 2 * np.pi * np.fft.fftfreq(N)
    k2 = k[:, None] ** 2 + k[None, :] ** 2
    out = {}
    for n in range(max(snapshots) + 1):
        if n in snapshots:
            out[n] = (phi + 1) / 2
        phi = np.real(np.fft.ifft2((np.fft.fft2(phi) - dt * k2 * np.fft.fft2(phi**3 - phi)) / (1 + dt * k2**2)))
    return out

_CODE_explore_unmixing = r'''
def _explore_unmixing_plot(x_mean=0.50):
    frames = _cahn_hilliard(x_mean)
    fig, axes = plt.subplots(1, 4, figsize=(15, 4.2))
    for a, (n, field) in zip(axes, frames.items()):
        im = a.imshow(field, cmap="cividis", vmin=0, vmax=1); a.set_xticks([]); a.set_yticks([]); a.set_xlabel(f"time step {n}")
    fig.colorbar(im, ax=axes, shrink=0.8, label="local $x_B$"); plt.show()

interact(_explore_unmixing_plot, x_mean=Dropdown(options=[0.50, 0.30, 0.15], value=0.50, description="x_B"));
'''

def explore_unmixing():
    _run_in_notebook(_CODE_explore_unmixing)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["06"] = [
    quiz_number("What is ΔG_mix for x_B = 0.25, T = 1000 K and Ω = 12 kJ/mol, in J/mol? Include the sign."),
    quiz_number("What is the critical temperature for Ω = 15 kJ/mol, in K?"),
    quiz_number("An alloy with an overall x_B = 0.25 splits into phases with x_B = 0.11 and 0.89. What fraction of the atoms is in the B-rich phase?"),
    quiz_choice("An alloy lies inside the miscibility gap but outside the spinodal. What must happen before it separates?",
                "Nothing, it separates at once", "A large enough nucleus must form", "It must be heated above Tc", "It can never separate"),
]
