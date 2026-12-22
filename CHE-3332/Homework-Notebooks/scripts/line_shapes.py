"""
line_shapes.py: course script for Notebook 09b, "Line Shapes and Perturbation Theory".
Loaded in the notebook with:  %run line_shapes.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
from scipy.linalg import eigh_tridiagonal
from scipy.special import voigt_profile

H = 6.62607015e-34       # J s
C_CM = 2.99792458e10     # speed of light, cm/s
KB = 1.380649e-23        # J/K
AMU = 1.66053906660e-27  # kg

C_M = 2.99792458e8       # speed of light, m/s
LINES = pd.DataFrame({"line": ["CO rotation", "CO vibration", "Na atom, yellow"], "frequency (Hz)": [1.1527e11, 6.4254e13, 5.0885e14],
                      "mass (amu)": [28.0, 28.0, 22.99], "lifetime (s)": [5.0e-9, 5.0e-9, 1.62e-8]})


def _lor(x, x0, fwhm):
    return 1 / (1 + (2 * (x - x0) / fwhm) ** 2)


def _gau(x, x0, fwhm):
    return np.exp(-4 * np.log(2) * ((x - x0) / fwhm) ** 2)


def _dop(nu0, m, T):
    return 2 * nu0 / C_M * np.sqrt(2 * KB * T * np.log(2) / (m * AMU))


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_t = [(1.0, 0.0, 2.0), (3.0, 1.0, 0.7), (0.2, 0.0, 1.0)]
check_function("gaussian", gaussian, _gau, _t)
check_function("lorentzian", lorentzian, _lor, _t)
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
check_function("doppler_fwhm", doppler_fwhm, _dop, [(1e14, 28.0, 300.0), (5e14, 40.0, 1000.0)], hint="Convert the mass to kg with AMU.")
check_function("lifetime_fwhm", lifetime_fwhm, lambda t: 1 / (2 * np.pi * t), [(1e-9,), (1e-12,)])
_d, _l = _dop(LINES["frequency (Hz)"], LINES["mass (amu)"], 300), 1 / (2 * np.pi * LINES["lifetime (s)"])
check_column(LINES, "Doppler (MHz)", _d / 1e6, hint="1 MHz is 1e6 Hz.")
check_column(LINES, "lifetime (MHz)", _l / 1e6)
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_linewidth() ----
_CODE_explore_linewidth = r'''
def _explore_linewidth_plot(line="CO vibration", T=300, P=1.0):
    row = LINES.set_index("line").loc[line]
    fD, fL = _dop(row["frequency (Hz)"], row["mass (amu)"], T) / 1e6, 6.0 * P       # MHz; about 6 MHz per Torr (FWHM)
    span = 3 * max(fD, fL)
    x = np.linspace(-span, span, 3001)
    v = voigt_profile(x, fD / 2.3548, fL / 2)
    fig, ax = plt.subplots(figsize=(10, 5.5))
    ax.plot(x, _gau(x, 0, fD), "--", lw=2, label=f"Doppler only: {fD:.3g} MHz")
    ax.plot(x, _lor(x, 0, fL), "--", lw=2, label=f"collisions only: {fL:.3g} MHz")
    ax.plot(x, v / v.max(), "k", lw=2.5, label="both")
    ax.set_xlabel("distance from the line center (MHz)"); ax.set_ylabel("relative intensity"); ax.set_ylim(0, 1.35); ax.legend(loc="upper left")
    plt.show()

interact(_explore_linewidth_plot, line=Dropdown(options=["CO rotation", "CO vibration"], value="CO vibration"),
         T=IntSlider(value=300, min=20, max=1500, step=20, description="T (K)"),
         P=Dropdown(options=[0.01, 0.05, 0.2, 1, 5, 25, 100, 760], value=1, description="P (Torr)"));
'''

def explore_linewidth():
    _run_in_notebook(_CODE_explore_linewidth)


def E0_exact(gamma, L=8.0, n=2000):
    """Ground-state energy of -1/2 d²/dx² + 1/2 x² + gamma x⁴ on a grid (ħ = μ = k = 1)."""
    x = np.linspace(-L, L, n)
    dx = x[1] - x[0]
    return eigh_tridiagonal(1 / dx**2 + 0.5 * x**2 + gamma * x**4, np.full(n - 1, -0.5 / dx**2), select="i", select_range=(0, 0))[0][0]


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_slope = (E0_exact(1e-4) - E0_exact(0.0)) / 1e-4
check_function("E0_first_order", E0_first_order, lambda g: E0_exact(0.0) + _slope * g, [(0.01,), (0.1,)], rtol=2e-3,
               hint="With no quartic term the energy is 1/2. The correction is proportional to gamma.")
_g = compare["gamma"]
check_column(compare, "exact", [E0_exact(g) for g in _g])
check_column(compare, "first order", [E0_exact(0.0) + _slope * g for g in _g], rtol=3e-3)
_e = np.array([E0_exact(g) for g in _g])
check_column(compare, "error (%)", 100 * (0.5 * np.round(2 * E0_exact(0.0), 3) + np.round(_slope, 2) * _g - _e) / _e, rtol=0.05, atol=0.05,
             hint="100 * (first order - exact) / exact")
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["09b"] = [
    quiz_number("An excited state lives for 5.0 ps. What is the lifetime width (FWHM) of its line, in GHz (1 GHz = 10⁹ Hz)?"),
    quiz_number("An argon atom (39.95 amu) emits at 4.00e14 Hz. What is the Doppler width (FWHM) at 600 K, in MHz?"),
    quiz_choice("A Gaussian and a Lorentzian line have the same height and the same FWHM. Which is more intense far from the center?",
                "The Gaussian", "The Lorentzian", "They are equal", "It depends on the frequency"),
    quiz_choice("A gas is at a pressure where collisions control the width of its lines. The pressure is doubled at the same temperature. What happens to the width?",
                "It halves", "It stays the same", "It increases by √2", "It doubles"),
]
