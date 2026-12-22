"""
q6b_penetration_and_spectrum.py: course script for Notebook Q6b, "Penetration and the Hydrogen Spectrum".
Loaded in the notebook with:  %run q6b_penetration_and_spectrum.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
import scipy.special as spe
from scipy.integrate import cumulative_trapezoid, trapezoid
from math import factorial

R_H = 109677.58          # Rydberg constant for hydrogen (cm^-1)

# Vacuum wavelengths (nm) of four lines from one series of the hydrogen spectrum
LINES = pd.DataFrame({"wavelength (nm)": [1875.63, 1282.17, 1094.12, 1005.22]})


def R_nl(r, n, l):
    """Hydrogen radial function, r in units of a0."""
    coeff = np.sqrt((2.0 / n) ** 3 * factorial(n - l - 1) / (2.0 * n * factorial(n + l)))
    return coeff * np.exp(-r / n) * (2.0 * r / n) ** l * spe.assoc_laguerre(2.0 * r / n, n - l - 1, 2 * l + 1)


def _P_inside(n, l, r0):
    r = np.linspace(0, r0, 20001)
    return trapezoid(r**2 * R_nl(r, n, l)**2, r)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("P_inside", P_inside, _P_inside, [(1, 0, 1.0), (4, 1, 3.0)], rtol=2e-3, hint="Integrate r**2 * R_nl(r, n, l)**2 from 0 to r0.")
check_column(shell3, "P within 1 a0", [_P_inside(3, l, 1.0) for l in range(3)], rtol=5e-3)
check_column(shell3, "P within 0.5 a0", [_P_inside(3, l, 0.5) for l in range(3)], rtol=5e-3)
check_plot(ax, lines=3)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_shielding() ----
_CODE_explore_shielding = r'''
def _explore_shielding_plot(core=1.7, r0=1.0):
    r = np.linspace(0, 14, 3000)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.fill_between(r, 4 * core**3 * r**2 * np.exp(-2 * core * r) * 0.3, color="gray", alpha=0.3, label="1s core (scaled)")
    note = f"electron inside {r0:.1f} a0:"
    for l, name in [(0, "2s"), (1, "2p")]:
        d = r**2 * R_nl(r, 2, l)**2
        ax.plot(r, d, lw=2.5, label=name)
        ax.fill_between(r, d, where=r <= r0, alpha=0.4, color=f"C{l}")
        note += f"\n{name}: {100 * _P_inside(2, l, r0):.1f}%"
    ax.axvline(r0, color="k", ls=":")
    ax.set_xlabel("r (a$_0$)"); ax.set_ylabel("$r^2R^2$"); ax.legend(loc="upper right")
    plot_note(ax, note, loc="center right"); plt.show()

interact(_explore_shielding_plot, core=fixed(1.7), r0=FloatSlider(value=1.0, min=0.2, max=6.0, step=0.2, description="r (a0)"));
'''

def explore_shielding():
    _run_in_notebook(_CODE_explore_shielding)


# ---- explore_series() ----
_CODE_explore_series = r'''
def _explore_series_plot(n_lower=1):
    n = np.arange(n_lower + 1, n_lower + 14)
    lam = 1e7 / (R_H * (1 / n_lower**2 - 1 / n**2))
    fig, ax = plt.subplots(figsize=(11, 3.8))
    ax.vlines(LINES["wavelength (nm)"], 0.55, 1.0, color="k", lw=3)
    ax.vlines(lam, 0.0, 0.45, color="C3", lw=2)
    ax.set_xlim(80, 9000); ax.set_ylim(0, 1.6); ax.set_xscale("log"); ax.set_yticks([]); ax.set_xlabel("wavelength (nm)")
    plot_note(ax, f"black: measured lines\nred: predicted for lower level n = {n_lower}", loc="upper left", fontsize=12)
    plt.show()

interact(_explore_series_plot, n_lower=IntSlider(value=1, min=1, max=5, description="lower n"));
'''

def explore_series():
    _run_in_notebook(_CODE_explore_series)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_x = 1 / np.array([4, 5, 6, 7])**2
_y = 1e7 / LINES["wavelength (nm)"]
_s, _b = np.polyfit(_x, _y, 1)
check_column(LINES, "upper n", [4, 5, 6, 7], hint="The upper levels start one above the lower level. The longest wavelength is the smallest jump.")
check_column(LINES, "1/lambda (cm⁻¹)", _y, hint="1 cm = 1e7 nm.")
check_value("slope", slope, _s, rtol=2e-3)
check_value("limit_nm", limit_nm, 1e7 / _b, rtol=2e-3, hint="At the limit, 1/n² is zero, so 1/wavelength is the intercept.")
check_value("ionization_eV", ionization_eV, 1239.84 * _b / 1e7, rtol=2e-3, hint="It is the energy of a photon at the series limit.")
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["Q6b"] = [
    quiz_number("What is the probability of finding a 2s electron of hydrogen within 1.50 a0 of the nucleus? Give a decimal between 0 and 1."),
    quiz_number("What is the wavelength, in nm, of the light emitted when hydrogen goes from n = 7 to n = 4?"),
    quiz_choice("In a many-electron atom, why is 3s lower in energy than 3p?", "3s has fewer nodes", "3p holds more electrons",
                "3s is larger on average", "A 3s electron spends more time close to the nucleus, where it is less shielded"),
    quiz_choice("What does the short-wavelength limit of a spectral series tell you?", "The size of the atom",
                "The energy needed to remove the electron from the lower level", "The number of nodes in the upper level", "The mass of the nucleus"),
]
