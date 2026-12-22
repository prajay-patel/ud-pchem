"""
vibrational_spectra.py: course script for Notebook 09, "Vibrational Spectroscopy".
Loaded in the notebook with:  %run vibrational_spectra.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd

H = 6.62607015e-34       # J s
C_CM = 2.99792458e10     # speed of light, cm/s
KB = 1.380649e-23        # J/K
AMU = 1.66053906660e-27  # kg

BONDS = pd.DataFrame({"molecule": ["N2", "CO", "NO", "O2", "F2"], "bond order": [3, 3, 2.5, 2, 1],
                      "m1 (amu)": [14.0031, 12.0000, 14.0031, 15.9949, 18.9984], "m2 (amu)": [14.0031, 15.9949, 15.9949, 15.9949, 18.9984],
                      "wavenumber (cm⁻¹)": [2329.9, 2143.3, 1876.0, 1556.4, 893.9]})


def lorentzian(x, center, fwhm):
    """Lorentzian line with a height of 1. fwhm is the full width at half maximum."""
    return 1 / (1 + (2 * (x - center) / fwhm) ** 2)


def _mu(m1, m2):
    return m1 * m2 / (m1 + m2) * AMU


def _k(nu, mu):
    return mu * (2 * np.pi * C_CM * nu) ** 2


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("reduced_mass", reduced_mass, _mu, [(1.0078, 34.9689), (12.0, 15.9949)], atol=0, hint="Multiply by AMU to get kg.")
check_function("force_constant", force_constant, _k, [(2000.0, 1e-26), (500.0, 5e-26)], hint="Solve the wavenumber equation for k.")
_m = _mu(BONDS["m1 (amu)"], BONDS["m2 (amu)"])
check_column(BONDS, "mu (kg)", _m)
check_column(BONDS, "k (N/m)", _k(BONDS["wavenumber (cm⁻¹)"], _m))
check_plot(ax, lines=1)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
_r = _mu(12.0, 15.9949) / _mu(13.00335, 15.9949)
check_value("nu_13CO (cm⁻¹)", nu_13CO, 2143.3 * np.sqrt(_r), rtol=5e-4, hint="k stays the same, so only the reduced mass changes.")
check_function("excited_ratio", excited_ratio, lambda nu, T: np.exp(-H * C_CM * nu / (KB * T)), [(2143.3, 1000.0), (200.0, 300.0)], atol=0)
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_morse() ----
_CODE_explore_morse = r'''
def _explore_morse_plot(xe=0.018):
    nu_e = 2990.0
    De = nu_e / (4 * xe)
    v = np.arange(int(1 / (2 * xe) - 0.5) + 1)
    G = nu_e * (v + 0.5) - nu_e * xe * (v + 0.5) ** 2
    r = np.linspace(-1.0, 5.5, 800)
    V = De * (1 - np.exp(-r)) ** 2
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5))
    ax1.plot(r, V / 1e3, "k", lw=2.5)
    for g in G:
        inside = r[V <= g]
        ax1.plot([inside.min(), inside.max()], [g / 1e3] * 2, color="C0", lw=1.5)
    ax1.axhline(De / 1e3, color="C3", ls="--")
    for x, low, name, c in ((4.0, G[0], "$D_0$", "C2"), (4.8, 0, "$D_e$", "C3")):
        ax1.annotate("", xy=(x, low / 1e3), xytext=(x, De / 1e3), arrowprops=dict(arrowstyle="<->", color=c, lw=2))
        ax1.text(x + 0.08, De / 2e3, name, color=c, fontsize=15)
    ax1.set_ylim(0, 1.12 * De / 1e3); ax1.set_xlabel("bond stretch (arbitrary units)"); ax1.set_ylabel("energy (1000 cm$^{-1}$)")
    gaps = np.array([G[n] - G[0] for n in (1, 2, 3)])
    ax2.bar([1, 2, 3], gaps, width=0.5, label="this oscillator")
    ax2.plot([0.6, 3.4], [0.6 * gaps[0], 3.4 * gaps[0]], "k--", label="exact multiples of the first")
    for n, g in zip((1, 2, 3), gaps):
        ax2.text(n, g / 2, f"{g / gaps[0]:.2f}×", ha="center", color="white", fontsize=13)
    ax2.set_xticks([1, 2, 3], ["0 → 1", "0 → 2", "0 → 3"]); ax2.set_ylabel("wavenumber (cm$^{-1}$)"); ax2.legend(loc="upper left")
    plt.tight_layout(); plt.show()

interact(_explore_morse_plot, xe=FloatSlider(value=0.018, min=0.005, max=0.05, step=0.001, readout_format=".3f", description="xₑ"));
'''

def explore_morse():
    _run_in_notebook(_CODE_explore_morse)


# ---- explore_hcl() ----
_CODE_explore_hcl = r'''
def _explore_hcl_plot(T=300, width=2.0):
    B0, B1 = 10.4398, 10.1365                          # cm^-1
    x = np.linspace(2550, 3150, 6000)
    fig, ax = plt.subplots(figsize=(13, 5))
    for label, nu0, share, color in (("H$^{35}$Cl", 2885.98, 0.758, "C0"), ("H$^{37}$Cl", 2883.87, 0.242, "C1")):
        J = np.arange(0, 30)
        pop = (2 * J + 1) * np.exp(-H * C_CM * B0 * J * (J + 1) / (KB * T)); pop /= pop.sum()
        up = nu0 + B1 * (J + 1) * (J + 2) - B0 * J * (J + 1)
        down = nu0 + B1 * (J - 1) * J - B0 * J * (J + 1)
        y = sum(share * p * lorentzian(x, c, width) for p, c in zip(np.concatenate([pop, pop[1:]]), np.concatenate([up, down[1:]])))
        ax.plot(x, y, color=color, label=label)
    ax.axvline(2885.98, color="0.5", ls=":", label="vibration only")
    ax.set_xlabel("wavenumber (cm$^{-1}$)"); ax.set_ylabel("absorbance (arbitrary)"); ax.legend(loc="upper right")
    plt.show()

interact(_explore_hcl_plot, T=IntSlider(value=300, min=20, max=1000, step=20, description="T (K)"),
         width=FloatSlider(value=2.0, min=0.5, max=40, step=0.5, description="width (cm⁻¹)"));
'''

def explore_hcl():
    _run_in_notebook(_CODE_explore_hcl)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["09"] = [
    quiz_number("The fundamental of ³⁵Cl₂ is at 554.4 cm⁻¹ (³⁵Cl = 34.9689 amu). What is its force constant, in N/m?"),
    quiz_number("Predict the fundamental of ¹²C¹⁸O in cm⁻¹ from the ¹²C¹⁶O value, 2143.3 cm⁻¹ (¹⁸O = 17.9992 amu)."),
    quiz_number("A vibration has a wavenumber of 800 cm⁻¹. What is the ratio of molecules in v = 1 to v = 0 at 1000 K?"),
    quiz_choice("The 0 → 2 overtone of a real molecule appears at less than twice the wavenumber of the fundamental. Why?",
                "The levels get closer together as v increases", "The bond gets stiffer as v increases", "The reduced mass changes", "The molecule rotates"),
]
