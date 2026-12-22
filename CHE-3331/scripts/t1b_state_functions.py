"""
t1b_state_functions.py: course script for Notebook T1b, "State Functions and the Critical Point".
Loaded in the notebook with:  %run t1b_state_functions.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
R = 0.08314   # gas constant in L·bar/(mol·K)

# van der Waals constants: a in L²·bar/mol², b in L/mol
VDW = pd.DataFrame({
    "a": [0.0346, 0.208, 1.355, 1.370, 1.382, 3.640, 5.537, 2.303, 4.225],
    "b": [0.0238, 0.01672, 0.0320, 0.0387, 0.03186, 0.04267, 0.0305, 0.0431, 0.0371],
}, index=["He", "Ne", "Ar", "N2", "O2", "CO2", "H2O", "CH4", "NH3"])


def _P_vdw(V, T, a, b):
    return R * T / (V - b) - a / V**2


A_CO2, B_CO2 = VDW.loc["CO2"]


def P_vdw(V, T, a=A_CO2, b=B_CO2):
    """van der Waals pressure (bar) of one mole. V in L, T in K. The default constants are for CO2."""
    return R * T / (V - b) - a / V**2


def _dx(f, x, y, h=1e-4):
    return (f(x + h, y) - f(x - h, y)) / (2 * h)


def _dy(f, x, y, h=1e-4):
    return (f(x, y + h) - f(x, y - h)) / (2 * h)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_fs = [(lambda x, y: x**2 * y, 1.5, 2.0), (lambda x, y: np.sin(x) * np.exp(y), 0.3, -0.5)]
check_function("partial_x", partial_x, _dx, _fs, rtol=1e-3, hint="Only x changes, and y stays the same.")
check_function("partial_y", partial_y, _dy, _fs, rtol=1e-3, hint="Only y changes, and x stays the same.")
check_value("dPdT", dPdT, _dy(P_vdw, 1.0, 300.0), rtol=1e-3)
check_value("dPdV", dPdV, _dx(P_vdw, 1.0, 300.0), rtol=1e-3)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
_T, _V = points["T (K)"], points["V (L)"]
check_column(points, "U left", [0.0] * len(points), atol=1e-6)
check_column(points, "U right", [0.0] * len(points), atol=1e-6)
check_column(points, "q left", [0.0] * len(points), atol=1e-6, hint="C_V doesn't depend on V.")
check_column(points, "q right", R / _V, rtol=2e-3, hint="Take the derivative of the pressure with respect to T.")
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_isotherm() ----
_CODE_explore_isotherm = r'''
def _explore_isotherm_plot(T=290):
    V = np.linspace(0.07, 0.40, 600)
    P, s = P_vdw(V, T), _dx(P_vdw, V, T, 1e-5)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    ax1.plot(V, P, lw=2.5); ax1.set_ylim(0, 160); ax1.set_ylabel("P (bar)")
    ax2.plot(V, s, lw=2.5); ax2.axhline(0, color="k", lw=0.8); ax2.set_ylim(-1500, 700); ax2.set_ylabel(r"slope, $(\partial P/\partial V)_T$ (bar/L)")
    up = s > 0
    ax1.fill_between(V, 0, 160, where=up, color="C3", alpha=0.15); ax2.fill_between(V, -1500, 700, where=up, color="C3", alpha=0.15, label="positive slope")
    ax2.legend(loc="lower right")
    for ax in (ax1, ax2):
        ax.set_xlabel("V (L)")
    plt.tight_layout(); plt.show()

interact(_explore_isotherm_plot, T=IntSlider(value=290, min=270, max=340, step=2, description="T (K)"));
'''

def explore_isotherm():
    _run_in_notebook(_CODE_explore_isotherm)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_V = np.linspace(0.08, 0.40, 3201)
check_column(search, "largest slope", [_dx(P_vdw, _V, T).max() for T in search["T (K)"]], rtol=0.02, atol=0.5, hint="Use np.max on the slopes at every volume in V.")
check_value("Tc (K)", Tc, 304.0, rtol=5e-3, hint="It is where the largest slope reaches zero.")
check_value("Vc (L)", Vc, 0.128, rtol=0.03, hint="V[np.argmax(slopes)] is the volume with the largest slope.")
check_plot(ax, lines=1)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["T1b"] = [
    quiz_number("What is the partial derivative of f(x, y) = x² sin(y) with respect to x at x = 2.0 and y = 1.0 (radians)?"),
    quiz_number("Repeat your critical point search for N2 (a = 1.370, b = 0.0387). What is its van der Waals critical temperature, in K?"),
    quiz_choice("A gas goes from state 1 to state 2 by two different paths. Which quantity must be the same for both?", "q", "w", "q + w", "None of them"),
    quiz_choice("What is true of the critical isotherm at the critical point?", "Its slope is zero and its curvature is zero", "Its slope is zero and its curvature is positive",
                "Its slope is positive", "Its pressure is zero"),
]
