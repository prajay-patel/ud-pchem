"""
t2b_adiabats_and_carnot.py: course script for Notebook T2b, "Adiabats and the Carnot Cycle".
Loaded in the notebook with:  %run t2b_adiabats_and_carnot.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd

R = 8.314462618         # J mol^-1 K^-1


def _w_rev(n, T, V1, V2):
    return -n * R * T * np.log(V2 / V1)


def _T_ad(T1, V1, V2, CvR):
    return T1 * (V1 / V2) ** (1 / CvR)


def _corners(Th, Tc, V1=1.0, V2=3.0, CvR=1.5):
    return V1, V2, V2 * (Th / Tc) ** CvR, V1 * (Th / Tc) ** CvR


def carnot_table(Th=600.0, Tc=300.0):
    """The four steps of a Carnot cycle for 1 mol of a monatomic gas."""
    V = _corners(Th, Tc)
    return pd.DataFrame({"kind": ["isothermal", "adiabatic", "isothermal", "adiabatic"], "V1 (L)": [V[0], V[1], V[2], V[3]], "V2 (L)": [V[1], V[2], V[3], V[0]],
                         "T1 (K)": [Th, Th, Tc, Tc], "T2 (K)": [Th, Tc, Tc, Th]}, index=[1, 2, 3, 4])


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("T_adiabatic", T_adiabatic, _T_ad, [(300.0, 1.0, 3.0, 1.5), (500.0, 4.0, 1.0, 2.5)], hint="The exponent is 1/CvR.")
_V = path["V (L)"]
_Ta = _T_ad(300.0, 1.0, _V, 1.5)
check_column(path, "T adiabatic", _Ta)
check_column(path, "P adiabatic", R * _Ta / (_V * 1e-3) / 1e5, hint="P = nRT/V with V in m³ gives Pa. Divide by 1e5 to get bar.")
check_column(path, "P isothermal", R * 300.0 / (_V * 1e-3) / 1e5)
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_paths() ----
_CODE_explore_paths = r'''
_GASES = {"monatomic (Ar)": 1.5, "diatomic (N2)": 2.5, "nonlinear (CH4)": 3.25}

def _explore_paths_plot(gas="monatomic (Ar)", V2=3.0):
    CvR, V = _GASES[gas], np.linspace(1, V2, 300)
    Ta = _T_ad(300.0, 1.0, V, CvR)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    for y, c, name in ((np.full_like(V, 300.0), "k", "isothermal"), (Ta, "C0", "adiabatic")):
        P = R * y / (V * 1e-3) / 1e5
        ax1.plot(V, P, color=c, lw=2.5, label=name); ax1.fill_between(V, P, color=c, alpha=0.12)
        ax2.plot(V, y, color=c, lw=2.5, label=name)
    ax1.set_ylabel("P (bar)"); ax2.set_ylabel("T (K)"); ax1.set_ylim(0, 26); ax2.set_ylim(0, 330)
    for ax in (ax1, ax2):
        ax.set_xlabel("V (L)"); ax.legend(loc="lower left")
    plot_note(ax1, f"$C_{{V,m}}$ = {CvR:g} R\nisothermal: w = {_w_rev(1, 300, 1, V2):.0f} J\nadiabatic: w = {CvR * R * (Ta[-1] - 300):.0f} J")
    plt.tight_layout(); plt.show()

interact(_explore_paths_plot, gas=Dropdown(options=list(_GASES), value="monatomic (Ar)"), V2=FloatSlider(value=3.0, min=1.2, max=6, step=0.2, description="V2 (L)"));
'''

def explore_paths():
    _run_in_notebook(_CODE_explore_paths)


# ---- explore_carnot() ----
_CODE_explore_carnot = r'''
def _explore_carnot_plot(Th=600, Tc=300):
    V1, V2, V3, V4 = _corners(Th, Tc)
    bar = lambda T, V: R * T / (V * 1e-3) / 1e5
    legs = [(np.linspace(V1, V2, 80), lambda V: Th + 0 * V, "C3", "1 isothermal, hot"), (np.linspace(V2, V3, 80), lambda V: _T_ad(Th, V2, V, 1.5), "C1", "2 adiabatic"),
            (np.linspace(V3, V4, 80), lambda V: Tc + 0 * V, "C0", "3 isothermal, cold"), (np.linspace(V4, V1, 80), lambda V: _T_ad(Tc, V4, V, 1.5), "C2", "4 adiabatic")]
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for V, T, c, name in legs:
        ax.loglog(V, bar(T(V), V), color=c, lw=3, label=name)
    ax.set_xlabel("V (L)"); ax.set_ylabel("P (bar)"); ax.legend(loc="lower left")
    plot_note(ax, f"heat in: {R * Th * np.log(3):.0f} J\nwork out: {R * (Th - Tc) * np.log(3):.0f} J"); plt.show()

interact(_explore_carnot_plot, Th=IntSlider(value=600, min=350, max=1200, step=50, description="hot (K)"), Tc=IntSlider(value=300, min=100, max=340, step=20, description="cold (K)"));
'''

def explore_carnot():
    _run_in_notebook(_CODE_explore_carnot)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_c = carnot_table()
_iso = _c["kind"] == "isothermal"
_w = np.where(_iso, _w_rev(1.0, _c["T1 (K)"], _c["V1 (L)"], _c["V2 (L)"]), 1.5 * R * (_c["T2 (K)"] - _c["T1 (K)"]))
_dU = 1.5 * R * (_c["T2 (K)"] - _c["T1 (K)"])
check_column(cycle, "dU (J)", _dU, atol=1e-6)
check_column(cycle, "w (J)", _w, hint="Use w = -nRT ln(V2/V1) where the step is isothermal and w = dU where it is adiabatic.")
check_column(cycle, "q (J)", _dU - _w, atol=1e-6, hint="First law: dU = q + w.")
check_value("efficiency", efficiency, 0.5, hint="Divide the work done BY the gas in the whole cycle by the heat taken in during step 1.")
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["T2b"] = [
    quiz_number("One mole of N2 (Cv = 2.5 R) at 400 K expands reversibly and adiabatically from 2.00 L to 5.00 L. What is its final temperature, in K?"),
    quiz_number("What is w for that expansion, in J? Include the sign."),
    quiz_number("A Carnot engine works between 850 K and 310 K. It takes in 5.00 kJ of heat at the higher temperature in each cycle. How much work does it do per cycle, in kJ? Give a positive number."),
    quiz_choice("Why does an ideal gas cool in a reversible adiabatic expansion?", "Heat leaves the gas", "The gas uses its internal energy to do work",
                "Its molecules attract each other", "Its entropy decreases"),
]
