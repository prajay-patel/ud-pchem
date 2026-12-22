"""
rate_laws_and_temperature.py: course script for Notebook 02b, "Rate Laws and Temperature".
Loaded in the notebook with:  %run rate_laws_and_temperature.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd

R_GAS = 8.314462618         # J mol^-1 K^-1
KB = 1.380649e-23           # J K^-1
H_PLANCK = 6.62607015e-34   # J s

# Initial-rate data for BrO3- + 5 Br- + 6 H+ -> 3 Br2 + 3 H2O (practice set; HW 3 Problem 4 uses its own data)
RATES = pd.DataFrame({"run": [1, 2, 3, 4], "BrO3 (M)": [0.10, 0.20, 0.20, 0.10], "Br (M)": [0.10, 0.10, 0.20, 0.10],
                      "H (M)": [0.10, 0.10, 0.10, 0.20],
                      "rate (M/s)": [8.0e-4, 1.62e-3, 3.17e-3, 3.25e-3]}).set_index("run")

# "Measured" rate constants for a solution-phase reaction (simulated, 2% noise)
_T = np.array([280., 290., 300., 310., 320., 330., 340.])
_k = 2.5e10 * np.exp(-62.0e3 / (R_GAS * _T)) * (1 + 0.02 * np.random.default_rng(7).standard_normal(_T.size))
ARRH = pd.DataFrame({"T (K)": _T, "k (1/s)": np.round(_k, 8)})


def _column(table, name):
    """A table column, or ... if the student hasn't filled it in."""
    return ... if name not in table or any(v is ... for v in table[name]) else table[name]


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("order", order, lambda r1, r2, c1, c2: np.log(r2 / r1) / np.log(c2 / c1),
               [(1.0, 4.0, 1.0, 2.0), (3.0, 1.0, 0.2, 0.1)])
check_value("order in BrO3-", a, 1, hint="Which two runs differ only in BrO3-?")
check_value("order in Br-", b, 1, hint="Which two runs differ only in Br-?")
check_value("order in H+", c, 2, hint="Which two runs differ only in H+?")
check_value("the k column", _column(RATES, "k"), rate / (BrO3 * Br * H**2), rtol=1e-3, hint="Solve the rate law for k.")
check_value("k_avg", k_avg, (rate / (BrO3 * Br * H**2)).mean(), rtol=5e-3)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_arrhenius() ----
_CODE_explore_arrhenius = r'''
def _explore_arrhenius_plot(Ea_kJ=50.0, log10A=12.0):
    T = np.linspace(280, 350, 200)
    lnk = np.log(10.0**log10A) - Ea_kJ * 1e3 / (R_GAS * T)
    lnk0 = np.log(10.0**12) - 50e3 / (R_GAS * T)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    ax1.plot(T, np.exp(lnk - lnk[0]), lw=2.5)
    ax1.set_xlabel("T (K)"); ax1.set_ylabel("k relative to 280 K")
    ax2.plot(1 / T, lnk0, "--", color="0.6", lw=2, label="starting values")
    ax2.plot(1 / T, lnk, lw=2.5, label="your values")
    ax2.set_xlabel("1/T (K$^{-1}$)"); ax2.set_ylabel("ln(k / s$^{-1}$)"); ax2.legend(loc="best")
    ax2.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))
    plot_note(ax1, f"$E_a$ = {Ea_kJ:.0f} kJ/mol\n$A$ = $10^{{{log10A:g}}}$ s$^{{-1}}$", loc="upper left")
    plt.tight_layout(); plt.show()

interact(_explore_arrhenius_plot, Ea_kJ=FloatSlider(value=50, min=20, max=120, step=10),
         log10A=FloatSlider(value=12, min=8, max=16, step=1));
'''

def explore_arrhenius():
    _run_in_notebook(_CODE_explore_arrhenius)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_value("the 1/T column", _column(ARRH, "1/T"), 1 / ARRH["T (K)"])
check_value("the ln k column", _column(ARRH, "ln k"), np.log(ARRH["k (1/s)"]))
check_value("Ea (J/mol)", Ea, 62.0e3, rtol=0.03, hint="The slope is -Ea/R. Check the sign and the units.")
check_value("A (1/s)", A, 2.5e10, rtol=0.6, hint="The intercept is ln A.")
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
check_value("ΔH‡ (J/mol)", dH, 62.0e3 - R_GAS * 310, rtol=0.03, hint="The slope is -ΔH‡/R.")
check_value("ΔS‡ (J/mol/K)", dS, R_GAS * np.log(2.5e10 * H_PLANCK / (np.e * KB * 310)), atol=6, rtol=0,
            hint="Subtract ln(kB/h) from the intercept, then multiply by R.")
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["02b"] = [
    quiz_choice("Doubling one concentration makes the initial rate 8 times larger, with everything else fixed. What is the order in that reactant?",
                "2", "3", "4", "8"),
    quiz_number("Use your fitted Ea and A from Exercise 2.1 to predict k at 350 K, in s⁻¹."),
    quiz_number("Another reaction has k = 1.25e-4, 3.75e-4, 1.05e-3 and 2.77e-3 s⁻¹ at 300, 310, 320 and 330 K. Fit these data to find Ea, in kJ/mol."),
    quiz_choice("Which line draws measured points as separate circles that will be named in the legend?",
                "ax.plot(x, y, 'o', label='data')", "ax.plot(x, y, '-', label='data')", "ax.plot(x, y, 'o')", "ax.legend(x, y, 'data')"),
]
