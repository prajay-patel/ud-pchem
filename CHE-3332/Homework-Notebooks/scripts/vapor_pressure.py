"""
vapor_pressure.py: course script for Notebook 04b, "Vapor Pressure and the Enthalpy of Vaporization".
Loaded in the notebook with:  %run vapor_pressure.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
from scipy import stats

R_GAS = 8.314462618         # J mol^-1 K^-1

# Vapor pressure of liquid ethanol (from the Antoine equation, rounded like lab data)
_Tc = np.array([20., 25., 30., 35., 40., 45.])
VP = pd.DataFrame({"T (°C)": _Tc, "P (Torr)": np.round(10 ** (8.20417 - 1642.89 / (230.300 + _Tc)), 2)})
PLACES = pd.DataFrame({"P (atm)": [1.000, 0.830, 0.770, 0.640, 0.330]},
                      index=["sea level", "Denver", "Mexico City", "La Paz", "Mount Everest"])


def _boil(T1, P1, P2, dH):
    return 1 / (1 / T1 - R_GAS * np.log(P2 / P1) / dH)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("boiling_T", boiling_T, _boil, [(373.15, 1.0, 0.830, 40.65e3), (350.0, 100.0, 300.0, 30e3)],
               rtol=1e-5, hint="Solve the Clausius-Clapeyron equation for 1/T2 first.")
check_column(PLACES, "boiling T (°C)", _boil(373.15, 1.0, PLACES["P (atm)"], 40.65e3) - 273.15, hint="Convert K to °C.")
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_vapor_pressure() ----
_CODE_explore_vapor_pressure = r'''
def _explore_vapor_pressure_plot(dH=40):
    T = np.linspace(280, 380, 200)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    for d, style, color, name in ((40, "--", "0.6", "starting value"), (dH, "-", "C0", "your value")):
        lnP = -d * 1e3 / R_GAS * (1 / T - 1 / 373.15)
        ax1.plot(T, np.exp(lnP), style, color=color, lw=2.5, label=name)
        ax2.plot(1 / T, lnP, style, color=color, lw=2.5, label=name)
    ax1.set_xlabel("T (K)"); ax1.set_ylabel("P (atm)"); ax2.set_xlabel("1/T (K$^{-1}$)"); ax2.set_ylabel("ln(P / atm)")
    ax2.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))
    ax1.legend(loc="upper left"); ax2.legend(loc="upper right"); plt.tight_layout(); plt.show()

interact(_explore_vapor_pressure_plot, dH=IntSlider(value=40, min=20, max=80, step=5, description="ΔH (kJ/mol)"));
'''

def explore_vapor_pressure():
    _run_in_notebook(_CODE_explore_vapor_pressure)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_x, _y = 1 / (VP["T (°C)"] + 273.15), np.log(VP["P (Torr)"])
_r = stats.linregress(_x, _y)
check_column(VP, "1/T", _x, hint="T must be in kelvin.")
check_column(VP, "ln P", _y)
check_value("dH (J/mol)", dH, -R_GAS * _r.slope, rtol=2e-3, hint="The slope is -ΔH/R.")
check_value("dH_95 (J/mol)", dH_95, R_GAS * _r.stderr * stats.t.ppf(0.975, 4), rtol=0.01, hint="Multiply the 95% interval of the slope by R.")
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["04b"] = [
    quiz_number("Use your fit from Exercise 2.1 to predict the vapor pressure of ethanol at 50 °C, in Torr."),
    quiz_number("At what pressure does water boil at 110.0 °C, in atm? Use ΔH = 40.65 kJ/mol and the normal boiling point, 373.15 K."),
    quiz_choice("You repeat a ln P against 1/T fit with the pressures in kPa instead of Torr. What changes?",
                "Only the slope", "Only the intercept", "Both", "Neither"),
    quiz_choice("A fit to 5 points gives a slope with a standard error of 0.50. How large is the 95% confidence interval, as ± a value?",
                "0.50", "1.0", "1.6", "2.5"),
]
