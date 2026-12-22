"""
chemical_potential.py: course script for Notebook 04, "Chemical Potential and Phase Diagrams".
Loaded in the notebook with:  %run chemical_potential.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd

R_GAS = 8.314462618         # J mol^-1 K^-1

# Benzene: molar entropies (J/K/mol), transition temperatures (K) and triple point
_S = {"solid": 137.9, "liquid": 173.3, "gas": 260.5}
_TM, _TB = 278.7, 353.2
T_TP, P_TP = 278.5, 4.78e3  # K, Pa
DH_FUS, DH_VAP = 9.87e3, 33.9e3                        # J/mol (vaporization near the triple point)
_DV_FUS = 10.3e-6                                      # m^3/mol
P_melt = np.logspace(np.log10(P_TP), 8, 100)           # solid-liquid line, ready to plot
T_melt = T_TP * np.exp((P_melt - P_TP) * _DV_FUS / DH_FUS)


def _mu(T, S, T_ref, mu_ref):
    return mu_ref - S * (T - T_ref)


def _coex(T, dH):
    return P_TP * np.exp(-dH / R_GAS * (1 / T - 1 / T_TP))


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("mu_line", mu_line, _mu, [(300.0, 137.9, 278.7, 0.0), (350.0, 200.0, 300.0, -500.0)], hint="A straight line with slope -S that passes through (T_ref, mu_ref).")
_T = np.array(table["T (K)"], dtype=float)
_mb = -_S["liquid"] * (_TB - _TM)
_mus = {"solid": _mu(_T, _S["solid"], _TM, 0), "liquid": _mu(_T, _S["liquid"], _TM, 0), "gas": _mu(_T, _S["gas"], _TB, _mb)}
for _name in _mus:
    check_column(table, _name, _mus[_name], rtol=1e-3, atol=1)
if "stable" not in table or any(v is ... for v in table["stable"]):
    print("[To do] column stable: not done yet.")
else:
    check_property("column stable", list(table["stable"]) == list(pd.DataFrame(_mus).idxmin(axis=1)),
                   "you found the stable phase at every temperature.", "check which phase has the lowest chemical potential.")
check_plot(ax, lines=3)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_mu() ----
_CODE_explore_mu = r'''
def _explore_mu_plot(P_atm=1.0):
    T = np.linspace(240, 420, 6001)
    mb = -_S["liquid"] * (_TB - _TM)
    dP = (P_atm - 1) * 101325
    mus = np.vstack([_mu(T, _S["solid"], _TM, 0) + 77e-6 * dP, _mu(T, _S["liquid"], _TM, 0) + 87e-6 * dP,
                     _mu(T, _S["gas"], _TB, mb) + R_GAS * T * np.log(P_atm)])
    best = mus.argmin(axis=0)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for y, name, c in zip(mus, _S, ("C0", "C2", "C3")):
        ax.plot(T, y / 1e3, color=c, lw=2.5, label=name)
    edges = T[1:][np.diff(best) != 0]
    for e in edges:
        ax.axvline(e, color="0.4", ls=":")
    ax.set_xlabel("T (K)"); ax.set_ylabel(r"$\mu$ (kJ/mol)"); ax.set_ylim(-30, 12); ax.legend(loc="lower left")
    plot_note(ax, f"P = {P_atm:g} atm\nstable phase changes at " + " and ".join(f"{e:.0f} K" for e in edges))
    plt.show()

interact(_explore_mu_plot, P_atm=FloatSlider(value=1.0, min=0.05, max=5, step=0.05, description="P (atm)"));
'''

def explore_mu():
    _run_in_notebook(_CODE_explore_mu)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
check_function("dmu_T", dmu_T, lambda Sm, T1, T2: -Sm * (T2 - T1), [(33.15, 298.15, 348.15), (70.0, 300.0, 250.0)])
check_function("dmu_P", dmu_P, lambda Vm, P1, P2: Vm * (P2 - P1), [(1.8e-5, 1e5, 5e6), (1e-4, 2e5, 1e5)])
check_value("dmu_Cu (J/mol)", dmu_Cu, -33.15 * 50, rtol=1e-3)
check_value("dmu_water (J/mol)", dmu_water, 18.015e-3 / 997.0 * 4.9e6, rtol=3e-3, hint="Find Vm in m³/mol and use pressures in Pa.")
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_phase_diagram() ----
_CODE_explore_phase_diagram = r'''
def _explore_phase_diagram_plot(dH_vap=45, dH_fus=6, dV_fus=-1.6):
    Tt, Pt, Tc = 273.16, 611.657, 647.1
    clausius = lambda T, dH: Pt * np.exp(-dH * 1e3 / R_GAS * (1 / T - 1 / Tt))
    Ts, Tl, Pm = np.linspace(200, Tt, 200), np.linspace(Tt, Tc, 300), np.logspace(np.log10(Pt), 9, 300)
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.semilogy(Ts, clausius(Ts, dH_vap + dH_fus), lw=2.5, label="solid-gas")
    ax.semilogy(Tl, clausius(Tl, dH_vap), lw=2.5, label="liquid-gas")
    ax.semilogy(Tt * np.exp((Pm - Pt) * dV_fus * 1e-6 / (dH_fus * 1e3)), Pm, lw=2.5, label="solid-liquid")
    ax.plot(Tt, Pt, "ko", ms=9)
    ax.axhline(101325, color="0.6", ls=":", label="1 atm")
    ax.set_xlim(200, 680); ax.set_ylim(1, 1e9); ax.set_xlabel("T (K)"); ax.set_ylabel("P (Pa)"); ax.legend(loc="lower right")
    plt.show()

interact(_explore_phase_diagram_plot, dH_vap=IntSlider(value=45, min=20, max=60, description="ΔH vap"),
         dH_fus=IntSlider(value=6, min=1, max=20, description="ΔH fus"), dV_fus=FloatSlider(value=-1.6, min=-4, max=4, step=0.2, description="ΔV fus"));
'''

def explore_phase_diagram():
    _run_in_notebook(_CODE_explore_phase_diagram)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_function("P_coex", P_coex, _coex, [(300.0, 33.9e3), (260.0, 43.77e3)], hint="At T = T_TP the pressure must equal P_TP.")
check_value("dH_sub (J/mol)", dH_sub, DH_FUS + DH_VAP, hint="Melting and then boiling gets you from solid to gas.")
check_plot(ax, lines=3)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["04"] = [
    quiz_choice("Liquid and gas are in equilibrium in a one-component system. How many of T and P can you change independently without losing a phase?",
                "0", "1", "2", "3"),
    quiz_number("Silver (Sm = 42.6 J K⁻¹ mol⁻¹) is heated from 25 °C to 125 °C. How much does its chemical potential change, in J/mol? Include the sign."),
    quiz_number("Liquid mercury (M = 200.59 g/mol, density 13.53 g/mL) is compressed from 0.10 MPa to 20.0 MPa. How much does its chemical potential change, in J/mol?"),
    quiz_choice("A table has the columns solid, liquid and gas, filled with chemical potentials. What does table.idxmin(axis=1) return?",
                "The lowest chemical potential in each row", "The name of the stable phase in each row",
                "The lowest temperature", "The number of stable phases"),
]
