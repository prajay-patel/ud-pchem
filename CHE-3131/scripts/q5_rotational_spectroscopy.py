"""
q5_rotational_spectroscopy.py: course script for the notebook "Rotational Spectroscopy of Diatomic Molecules".
Loaded in the notebook with:  %run q5_rotational_spectroscopy.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

import pandas as pd
h = 6.62607015e-34; c_cm = 2.99792458e10; kB = 1.380649e-23; amu = 1.66053907e-27
MOLS = {"H35Cl": 10.59, "CO": 1.931, "N2 (Raman only)": 1.998, "HI": 6.43, "I2 (Raman only)": 0.0374}
MOL_TEX = {"H35Cl": r"H$^{35}$Cl", "CO": "CO", "N2 (Raman only)": r"N$_2$", "HI": "HI", "I2 (Raman only)": r"I$_2$"}

def _pop(J, B, T):
    return (2 * J + 1) * np.exp(-h * c_cm * B * J * (J + 1) / (kB * T))

def _Jmax(B, T):
    return np.sqrt(kB * T / (2 * h * c_cm * B)) - 0.5

def lorentzian(x, center, width=0.3):
    return width**2 / ((x - center) ** 2 + width**2)

# "Measured" far-IR absorption lines of H35Cl (J -> J+1), with centrifugal distortion
_B0, _D = 10.4398, 5.28e-4
HCL_LINES = pd.DataFrame({"J (lower)": np.arange(10)})
HCL_LINES["line (cm⁻¹)"] = np.round(2 * _B0 * (HCL_LINES["J (lower)"] + 1) - 4 * _D * (HCL_LINES["J (lower)"] + 1) ** 3, 2)
_mu_HCl = 1.00783 * 34.96885 / (1.00783 + 34.96885) * amu


# ---- plot_energy_ladder() ----
_CODE_plot_energy_ladder = r'''
F = lambda J: J * (J + 1)
fig, ax = plt.subplots(figsize=(8, 6)); ax.axis("off")
for J in range(6):
    ax.plot([0, 1], [F(J), F(J)], "C0"); ax.text(-0.06, F(J), f"$J$ = {J}", ha="right", va="center", fontsize=13)
    if J < 5:
        ax.annotate("", (0.08 + 0.06 * J, F(J + 1)), (0.08 + 0.06 * J, F(J)), arrowprops=dict(arrowstyle="->", lw=2))
        ax.text(0.10 + 0.06 * J, (F(J) + F(J + 1)) / 2, rf"{F(J+1)-F(J)}$\tilde{{B}}$", fontsize=11)
    if J < 4:
        ax.annotate("", (0.55 + 0.1 * J, F(J + 2)), (0.55 + 0.1 * J, F(J)), arrowprops=dict(arrowstyle="->", lw=2, color="r"))
        ax.text(0.57 + 0.1 * J, (F(J) + F(J + 2)) / 2, rf"{F(J+2)-F(J)}$\tilde{{B}}$", fontsize=11, color="r")
ax.text(0.1, 32, r"microwave $\Delta J$ = +1", fontsize=14); ax.text(0.55, 32, r"Raman $\Delta J$ = +2", fontsize=14, color="r")
plt.show()
'''

def plot_energy_ladder():
    _run_in_notebook(_CODE_plot_energy_ladder)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("population", population, _pop, [(0, 10.59, 298), (3, 10.59, 298), (20, 1.931, 500)], rtol=1e-6)
print("most populated J (numerical):", J_peak, "   formula:", J_formula)
check_value("most populated J for HCl at 298 K", J_peak, 3)
check_value("Jmax formula", J_formula, _Jmax(10.59, 298), rtol=1e-4)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_spectrum() ----
_CODE_explore_spectrum = r'''
def _explore_spectrum_plot(molecule="H35Cl", T=298, kind="microwave"):
    B = MOLS[molecule]
    Js = np.arange(0, 200)
    pop = _pop(Js, B, T); pop = pop / pop.sum()
    jmax_show = int(min(199, max(10, 4 * _Jmax(B, T))))
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 8))
    ax1.bar(Js[:jmax_show], pop[:jmax_show], color="C0")
    ax1.axvline(_Jmax(B, T), color="k", ls="--", label=rf"$J_{{max}}$ = {_Jmax(B, T):.1f}")
    ax1.set_xlabel(r"$J$"); ax1.set_ylabel(r"fraction in level $J$"); ax1.legend(loc="upper right")
    plot_note(ax1, MOL_TEX[molecule] + "\n" + rf"$\tilde{{B}}$ = {B} cm$^{{-1}}$, $T$ = {T} K", loc="center right")
    if kind == "microwave":
        if "Raman only" in molecule:
            ax2.text(0.5, 0.5, "No permanent dipole → no microwave spectrum!", ha="center", transform=ax2.transAxes, fontsize=13)
        else:
            lines = 2 * B * (Js + 1)
            x = np.linspace(0, lines[jmax_show], 4000)
            ax2.plot(x, sum(p * lorentzian(x, l, 0.02 * B) for p, l in zip(pop[:jmax_show], lines[:jmax_show])), "C0")
            ax2.set_xlabel(r"wavenumber (cm$^{-1}$)")
    else:
        shifts = 4 * B * (Js + 1.5)
        xmax = shifts[jmax_show]
        x = np.linspace(-xmax, xmax, 6000)
        y = sum(p * (lorentzian(x, -s, 0.02 * B) + lorentzian(x, s, 0.02 * B)) for p, s in zip(pop[:jmax_show], shifts[:jmax_show]))
        ax2.plot(x, y, "r"); ax2.axvline(0, color="gray", lw=4, alpha=0.3)
        ax2.set_xlabel(r"Raman shift (cm$^{-1}$)")
        plot_note(ax2, "Stokes", loc="upper left"); plot_note(ax2, "anti-Stokes", loc="upper right")
    ax2.set_ylabel(r"intensity ($\propto$ population)"); ax2.set_yticks([])
    plt.tight_layout(); plt.show()

interact(_explore_spectrum_plot, molecule=Dropdown(options=list(MOLS), value="H35Cl"),
         T=IntSlider(value=298, min=10, max=1500, step=10), kind=Dropdown(options=["microwave", "Raman"], value="microwave"));
'''

def explore_spectrum():
    _run_in_notebook(_CODE_explore_spectrum)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
print("B =", B_fit, "cm⁻¹,   r =", r_fit, "Å")
_B_lin = np.polyfit(x, y, 1)[0] / 2
check_value("B (cm⁻¹)", B_fit, _B_lin, rtol=1e-3, hint="slope = 2B")
check_value("bond length (Å)", r_fit, np.sqrt(h / (8 * np.pi**2 * c_cm * _mu_HCl * _B_lin)) * 1e10, rtol=1e-3,
            hint="r = sqrt(h / (8π² c μ B)); convert m → Å with ×1e10")
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)
