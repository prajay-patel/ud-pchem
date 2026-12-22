"""
rotational_spectra.py: course script for Notebook 10, "Rotational Spectra from Molecular Structures".
Loaded in the notebook with:  %run rotational_spectra.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import re as _re
import pandas as pd
from ase import Atoms
from ase.data import covalent_radii
from ase.data.colors import jmol_colors

H_PLANCK = 6.62607015e-34   # J s
C_CM = 2.99792458e10        # speed of light in cm/s
KB = 1.380649e-23           # J/K
AMU = 1.66053906660e-27     # kg

# Isotope masses (amu)
M_H, M_D, M_C, M_N, M_O, M_CL35 = 1.00783, 2.01410, 12.0, 14.00307, 15.99491, 34.96885


def _linear(symbols, bonds, masses):
    """A linear molecule along x with the given bond lengths (Å) and isotope masses (amu)."""
    x = np.concatenate([[0.0], np.cumsum(bonds)])
    return Atoms(symbols, positions=[[xi, 0, 0] for xi in x], masses=masses)


# Equilibrium bond lengths. The practice molecules differ from the ones in HW 6 and HW 7.
MOLECULES = {"HCl": _linear(["H", "Cl"], [1.2746], [M_H, M_CL35]),
             "CO": _linear(["C", "O"], [1.1283], [M_C, M_O]),
             "HCN": _linear(["H", "C", "N"], [1.0655, 1.1532], [M_H, M_C, M_N]),
             "N2": _linear(["N", "N"], [1.0977], [M_N, M_N]),
             "CO2": _linear(["O", "C", "O"], [1.1600, 1.1600], [M_O, M_C, M_O])}
_REF = {**{k: m.copy() for k, m in MOLECULES.items()}, "DCl": _linear(["H", "Cl"], [1.2746], [M_D, M_CL35])}
_POLAR = {"HCl": True, "DCl": True, "CO": True, "HCN": True, "N2": False, "CO2": False}
_SPIN = {"N2": (2, 1), "CO2": (1, 0)}      # nuclear spin weights for even and odd J


def _I(mol):
    m, x = mol.get_masses() * AMU, mol.positions[:, 0] * 1e-10
    return (m * (x - (m * x).sum() / m.sum()) ** 2).sum()


def _B(mol):
    return H_PLANCK / (8 * np.pi**2 * C_CM * _I(mol))


def view3d(mol):
    """ASE's interactive 3D viewer, with the molecule centered and the camera moved back so that all of it shows."""
    from ase.visualize import view
    mol = mol.copy()
    mol.positions -= (mol.positions.min(axis=0) + mol.positions.max(axis=0)) / 2
    viewer = view(mol, viewer="x3d")
    distance = 2 * np.ptp(mol.positions[:, 0]) + 5
    viewer.data = _re.sub(r'<viewpoint position="[^"]*"', f'<viewpoint position="0 0 {distance:.2f}"', viewer.data)
    return viewer


def show_molecule(mol):
    """Picture of a linear molecule with its bond lengths and center of mass."""
    x, y0 = mol.positions[:, 0], 0.0
    z = mol.get_atomic_numbers()
    fig, ax = plt.subplots(figsize=(7, 2.8))
    ax.plot(x, 0 * x, color="0.6", lw=9, zorder=1)
    for xi, zi, s, m in zip(x, z, mol.get_chemical_symbols(), mol.get_masses()):
        r = 0.42 * covalent_radii[zi]
        ax.add_patch(plt.Circle((xi, y0), r, fc=jmol_colors[zi], ec="k", zorder=2))
        ax.text(xi, -0.68, f"{s}\n{m:.3f} amu", ha="center", va="center", fontsize=11)
    for a, b in zip(x[:-1], x[1:]):
        ax.text((a + b) / 2, 0.52, f"{b - a:.4f} Å", ha="center", fontsize=12)
    com = mol.get_center_of_mass()[0]
    ax.plot([com], [y0], "x", color="tab:red", ms=11, mew=3, zorder=5, label="center of mass")
    ax.set_xlim(x.min() - 0.7, x.max() + 0.7); ax.set_ylim(-0.95, 1.15)
    ax.set_aspect("equal"); ax.axis("off"); ax.legend(loc="upper right", frameon=False)
    plt.show()


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_ref = _REF["HCl"]
check_value("bond length r (m)", r, 1.2746e-10, hint="get_distance gives Å. Multiply by 1e-10.")
check_value("reduced mass mu (kg)", mu, 1.00783 * 34.96885 / (1.00783 + 34.96885) * AMU, rtol=2e-3, hint="Convert amu to kg with AMU.")
check_value("moment of inertia I (kg m²)", I, _I(_ref), rtol=3e-3)
check_value("B in GHz", B_GHz, _B(_ref) * C_CM / 1e9, rtol=3e-3, hint="h/(8π²I) is in Hz.")
check_value("B in cm⁻¹", B_cm, _B(_ref), rtol=3e-3, hint="Divide B in Hz by the speed of light in cm/s (C_CM).")
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
if abs(DCl.get_masses()[0] - M_D) > 0.01:
    print("[To do] DCl: the H atom doesn't have the mass of deuterium yet." if abs(DCl.get_masses()[0] - M_H) < 0.01
          else "[Not yet] DCl: check the first mass. Deuterium is 2.0141 amu.")
elif abs(DCl.get_masses()[1] - M_CL35) > 0.01:
    print("[Not yet] DCl: the second mass should still be 34.969 amu.")
else:
    print("[OK] DCl: masses are set.")
check_function("moment_of_inertia", moment_of_inertia, _I, [_REF["CO"], _REF["HCN"], _REF["CO2"]], rtol=1e-4,
               hint="x_cm = Σ m x / Σ m, then I = Σ m (x - x_cm)².")
check_value("the B column", ... if any(v is ... for v in TABLE["B (cm^-1)"]) else TABLE["B (cm^-1)"],
            [_B(_REF[k]) for k in TABLE.index], rtol=2e-3, hint="B in cm⁻¹ is h/(8π²cI) with c in cm/s. Check that DCl is set too.")
_mw = list(TABLE["absorbs"])
if any(v is ... for v in _mw):
    print("[To do] the absorbs column: not done yet.")
else:
    check_property("the absorbs column", [bool(v) for v in _mw] == [_POLAR[k] for k in TABLE.index],
                   "the absorbs column: correct!", "the absorbs column: which molecules have a permanent dipole moment?")
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_function("raman_shift", raman_shift, lambda J, B: B * (4 * J + 6), [(0, 1.931), (1, 1.931), (7, 10.0)],
               hint="ΔJ = +2, so subtract the energy of level J from the energy of level J + 2.")
if len(ax.collections) + len(ax.lines) < 2:
    print("[To do] your plot: draw both sets of lines, absorption and Raman.")
else:
    check_plot(ax, lines=0)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- explore_spectra() ----
_TEX = {"HCl": "H$^{35}$Cl", "DCl": "D$^{35}$Cl", "CO": "CO", "HCN": "HCN", "N2": "N$_2$", "CO2": "CO$_2$"}
_CODE_explore_spectra = r'''
def _explore_spectra_plot(molecule="HCl", T=300, same_axis=True):
    B, J = _B(_REF[molecule]), np.arange(0, 120)
    even, odd = _SPIN.get(molecule, (1, 1))
    pop = np.where(J % 2 == 0, even, odd) * (2 * J + 1) * np.exp(-H_PLANCK * C_CM * B * J * (J + 1) / (KB * T))
    pop = pop / pop.max()
    show = pop > 2e-3
    mw, ram = 2 * B * (J + 1), B * (4 * J + 6)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 6.5), sharex=True)
    if _POLAR[molecule]:
        ax1.vlines(mw[show], 0, pop[show], color="tab:blue", lw=2)
    else:
        ax1.text(0.5, 0.5, "no permanent dipole moment, so no absorption", transform=ax1.transAxes, ha="center", fontsize=14)
    ax2.vlines(ram[show], 0, pop[show], color="tab:red", lw=2)
    for a, lab in ((ax1, "absorption"), (ax2, "Raman (Stokes)")):
        a.set_ylim(0, 1.15); a.set_ylabel("intensity"); plot_note(a, lab, loc="upper right")
    ax2.set_xlim(0, 400 if same_axis else 1.05 * ram[show].max())
    ax2.set_xlabel("line position or Raman shift (cm$^{-1}$)")
    plot_note(ax1, f"{_TEX[molecule]}: $B$ = {B:.3f} cm$^{{-1}}$, $T$ = {T} K", loc="upper center")
    plt.tight_layout(); plt.show()

interact(_explore_spectra_plot, molecule=Dropdown(options=list(_TEX), value="HCl"),
         T=IntSlider(value=300, min=20, max=1000, step=20, description="T (K)"),
         same_axis=Checkbox(value=True, description="fixed 0 to 400 cm⁻¹ axis"));
'''

def explore_spectra():
    _run_in_notebook(_CODE_explore_spectra)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
_mu = 1.00783 * 18.99840 / (1.00783 + 18.99840) * AMU
check_value("B for HF (cm⁻¹)", B_HF, 41.11 / 2, rtol=3e-3, hint="Which transition gives the first line, and how many B is it?")
check_value("bond length of HF (Å)", r_HF, np.sqrt(H_PLANCK / (8 * np.pi**2 * C_CM * _mu * 41.11 / 2)) * 1e10, rtol=3e-3,
            hint="Go backwards: B gives I, then r = sqrt(I/μ). Convert m to Å.")
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["10"] = [
    quiz_number("The first absorption line (J = 0 → 1) of ¹²C³²S is at 48.991 GHz. What is its rotational constant B, in cm⁻¹?"),
    quiz_number("The first two lines in the rotational Raman spectrum of ¹H¹²⁷I are at 38.55 and 64.24 cm⁻¹. What is the bond length, in Å? The masses are 1.0078 and 126.904 amu."),
    quiz_number("The linear molecules ³⁵Cl¹²C¹⁴N and ³⁷Cl¹²C¹⁴N (Cl–C≡N) have B = 5970.84 MHz and 5847.26 MHz. Edit a copy of the two-isotopologue code to find the C–Cl bond length, in Å. The masses are 34.969 (³⁵Cl), 36.966 (³⁷Cl), 12.000 (¹²C) and 14.003 (¹⁴N) amu."),
    quiz_choice("Which change moves the tallest line of an absorption spectrum to higher wavenumber but leaves the spacing between the lines the same?",
                "Heating the gas", "Cooling the gas", "Replacing H with D", "Stretching the bond"),
]
