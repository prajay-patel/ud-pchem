"""
q4_rings_and_rotors.py: course script for Notebook Q4, "Particles on Rings and Rigid Rotors".
Loaded in the notebook with:  %run q4_rings_and_rotors.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd

h = 6.62607015e-34       # J s
hbar = 1.054571817e-34   # J s
m_e = 9.1093837e-31      # kg
c = 2.99792458e8         # m/s
eV = 1.602176634e-19     # J
amu = 1.66053907e-27     # kg


def _E_ring(m, R):
    return m**2 * hbar**2 / (2 * m_e * (R * 1e-10)**2) / eV


def _B(m1, m2, r):
    I = m1 * m2 / (m1 + m2) * amu * (r * 1e-10)**2
    return h / (8 * np.pi**2 * c * 100 * I)


# ---- explore_ring() ----
_CODE_explore_ring = r'''
def _explore_ring_plot(m=2.0):
    phi = np.linspace(0, 2 * np.pi, 600)
    r = 1 + 0.3 * np.cos(m * phi)
    fig, ax = plt.subplots(figsize=(7, 6))
    ax.plot(np.cos(phi), np.sin(phi), "k:", lw=1)
    ax.plot(r * np.cos(phi), r * np.sin(phi), lw=2.5, color="C3")
    ax.plot([1.3, r[-1]], [0, 0], "o", color="C0", ms=8)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_ylim(-1.4, 2.1)
    ok = "The wave meets itself." if float(m).is_integer() else "The wave doesn't meet itself after one turn."
    plot_note(ax, f"$m$ = {m:g},  energy = {m**2:g} " + r"$\hbar^2/2I$" + "\n" + ok, loc="upper left")
    plt.show()

interact(_explore_ring_plot, m=FloatSlider(value=2.0, min=0, max=6, step=0.25, description="m"));
'''

def explore_ring():
    _run_in_notebook(_CODE_explore_ring)


# ---- explore_electrons() ----
_CODE_explore_electrons = r'''
def _explore_electrons_plot(electrons=6, R=2.5):
    fig, ax = plt.subplots(figsize=(8, 6.5))
    left, top = electrons, 1
    while 2 * (2 * top + 1) < electrons + 1:
        top += 1
    homo = lumo = None
    for m in range(top + 2):
        E = _E_ring(m, R)
        for k, x0 in enumerate([0.45] if m == 0 else [0.2, 0.7]):
            n = min(left, 2); left -= n
            ax.plot([x0, x0 + 0.35], [E, E], "k-", lw=3)
            ax.text(x0 + 0.175, E, {2: "↑↓", 1: "↑", 0: ""}[n], ha="center", va="center", fontsize=14, fontweight="bold", color="C3")
            if n: homo = E
            elif lumo is None: lumo = E
        ax.text(1.12, E, "m = 0" if m == 0 else f"m = ±{m}", va="center", fontsize=13)
    ax.set_xlim(0, 2.3); ax.set_xticks([]); ax.set_ylabel("energy (eV)")
    plot_note(ax, f"ring radius {R:.2f} Å\n{electrons} electrons\ngap = {lumo - homo:.2f} eV", loc="center right")
    plt.show()

interact(_explore_electrons_plot, electrons=IntSlider(value=10, min=2, max=26, step=4, description="electrons"),
         R=FloatSlider(value=2.5, min=2.0, max=6.0, step=0.5, description="R (Å)"));
'''

def explore_electrons():
    _run_in_notebook(_CODE_explore_electrons)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_R = rings["electrons"] * 1.40 / (2 * np.pi)
_m = (rings["electrons"] - 2) / 4
_gap = _E_ring(_m + 1, _R) - _E_ring(_m, _R)
check_function("E_ring", E_ring, _E_ring, [(1, 2.0), (3, 4.5)], hint="Convert the radius from Å to m, and the energy from J to eV.")
check_column(rings, "R (Å)", _R, hint="The circumference is the number of carbons times 1.40 Å.")
check_column(rings, "m HOMO", _m, hint="The m = 0 level holds 2 electrons, and every other level holds 4.")
check_column(rings, "gap (eV)", _gap)
check_column(rings, "wavelength (nm)", h * c / (_gap * eV) * 1e9)
check_plot(ax)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_function("rotational_B", rotational_B, _B, [(1.008, 34.969, 1.275), (12.0, 15.995, 1.128)], hint="Convert amu to kg, Å to m, and use c in cm/s.")
check_column(mols, "B (cm⁻¹)", _B(mols["m1 (amu)"], mols["m2 (amu)"], mols["bond length (Å)"]))
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["Q4"] = [
    quiz_number("An electron moves on a ring with a radius of 3.00 Å. What is the energy of the m = 4 level, in eV?"),
    quiz_number("What is the rotational constant B, in cm⁻¹, of ¹⁴N¹⁶O? The masses are 14.003 and 15.995 amu, and the bond length is 1.151 Å."),
    quiz_choice("Why must m be a whole number for a particle on a ring?", "The energy must be positive", "The particle has a charge", "The ring has a finite mass", "The wavefunction must have the same value after a full turn"),
    quiz_choice("A diatomic molecule's bond gets longer. What happens to the spacing of its rotational levels?", "It gets larger", "It gets smaller", "It stays the same", "The levels become evenly spaced"),
]
