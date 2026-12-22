"""
q8b_secular_equations.py: course script for Notebook Q8b, "Secular Equations and Molecular Shape".
Loaded in the notebook with:  %run q8b_secular_equations.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
from scipy.linalg import eigh, eigvalsh


def two_level_diagram(E_A, E_B, energies, coeffs, labels=("H 1s", "atom X")):
    """Draw a two-atom MO diagram: atomic levels on the sides, MOs in the middle."""
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot([0, 1], [E_A, E_A], "C0-", lw=3); ax.text(0.5, E_A + 0.3, labels[0], ha="center", fontsize=13)
    ax.plot([4, 5], [E_B, E_B], "C3-", lw=3); ax.text(4.5, E_B - 0.3, labels[1], ha="center", va="top", fontsize=13)
    for E, c, name in zip(energies, coeffs.T, ["bonding", "antibonding"]):
        ax.plot([2, 3], [E, E], "k-", lw=3)
        ax.plot([1, 2], [E_A, E], "k:", lw=1); ax.plot([3, 4], [E, E_B], "k:", lw=1)
        above = name == "antibonding"
        ax.text(2.5, E + (0.25 if above else -0.3), f"{name}: {E:.2f} eV",
                ha="center", va="bottom" if above else "top", fontsize=11)
    ax.text(2.5, energies[0], "↑↓", ha="center", va="center", fontsize=14, fontweight="bold")
    ax.set_xticks([]); ax.set_ylabel("energy (eV)"); ax.set_xlim(-0.3, 5.3)
    lo, hi = min(E_A, E_B, *energies), max(E_A, E_B, *energies)
    ax.set_ylim(lo - 2.2, hi + 2.0)
    plt.show()

def beta_of_r(r, beta0=-3.0, r0=0.87, k=3.0):
    """Resonance (hopping) integral in eV that decays with H–H distance r (Å)."""
    return beta0 * np.exp(-k * (r - r0))

def h3_hamiltonian(angle_deg, r=0.87, alpha=-13.6):
    """3x3 Hückel matrix for H–H–H with two bonds of length r and angle H1–H2–H3 (degrees)."""
    r13 = 2 * r * np.sin(np.radians(angle_deg) / 2)
    b, b13 = beta_of_r(r), beta_of_r(r13)
    return np.array([[alpha, b, b13], [b, alpha, b], [b13, b, alpha]])


def _secular(E1, E2, beta, S):
    e, v = eigh(np.array([[E1, beta], [beta, E2]]), np.array([[1.0, S], [S, 1.0]]))
    return e, v


def _hydrides():
    rows = []
    for E2, S in zip(HYDRIDES["E of X (eV)"], HYDRIDES["S"]):
        e, v = _secular(-13.6, E2, 1.75 * S * (-13.6 + E2) / 2, S)
        rows.append([e[0], e[1], 100 * v[0, 0]**2 / (v[:, 0] @ v[:, 0])])
    return np.array(rows).T


# Valence orbital energies in the style of extended Hückel theory
HYDRIDES = pd.DataFrame({"E of X (eV)": [-5.4, -12.7, -14.2], "S": [0.35, 0.30, 0.30]}, index=["LiH", "HI", "HCl"])


def _orbital(X, Z, z0, kind):
    g = np.exp(-np.sqrt(X**2 + (Z - z0)**2))
    return {"s": g, "pz": (Z - z0) * g, "px": X * g}[kind]


# ---- explore_secular() ----
_CODE_explore_secular = r'''
def _explore_secular_plot(E_X=-13.5, beta=-7.5, S=0.3):
    e, v = _secular(-13.6, E_X, beta, S)
    v = v * np.sign(v[1, :])
    two_level_diagram(-13.6, E_X, e, v)
    print(f"bonding level lowered by {min(-13.6, E_X) - e[0]:.2f} eV, antibonding level raised by {e[1] - max(-13.6, E_X):.2f} eV")
    print(f"the bonding orbital is {100 * v[0, 0]**2 / (v[:, 0] @ v[:, 0]):.0f}% on H")

interact(_explore_secular_plot, E_X=FloatSlider(value=-13.5, min=-22, max=-5, step=0.5, description="E of X"),
         beta=FloatSlider(value=-7.5, min=-12, max=0, step=0.5, description="β"), S=FloatSlider(value=0.3, min=0, max=0.5, step=0.05, description="S"));
'''

def explore_secular():
    _run_in_notebook(_CODE_explore_secular)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_f = lambda E1, E2, beta, S: _secular(E1, E2, beta, S)[0]
check_function("solve", lambda *a: ... if solve(*a) is ... else solve(*a)[0], _f, [(-13.6, -10.0, -4.0, 0.0), (-13.6, -8.0, -5.0, 0.25)], hint="The two matrices go into eigh(H, S_matrix).")
_eb, _ea, _pH = _hydrides()
check_column(HYDRIDES, "E bonding", _eb)
check_column(HYDRIDES, "E antibonding", _ea)
check_column(HYDRIDES, "% on H", _pH, rtol=5e-3, hint="v[0, 0] is the coefficient of H in the bonding orbital, and v[1, 0] is the coefficient of X.")
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_overlap() ----
_CODE_explore_overlap = r'''
def _explore_overlap_plot(left="s", right="pz", distance=3.0):
    x, z = np.linspace(-5, 5, 201), np.linspace(-7, 7, 281)
    X, Z = np.meshgrid(x, z, indexing="ij")
    prod = _orbital(X, Z, -distance / 2, left) * _orbital(X, Z, distance / 2, right)
    S = prod.sum() * (x[1] - x[0]) * (z[1] - z[0])
    m = np.abs(prod).max()
    fig, ax = plt.subplots(figsize=(9, 6.5))
    ax.contourf(z, x, prod, levels=np.linspace(-m, m, 41), cmap="RdBu_r")
    ax.plot([-distance / 2, distance / 2], [0, 0], "ko", ms=8)
    ax.set_aspect("equal"); ax.set_xlabel("z, along the bond (a$_0$)"); ax.set_ylabel("x (a$_0$)")
    plot_note(ax, "red + blue " + ("cancel: the overlap is zero" if abs(S) < 1e-9 else "don't cancel: there is overlap"), loc="upper left")
    plt.show()

interact(_explore_overlap_plot, left=Dropdown(options=["s", "pz", "px"], value="s", description="left atom"), right=Dropdown(options=["s", "pz", "px"], value="pz", description="right atom"),
         distance=FloatSlider(value=3.0, min=1.0, max=6.0, step=0.5, description="distance"));
'''

def explore_overlap():
    _run_in_notebook(_CODE_explore_overlap)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_E = np.array([eigvalsh(h3_hamiltonian(a)) for a in walsh["angle"]])
check_column(walsh, "MO 1", _E[:, 0], hint="eigvalsh returns the three energies from low to high.")
check_column(walsh, "MO 2", _E[:, 1])
check_column(walsh, "MO 3", _E[:, 2])
check_column(walsh, "2 electrons", 2 * _E[:, 0], hint="Two electrons fill the lowest orbital.")
check_column(walsh, "4 electrons", 2 * _E[:, 0] + 2 * _E[:, 1])
check_plot(ax, lines=3)
check_value("best_angle_2", best_angle_2, walsh["angle"][np.argmin(2 * _E[:, 0])])
check_value("best_angle_4", best_angle_4, walsh["angle"][np.argmin(2 * _E[:, 0] + 2 * _E[:, 1])])
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["Q8b"] = [
    quiz_number("Two orbitals at −11.0 eV and −14.0 eV have β = −4.00 eV and S = 0.200. What is the energy of the bonding orbital, in eV? Include the sign."),
    quiz_number("What percentage of that bonding orbital is on the atom at −14.0 eV? Use the same formula as in the exercise."),
    quiz_choice("Which pair of orbitals has no overlap when the atoms lie on the z axis?", "s and s", "s and p_z", "s and p_x", "p_z and p_z"),
    quiz_choice("Two atoms form a bonding orbital. The orbital energies of the atoms are very different. Where are its electrons mostly found?",
                "On the atom with the higher orbital energy", "On the atom with the lower orbital energy", "Shared equally", "Outside the molecule"),
]
