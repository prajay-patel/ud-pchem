"""
perturbation_theory_and_mp2.py: course script for Notebook 11, "Perturbation Theory: From Oscillators to MP2".
Loaded in the notebook with:  %run perturbation_theory_and_mp2.py
Students do not need to read or edit this file.

Parts 1 and 2 use oscillator units (hbar = mu = k = 1), so energies are in units of hbar*omega.
Part 3 uses Psi4 and atomic units (hartree).
"""
from math import factorial, pi, sqrt

from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
from scipy.linalg import eigh_tridiagonal
from scipy.special import eval_hermite

_X = np.linspace(-5, 5, 1001)          # the grid used in Parts 1 and 2


def psi(n, x):
    """Normalized harmonic-oscillator wavefunction number n, in oscillator units."""
    return eval_hermite(n, x) * np.exp(-x**2 / 2) / sqrt(2.0**n * factorial(n) * sqrt(pi))


def _solve(dV, x=_X):
    """Exact (numerical) ground state of the harmonic oscillator plus dV: energy and wavefunction."""
    dx = x[1] - x[0]
    diag = 1 / dx**2 + 0.5 * x**2 + dV
    E, c = eigh_tridiagonal(diag, np.full(x.size - 1, -0.5 / dx**2), select="i", select_range=(0, 0))
    wave = c[:, 0] / sqrt(dx)
    return E[0], wave * np.sign(wave.sum())


def exact_E0(dV):
    """Exact (numerical) ground-state energy when dV, an array on the grid x, is added to the oscillator."""
    return _solve(np.asarray(dV, dtype=float))[0]


def _integral(y):
    return float(np.sum((y[1:] + y[:-1]) / 2) * (_X[1] - _X[0]))


def _coupling_ref(n, dV):
    return _integral(psi(n, _X) * dV * psi(0, _X))


def _column(table, name):
    """A table column, or ... if the student hasn't filled it in."""
    return ... if name not in table or any(v is ... for v in table[name]) else table[name]


# ---- explore_perturbation() ----
_SHAPES = {"bump: b exp(-x²)": lambda x: np.exp(-x**2), "cubic: 0.04 b x³": lambda x: 0.04 * x**3}


def _explore_perturbation_plot(shape="bump: b exp(-x²)", b=0.5):
    dV = b * _SHAPES[shape](_X)
    E, wave = _solve(dV)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    ax1.plot(_X, 0.5 * _X**2, "--", color="0.6", lw=2, label="harmonic")
    ax1.plot(_X, 0.5 * _X**2 + dV, "k-", lw=2.5, label="modified")
    ax1.axhline(0.5, color="0.6", ls=":", label="$E_0$ harmonic")
    ax1.axhline(E, color="tab:red", lw=2, label="$E_0$ modified (exact)")
    ax1.set_ylim(-0.3, 4); ax1.set_xlim(-3.5, 3.5)
    ax1.set_xlabel("x"); ax1.set_ylabel(r"energy ($\hbar\omega$)"); ax1.legend(loc="upper center")
    ax2.plot(_X, psi(0, _X)**2, "--", color="0.6", lw=2, label="harmonic")
    ax2.plot(_X, wave**2, color="tab:red", lw=2.5, label="modified (exact)")
    ax2.set_xlim(-3.5, 3.5); ax2.set_ylim(0, 0.72)
    ax2.set_xlabel("x"); ax2.set_ylabel(r"$|\psi_0|^2$"); ax2.legend(loc="upper right")
    plt.tight_layout(); plt.show()


def explore_perturbation():
    interact(_explore_perturbation_plot, shape=Dropdown(options=list(_SHAPES), value="bump: b exp(-x²)", description="shape"),
             b=FloatSlider(value=0.5, min=0, max=2, step=0.1, description="strength b", continuous_update=False))


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_x = np.linspace(-5, 5, 1001)
check_value("first_order", first_order(np.exp(-_x**2)), 1 / np.sqrt(2),
            hint="Integrate psi0**2 times dV over x with trapezoid(y, x).")
_b = np.arange(0, 2.01, 0.25)
_first = 0.5 + _b / np.sqrt(2)
_exact = np.array([exact_E0(_bi * np.exp(-_x**2)) for _bi in _b])
check_value('the "first order" column', _column(bump, "first order"), _first,
            hint="Start from the unperturbed energy, 0.5, and add the first-order correction for each b.")
check_value('the "error (%)" column', _column(bump, "error (%)"), 100 * (_first - _exact) / _exact, rtol=0.01, atol=2e-3,
            hint="Use 100 * (first order - exact) / exact.")
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_x = np.linspace(-5, 5, 1001)
_cub = 0.08 * _x**3
check_value("E1", E1, 0.0, atol=1e-6, hint="Call your first_order function with the new dV.")
_ref = np.array([_coupling_ref(_n, _cub) for _n in range(1, 7)])
_mine = _column(mix, "coupling")
check_value('the "coupling" column', _mine if _mine is ... else np.abs(np.asarray(_mine, dtype=float)), np.abs(_ref), atol=1e-6,
            hint="Integrate psi(n, x) * dV * psi0 over x.")
check_value('the "gap" column', _column(mix, "gap"), -np.arange(1, 7), hint="E0 - En with En = n + 1/2. It should be negative.")
check_value('the "contribution" column', _column(mix, "contribution"), _ref**2 / -np.arange(1, 7), atol=1e-6,
            hint="Square the coupling, then divide by the gap.")
check_value("E2", E2, np.sum(_ref**2 / -np.arange(1, 7)), hint="Add up the contribution column with .sum().")
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ------------------------------------------------------------------ Part 3: MP2 with Psi4
def double_excitations(wfn):
    """Table of the double excitations of a two-electron molecule, from a Psi4 Hartree-Fock wavefunction.

    Each row moves both electrons from the occupied orbital into empty orbitals a and b.
    coupling is the repulsion integral (ia|ib) in hartree; e_a and e_b are the orbital energies.
    """
    import psi4
    C_occ, C_vir = wfn.Ca_subset("AO", "OCC"), wfn.Ca_subset("AO", "VIR")
    if C_occ.shape[1] != 1:
        raise ValueError("double_excitations only works for two-electron molecules such as H2.")
    integrals = np.asarray(psi4.core.MintsHelper(wfn.basisset()).mo_eri(C_occ, C_vir, C_occ, C_vir))[0, :, 0, :]
    e_vir = np.asarray(wfn.epsilon_a_subset("AO", "VIR"))
    first = 2                                       # orbital 1 is the occupied one
    rows = [{"a": a + first, "b": b + first, "coupling": integrals[a, b], "e_a": e_vir[a], "e_b": e_vir[b]}
            for a in range(e_vir.size) for b in range(e_vir.size)]
    return pd.DataFrame(rows)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
_gap = 2 * e_occ - pairs["e_a"] - pairs["e_b"]
check_value('the "gap" column', _column(pairs, "gap"), _gap,
            hint="Energy of the two electrons before (2 * e_occ) minus after (e_a + e_b).")
check_value('the "contribution" column', _column(pairs, "contribution"), pairs["coupling"]**2 / _gap,
            hint="The same formula as in Part 2.")
check_value("E2_mine (compared with Psi4's MP2 correction)", E2_mine, E_MP2 - E_HF, rtol=1e-3,
            hint="Add up the contribution column with .sum().")
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- show_stretch() ----
_CURVE = {}


def _h2_curve():
    """HF, MP2 and exact (full CI) energies of H2/6-31G, plus the smallest occupied-to-empty gap."""
    if not _CURVE:
        import psi4
        distances = [0.5, 0.6, 0.7, 0.74, 0.8, 0.9, 1.0, 1.2, 1.4, 1.7, 2.0, 2.5, 3.0, 3.5, 4.0]
        rows = []
        for R in distances:
            psi4.core.clean()
            mol = psi4.geometry(f"0 1\nH\nH 1 {R}")
            psi4.set_options({"basis": "6-31g", "scf_type": "pk", "mp2_type": "conv", "reference": "rhf"})
            hf, wfn = psi4.energy("scf", molecule=mol, return_wfn=True)
            pairs = double_excitations(wfn)
            e_occ = np.asarray(wfn.epsilon_a_subset("AO", "OCC"))[0]
            mp2 = hf + (pairs["coupling"]**2 / (2 * e_occ - pairs["e_a"] - pairs["e_b"])).sum()
            rows.append({"R": R, "HF": hf, "MP2": mp2, "exact": psi4.energy("fci", molecule=mol),
                         "gap": 2 * (pairs["e_a"].min() - e_occ)})
        psi4.core.clean()
        _CURVE["table"] = pd.DataFrame(rows)
    return _CURVE["table"]


def show_stretch():
    """Plot the H2 energy curves and the smallest gap in the MP2 sum as the bond stretches."""
    t = _h2_curve()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    ax1.plot(t["R"], t["exact"], "k-", lw=2.5, label="exact (this basis set)")
    ax1.plot(t["R"], t["HF"], "--", color="tab:blue", lw=2, label="Hartree–Fock")
    ax1.plot(t["R"], t["MP2"], "-", color="tab:red", lw=2, label="MP2")
    ax1.set_xlabel("H–H distance (Å)"); ax1.set_ylabel("energy (hartree)"); ax1.legend(loc="lower right")
    ax2.plot(t["R"], t["gap"], "o-", color="tab:green")
    ax2.set_ylim(0, None)
    ax2.set_xlabel("H–H distance (Å)"); ax2.set_ylabel("size of smallest gap (hartree)")
    plt.tight_layout(); plt.show()


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["11"] = [
    quiz_choice("For which perturbation is the first-order correction to the oscillator's ground-state energy exactly zero?",
                "0.10 x²", "0.10 exp(−x²)", "0.10 x⁵", "0.10 x⁶"),
    quiz_number("Add ΔV = 0.20 x⁶ to the oscillator. What is the ground-state energy through first order (E₀ plus the first-order correction), in units of ħω?"),
    quiz_number("Add ΔV = 0.30 x to the oscillator. What is the second-order correction to the ground-state energy, in units of ħω? Include the sign."),
    quiz_choice("Four double excitations have these couplings and gaps, in hartree. Which one lowers the MP2 energy the most?",
                "coupling 0.05, gap −2.0", "coupling 0.04, gap −1.0", "coupling 0.08, gap −5.0", "coupling 0.02, gap −0.5"),
]
