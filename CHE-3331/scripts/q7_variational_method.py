"""
q7_variational_method.py: course script for Notebook Q7, "The Variational Method: From the H Atom to H₂".
Loaded in the notebook with:  %run q7_variational_method.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

from scipy.optimize import minimize_scalar
from scipy.special import erf
import pandas as pd

HARTREE_TO_KJ = 2625.4996   # kJ/mol

def _E_gauss(alpha):
    return 1.5 * alpha - 2 * np.sqrt(2 * alpha / np.pi)

def W(alpha, R, mul):
    """Variational energy (hartree, electronic only) of H2: Heitler–London wavefunction built from
    Gaussian orbitals exp(-alpha r^2) on each atom. mul = 1: singlet (bonding); mul = 3: triplet (antibonding).
    R in bohr. Adapted from Cruzeiro & Polfer (eq. 20), with the electron–electron Coulomb term
    corrected to erf(sqrt(alpha) R)/R so that H2 dissociates to two H atoms."""
    s = +1 if mul == 1 else -1
    S2 = np.exp(-alpha * R**2)                       # (overlap)^2
    one_electron = (3 * alpha - 4 * np.sqrt(2 * alpha / np.pi) - (2 / R) * erf(np.sqrt(2 * alpha) * R)
                    + s * S2 * (alpha * (3 - alpha * R**2) - (8 / R) * erf(R * np.sqrt(alpha / 2))))
    two_electron = erf(np.sqrt(alpha) * R) / R + s * S2 * 2 * np.sqrt(alpha / np.pi)
    return (one_electron + two_electron) / (1 + s * S2)

def density(x, z, alpha, R, mul):
    """One-electron probability density of H2 in the xz plane (y = 0)."""
    s = +1 if mul == 1 else -1
    return 0.5 * (2 * alpha / np.pi) ** 1.5 * np.exp(-2 * alpha * x**2) * (
        np.exp(-2 * alpha * (z - R / 2) ** 2) + s * 2 * np.exp(-2 * alpha * z**2) * np.exp(-alpha * R**2)
        + np.exp(-2 * alpha * (z + R / 2) ** 2)) / (1 + s * np.exp(-alpha * R**2))

def _alpha_min(R, mul):
    return minimize_scalar(lambda a: W(a, R, mul), bounds=(0.01, 3.0), method="bounded", options={"xatol": 1e-8}).x

_ALPHA_H = 8 / (9 * np.pi)
_E_H = _E_gauss(_ALPHA_H)

def _pes(Rs, mul=1):
    return np.array([W(_alpha_min(R, mul), R, mul) + 1 / R for R in Rs])


# ---- explore_gauss() ----
_CODE_explore_gauss = r'''
def _explore_gauss_plot(alpha=0.5):
    a = np.linspace(0.02, 1.5, 400)
    r = np.linspace(0, 5, 300)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    ax1.plot(a, _E_gauss(a), lw=2); ax1.axhline(-0.5, color="k", ls="--", label=r"exact, $-0.5\,E_h$")
    ax1.plot(alpha, _E_gauss(alpha), "ro", ms=10, label=rf"$E(\alpha$ = {alpha:.2f}) = {_E_gauss(alpha):.4f} $E_h$")
    ax1.set_xlabel(r"$\alpha$ ($a_0^{-2}$)"); ax1.set_ylabel(r"$E$ ($E_h$)"); ax1.set_ylim(-0.6, 0.6); ax1.legend(loc="upper left")
    norm_g = (2 * alpha / np.pi) ** 0.75
    ax2.plot(r, np.exp(-r) / np.sqrt(np.pi), "k", lw=2, label="exact 1s")
    ax2.plot(r, norm_g * np.exp(-alpha * r**2), "r", lw=2, label=rf"Gaussian, $\alpha$ = {alpha:.2f}")
    ax2.set_xlabel(r"$r$ ($a_0$)"); ax2.set_ylabel(r"$\psi(r)$ (normalized)"); ax2.legend(loc="upper right")
    plt.tight_layout(); plt.show()

interact(_explore_gauss_plot, alpha=FloatSlider(value=0.5, min=0.05, max=1.5, step=0.01));
'''

def explore_gauss():
    _run_in_notebook(_CODE_explore_gauss)


# ---- explore_H2() ----
_CODE_explore_H2 = r'''
def _explore_H2_plot(R=1.4):
    a = np.linspace(0.05, 1.2, 300)
    a1, a3 = _alpha_min(R, 1), _alpha_min(R, 3)
    x, z = np.meshgrid(np.linspace(-3, 3, 200), np.linspace(-3.5, 3.5, 200))
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))
    axes[0].plot(a, W(a, R, 1), label="bonding"); axes[0].plot(a, W(a, R, 3), label="antibonding")
    axes[0].plot(a1, W(a1, R, 1), "ko"); axes[0].plot(a3, W(a3, R, 3), "ko")
    axes[0].axvline(_ALPHA_H, color="gray", ls=":", label=rf"$\alpha_H$ = {_ALPHA_H:.3f}")
    axes[0].set_xlabel(r"$\alpha$ ($a_0^{-2}$)"); axes[0].set_ylabel(r"$W$ ($E_h$)"); axes[0].legend(loc="lower right", fontsize=10)
    plot_note(axes[0], rf"$R$ = {R} $a_0$" + "\n" + rf"$\alpha_{{min}}$ = {a1:.3f} (bond)" + "\n" + rf"$\alpha_{{min}}$ = {a3:.3f} (anti)", loc="upper center")
    for ax, mul, al, title in [(axes[1], 1, a1, "bonding"), (axes[2], 3, a3, "antibonding")]:
        ax.contourf(x, z, density(x, z, al, R, mul), levels=30, cmap="magma")
        ax.plot([0, 0], [-R / 2, R / 2], "c+", ms=12, mew=2)
        ax.set_aspect("equal"); plot_note(ax, f"{title}", loc="upper left"); ax.set_xlabel(r"$x$ ($a_0$)"); ax.set_ylabel(r"$z$ ($a_0$)")
    plt.tight_layout(); plt.show()

interact(_explore_H2_plot, R=FloatSlider(value=1.4, min=0.4, max=5.0, step=0.1));
'''

def explore_H2():
    _run_in_notebook(_CODE_explore_H2)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("E_gauss", E_gauss, _E_gauss, [0.1, 0.2829, 1.0], hint="Both terms are in hartree. Only alpha is inside the square root with 2 and pi.")
check_value("alpha_best", alpha_best, _ALPHA_H, rtol=2e-3)
check_value("E_best (hartree)", E_best, _E_H, rtol=1e-4)
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_b, _a = _pes(curve["R (a0)"], 1), _pes(curve["R (a0)"], 3)
check_function("lowest_energy", lowest_energy, lambda R, mul: _pes([R], mul)[0], [(1.4, 1), (2.0, 3)], rtol=1e-4, hint="Add the repulsion of the nuclei, 1/R, to the minimum of W.")
check_column(curve, "bonding", (_b - 2 * _E_H) * HARTREE_TO_KJ, atol=0.5, hint="Subtract the energy of two separate atoms, 2 * E_best, and convert to kJ/mol.")
check_column(curve, "antibonding", (_a - 2 * _E_H) * HARTREE_TO_KJ, atol=0.5)
check_value("R_eq (a0)", R_eq, curve["R (a0)"][np.argmin(_b)], atol=0.03)
check_value("D_e (kJ/mol)", D_e, (2 * _E_H - _b.min()) * HARTREE_TO_KJ, rtol=3e-3, hint="It is positive: the depth of the well.")
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["Q7"] = [
    quiz_number("What energy, in hartree, does the Gaussian guess give for the hydrogen atom with α = 0.600? Include the sign."),
    quiz_number("What total energy does the model give for bonding H₂ at R = 2.50 a0, relative to two separate atoms? Give it in kJ/mol and include the sign."),
    quiz_choice("A trial wavefunction for hydrogen gives an energy of −0.46 hartree. Another gives −0.48 hartree. Which statement is true?",
                "The second one is closer to the true energy", "The first one is closer to the true energy", "Both are below the true energy", "You can't tell without the exact answer"),
    quiz_choice("Where does the bonding wavefunction of H₂ put more electron density than the antibonding one?", "Far from both nuclei", "On one nucleus only", "Between the nuclei", "Nowhere, the densities are equal"),
]
