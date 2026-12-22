"""
q6_hydrogen_atom.py: course script for Notebook Q6, "The Hydrogen Atom: Orbitals and Nodes".
Loaded in the notebook with:  %run q6_hydrogen_atom.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
import scipy.special as spe
from scipy.integrate import trapezoid
from math import factorial


def R_nl(r, n, l):
    """Hydrogen radial function, r in units of a0."""
    coeff = np.sqrt((2.0 / n) ** 3 * factorial(n - l - 1) / (2.0 * n * factorial(n + l)))
    return coeff * np.exp(-r / n) * (2.0 * r / n) ** l * spe.assoc_laguerre(2.0 * r / n, n - l - 1, 2 * l + 1)


def _Y_real(l, m, theta, phi):
    Yc = (lambda L, M: spe.sph_harm_y(L, M, theta, phi)) if hasattr(spe, "sph_harm_y") else (lambda L, M: spe.sph_harm(M, L, phi, theta))
    if m > 0:
        return np.sqrt(2) * (-1) ** m * Yc(l, m).real
    if m < 0:
        return np.sqrt(2) * (-1) ** m * Yc(l, -m).imag
    return Yc(l, 0).real


def _r_avg(n, l):
    return 0.5 * (3 * n**2 - l * (l + 1))


def _r_peak(n, l):
    r = np.linspace(0, 4 * n**2 + 10, 200001)
    return r[np.argmax(r**2 * R_nl(r, n, l)**2)]


# ---- explore_radial() ----
_CODE_explore_radial = r'''
def _explore_radial_plot(n=2, l=0):
    if l >= n:
        print(f"l must be less than n. For n = {n}, l can be 0 to {n-1}.")
        return
    rmax = 2.5 * n**2 + 5
    r = np.linspace(1e-6, rmax, 3000)
    R = R_nl(r, n, l)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    ax1.plot(r, R, lw=2); ax1.axhline(0, color="k", lw=0.6)
    s = np.sign(R); idx = np.where(s[1:] != s[:-1])[0]
    ax1.plot(r[idx], np.zeros(len(idx)), "ko")
    ax1.set_xlabel(r"$r$ ($a_0$)"); ax1.set_ylabel(r"$R_{nl}(r)$")
    plot_note(ax1, rf"$R_{{{n}{l}}}$: {len(idx)} radial node(s)", loc="upper right")
    ax2.plot(r, r**2 * R**2, lw=2, color="C3"); ax2.fill_between(r, r**2 * R**2, alpha=0.15, color="C3")
    ax2.axvline(_r_avg(n, l), color="k", ls="--", label=rf"$\langle r \rangle$ = {_r_avg(n, l):.1f} $a_0$")
    ax2.set_xlabel(r"$r$ ($a_0$)"); ax2.set_ylabel(r"$r^2R_{nl}^2$"); ax2.legend(loc="upper right")
    plt.tight_layout(); plt.show()

interact(_explore_radial_plot, n=IntSlider(value=2, min=1, max=6), l=IntSlider(value=0, min=0, max=5));
'''

def explore_radial():
    _run_in_notebook(_CODE_explore_radial)


# ---- explore_orbital() ----
_CODE_explore_orbital = r'''
def _explore_orbital_plot(n=3, l=1, m=0):
    if l >= n or abs(m) > l:
        print("You need l < n and |m| ≤ l.")
        return
    lim = 2.5 * n**2 + 4
    x, z = np.meshgrid(np.linspace(-lim, lim, 400), np.linspace(-lim, lim, 400))
    r = np.sqrt(x**2 + z**2) + 1e-12
    theta = np.arccos(z / r)
    phi = np.where(x >= 0, 0.0, np.pi)          # in the xz plane, φ is 0 (x > 0) or π (x < 0)
    psi = R_nl(r, n, l) * _Y_real(l, m, theta, phi)
    vmax = np.abs(psi).max()
    plt.figure(figsize=(7, 6.5))
    plt.contourf(x, z, psi, levels=np.linspace(-vmax, vmax, 41), cmap="RdBu_r")
    plt.colorbar(label=r"$\psi$"); plt.gca().set_aspect("equal")
    plt.xlabel(r"$x$ ($a_0$)"); plt.ylabel(r"$z$ ($a_0$)")
    plot_note(plt.gca(), rf"$\psi_{{{n},{l},{m}}}$ in the $xz$ plane", loc="upper left")
    plt.show()

interact(_explore_orbital_plot, n=IntSlider(value=3, min=1, max=5), l=IntSlider(value=1, min=0, max=4),
         m=IntSlider(value=0, min=-4, max=4));
'''

def explore_orbital():
    _run_in_notebook(_CODE_explore_orbital)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_column(table, "radial nodes", table["n"] - table["l"] - 1, hint="Count the sign changes of R_nl(r, n, l).")
check_column(table, "angular nodes", table["l"], hint="It depends only on l.")
check_column(table, "total nodes", table["n"] - 1)
check_plot(ax, lines=4)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_n, _l = orbitals["n"], orbitals["l"]
check_function("r_peak", r_peak, _r_peak, [(1, 0), (4, 3)], rtol=3e-3, hint="np.argmax gives the position of the largest value of the distribution.")
check_function("r_average", r_average, _r_avg, [(1, 0), (4, 3)], rtol=2e-3, hint="Multiply the distribution by r before you integrate.")
check_column(orbitals, "peak (a0)", [_r_peak(int(a), int(b)) for a, b in zip(_n, _l)], rtol=5e-3)
check_column(orbitals, "average (a0)", _r_avg(_n, _l), rtol=2e-3)
check_plot(ax, lines=3)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["Q6"] = [
    quiz_number("How many radial nodes does a 6d orbital have?"),
    quiz_number("What is the average distance from the nucleus, in units of a0, of an electron in a 4p orbital of hydrogen?"),
    quiz_choice("Why is the radial distribution of a 1s orbital zero at the nucleus, even though the wavefunction is largest there?",
                "The wavefunction has a node there", "The shell at r = 0 has no volume", "The nucleus repels the electron", "The function isn't normalized"),
    quiz_choice("Which orbitals of hydrogen have exactly 3 nodes in total?", "Only 4s", "Only 4f", "3s, 3p and 3d", "Every orbital with n = 4"),
]
