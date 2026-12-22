"""
q4b_spherical_harmonics.py: course script for Notebook Q4b, "Spherical Harmonics and Real Orbitals".
Loaded in the notebook with:  %run q4b_spherical_harmonics.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
import scipy.special as _sp
from scipy.integrate import trapezoid
from matplotlib import cm


def Y_complex(l, m, theta, phi):
    """Complex spherical harmonic Y_l^m. theta = polar angle (0..π), phi = azimuthal angle (0..2π).
    Works with both new SciPy (sph_harm_y) and old SciPy (sph_harm)."""
    if hasattr(_sp, "sph_harm_y"):
        return _sp.sph_harm_y(l, m, theta, phi)
    return _sp.sph_harm(m, l, phi, theta)

def Y_real(l, m, theta, phi):
    """Real spherical harmonics (the familiar p_x, p_y, d_xy, ... shapes)."""
    if m > 0:
        return np.sqrt(2) * (-1) ** m * Y_complex(l, m, theta, phi).real
    if m < 0:
        return np.sqrt(2) * (-1) ** m * Y_complex(l, -m, theta, phi).imag
    return Y_complex(l, 0, theta, phi).real

REAL_NAMES = {(0, 0): r"$s$", (1, -1): r"$p_y$", (1, 0): r"$p_z$", (1, 1): r"$p_x$",
              (2, -2): r"$d_{xy}$", (2, -1): r"$d_{yz}$", (2, 0): r"$d_{z^2}$", (2, 1): r"$d_{xz}$", (2, 2): r"$d_{x^2-y^2}$"}

_th = np.linspace(0, np.pi, 181)
_ph = np.linspace(0, 2 * np.pi, 361)
_TH, _PH = np.meshgrid(_th, _ph, indexing="ij")


def _overlap(l1, m1, l2, m2):
    f = Y_real(l1, m1, _TH, _PH) * Y_real(l2, m2, _TH, _PH) * np.sin(_TH)
    return trapezoid(trapezoid(f, _ph, axis=1), _th)


# ---- explore_Ylm() ----
_CODE_explore_Ylm = r'''
TH, PH = np.meshgrid(np.linspace(0, np.pi, 80), np.linspace(0, 2 * np.pi, 120), indexing="ij")

def _explore_Ylm_plot(l=1, m=0, kind="real", elevation=20, azimuth=30):
    if abs(m) > l:
        print(f"|m| must be ≤ l. For l = {l}, m runs from {-l} to {l}.")
        return
    Y = Y_real(l, m, TH, PH) if kind == "real" else np.abs(Y_complex(l, m, TH, PH))
    r = np.abs(Y)
    x, y, z = r * np.sin(TH) * np.cos(PH), r * np.sin(TH) * np.sin(PH), r * np.cos(TH)
    colors = cm.coolwarm(0.5 + 0.5 * np.sign(Y)) if kind == "real" else cm.viridis(r / r.max())
    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(projection="3d")
    ax.plot_surface(x, y, z, facecolors=colors, rstride=1, cstride=1, linewidth=0, antialiased=False)
    lim = r.max()
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim); ax.set_box_aspect([1, 1, 1])
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z"); ax.view_init(elevation, azimuth)
    name = REAL_NAMES.get((l, m), "") if kind == "real" else "|Y|"
    plot_note(ax, f"{kind} " + rf"$Y_{{{l}}}^{{{m}}}$  " + name, loc="upper left")
    plt.show()

interact(_explore_Ylm_plot, l=IntSlider(value=1, min=0, max=4), m=IntSlider(value=0, min=-4, max=4),
         kind=Dropdown(options=["real", "complex"], value="real"),
         elevation=IntSlider(value=20, min=-90, max=90, step=10), azimuth=IntSlider(value=30, min=-180, max=180, step=15));
'''

def explore_Ylm():
    _run_in_notebook(_CODE_explore_Ylm)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_column(nodes, "nodes", nodes["l"], hint="Count how many times the sign changes as theta goes from 0 to 180 degrees.")
check_plot(ax, lines=3)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
check_function("overlap", overlap, _overlap, [(1, 0, 1, 0), (1, 0, 2, 0), (2, 1, 2, 1)], rtol=1e-3, atol=1e-4, hint="Don't forget the factor np.sin(TH).")
if done(overlap, 1, 0, 1, 0):
    states = [(l, m) for l in range(3) for m in range(-l, l + 1)]
    S = np.array([[overlap(*a, *b) for b in states] for a in states])
    plt.figure(figsize=(6.5, 5.5))
    plt.imshow(S, cmap="RdBu_r", vmin=-1, vmax=1)
    labels = [REAL_NAMES[s] for s in states]
    plt.xticks(range(9), labels, rotation=60); plt.yticks(range(9), labels)
    plt.colorbar(label="overlap"); plt.show()
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_a = np.sqrt(3 / (4 * np.pi)) * np.sin(TH)
_ip = lambda f: ... if f is ... else np.abs(np.imag(f)).max()
_rp = lambda f: ... if f is ... else np.real(f)
check_value("px has no imaginary part", _ip(px), 0.0, atol=1e-10)
check_value("px", _rp(px), _a * np.cos(PH), atol=1e-8, hint="Check the order and the sign of the two terms.")
check_value("py has no imaginary part", _ip(py), 0.0, atol=1e-10, hint="In Python, i is written 1j.")
check_value("py", _rp(py), _a * np.sin(PH), atol=1e-8)
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["Q4b"] = [
    quiz_number("How many angular nodes does a real spherical harmonic with l = 4 have?"),
    quiz_number("The real function p_z is √(3/4π) cos θ. What is its value at θ = 40°?"),
    quiz_choice("Which pair of functions has an overlap of zero?", "p_x and p_y", "p_x and p_x", "p_z and p_z", "Every pair has some overlap"),
    quiz_choice("How do p_x and p_y differ from the complex functions with m = +1 and m = −1?", "They have a higher energy", "They have more nodes",
                "They have a definite direction in space but no definite m", "They aren't solutions of the rigid rotor"),
]
