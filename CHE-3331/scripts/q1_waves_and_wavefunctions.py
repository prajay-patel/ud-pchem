"""
q1_waves_and_wavefunctions.py: course script for the notebook "Waves, Standing Waves, and Matter Waves".
Loaded in the notebook with:  %run q1_waves_and_wavefunctions.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

h = 6.62607015e-34   # J·s

def _standing(x, t, n, L=1.0, v=330.0):
    w = n * np.pi * v / L
    return np.sin(n * np.pi * x / L) * np.cos(w * t)

def _count_nodes(y):
    s = np.sign(y)
    s = s[s != 0]
    return int(np.sum(s[1:] != s[:-1]))

def _de_broglie(m, v):
    return h / (m * v)


# ---- explore_traveling() ----
_CODE_explore_traveling = r'''
def _explore_traveling_plot(wavelength=1.0, frequency=1.0, t=0.0):
    x = np.linspace(0, 4, 800)
    k, w = 2 * np.pi / wavelength, 2 * np.pi * frequency
    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.plot(x, np.sin(k * x), color="gray", ls=":", label="t = 0")
    ax.plot(x, np.sin(k * x - w * t), lw=2.5, label=f"$t$ = {t:.2f} s")
    ax.set_xlabel(r"$x$ (m)"); ax.set_ylabel(r"$\psi(x, t)$"); ax.set_ylim(-1.2, 2.0)
    plot_note(ax, rf"$\lambda$ = {wavelength} m, $\nu$ = {frequency} Hz" + "\n" + rf"speed = $\lambda\nu$ = {wavelength*frequency:.2f} m s$^{{-1}}$", loc="upper left")
    ax.legend(loc="upper right"); plt.show()

interact(_explore_traveling_plot, wavelength=FloatSlider(value=1.0, min=0.25, max=2.0, step=0.25),
         frequency=FloatSlider(value=1.0, min=0.25, max=2.0, step=0.25),
         t=FloatSlider(value=0.0, min=0, max=2, step=0.05));
'''

def explore_traveling():
    _run_in_notebook(_CODE_explore_traveling)


# ---- explore_standing() ----
_CODE_explore_standing = r'''
def _explore_standing_plot(n=1, t_ms=0.0):
    x = np.linspace(0, 1, 500)
    t = t_ms / 1000
    fig, ax = plt.subplots(figsize=(9, 4.5))
    for tt in np.linspace(0, 2 / (n * 330), 9):
        ax.plot(x, _standing(x, tt, n), color="gray", alpha=0.25)
    ax.plot(x, _standing(x, t, n), lw=3, color="C3", label=f"$t$ = {t_ms:.2f} ms")
    nodes = np.arange(1, n) / n
    ax.plot(nodes, np.zeros_like(nodes), "ko", ms=8, label=f"{n - 1} node(s)")
    ax.set_ylim(-1.2, 1.9); ax.set_xlabel(r"$x$ (m)"); ax.set_ylabel(r"$u(x, t)$")
    plot_note(ax, rf"mode $n$ = {n}: $\nu_n$ = {n * 330 / 2:.0f} Hz", loc="upper left")
    ax.legend(loc="upper right"); plt.show()

interact(_explore_standing_plot, n=IntSlider(value=1, min=1, max=8),
         t_ms=FloatSlider(value=0.0, min=0, max=6, step=0.1));
'''

def explore_standing():
    _run_in_notebook(_CODE_explore_standing)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_function("standing_wave", standing_wave, _standing,
               [(0.3, 0.0, 1), (0.3, 0.001, 2), (0.71, 0.0004, 5, 2.0, 100.0)])
print("nodes for n = 1..6:", node_counts)
check_value("node counts", node_counts, [0, 1, 2, 3, 4, 5], hint="Is it n − 1?")
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- explore_superposition() ----
_CODE_explore_superposition = r'''
def _explore_superposition_plot(n1=1, n2=2, c1=1.0, c2=0.5, t_ms=0.0):
    x = np.linspace(0, 1, 500)
    t = t_ms / 1000
    u1, u2 = c1 * _standing(x, t, n1), c2 * _standing(x, t, n2)
    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.plot(x, u1, ":", label=rf"{c1}$\cdot u_{{{n1}}}$"); ax.plot(x, u2, ":", label=rf"{c2}$\cdot u_{{{n2}}}$")
    ax.plot(x, u1 + u2, "k", lw=3, label="sum")
    ax.set_ylim(-2, 2); ax.set_xlabel(r"$x$ (m)"); ax.set_ylabel(r"$u(x, t)$"); ax.legend(loc="upper right"); plt.show()

interact(_explore_superposition_plot, n1=IntSlider(value=1, min=1, max=6), n2=IntSlider(value=2, min=1, max=6),
         c1=FloatSlider(value=1.0, min=0, max=1, step=0.1), c2=FloatSlider(value=0.5, min=0, max=1, step=0.1),
         t_ms=FloatSlider(value=0.0, min=0, max=6, step=0.1));
'''

def explore_superposition():
    _run_in_notebook(_CODE_explore_superposition)


# ---- check_4_1() ----
_CODE_check_4_1 = r'''
display(objects)
check_function("de_broglie", de_broglie, _de_broglie, [(0.145, 40.0), (9.109e-31, 1e6)], rtol=1e-6)
'''

def check_4_1():
    _run_in_notebook(_CODE_check_4_1)
