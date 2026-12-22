"""
t3_kinetic_theory_of_gases.py: course script for Notebook T3, "Kinetic Theory of Gases".
Loaded in the notebook with:  %run t3_kinetic_theory_of_gases.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
from scipy.integrate import quad

R = 8.314462618   # J mol^-1 K^-1
MOLAR_MASS = {"H2": 2.016e-3, "He": 4.003e-3, "N2": 28.01e-3, "O2": 32.00e-3, "CO2": 44.01e-3, "Xe": 131.3e-3}  # kg/mol


def _f_MB(v, M, T):
    return 4 * np.pi * (M / (2 * np.pi * R * T)) ** 1.5 * v**2 * np.exp(-M * v**2 / (2 * R * T))


def simulate_gas(N=300, box=100.0, radius=1.5, steps=1500, dt=0.1, v0=1.0, seed=7, save_every=15):
    """2D hard-disk gas (mass = 1). Every particle starts with the SAME speed v0."""
    rng = np.random.default_rng(seed)
    side = int(np.ceil(np.sqrt(N)))
    grid = (np.arange(side) + 0.5) * box / side
    X, Y = np.meshgrid(grid, grid)
    pos = np.c_[X.ravel(), Y.ravel()][:N] + rng.uniform(-0.3, 0.3, (N, 2))
    ang = rng.uniform(0, 2 * np.pi, N)
    vel = v0 * np.c_[np.cos(ang), np.sin(ang)]
    speeds, frames = [], []
    iu = np.triu_indices(N, 1)
    for step in range(steps + 1):
        if step % save_every == 0:
            frames.append(pos.copy())
            speeds.append(np.linalg.norm(vel, axis=1))
        pos += vel * dt
        for d in (0, 1):                                    # bounce off the walls
            low, high = pos[:, d] < radius, pos[:, d] > box - radius
            vel[low | high, d] *= -1
            pos[low, d] = radius; pos[high, d] = box - radius
        diff = pos[:, None, :] - pos[None, :, :]
        d2 = (diff**2).sum(-1)
        close = d2[iu] < (2 * radius) ** 2
        for i, j in zip(iu[0][close], iu[1][close]):        # elastic collisions between equal masses
            rij = pos[i] - pos[j]
            vij = vel[i] - vel[j]
            approach = vij @ rij
            if approach < 0:
                impulse = approach / (rij @ rij) * rij
                vel[i] -= impulse; vel[j] += impulse
    return np.array(frames), np.array(speeds), box


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("f_MB", f_MB, _f_MB, [(500.0, 28.01e-3, 298.0), (1500.0, 4.003e-3, 1000.0)], atol=0, hint="M is in kg/mol, and the power is 1.5.")
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_MB() ----
_CODE_explore_MB = r'''
def _explore_MB_plot(gas="N2", T=300):
    M, v = MOLAR_MASS[gas], np.linspace(0, 4000, 800)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(v, 1e3 * _f_MB(v, 28.01e-3, 300), "--", color="0.5", lw=2, label="N$_2$, 300 K")
    ax.plot(v, 1e3 * _f_MB(v, M, T), lw=2.5, label=f"{chem(gas)}, {T} K")
    for s, name, col in ((np.sqrt(2 * R * T / M), "most probable", "C1"), (np.sqrt(8 * R * T / (np.pi * M)), "mean", "C2"), (np.sqrt(3 * R * T / M), "root mean square", "C3")):
        ax.axvline(s, color=col, ls=":", lw=2, label=f"{name}: {s:.0f} m/s")
    ax.set_xlabel("speed (m/s)"); ax.set_ylabel(r"$f(v)$ (10$^{-3}$ s/m)"); ax.legend(loc="upper right", fontsize=12); plt.show()

interact(_explore_MB_plot, gas=Dropdown(options=list(MOLAR_MASS), value="N2"), T=IntSlider(value=300, min=50, max=2000, step=50, description="T (K)"));
'''

def explore_MB():
    _run_in_notebook(_CODE_explore_MB)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
_M = 28.01e-3
_T = table["T (K)"]
check_column(table, "mean speed", [quad(lambda v: v * _f_MB(v, _M, T), 0, 20000, limit=200)[0] for T in _T], rtol=2e-3, hint="Put v * f_MB(v, M, T) inside the integral.")
check_column(table, "fraction above 1000", [quad(lambda v: _f_MB(v, _M, T), 1000, 20000, limit=200)[0] for T in _T], rtol=5e-3, hint="Integrate f_MB from 1000 to 20000 m/s.")
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_simulation() ----
_CODE_explore_simulation = r'''
print("Simulating 300 particles. This takes up to 30 seconds.")
_frames, _speeds, _box = simulate_gas()

def _explore_simulation_plot(time=0):
    kT = np.mean(_speeds[0] ** 2) / 2
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5))
    ax1.scatter(*_frames[time].T, s=22, c=_speeds[time], cmap="coolwarm", vmin=0, vmax=2.5)
    ax1.set_xlim(0, _box); ax1.set_ylim(0, _box); ax1.set_aspect("equal"); ax1.set_xticks([]); ax1.set_yticks([]); ax1.set_xlabel("blue: slow,  red: fast")
    ax2.hist(_speeds[max(0, time - 5): time + 1].ravel(), bins=30, range=(0, 3.5), density=True, alpha=0.6, edgecolor="k", label="simulation")
    v = np.linspace(0, 3.5, 200)
    ax2.plot(v, v / kT * np.exp(-v**2 / (2 * kT)), "k-", lw=2.5, label="Maxwell-Boltzmann (2D)")
    ax2.set_xlabel("speed"); ax2.set_ylabel("probability density"); ax2.set_ylim(0, 2.5); ax2.legend(loc="upper right")
    plot_note(ax2, f"total energy = {np.sum(_speeds[time] ** 2) / 2:.1f}", loc="center right"); plt.tight_layout(); plt.show()

interact(_explore_simulation_plot, time=IntSlider(value=0, min=0, max=len(_frames) - 1, description="time"));
'''

def explore_simulation():
    _run_in_notebook(_CODE_explore_simulation)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["T3"] = [
    quiz_number("What fraction of N2 molecules move faster than 800 m/s at 500 K? Integrate your function."),
    quiz_number("What is the mean speed of helium atoms (M = 4.003e-3 kg/mol) at 300 K, in m/s?"),
    quiz_choice("A gas is heated from 200 K to 800 K. What happens to its mean speed?", "It stays the same", "It doubles", "It is 4 times larger", "It is 16 times larger"),
    quiz_choice("How does the Maxwell-Boltzmann curve change when a gas is heated?", "It becomes narrower and taller", "It moves to higher speed and keeps its shape",
                "It becomes broader and lower, and the area stays 1", "It becomes broader, and the area grows"),
]
