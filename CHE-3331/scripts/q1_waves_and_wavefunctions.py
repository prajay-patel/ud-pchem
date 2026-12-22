"""
q1_waves_and_wavefunctions.py: course script for Notebook Q1, "Waves, Photons and Matter Waves".
Loaded in the notebook with:  %run q1_waves_and_wavefunctions.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd

h = 6.62607015e-34      # J s
c = 2.99792458e8        # m/s
eV = 1.602176634e-19    # J

# Simulated data: kinetic energy of electrons ejected from an unknown metal
PHOTO = pd.DataFrame({"frequency (10^14 Hz)": [7.5, 8.2, 9.0, 10.0, 11.5, 13.0, 15.0],
                      "KE (eV)": [0.24, 0.51, 0.86, 1.25, 1.90, 2.49, 3.35]})
WORK_FUNCTIONS = pd.Series({"cesium": 1.95, "potassium": 2.29, "calcium": 2.87, "magnesium": 3.66, "silver": 4.26, "platinum": 5.64},
                           name="work function (eV)")


def _wave(x, n, L):
    return np.sin(n * np.pi * x / L)


def _count_nodes(y):
    s = np.sign(y)
    return int(np.sum(s[1:] != s[:-1]))


def _de_broglie(m, v):
    return h / (m * v)


# ---- explore_standing() ----
_CODE_explore_standing = r'''
def _explore_standing_plot(n=1.0, t=0.0):
    x = np.linspace(0, 1, 500)
    fig, ax = plt.subplots(figsize=(9, 4.5))
    ok = float(n).is_integer()
    for tt in np.linspace(0, 1, 9):
        ax.plot(x, np.sin(n * np.pi * x) * np.cos(np.pi * tt), color="gray", alpha=0.25)
    ax.plot(x, np.sin(n * np.pi * x) * np.cos(2 * np.pi * t), lw=3, color="C3")
    if ok:
        ax.plot(np.arange(1, int(n)) / n, np.zeros(int(n) - 1), "ko", ms=8)
    ax.plot([0, 1], [0, 0], "ks", ms=10)
    ax.set_ylim(-1.2, 1.9); ax.set_xlabel("x / L"); ax.set_ylabel("height of the string")
    plot_note(ax, f"n = {n:g},  wavelength = {2 / n:.2f} L\n" + ("fits between the fixed ends" if ok else "doesn't fit: the right end would have to move"), loc="upper left")
    plt.show()

interact(_explore_standing_plot, n=FloatSlider(value=1, min=1, max=6, step=0.25, description="n"),
         t=FloatSlider(value=0, min=0, max=1, step=0.05, description="time"));
'''

def explore_standing():
    _run_in_notebook(_CODE_explore_standing)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("standing_wave", standing_wave, _wave, [(0.3, 1, 1.0), (0.3, 4, 1.0), (0.7, 3, 2.0)], hint="The wave is sin(n pi x / L).")
check_column(table, "wavelength", 2 / table["n"], hint="The string has a length of 1, so the wavelength is 2L/n.")
check_column(table, "nodes", table["n"] - 1, hint="Count sign changes, and leave out the two ends.")
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_s, _b = np.polyfit(PHOTO["frequency (10^14 Hz)"], PHOTO["KE (eV)"], 1)
check_value("h_fit (J s)", h_fit, _s * eV / 1e14, rtol=2e-3, hint="The slope is in eV per 10^14 Hz. Multiply by eV and divide by 1e14.")
check_value("work_function (eV)", work_function, -_b, rtol=2e-3, hint="It is the negative of the intercept.")
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- check_2_2() ----
_CODE_check_2_2 = r'''
check_function("de_broglie", de_broglie, _de_broglie, [(0.145, 40.0), (9.109e-31, 1e6)])
check_column(objects, "wavelength (m)", _de_broglie(objects["mass (kg)"], objects["speed (m/s)"]))
check_column(objects, "wavelength / size", _de_broglie(objects["mass (kg)"], objects["speed (m/s)"]) / objects["size of the gap (m)"])
'''

def check_2_2():
    _run_in_notebook(_CODE_check_2_2)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["Q1"] = [
    quiz_number("A string of length 0.75 m is fixed at both ends. What is the wavelength, in m, of the standing wave with 4 interior nodes?"),
    quiz_number("Light with a wavelength of 250 nm hits a metal with a work function of 3.20 eV. What is the maximum kinetic energy of the ejected electrons, in eV?"),
    quiz_choice("You make the light in a photoelectric experiment twice as bright without changing its frequency. What happens?",
                "Each electron has twice the kinetic energy", "The work function gets smaller", "More electrons are ejected, with the same maximum kinetic energy", "Nothing changes"),
    quiz_choice("A proton and an electron move at the same speed. Which one has the longer de Broglie wavelength?", "The electron", "The proton", "They are equal", "It depends on the charge"),
]
