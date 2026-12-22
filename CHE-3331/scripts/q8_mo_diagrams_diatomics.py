"""
q8_mo_diagrams_diatomics.py: course script for Notebook Q8, "Molecular Orbitals of Diatomic Molecules".
Loaded in the notebook with:  %run q8_mo_diagrams_diatomics.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import os
import pandas as pd

EV = 27.211386

# Second-period atoms with the number 2S + 1, where S is the total spin
ATOMS = {"Li": 2, "Be": 1, "B": 2, "C": 3, "N": 4, "O": 3, "F": 2, "Ne": 1}

# Second-period diatomics: element, bond length (Å), 2S + 1
DIATOMICS = {"Li2": ("Li", 2.673, 1), "Be2": ("Be", 2.45, 1), "B2": ("B", 1.590, 3), "C2": ("C", 1.243, 1),
             "N2": ("N", 1.098, 1), "O2": ("O", 1.208, 3), "F2": ("F", 1.412, 1)}

# Measured bond lengths and bond energies
SUMMARY = pd.DataFrame({"bond length (Å)": [2.673, 2.45, 1.590, 1.243, 1.098, 1.208, 1.412],
                        "bond energy (kJ/mol)": [105, 11, 290, 599, 942, 495, 155]}, index=list(DIATOMICS))

try:
    import psi4
    psi4.core.be_quiet(); psi4.set_memory("2 GB", quiet=True)
    import os; os.makedirs("psi4_outputs", exist_ok=True)
    PSI4_OK = True
except ImportError:
    PSI4_OK = False
    print("Psi4 is not available here. Run this notebook on ChemCompute JupyterHub.")

_LABELS = {"Ag": "σg", "B1u": "σu", "B2u": "πu", "B3u": "πu", "B2g": "πg", "B3g": "πg", "B1g": "δg", "Au": "δu",
           "A1": "σ", "B1": "π", "B2": "π", "A2": "δ"}

def run_diatomic(A, B, r, multiplicity=1, method="b3lyp", basis="cc-pVTZ"):
    """Run Psi4 on the diatomic A–B (bond length r in Å).
    Returns a table of orbitals: energy (eV, averaged over α and β spin), symmetry label, and occupation."""
    psi4.core.clean(); psi4.core.clean_options()
    psi4.set_output_file(f"psi4_outputs/{A}{B}.out", False)
    mol = psi4.geometry(f"0 {multiplicity}\n{A}\n{B} 1 {r}")
    psi4.set_options({"basis": basis, "reference": "uks" if multiplicity > 1 else "rks"})
    E, wfn = psi4.energy(method, molecule=mol, return_wfn=True)
    irreps = wfn.molecule().irrep_labels()
    ea, eb, na, nb = wfn.epsilon_a(), wfn.epsilon_b(), wfn.nalphapi(), wfn.nbetapi()
    rows = []
    for h in range(wfn.nirrep()):
        for i in range(ea.dimpi()[h]):
            rows.append({"energy (eV)": 0.5 * (ea.get(h, i) + eb.get(h, i)) * EV, "irrep": irreps[h],
                         "label": _LABELS.get(irreps[h], irreps[h]),
                         "occupation": int(i < na[h]) + int(i < nb[h])})
    df = pd.DataFrame(rows).sort_values("energy (eV)").reset_index(drop=True)
    df.attrs["total energy (Eh)"] = E
    return df

def run_atom(el, multiplicity, method="b3lyp", basis="cc-pVTZ"):
    """2s and 2p orbital energies (eV) of an atom (spin-averaged; the 2p value is averaged over px, py, pz)."""
    psi4.core.clean(); psi4.core.clean_options()
    psi4.set_output_file(f"psi4_outputs/{el}.out", False)
    mol = psi4.geometry(f"0 {multiplicity}\n{el}\nsymmetry d2h")
    psi4.set_options({"basis": basis, "reference": "uks" if multiplicity > 1 else "rks"})
    E, wfn = psi4.energy(method, molecule=mol, return_wfn=True)
    irreps = wfn.molecule().irrep_labels()
    ea, eb = wfn.epsilon_a(), wfn.epsilon_b()
    get = lambda name, i: 0.5 * (ea.get(irreps.index(name), i) + eb.get(irreps.index(name), i)) * EV
    e2s = get("Ag", 1)                                         # 1s is Ag[0], 2s is Ag[1]
    e2p = np.mean([get(n, 0) for n in ("B1u", "B2u", "B3u")])   # p_z, p_y, p_x
    return e2s, e2p


def run_atoms():
    """Orbital energies of Li to Ne."""
    return pd.DataFrame([[el, *run_atom(el, spin)] for el, spin in ATOMS.items()], columns=["element", "2s (eV)", "2p (eV)"])


def run_all_diatomics():
    """A dictionary with the orbital table of each molecule from Li2 to F2."""
    return {name: run_diatomic(el, el, r, spin) for name, (el, r, spin) in DIATOMICS.items()}


def _bond_order(df):
    v = df.iloc[2:]
    count = lambda labels: v.loc[v["label"].isin(labels), "occupation"].sum()
    return (count(["σg", "πu"]) - count(["σu", "πg"])) / 2


MO_TEX = {"σg": r"$\sigma_g$", "σu": r"$\sigma_u^*$", "πu": r"$\pi_u$", "πg": r"$\pi_g^*$", "σ": r"$\sigma$", "π": r"$\pi$"}

def draw_mo_diagram(df, title="", n_core=2, n_show=10):
    val = df.iloc[n_core:n_core + n_show]
    fig, ax = plt.subplots(figsize=(7, 7.5))
    label_y, last = [], (None, 0.0, 1)
    span = val["energy (eV)"].max() - val["energy (eV)"].min()
    for _, row in val.iterrows():
        E = round(row["energy (eV)"], 2)
        k = int(row["label"].startswith("π") and last[0] == row["label"] and E - last[1] < 1.2 and last[2] == 0)
        last = (row["label"], E, k)                       # put a pair of π orbitals side by side
        x0 = 0.3 + 0.45 * k
        color = "C0" if row["label"] in ("σg", "πu", "σ") else ("C3" if row["label"] in ("σu", "πg") else "C2")
        ax.plot([x0, x0 + 0.35], [E, E], color=color, lw=3)
        arrows = {2: "↑↓", 1: "↑", 0: ""}[row["occupation"]]
        ax.text(x0 + 0.175, E, arrows, ha="center", va="center", fontsize=11, fontweight="bold",
                bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.0))
        if k == 0:
            y = E
            if label_y and y - label_y[-1] < 0.045 * span:     # nudge labels that would overlap
                y = label_y[-1] + 0.045 * span
            label_y.append(y)
            ax.text(1.3, y, MO_TEX.get(row["label"], row["label"]), va="center", fontsize=14)
    hetero = any(l in ("σ", "π") for l in val["label"])
    key = "blue = σ, green = π" if hetero else "blue = bonding\nred = antibonding"
    ax.set_xlim(0, 2.4); ax.set_xticks([]); ax.set_ylabel("orbital energy (eV)")
    plot_note(ax, chem(title) + "\n" + key, loc="center right", fontsize=12)
    plt.show()


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_column(atoms, "gap (eV)", atoms["2p (eV)"] - atoms["2s (eV)"])
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_mo() ----
_CODE_explore_mo = r'''
def _explore_mo_plot(molecule="N2"):
    draw_mo_diagram(mo[molecule], title=molecule)

interact(_explore_mo_plot, molecule=Dropdown(options=list(DIATOMICS), value="N2"));
'''

def explore_mo():
    _run_in_notebook(_CODE_explore_mo)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_function("bond_order", lambda name: bond_order(mo[name]), lambda name: _bond_order(mo[name]), ["N2", "F2"], hint="Add up the occupation of the bonding and of the antibonding orbitals, and divide the difference by 2.")
check_column(SUMMARY, "bond order", [_bond_order(mo[m]) for m in SUMMARY.index], atol=1e-6)
check_plot(ax)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- plot_sigma_pi() ----
_CODE_plot_sigma_pi = r'''
def _second_sigma(df):
    v = df.iloc[2:]
    return v[v["label"] == "σg"]["energy (eV)"].iloc[1], v[v["label"] == "πu"]["energy (eV)"].iloc[0]

_e = np.array([_second_sigma(df) for df in mo.values()])
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot([chem(m) for m in mo], _e[:, 0], "o-", label=r"$\sigma_g$ from 2p")
ax.plot([chem(m) for m in mo], _e[:, 1], "o-", label=r"$\pi_u$ from 2p")
ax.set_ylabel("orbital energy (eV)"); ax.legend(); plt.show()
'''

def plot_sigma_pi():
    _run_in_notebook(_CODE_plot_sigma_pi)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
_occ = NO[NO["occupation"] > 0] if NO is not ... else None
check_value("homo_label", ... if homo_label is ... else float(homo_label == _occ["label"].iloc[-1]), 1.0, hint="The table is sorted by energy. Take the last row with electrons in it.")
check_value("homo_energy (eV)", homo_energy, ... if _occ is None else _occ["energy (eV)"].iloc[-1], rtol=2e-3)
check_value("unpaired", unpaired, 0 if _occ is None else int((NO["occupation"] == 1).sum()), hint="Count the rows with an occupation of 1.")
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["Q8"] = [
    quiz_number("What is the bond order of the O₂⁺ ion?"),
    quiz_number("How many unpaired electrons does B₂ have in its ground state?"),
    quiz_choice("Why is the σg orbital from 2p above the πu orbitals in N₂ but below them in O₂?", "O₂ has a longer bond than N₂",
                "The gap between 2s and 2p is smaller in N, so the σ orbitals mix more", "N₂ has no antibonding electrons", "The π orbitals of O₂ are empty"),
    quiz_choice("NO loses an electron easily and forms NO⁺. What happens to the bond?", "It gets longer and weaker", "It breaks", "It doesn't change", "It gets shorter and stronger"),
]
