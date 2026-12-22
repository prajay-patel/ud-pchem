"""
vibrations_and_symmetry.py: course script for Notebook 08, "Group Theory for Vibrations".
Loaded in the notebook with:  %run vibrations_and_symmetry.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook
from symmetry_tools import *
from symmetry_tools import _reduce_ref

OPS = ["E", "C2", "σv(xz)", "σv'(yz)"]                       # the operations of C2v
METHANE = pd.DataFrame({"wavenumber (cm⁻¹)": [2917, 1534, 3019, 1306], "irrep": ["A1", "E", "T2", "T2"]})


def _chi(angle, improper=False):
    return (-1 if improper else 1) + 2 * np.cos(np.radians(angle))


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("chi_xyz", chi_xyz, _chi, [(0, False), (180, False), (0, True), (90, True), (120, False)], atol=1e-9)
_un = [3, 1, 1, 3]
check_column(water, "chi_xyz", [3, -1, 1, 1], atol=1e-9)
check_column(water, "unmoved", _un, hint="Which atoms lie on the axis or in the plane?")
check_column(water, "chi_3N", [9, -1, 1, 3], atol=1e-9)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
check_function("n_times", n_times, lambda c, i, g: np.sum(np.array(c) * i * g) / np.sum(g),
               [(np.array([9, -1, 1, 3]), np.array([1, 1, 1, 1]), np.array([1, 1, 1, 1])), (np.array([12, 0, 2]), np.array([2, -1, 0]), np.array([1, 2, 3]))])
if any(v is ... for v in counts.values()):
    print("[To do] counts: not done yet.")
else:
    check_property("counts", {k: int(round(v)) for k, v in counts.items()} == {"A1": 2, "A2": 0, "B1": 0, "B2": 1},
                   "correct!", "check that you used chi_vib and one row of the character table at a time.")
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_vibrations() ----
_CODE_explore_vibrations = r'''
def _explore_vibrations_plot(molecule="H2O"):
    mol = get_molecule(molecule)
    group, tab = gamma_3N(mol)
    vib = _reduce_ref(tab["Γ_3N"] - tab["Γ_trans"] - tab["Γ_rot"], group)
    found = [i for i, n in vib.items() if n]
    fig = plt.figure(figsize=(4 * min(len(found), 4), 4.3 * ((len(found) + 3) // 4)))
    for q, irrep in enumerate(found):
        ax = fig.add_subplot((len(found) + 3) // 4, min(len(found), 4), q + 1, projection="3d")
        draw_displacement(mol, symmetry_displacement(mol, group, irrep), ax=ax, title=irrep)
    plt.tight_layout(); plt.show()
    print(f"{molecule}: point group {group}, vibrations = {fmt_rep(vib)}")

interact(_explore_vibrations_plot, molecule=Dropdown(options=["H2O", "NH3", "BF3", "CH4", "XeF4"], value="H2O"));
'''

def explore_vibrations():
    _run_in_notebook(_CODE_explore_vibrations)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_ir = METHANE["irrep"] == "T2"
for _name, _want in (("IR", _ir), ("Raman", METHANE["irrep"].isin(["A1", "E", "T2"]))):
    if _name not in METHANE or any(v is ... for v in METHANE[_name]):
        print(f"[To do] column {_name}: not done yet.")
    else:
        check_property(f"column {_name}", list(METHANE[_name]) == list(_want), "correct!", "look at the last two columns of the Td table again.")
if check_plot(ax, lines=1):
    check_property("the two spectra", len(ax.containers) >= 2, "both are there.", "draw one ax.stem for IR and one for Raman.")
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["08"] = [
    quiz_number("How many normal modes of vibration does benzene, C₆H₆, have?"),
    quiz_number("Formaldehyde, H₂CO, has a C₂ axis along the C=O bond. What is the character of its 3N representation for the C₂ operation?"),
    quiz_number("In C₃ᵥ, a representation has the characters 4, 1 and 2 for E, 2C₃ and 3σᵥ. How many times does it contain A₁?"),
    quiz_choice("A vibration belongs to an irrep that transforms like z, but like none of the quadratic functions. Where does it appear?",
                "Only in the IR spectrum", "Only in the Raman spectrum", "In both", "In neither"),
]
