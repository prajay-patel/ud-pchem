"""
molecular_symmetry.py: course script for Notebook 07, "Molecular Symmetry".
Loaded in the notebook with:  %run molecular_symmetry.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook
from symmetry_tools import *

TEST_SET = ["H2O", "BCl3", "CCl4", "H2CO", "allene", "C2H4", "C6H6"]


def _rot_z(angle):
    t = np.radians(angle)
    return np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("rot_z", rot_z, _rot_z, [(90.0,), (120.0,), (30.0,)], hint="Convert degrees to radians first.")
check_value("sigma_xy", sigma_xy, np.diag([1, 1, -1]))
check_value("inversion", inversion, -np.eye(3))
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_operation() ----
_CODE_explore_operation = r'''
_OPS = {"rotate 60° about z": _rot_z(60), "rotate 90° about z": _rot_z(90), "rotate 120° about z": _rot_z(120), "rotate 180° about z": _rot_z(180),
        "rotate 180° about x": np.diag([1, -1, -1]), "reflect through xy": np.diag([1, 1, -1]), "reflect through xz": np.diag([1, -1, 1]),
        "invert through the center": INVERSION}

def _explore_operation_plot(molecule="XeF4", operation="rotate 90° about z"):
    mol, R = get_molecule(molecule), _OPS[operation]
    fig = plt.figure(figsize=(12, 5.5))
    draw_molecule(mol, fig.add_subplot(121, projection="3d"), title="before", view=(55, 20))
    draw_molecule(apply_op(mol, R), fig.add_subplot(122, projection="3d"), ghost=mol, title=f"after: {operation}", view=(55, 20))
    plt.show()
    p = permutation(mol, R)
    print("This is NOT a symmetry operation of the molecule." if p is None else "This is a symmetry operation of the molecule.")

interact(_explore_operation_plot, molecule=Dropdown(options=["XeF4", "BF3", "NH3", "H2O"], value="XeF4"),
         operation=Dropdown(options=list(_OPS), value="rotate 90° about z"));
'''

def explore_operation():
    _run_in_notebook(_CODE_explore_operation)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
_a = np.arange(0, 361, 5)
for _m in ("BF3", "XeF4"):
    check_column(table, _m, [mismatch(get_molecule(_m), _rot_z(a)) for a in _a], rtol=1e-3, atol=1e-6)
check_value("n_BF3", n_BF3, 3, hint="Divide 360° by the smallest rotation angle (above 0°) that works.")
check_value("n_XeF4", n_XeF4, 4)
check_plot(ax, lines=2)
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_elements() ----
_CODE_explore_elements = r'''
def _explore_elements_plot(molecule="H2O", turn=35, tilt=20):
    mol = get_molecule(molecule)
    fig = plt.figure(figsize=(8, 7))
    draw_molecule(mol, fig.add_subplot(projection="3d"), element_list(mol), labels=False, title=chem(molecule), view=(tilt, turn))
    plt.show()

interact(_explore_elements_plot, molecule=Dropdown(options=["NH3", *TEST_SET], value="H2O"),
         turn=IntSlider(value=35, min=0, max=360, step=5), tilt=IntSlider(value=20, min=-90, max=90, step=5));
'''

def explore_elements():
    _run_in_notebook(_CODE_explore_elements)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
for _m in TEST_SET:
    if prediction[_m] is ...:
        print(f"[To do] {_m}: make a prediction first.")
    else:
        check_property(_m, str(prediction[_m]).replace(" ", "") == point_group(get_molecule(_m)), f"{prediction[_m]} is right!",
                       "not quite. Look at its elements in the explorer and go through the flowchart again.")
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- check_2_2() ----
_CODE_check_2_2 = r'''
_mu = np.array([np.linalg.norm(bond_dipole(get_molecule(m))) for m in polarity["molecule"]])
check_column(polarity, "size", _mu, atol=1e-6, hint="Use np.linalg.norm to get the length of a vector.")
if "polar" not in polarity or any(v is ... for v in polarity["polar"]):
    print("[To do] column polar: not done yet.")
else:
    check_property("column polar", list(polarity["polar"]) == list(_mu > 0.01), "correct!", "compare the size column with 0.01.")
'''

def check_2_2():
    _run_in_notebook(_CODE_check_2_2)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["07"] = [
    quiz_number("Use ASE to find the F-N-F angle in NF3 (get_molecule(\"NF3\")), in degrees."),
    quiz_choice("Which operation does the matrix np.diag([-1, -1, 1]) carry out?", "A 180° rotation about z", "Reflection through the xy plane",
                "Inversion", "Reflection through the xz plane"),
    quiz_choice("A molecule has one C3 axis, no perpendicular C2 axes, no horizontal mirror plane and three vertical mirror planes. What is its point group?",
                "C3", "C3h", "C3v", "D3h"),
    quiz_choice("Which point group is impossible for a polar molecule?", "Cs", "C2", "C4v", "D3h"),
]
