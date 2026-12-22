"""
symmetry_tools.py: molecules, symmetry operations, point groups and character tables (used by Notebooks 07 and 08).
Students do not need to read or edit this file.
"""
import numpy as np
import pandas as pd
from ase import Atoms
from ase.build import molecule as _ase_molecule
from ase.data import covalent_radii
from ase.data.colors import jmol_colors
from ase.neighborlist import natural_cutoffs, NeighborList

def Cn(axis, n, k=1):
    """Matrix for the proper rotation C_n^k about `axis` (angle 2πk/n)."""
    a = np.asarray(axis, float); a = a / np.linalg.norm(a)
    th = 2 * np.pi * k / n
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K

def sigma(normal):
    """Matrix for reflection through the plane with the given normal vector."""
    v = np.asarray(normal, float); v = v / np.linalg.norm(v)
    return np.eye(3) - 2 * np.outer(v, v)

INVERSION = -np.eye(3)

def Sn(axis, n, k=1):
    """Improper rotation S_n^k: rotate by 2πk/n, then reflect through the plane perpendicular to the axis."""
    return np.linalg.matrix_power(sigma(axis), k % 2) @ Cn(axis, n, k)

def centered(atoms):
    """Positions relative to the center of mass (every symmetry element passes through it)."""
    return atoms.get_positions() - atoms.get_center_of_mass()

def mismatch(atoms, R):
    """How far the molecule is from matching itself after R: the largest distance (Å) from a moved atom to the nearest original atom."""
    pos = centered(atoms)
    return max(np.linalg.norm(pos - p, axis=1).min() for p in pos @ np.asarray(R, float).T)

def apply_op(atoms, R):
    """Return a copy of the molecule with the operation matrix R applied to every atom."""
    new = atoms.copy()
    com = atoms.get_center_of_mass()
    new.set_positions((centered(atoms) @ R.T) + com)
    return new

def permutation(atoms, R, tol=0.08):
    """Where each atom ends up after operation R (list of atom indices), or None if R is not a symmetry operation."""
    pos = centered(atoms); new = pos @ R.T
    Z = atoms.get_atomic_numbers()
    perm = []
    for i, p in enumerate(new):
        d = np.linalg.norm(pos - p, axis=1)
        j = int(np.argmin(d))
        if d[j] > tol or Z[j] != Z[i] or j in perm:
            return None
        perm.append(j)
    return perm

def is_symmetry_op(atoms, R, tol=0.08):
    return permutation(atoms, R, tol) is not None

def unmoved_atoms(atoms, R, tol=0.08):
    p = permutation(atoms, R, tol)
    return None if p is None else sum(1 for i, j in enumerate(p) if i == j)

def _unique_dirs(vecs, tol=1e-3):
    out = []
    for v in vecs:
        n = np.linalg.norm(v)
        if n < 1e-6:
            continue
        v = v / n
        if not any(abs(abs(np.dot(v, u)) - 1) < tol for u in out):
            out.append(v)
    return out

def _candidate_dirs(atoms):
    pos = centered(atoms); Z = atoms.get_atomic_numbers()
    I = np.zeros((3, 3))
    for m, r in zip(atoms.get_masses(), pos):
        I += m * (np.dot(r, r) * np.eye(3) - np.outer(r, r))
    c = list(pos)
    n = len(pos)
    for i in range(n):
        for j in range(i + 1, n):
            if Z[i] == Z[j]:
                c.append(pos[i] + pos[j]); c.append(pos[i] - pos[j])
            c.append(np.cross(pos[i], pos[j]))
    c += [v for v in np.linalg.eigh(I)[1].T]      # principal axes last (arbitrary when degenerate)
    return _unique_dirs(c, tol=1e-6)

def is_linear(atoms, tol=1e-3):
    pos = centered(atoms)
    if len(pos) < 3:
        return True
    return np.linalg.svd(pos, compute_uv=False)[1] < tol

def find_symmetry_elements(atoms, tol=0.08, max_n=8):
    """Find the symmetry elements of a (non-linear) molecule.
    Returns a dict: 'axes' -> list of (n, unit vector) for the highest-order Cn along each axis,
    'planes' -> list of plane normals, 'inversion' -> bool, 'S' -> list of (n, axis) improper axes (n>2)."""
    dirs = _candidate_dirs(atoms)
    axes, planes, S = [], [], []
    for d in dirs:
        best = 1
        for n in range(max_n, 1, -1):
            if is_symmetry_op(atoms, Cn(d, n), tol):
                best = n; break
        if best > 1:
            axes.append((best, d))
        if is_symmetry_op(atoms, sigma(d), tol):
            planes.append(d)
        for n in range(2 * max_n, 2, -1):
            if is_symmetry_op(atoms, Sn(d, n), tol):
                S.append((n, d)); break
    axes = [(n, a) for k, (n, a) in enumerate(axes) if not any(abs(abs(np.dot(a, b)) - 1) < 1e-2 for _, b in axes[:k])]
    planes = _unique_dirs(planes, tol=1e-2)
    S = [(n, a) for k, (n, a) in enumerate(S) if not any(abs(abs(np.dot(a, b)) - 1) < 1e-3 for _, b in S[:k])]
    return {"axes": axes, "planes": planes, "inversion": is_symmetry_op(atoms, INVERSION, tol), "S": S}

def point_group(atoms, tol=0.08, verbose=False):
    """Assign the point group with the standard flowchart."""
    say = print if verbose else (lambda *a, **k: None)
    if is_linear(atoms):
        has_i = is_symmetry_op(atoms, INVERSION, tol)
        say("linear molecule;", "has i" if has_i else "no i")
        return "D∞h" if has_i else "C∞v"
    el = find_symmetry_elements(atoms, tol)
    axes, planes, inv = el["axes"], el["planes"], el["inversion"]
    high = [a for a in axes if a[0] >= 3]
    say(f"axes: {sorted([a[0] for a in axes], reverse=True)}, mirror planes: {len(planes)}, inversion: {inv}")
    if len(high) > 1:
        orders = [a[0] for a in high]
        if 5 in orders:
            return "Ih" if inv else "I"
        if 4 in orders:
            return "Oh" if inv else "O"
        if planes:
            return "Th" if inv else "Td"
        return "T"
    if not axes:
        if planes:
            return "Cs"
        return "Ci" if inv else "C1"
    n, z = max(axes, key=lambda a: a[0])
    perp_C2 = [a for a in axes if a[0] % 2 == 0 and abs(np.dot(a[1], z)) < 0.03 and is_symmetry_op(atoms, Cn(a[1], 2), tol)]
    sigma_h = any(abs(abs(np.dot(p, z)) - 1) < 1e-3 for p in planes)
    sigma_v = [p for p in planes if abs(np.dot(p, z)) < 0.03]
    say(f"principal axis C{n}; perpendicular C2 axes: {len(perp_C2)}; σh: {sigma_h}; vertical planes: {len(sigma_v)}")
    if len(perp_C2) >= n:
        if sigma_h:
            return f"D{n}h"
        if len(sigma_v) >= n:
            return f"D{n}d"
        return f"D{n}"
    if sigma_h:
        return f"C{n}h"
    if len(sigma_v) >= n:
        return f"C{n}v"
    if is_symmetry_op(atoms, Sn(z, 2 * n), tol):
        return f"S{2*n}"
    return f"C{n}"

POLAR_GROUPS = ("C1", "Cs", "C∞v") + tuple(f"C{n}" for n in range(2, 9)) + tuple(f"C{n}v" for n in range(2, 9))

# Pauling electronegativities for a bond-dipole estimate
_EN = {"H": 2.20, "B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44, "F": 3.98, "Si": 1.90, "P": 2.19, "S": 2.58,
       "Cl": 3.16, "Br": 2.96, "I": 2.66, "Xe": 2.60, "Pt": 2.28, "W": 2.36, "Co": 1.88, "Fe": 1.83}

def bonds(atoms, mult=1.15):
    cut = [c * mult for c in natural_cutoffs(atoms)]
    nl = NeighborList(cut, self_interaction=False, bothways=False, skin=0.0)
    nl.update(atoms)
    out = []
    for i in range(len(atoms)):
        for j in nl.get_neighbors(i)[0]:
            out.append((i, int(j)))
    return out

def bond_dipole(atoms):
    """Crude dipole estimate (debye-like units): sum over bonds of Δχ × unit bond vector pointing to the more electronegative atom."""
    pos, sym = atoms.get_positions(), atoms.get_chemical_symbols()
    mu = np.zeros(3)
    for i, j in bonds(atoms):
        v = pos[j] - pos[i]; v /= np.linalg.norm(v)
        mu += (_EN.get(sym[j], 2.5) - _EN.get(sym[i], 2.5)) * v
    return mu

# ---------- molecule builders ----------
def get_molecule(name):
    """Molecules from ASE's G2 database (e.g. 'H2O', 'NH3', 'CH4', 'C6H6', 'BF3', 'C2H6', 'C2H2', 'CO2')
    plus a few extras: 'XeF4', 'PCl5', 'trans-N2F2', 'allene', 'C2H6-eclipsed'."""
    extras = {
        "XeF4": lambda: Atoms("XeF4", positions=[[0, 0, 0], [1.95, 0, 0], [-1.95, 0, 0], [0, 1.95, 0], [0, -1.95, 0]]),
        "PCl5": lambda: Atoms("PCl5", positions=[[0, 0, 0], [0, 0, 2.12], [0, 0, -2.12]] +
                              [[2.02 * np.cos(a), 2.02 * np.sin(a), 0] for a in np.radians([90, 210, 330])]),
        "allene": lambda: Atoms("C3H4", positions=[[0, 0, 0], [0, 0, 1.31], [0, 0, -1.31],
                                                   [0.93, 0, 1.87], [-0.93, 0, 1.87], [0, 0.93, -1.87], [0, -0.93, -1.87]]),
        "C2H6-eclipsed": lambda: _eclipsed_ethane(),
    }
    if name in extras:
        return extras[name]()
    return _ase_molecule(name)

def _eclipsed_ethane():
    pos = [[0, 0, 0.765], [0, 0, -0.765]]
    for s in (1, -1):
        for a in np.radians([90, 210, 330]):
            pos.append([1.02 * np.cos(a), 1.02 * np.sin(a), s * 1.16])
    return Atoms("C2H6", positions=pos)

# ---------- drawing ----------
def draw_molecule(atoms, ax=None, elements=None, labels=True, title=None, scale=1.0, view=(20, 35), ghost=None):
    """Ball-and-stick picture with matplotlib (works everywhere, including in printouts).
    elements: list of ('C', n, axis) / ('sigma', normal) / ('i',) to draw symmetry elements.
    ghost: a second Atoms object drawn faintly (e.g. the original before an operation)."""
    import matplotlib.pyplot as plt
    if ax is None:
        fig = plt.figure(figsize=(6, 6)); ax = fig.add_subplot(projection="3d")
    com = atoms.get_center_of_mass()
    pos = atoms.get_positions() - com
    Z = atoms.get_atomic_numbers()
    R = np.abs(pos).max() + 0.6
    if ghost is not None:
        gp = ghost.get_positions() - ghost.get_center_of_mass()
        ax.scatter(*gp.T, s=[900 * scale * covalent_radii[z] ** 2 for z in ghost.get_atomic_numbers()],
                   facecolors="none", edgecolors="0.6", linewidths=1.2, depthshade=False)
    for i, j in bonds(atoms):
        ax.plot(*zip(pos[i], pos[j]), color="0.45", lw=4 * scale, solid_capstyle="round")
    ax.scatter(*pos.T, s=[900 * scale * covalent_radii[z] ** 2 for z in Z], c=[jmol_colors[z] for z in Z],
               edgecolors="k", linewidths=0.8, depthshade=False, alpha=1)
    if labels:
        for k, p in enumerate(pos):
            ax.text(*(p + 0.18), f"{atoms[k].symbol}{k}", fontsize=10, zorder=20)
    for el in elements or []:
        if el[0] == "C":
            n, a = el[1], np.asarray(el[2], float) / np.linalg.norm(el[2])
            ax.plot(*zip(-R * a, R * a), color="tab:red", lw=2.5)
            ax.text(*(R * a * 1.05), f"C{n}", color="tab:red", fontsize=13, weight="bold")
        elif el[0] == "S":
            n, a = el[1], np.asarray(el[2], float) / np.linalg.norm(el[2])
            ax.plot(*zip(-R * a, R * a), color="tab:purple", lw=2, ls="--")
            ax.text(*(R * a * 1.05), f"S{n}", color="tab:purple", fontsize=13, weight="bold")
        elif el[0] == "sigma":
            nrm = np.asarray(el[1], float); nrm /= np.linalg.norm(nrm)
            u = np.cross(nrm, [1, 0, 0] if abs(nrm[0]) < 0.9 else [0, 1, 0]); u /= np.linalg.norm(u)
            v = np.cross(nrm, u)
            s = np.linspace(-R * 0.9, R * 0.9, 2)
            U, V = np.meshgrid(s, s)
            P = U[..., None] * u + V[..., None] * v
            ax.plot_surface(P[..., 0], P[..., 1], P[..., 2], color="tab:blue", alpha=0.12, shade=False)
        elif el[0] == "i":
            ax.scatter([0], [0], [0], marker="*", s=300, color="gold", edgecolors="k", depthshade=False)
    ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_zlim(-R, R)
    ax.set_box_aspect((1, 1, 1), zoom=1.35); ax.view_init(*view); ax.set_axis_off()
    if title:
        ax.set_title(title, fontsize=14)
    return ax

def view3d(atoms):
    """Interactive 3D viewer (ASE's X3D viewer): drag to rotate, scroll to zoom."""
    from ase.visualize import view
    return view(atoms, viewer="x3d")

def element_list(atoms, tol=0.08):
    """Symmetry elements in the format draw_molecule() expects."""
    if is_linear(atoms):
        z = centered(atoms)[np.argmax(np.linalg.norm(centered(atoms), axis=1))]
        out = [("C", "∞", z)]
        if is_symmetry_op(atoms, INVERSION, tol):
            out.append(("i",))
        return out
    el = find_symmetry_elements(atoms, tol)
    out = [("C", n, a) for n, a in el["axes"]] + [("sigma", p) for p in el["planes"]]
    if el["inversion"]:
        out.append(("i",))
    return out

# ---------- group theory: character tables, Γ_3N, symmetry-adapted displacements ----------

def _T(classes, rows):
    """classes: list of (label, size, trace, det, prefer_more_atoms)
    rows: list of (irrep, characters, linear functions, quadratic functions)"""
    return {"classes": classes, "irreps": {r[0]: np.array(r[1], float) for r in rows},
            "linear": {r[0]: r[2] for r in rows}, "quadratic": {r[0]: r[3] for r in rows}}

CHAR_TABLES = {
 "C2v": _T([("E", 1, 3, 1, None), ("C2", 1, -1, 1, None), ("σv(xz)", 1, 1, -1, False), ("σv'(yz)", 1, 1, -1, True)],
   [("A1", [1, 1, 1, 1], "z", "x², y², z²"), ("A2", [1, 1, -1, -1], "Rz", "xy"),
    ("B1", [1, -1, 1, -1], "x, Ry", "xz"), ("B2", [1, -1, -1, 1], "y, Rx", "yz")]),
 "C3v": _T([("E", 1, 3, 1, None), ("2C3", 2, 0, 1, None), ("3σv", 3, 1, -1, None)],
   [("A1", [1, 1, 1], "z", "x²+y², z²"), ("A2", [1, 1, -1], "Rz", ""),
    ("E", [2, -1, 0], "(x, y), (Rx, Ry)", "(x²−y², xy), (xz, yz)")]),
 "C4v": _T([("E", 1, 3, 1, None), ("2C4", 2, 1, 1, None), ("C2", 1, -1, 1, None), ("2σv", 2, 1, -1, True), ("2σd", 2, 1, -1, False)],
   [("A1", [1, 1, 1, 1, 1], "z", "x²+y², z²"), ("A2", [1, 1, 1, -1, -1], "Rz", ""),
    ("B1", [1, -1, 1, 1, -1], "", "x²−y²"), ("B2", [1, -1, 1, -1, 1], "", "xy"),
    ("E", [2, 0, -2, 0, 0], "(x, y), (Rx, Ry)", "(xz, yz)")]),
 "C2h": _T([("E", 1, 3, 1, None), ("C2", 1, -1, 1, None), ("i", 1, -3, -1, None), ("σh", 1, 1, -1, None)],
   [("Ag", [1, 1, 1, 1], "Rz", "x², y², z², xy"), ("Bg", [1, -1, 1, -1], "Rx, Ry", "xz, yz"),
    ("Au", [1, 1, -1, -1], "z", ""), ("Bu", [1, -1, -1, 1], "x, y", "")]),
 "D3h": _T([("E", 1, 3, 1, None), ("2C3", 2, 0, 1, None), ("3C2", 3, -1, 1, None), ("σh", 1, 1, -1, None), ("2S3", 2, -2, -1, None), ("3σv", 3, 1, -1, None)],
   [("A1'", [1, 1, 1, 1, 1, 1], "", "x²+y², z²"), ("A2'", [1, 1, -1, 1, 1, -1], "Rz", ""),
    ("E'", [2, -1, 0, 2, -1, 0], "(x, y)", "(x²−y², xy)"), ("A1''", [1, 1, 1, -1, -1, -1], "", ""),
    ("A2''", [1, 1, -1, -1, -1, 1], "z", ""), ("E''", [2, -1, 0, -2, 1, 0], "(Rx, Ry)", "(xz, yz)")]),
 "D3d": _T([("E", 1, 3, 1, None), ("2C3", 2, 0, 1, None), ("3C2", 3, -1, 1, None), ("i", 1, -3, -1, None), ("2S6", 2, 0, -1, None), ("3σd", 3, 1, -1, None)],
   [("A1g", [1, 1, 1, 1, 1, 1], "", "x²+y², z²"), ("A2g", [1, 1, -1, 1, 1, -1], "Rz", ""),
    ("Eg", [2, -1, 0, 2, -1, 0], "(Rx, Ry)", "(x²−y², xy), (xz, yz)"), ("A1u", [1, 1, 1, -1, -1, -1], "", ""),
    ("A2u", [1, 1, -1, -1, -1, 1], "z", ""), ("Eu", [2, -1, 0, -2, 1, 0], "(x, y)", "")]),
 "D4h": _T([("E", 1, 3, 1, None), ("2C4", 2, 1, 1, None), ("C2", 1, -1, 1, None), ("2C2'", 2, -1, 1, True), ("2C2''", 2, -1, 1, False),
            ("i", 1, -3, -1, None), ("2S4", 2, -1, -1, None), ("σh", 1, 1, -1, None), ("2σv", 2, 1, -1, True), ("2σd", 2, 1, -1, False)],
   [("A1g", [1, 1, 1, 1, 1, 1, 1, 1, 1, 1], "", "x²+y², z²"), ("A2g", [1, 1, 1, -1, -1, 1, 1, 1, -1, -1], "Rz", ""),
    ("B1g", [1, -1, 1, 1, -1, 1, -1, 1, 1, -1], "", "x²−y²"), ("B2g", [1, -1, 1, -1, 1, 1, -1, 1, -1, 1], "", "xy"),
    ("Eg", [2, 0, -2, 0, 0, 2, 0, -2, 0, 0], "(Rx, Ry)", "(xz, yz)"), ("A1u", [1, 1, 1, 1, 1, -1, -1, -1, -1, -1], "", ""),
    ("A2u", [1, 1, 1, -1, -1, -1, -1, -1, 1, 1], "z", ""), ("B1u", [1, -1, 1, 1, -1, -1, 1, -1, -1, 1], "", ""),
    ("B2u", [1, -1, 1, -1, 1, -1, 1, -1, 1, -1], "", ""), ("Eu", [2, 0, -2, 0, 0, -2, 0, 2, 0, 0], "(x, y)", "")]),
 "Td": _T([("E", 1, 3, 1, None), ("8C3", 8, 0, 1, None), ("3C2", 3, -1, 1, None), ("6S4", 6, -1, -1, None), ("6σd", 6, 1, -1, None)],
   [("A1", [1, 1, 1, 1, 1], "", "x²+y²+z²"), ("A2", [1, 1, 1, -1, -1], "", ""),
    ("E", [2, -1, 2, 0, 0], "", "(2z²−x²−y², x²−y²)"), ("T1", [3, 0, -1, 1, -1], "(Rx, Ry, Rz)", ""),
    ("T2", [3, 0, -1, -1, 1], "(x, y, z)", "(xy, xz, yz)")]),
 "Oh": _T([("E", 1, 3, 1, None), ("8C3", 8, 0, 1, None), ("6C2", 6, -1, 1, None), ("6C4", 6, 1, 1, None), ("3C2(=C4²)", 3, -1, 1, None),
           ("i", 1, -3, -1, None), ("6S4", 6, -1, -1, None), ("8S6", 8, 0, -1, None), ("3σh", 3, 1, -1, None), ("6σd", 6, 1, -1, None)],
   [("A1g", [1, 1, 1, 1, 1, 1, 1, 1, 1, 1], "", "x²+y²+z²"), ("A2g", [1, 1, -1, -1, 1, 1, -1, 1, 1, -1], "", ""),
    ("Eg", [2, -1, 0, 0, 2, 2, 0, -1, 2, 0], "", "(2z²−x²−y², x²−y²)"), ("T1g", [3, 0, -1, 1, -1, 3, 1, 0, -1, -1], "(Rx, Ry, Rz)", ""),
    ("T2g", [3, 0, 1, -1, -1, 3, -1, 0, -1, 1], "", "(xz, yz, xy)"), ("A1u", [1, 1, 1, 1, 1, -1, -1, -1, -1, -1], "", ""),
    ("A2u", [1, 1, -1, -1, 1, -1, 1, -1, -1, 1], "", ""), ("Eu", [2, -1, 0, 0, 2, -2, 0, 1, -2, 0], "", ""),
    ("T1u", [3, 0, -1, 1, -1, -3, -1, 0, 1, 1], "(x, y, z)", ""), ("T2u", [3, 0, 1, -1, -1, -3, 1, 0, 1, -1], "", "")]),
}

def show_table(group):
    t = CHAR_TABLES[group]
    df = pd.DataFrame({c[0]: [int(v[k]) for v in t["irreps"].values()] for k, c in enumerate(t["classes"])},
                      index=list(t["irreps"].keys()))
    df["linear, rotations"] = list(t["linear"].values())
    df["quadratic"] = list(t["quadratic"].values())
    df.index.name = group
    return df

def group_operations(atoms, tol=0.08):
    """All symmetry operation matrices of a (non-linear) molecule, found by closing its symmetry elements under multiplication."""
    el = find_symmetry_elements(atoms, tol)
    gens = [Cn(a, n) for n, a in el["axes"]] + [sigma(p) for p in el["planes"]] + [Sn(a, n) for n, a in el["S"]]
    if el["inversion"]:
        gens.append(INVERSION)
    ops = [np.eye(3)]
    key = lambda M: tuple(np.round(M, 4).ravel() + 0.0)
    seen = {key(ops[0])}
    frontier = list(ops)
    while frontier:
        new = []
        for A in frontier:
            for B in gens:
                C = A @ B
                if key(C) not in seen and len(seen) < 200:
                    seen.add(key(C)); ops.append(C); new.append(C)
        frontier = new
    return ops

def conjugacy_classes(ops):
    key = lambda M: tuple(np.round(M, 4).ravel() + 0.0)
    left, classes = {key(g): g for g in ops}, []
    for g in ops:
        if key(g) not in left:
            continue
        cls = {}
        for h in ops:
            c = h @ g @ h.T
            cls[key(c)] = c
        for k in cls:
            left.pop(k, None)
        classes.append(list(cls.values()))
    return classes

def gamma_3N(atoms, tol=0.08):
    """Characters of Γ_3N, Γ_trans and Γ_rot, matched to the columns of the character table.
    Returns (group, DataFrame with one row per class: size, unmoved atoms, χ_xyz, χ_3N, χ_trans, χ_rot)."""
    group = point_group(atoms, tol)
    if group not in CHAR_TABLES:
        raise ValueError(f"No character table stored for {group}. Available: {list(CHAR_TABLES)}")
    t = CHAR_TABLES[group]
    classes = conjugacy_classes(group_operations(atoms, tol))
    info = []
    for cls in classes:
        R = cls[0]
        info.append(dict(size=len(cls), trace=round(float(np.trace(R))), det=round(float(np.linalg.det(R))),
                         unmoved=unmoved_atoms(atoms, R, tol)))
    rows = []
    used = set()
    for label, size, trace, det, prefer_more in t["classes"]:
        cands = [k for k, c in enumerate(info) if k not in used and c["size"] == size and c["trace"] == trace and c["det"] == det]
        if not cands:
            raise RuntimeError(f"Could not match class {label}")
        if prefer_more is not None and len(cands) > 1:
            cands.sort(key=lambda k: info[k]["unmoved"], reverse=prefer_more)
        k = cands[0]; used.add(k)
        c = info[k]
        rows.append({"class": label, "size": size, "unmoved atoms": c["unmoved"], "χ_xyz": trace,
                     "Γ_3N": c["unmoved"] * trace, "Γ_trans": trace, "Γ_rot": det * trace})
    return group, pd.DataFrame(rows).set_index("class")

def _reduce_ref(chars, group):
    t = CHAR_TABLES[group]
    sizes = np.array([c[1] for c in t["classes"]], float)
    h = sizes.sum()
    return {irr: int(round(np.sum(sizes * np.asarray(chars, float) * chi) / h)) for irr, chi in t["irreps"].items()}

def fmt_rep(counts):
    return " + ".join(f"{n if n > 1 else ''}{irr}" for irr, n in counts.items() if n) or "0"

def symmetry_displacement(atoms, group, irrep, seed=0, tol=0.08):
    """A displacement pattern that transforms as `irrep`, made with the projection operator on random displacements.
    Translations and rotations are projected out. Returns an (N, 3) array (normalized) or None."""
    ops = group_operations(atoms, tol)
    classes = conjugacy_classes(ops)
    t = CHAR_TABLES[group]
    info = [(len(c), round(float(np.trace(c[0]))), round(float(np.linalg.det(c[0]))), unmoved_atoms(atoms, c[0], tol)) for c in classes]
    # map every operation to its table column through gamma_3N's matching
    col_chars = dict(zip([c[0] for c in t["classes"]], t["irreps"][irrep]))
    matched = {}
    used = set()
    for label, size, trace, det, prefer_more in t["classes"]:
        cands = [k for k, c in enumerate(info) if k not in used and c[0] == size and c[1] == trace and c[2] == det]
        if prefer_more is not None and len(cands) > 1:
            cands.sort(key=lambda k: info[k][3], reverse=prefer_more)
        used.add(cands[0]); matched[cands[0]] = col_chars[label]
    rng = np.random.default_rng(seed)
    d = rng.standard_normal((len(atoms), 3))
    P = np.zeros_like(d)
    for k, cls in enumerate(classes):
        for R in cls:
            perm = permutation(atoms, R, tol)
            Rd = np.zeros_like(d)
            for i, j in enumerate(perm):
                Rd[j] = R @ d[i]
            P += matched[k] * Rd
    # remove rigid translation and rotation
    m = atoms.get_masses()[:, None]; pos = centered(atoms)
    basis = [np.tile(e, (len(atoms), 1)) for e in np.eye(3)] + [np.cross(e, pos) for e in np.eye(3)]
    B = np.array([(b * np.sqrt(m)).ravel() for b in basis]).T
    Q, _ = np.linalg.qr(B)
    v = (P * np.sqrt(m)).ravel()
    v = v - Q @ (Q.T @ v)
    if np.linalg.norm(v) < 1e-8:
        return None
    v = (v.reshape(-1, 3) / np.sqrt(m))
    return v / np.abs(v).max()

def draw_displacement(atoms, disp, ax=None, title=None, length=0.6, view=(20, 35)):
    import matplotlib.pyplot as plt
    ax = draw_molecule(atoms, ax=ax, labels=False, title=title, view=view, scale=0.8)
    pos = centered(atoms)
    ax.quiver(*pos.T, *(length * disp).T, color="tab:red", linewidth=2.5, arrow_length_ratio=0.3)
    return ax
