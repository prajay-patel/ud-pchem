# ---------------------------------------------------------------
# Psi4 runner (you do NOT need to understand this code!)
# run_psi4(...) runs one calculation and returns the same kind of
# results that read_output(...) gets from a ChemCompute output file.
# ---------------------------------------------------------------
import time, re, os
try:
    import psi4
    psi4.set_memory("2 GB")
    psi4.core.be_quiet()
    PSI4_OK = True
    print(f"✅ Psi4 {psi4.__version__} is ready.")
except ImportError:
    PSI4_OK = False
    print("ℹ️  Psi4 is not installed here, so Option A won't work.")
    print("   You can still use Option B (ChemCompute output files or typed values).")

os.makedirs("psi4_outputs", exist_ok=True)

def _safe(name):
    return re.sub(r"[^A-Za-z0-9_.+-]", "_", name)

def _has(var):
    try:
        return psi4.core.has_variable(var)
    except AttributeError:
        return psi4.core.has_scalar_variable(var)

def run_psi4(geometry, method="scf", basis="cc-pVDZ", charge=0, multiplicity=1,
             reference=None, dipole=False, label=None, outfile=None, show=True):
    """Run ONE Psi4 single-point calculation and return a dictionary of results."""
    if not PSI4_OK:
        raise RuntimeError("Psi4 is not available here. Use Option B instead.")
    label = label or f"{method}_{basis}"
    outfile = outfile or f"psi4_outputs/{_safe(label)}.out"
    psi4.core.clean()
    psi4.core.clean_variables()
    psi4.core.clean_options()
    psi4.set_output_file(outfile, append=True)
    mol = psi4.geometry(f"{charge} {multiplicity}\n{geometry.strip()}")
    if reference is None:
        reference = "rhf" if multiplicity == 1 else "uhf"
    psi4.set_options({"basis": basis, "reference": reference})
    start = time.time()
    energy, wfn = psi4.energy(method, molecule=mol, return_wfn=True)
    r = {"program": "Psi4 (this notebook)", "method": method, "basis": basis,
         "charge": charge, "multiplicity": multiplicity,
         "n_basis_functions": wfn.basisset().nbf(), "final_energy": energy}
    for key, var in [("scf_energy", "SCF TOTAL ENERGY"), ("mp2_energy", "MP2 TOTAL ENERGY"),
                     ("ccsd_energy", "CCSD TOTAL ENERGY"), ("ccsd_t_energy", "CCSD(T) TOTAL ENERGY")]:
        r[key] = psi4.variable(var) if _has(var) else None
    if dipole:
        psi4.oeprop(wfn, "DIPOLE")
        mu = wfn.variable("CURRENT DIPOLE")
        try:
            mu = [float(x) for x in mu.np.ravel()]
        except AttributeError:
            mu = [float(x) for x in mu]
        r["dipole_debye"] = AU_TO_DEBYE * sum(x * x for x in mu) ** 0.5
    r["wall_time_s"] = time.time() - start
    r["file"] = outfile
    r["s2_expected"] = r["s2_observed"] = None
    if reference.lower() in ("uhf", "uks"):
        with open(outfile, errors="replace") as f:
            text = f.read()
        r["s2_expected"] = _last(r"@S\^2 Expected:\s*(-?[\d.E+-]+)", text)
        r["s2_observed"] = _last(r"@S\^2 Observed:\s*(-?[\d.E+-]+)", text)
    if show:
        extra = f"   μ = {r['dipole_debye']:.4f} D" if dipole else ""
        print(f"  ✔ {label:28s} E = {energy:.6f} Eh   ({r['wall_time_s']:.1f} s){extra}")
    return r
