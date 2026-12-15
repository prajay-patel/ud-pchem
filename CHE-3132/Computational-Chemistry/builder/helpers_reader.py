# ---------------------------------------------------------------
# Output-file reader (you do NOT need to understand this code!)
# It reads a Psi4 output file (from ChemCompute or from this
# notebook) or an ORCA output file and pulls out the numbers.
# ---------------------------------------------------------------
import re, os

HARTREE_TO_EV = 27.211386       # 1 Hartree ≈ 27.2 eV
HARTREE_TO_KCAL = 627.5095      # 1 Hartree = 627.5095 kcal/mol
AU_TO_DEBYE = 2.5417464519      # 1 atomic unit of dipole = 2.5417 Debye

def _last(pattern, text, flags=0, cast=float):
    hits = re.findall(pattern, text, flags)
    return cast(hits[-1]) if hits else None

def _first(pattern, text, flags=0, cast=float):
    m = re.search(pattern, text, flags)
    return cast(m.group(1)) if m else None

def _hms_to_seconds(s):
    parts = [float(p) for p in s.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0.0)
    return parts[0] * 3600 + parts[1] * 60 + parts[2]

def _read_psi4(text):
    r = {"program": "Psi4"}
    r["charge"] = _first(r"Charge\s*=\s*(-?\d+)", text, cast=int)
    r["multiplicity"] = _first(r"Multiplicity\s*=\s*(\d+)", text, cast=int)
    r["basis"] = _first(r"==> Primary Basis <==\s*\n\s*Basis Set:\s*(\S+)", text, cast=str)
    r["n_basis_functions"] = _first(r"==> Primary Basis <==.*?Number of basis functions?:\s*(\d+)",
                                    text, re.S, cast=int)
    r["functional"] = _first(r"=> Composite Functional:\s*(\S+)\s*<=", text, cast=str)
    # The first SCF (HF or DFT) energy in the file
    r["scf_energy"] = _first(r"@\S*?(?:RHF|UHF|ROHF|RKS|UKS)\s+Final Energy:\s*(-?\d+\.\d+)", text)
    # MP2: from the DF-MP2 module, the conventional MP2 module, or the coupled-cluster module
    mp2 = _first(r"DF-MP2 Energies.*?Total Energy\s*=\s*(-?\d+\.\d+)", text, re.S)
    if mp2 is None:
        mp2 = _last(r"MP2 [Tt]otal [Ee]nergy\s*(?:\(a\.u\.\))?\s*[=:]\s*(-?\d+\.\d+)", text)
    r["mp2_energy"] = mp2
    r["ccsd_energy"] = _last(r"\*\s*CCSD total energy\s*=\s*(-?\d+\.\d+)", text)
    r["ccsd_t_energy"] = _last(r"\*\s*CCSD\(T\) total energy\s*=\s*(-?\d+\.\d+)", text)
    # Dipole moment (newer Psi4 prints atomic units; older Psi4 prints Debye)
    mag = _last(r"Magnitude\s*:\s*(-?\d+\.\d+)", text)
    if mag is not None:
        r["dipole_debye"] = mag * AU_TO_DEBYE
    else:
        r["dipole_debye"] = _last(r"Dipole Moment: \[D\]\s*\n\s*X:.*?Total:\s*(-?\d+\.\d+)", text, re.S)
    wall = _first(r"Psi4 wall time for execution:\s*([\d:.]+)", text, cast=str)
    if wall is not None:
        r["wall_time_s"] = _hms_to_seconds(wall)
    else:
        r["wall_time_s"] = _last(r"Total time:.*?wall time\s*=\s*(\d+\.?\d*)\s*seconds", text, re.S)
    r["s2_expected"] = _first(r"@S\^2 Expected:\s*(-?[\d.E+-]+)", text)
    r["s2_observed"] = _first(r"@S\^2 Observed:\s*(-?[\d.E+-]+)", text)
    r["finished_ok"] = "exiting successfully" in text
    # "Final single point energy" = the most correlated energy found in the file
    for key in ["ccsd_t_energy", "ccsd_energy", "mp2_energy", "scf_energy"]:
        if r[key] is not None:
            r["final_energy"] = r[key]
            break
    else:
        r["final_energy"] = None
    return r

def _read_orca(text):
    r = {"program": "ORCA"}
    r["charge"] = _first(r"Total Charge\s+Charge\s+\.+\s*(-?\d+)", text, cast=int)
    r["multiplicity"] = _first(r"Multiplicity\s+Mult\s+\.+\s*(\d+)", text, cast=int)
    keywords = " ".join(re.findall(r"\|\s*\d+>\s*!(.*)", text))
    r["keywords"] = keywords.strip() or None
    r["n_basis_functions"] = _first(r"Number of basis functions\s+\.+\s*(\d+)", text, cast=int)
    r["final_energy"] = _last(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    r["scf_energy"] = _last(r"Total Energy\s*:\s*(-?\d+\.\d+) Eh", text)
    r["dipole_debye"] = _last(r"Magnitude \(Debye\)\s*:\s*(-?\d+\.\d+)", text)
    m = re.findall(r"TOTAL RUN TIME:\s*(\d+) days (\d+) hours (\d+) minutes (\d+) seconds (\d+) msec", text)
    if m:
        d, h, mi, s, ms = (int(x) for x in m[-1])
        r["wall_time_s"] = d * 86400 + h * 3600 + mi * 60 + s + ms / 1000
    else:
        r["wall_time_s"] = None
    r["finished_ok"] = "ORCA TERMINATED NORMALLY" in text
    return r

def read_output(filename, show=True):
    """Read a Psi4 or ORCA output file and return its key numbers."""
    if not os.path.exists(filename):
        print(f"❌ I can't find a file called '{filename}'.")
        print("   Check the spelling, and make sure you uploaded it to the same folder as this notebook.")
        print("   Files in this folder:", sorted(os.listdir(".")))
        return None
    with open(filename, errors="replace") as f:
        text = f.read()
    if "O   R   C   A" in text or "ORCA TERMINATED" in text:
        r = _read_orca(text)
    elif "Psi4" in text or "PSI4" in text:
        r = _read_psi4(text)
    else:
        print(f"❌ '{filename}' doesn't look like a Psi4 or ORCA output file.")
        return None
    r["file"] = filename
    if show:
        print(f"📄 {filename}  ({r['program']})")
        if not r.get("finished_ok"):
            print("   ⚠️  This calculation may NOT have finished normally. Check the end of the file.")
        labels = [("charge", "Charge", "{}"), ("multiplicity", "Multiplicity", "{}"),
                  ("basis", "Basis set", "{}"), ("functional", "Functional", "{}"),
                  ("keywords", "ORCA keywords", "{}"),
                  ("n_basis_functions", "Number of basis functions", "{}"),
                  ("scf_energy", "HF/DFT (SCF) energy (Eh)", "{:.6f}"),
                  ("mp2_energy", "MP2 energy (Eh)", "{:.6f}"),
                  ("ccsd_energy", "CCSD energy (Eh)", "{:.6f}"),
                  ("ccsd_t_energy", "CCSD(T) energy (Eh)", "{:.6f}"),
                  ("final_energy", "Final single point energy (Eh)", "{:.6f}"),
                  ("s2_expected", "<S^2> expected", "{:.4f}"),
                  ("s2_observed", "<S^2> observed (UHF)", "{:.4f}"),
                  ("dipole_debye", "Dipole moment (D)", "{:.4f}"),
                  ("wall_time_s", "Wall time (s)", "{:.2f}")]
        for key, label, fmt in labels:
            if r.get(key) is not None:
                print(f"   {label:32s} {fmt.format(r[key])}")
    return r
