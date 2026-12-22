"""
mechanism_simulator.py: write a reaction mechanism as text and integrate it (used by Notebooks 03, 03b and 03c).
Students do not need to read or edit this file.
"""
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from IPython.display import Math, display
from scipy.integrate import solve_ivp

from pchem_common import chem


class Mechanism:
    """A reaction mechanism built from elementary steps written as text.

    One step per line:   A + B -> C ; k1        (irreversible)
                         A + B <=> C ; k1, km1  (reversible: forward and reverse constants)
    Stoichiometric coefficients are allowed: 2 Cl -> Cl2 ; k
    Every elementary step follows mass-action kinetics: rate = k × product of [reactant]^coefficient.
    """
    def __init__(self, text):
        self.steps, self.species = [], []
        for raw in text.strip().splitlines():
            line = raw.split("#")[0].strip()
            if not line:
                continue
            eq, ks = [s.strip() for s in line.split(";")]
            knames = [s.strip() for s in ks.split(",")]
            rev = "<=>" in eq
            lhs, rhs = [s.strip() for s in eq.split("<=>" if rev else "->")]
            L, Rr = self._side(lhs), self._side(rhs)
            self.steps.append((L, Rr, knames[0]))
            if rev:
                if len(knames) < 2:
                    raise ValueError(f"Reversible step needs two rate constants: {raw}")
                self.steps.append((Rr, L, knames[1]))
        self.index = {s: i for i, s in enumerate(self.species)}
        self.k_names = [s[2] for s in self.steps]

    def _side(self, txt):
        out = {}
        for term in txt.split(" + "):
            term = term.strip()
            m = re.match(r"^(\d+)\s*(\S+)$", term)
            n, sp = (int(m.group(1)), m.group(2)) if m else (1, term)
            if sp not in self.species:
                self.species.append(sp)
            out[sp] = out.get(sp, 0) + n
        return out

    def step_rates(self, c, k):
        r = []
        for L, _, kn in self.steps:
            v = k[kn]
            for sp, n in L.items():
                v = v * c[self.index[sp]] ** n
            r.append(v)
        return np.array(r)

    def rhs(self, t, c, k):
        r = self.step_rates(c, k)
        d = np.zeros(len(self.species))
        for (L, Rr, _), v in zip(self.steps, r):
            for sp, n in L.items():
                d[self.index[sp]] -= n * v
            for sp, n in Rr.items():
                d[self.index[sp]] += n * v
        return d

    def show(self):
        """Print the rate equation that mass-action kinetics gives for every species."""
        def term(L, kn):
            s = f"k_{{{kn[1:]}}}" if kn.startswith("k") and len(kn) > 1 else kn
            for sp, n in L.items():
                s += f"[\\mathrm{{{sp}}}]" + (f"^{n}" if n > 1 else "")
            return s
        for sp in self.species:
            parts = []
            for L, Rr, kn in self.steps:
                net = Rr.get(sp, 0) - L.get(sp, 0)
                if net:
                    coef = "" if abs(net) == 1 else f"{abs(net)}"
                    parts.append(("+ " if net > 0 else "- ") + coef + term(L, kn))
            rhs = " ".join(parts).lstrip("+ ") if parts else "0"
            display(Math(f"\\frac{{d[\\mathrm{{{sp}}}]}}{{dt}} = {rhs}"))

    def simulate(self, y0, k, t_end, n=400, log_time=False, t_start=None):
        """Integrate from the initial concentrations y0 (dict; missing species start at 0).
        Returns a DataFrame with one column per species, indexed by time."""
        missing = [kn for kn in self.k_names if kn not in k]
        if missing:
            raise KeyError(f"Give a value for rate constant(s): {missing}")
        c0 = np.array([float(y0.get(sp, 0.0)) for sp in self.species])
        if log_time:
            t = np.logspace(np.log10(t_start or t_end * 1e-6), np.log10(t_end), n)
            t = np.concatenate([[0.0], t])
        else:
            t = np.linspace(0, t_end, n)
        sol = solve_ivp(self.rhs, (0, t_end), c0, args=(k,), t_eval=t, method="LSODA",
                        rtol=1e-8, atol=1e-14 * max(1.0, c0.max()))
        df = pd.DataFrame(sol.y.T, index=pd.Index(sol.t, name="t (s)"), columns=self.species)
        return df

    def kmc(self, n0, k, t_end=np.inf, rng=None, max_events=200_000):
        """Kinetic Monte Carlo (Gillespie) with whole numbers of molecules n0 and rate constants k per molecule or per pair.
        A step that uses 2 X has the rate k n(n - 1), the number version of k[X]^2.
        Returns a DataFrame with one row per event: the time, the step that happened (1, 2, ...) and every count."""
        rng = rng or np.random.default_rng()
        n = [int(n0.get(sp, 0)) for sp in self.species]
        steps = [([(self.index[sp], m) for sp, m in L.items()],
                  [(self.index[sp], R.get(sp, 0) - L.get(sp, 0)) for sp in {**L, **R}], k[kn]) for L, R, kn in self.steps]
        t, rows = 0.0, [(0.0, 0, *n)]
        while len(rows) <= max_events:
            rates = []
            for used, _, kv in steps:
                a = kv
                for i, m in used:
                    for q in range(m):
                        a *= n[i] - q
                rates.append(a)
            total = sum(rates)
            if total <= 0:
                break
            t += rng.exponential(1 / total)
            if t > t_end:
                break
            pick, s = rng.random() * total, 0
            while s < len(rates) - 1 and pick >= rates[s]:
                pick -= rates[s]
                s += 1
            for i, d in steps[s][1]:
                n[i] += d
            rows.append((t, s + 1, *n))
        return pd.DataFrame(rows, columns=["t (s)", "step", *self.species])

    def rate_of(self, species, conc_row, k):
        """d[species]/dt evaluated at one row of a simulation (a pandas Series)."""
        c = np.array([conc_row[sp] for sp in self.species])
        return self.rhs(0, c, k)[self.index[species]]


def plot_conc(df, species=None, log_time=False, log_conc=False, ax=None, **kw):
    """Plot concentrations from Mechanism.simulate()."""
    if ax is None:
        fig, ax = plt.subplots()
    for sp in species or df.columns:
        ax.plot(df.index, df[sp], lw=2.5, label=chem(sp), **kw)
    if log_time:
        ax.set_xscale("log")
    if log_conc:
        ax.set_yscale("log")
    ax.set_xlabel("time (s)"); ax.set_ylabel("concentration (M)"); ax.legend()
    return ax


def measure_rate(mech, y0, k, species, t_probe, t_end=None):
    """Simulate, then report d[species]/dt at time t_probe (a 'measured' rate)."""
    df = mech.simulate(y0, k, t_end or t_probe, n=2, log_time=False)
    return mech.rate_of(species, df.iloc[-1], k)
