"""
molecule_by_molecule.py: course script for Notebook 03c, "Reactions One Molecule at a Time".
Loaded in the notebook with:  %run molecule_by_molecule.py
Students do not need to read or edit this file.
"""
from mechanism_simulator import *
from pchem_common import *
from pchem_common import _run_in_notebook

# Chlorination of vinyl chloride (HW 4, Problem 7). R is the radical C2H3Cl2.
_CHAIN = Mechanism("""
Cl2 -> Cl + Cl ; k1
Cl + VC -> R ; k2
R + Cl2 -> P + Cl ; k3
R + R -> dimer ; k4
""")
K = {"k1": 0.002, "k2": 0.05, "k3": 0.01, "k4": 0.05}      # per second, for each molecule or pair of molecules
START = {"Cl2": 200, "VC": 400, "Cl": 0, "R": 0, "P": 0, "dimer": 0}
CHANGES = [{"Cl2": -1, "Cl": +2}, {"Cl": -1, "VC": -1, "R": +1}, {"R": -1, "Cl2": -1, "P": +1, "Cl": +1}, {"R": -2, "dimer": +1}]
_NAMES = {"Cl2": "Cl$_2$", "VC": "C$_2$H$_3$Cl", "Cl": "Cl·", "R": "C$_2$H$_3$Cl$_2$·", "P": "C$_2$H$_3$Cl$_3$", "dimer": "C$_4$H$_6$Cl$_4$"}
_COLORS = {"Cl2": "C2", "VC": "0.75", "Cl": "C1", "R": "C3", "P": "C0", "dimer": "k"}


def _rates(n):
    return np.array([K["k1"] * n["Cl2"], K["k2"] * n["Cl"] * n["VC"], K["k3"] * n["R"] * n["Cl2"], K["k4"] * n["R"] * (n["R"] - 1)])


def run_kmc(start, step_rates, next_event, t_end=60, seed=None):
    """Repeat next_event() until t_end. Returns one row per event: time, step number (1 to 4) and all counts."""
    rng, n, t = np.random.default_rng(seed), dict(start), 0.0
    rows = [{"t (s)": 0.0, "step": 0, **n}]
    while True:
        rates = step_rates(n)
        if rates is ... or sum(rates) <= 0:
            break
        event = next_event(np.asarray(rates, float), rng)
        if event is ... or event[0] is ...:
            break
        t += event[0]
        if t > t_end:
            break
        for name, change in CHANGES[event[1]].items():
            n[name] += change
        rows.append({"t (s)": t, "step": event[1] + 1, **n})
    return pd.DataFrame(rows)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_r = np.array([1.0, 3.0, 0.0, 6.0])
_rng = np.random.default_rng(0)
_ev = [next_event(_r, _rng) for _ in range(4000)]
if any(e is ... or e[0] is ... or e[1] is ... for e in _ev):
    print("[To do] next_event: not done yet.")
else:
    _dt, _s = np.array([e[0] for e in _ev], float), np.array([e[1] for e in _ev])
    check_property("waiting time", abs(_dt.mean() * 10 - 1) < 0.08 and abs(_dt.std() * 10 - 1) < 0.12,
                   "the average is 1/total, with the right spread.", "use rng.exponential with an average of 1/total.")
    check_property("choice of step", np.allclose([np.mean(_s == i) for i in range(4)], _r / 10, atol=0.03),
                   "fast steps are picked more often.", "each step's probability is its rate divided by the total.")
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_events() ----
_CODE_explore_events = r'''
_small = {"Cl2": 30, "VC": 45}
_movie = _CHAIN.kmc(_small, {"k1": 0.02, "k2": 0.5, "k3": 0.05, "k4": 0.1}, rng=np.random.default_rng(8))
_STEP_TEXT = {0: "start", 1: "step 1: Cl$_2$ splits", 2: "step 2: Cl· adds to C$_2$H$_3$Cl", 3: "step 3: the radical takes Cl from Cl$_2$",
              4: "step 4: two radicals join"}

def _explore_events_plot(event=0):
    row = _movie.iloc[event]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw={"width_ratios": [1, 1.4]})
    kinds = [s for s in _COLORS for _ in range(int(row[s]))]
    spots = np.random.default_rng(1).permutation(81)[:len(kinds)]
    for s in _COLORS:
        at = spots[[k == s for k in kinds]]
        ax1.scatter(at % 9, at // 9, s=230 if s in ("Cl", "R") else 120, color=_COLORS[s], edgecolors="k", label=f"{_NAMES[s]}: {len(at)}")
    ax1.set_xticks([]); ax1.set_yticks([]); ax1.set_xlim(-0.7, 8.7); ax1.set_ylim(-0.7, 8.7)
    ax1.set_title(f"t = {row['t (s)']:.2f} s,  {_STEP_TEXT[int(row['step'])]}", fontsize=13)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=3, fontsize=11)
    past = _movie.iloc[1:event + 1]
    for i in (1, 2, 3, 4):
        now = past[past["step"] == i]
        ax2.plot(now["t (s)"], now["step"], "|", ms=30, mew=2.5, color=("C2", "C1", "C0", "k")[i - 1])
    ax2.set_yticks([1, 2, 3, 4], ["1 initiation", "2 propagation", "3 propagation", "4 termination"])
    ax2.set_ylim(0.4, 4.6); ax2.set_xlim(0, _movie["t (s)"].iloc[-1] * 1.02); ax2.set_xlabel("time (s)")
    plt.tight_layout(); plt.show()

interact(_explore_events_plot, event=IntSlider(value=0, min=0, max=len(_movie) - 1, description="event"));
'''

def explore_events():
    _run_in_notebook(_CODE_explore_events)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_cases = [dict(START, Cl=2, R=3), dict(START, Cl2=50, VC=10, Cl=1, R=1), dict(START, R=4)]
check_function("step_rates", step_rates, _rates, [(c,) for c in _cases], hint="Step 4 needs a pair: use k4 * n['R'] * (n['R'] - 1).")
if run is ... or len(run) < 2:
    print("[To do] run: not done yet.")
else:
    check_value("n_start", n_start, int((run["step"] == 1).sum()), hint="Count the rows where step is 1.")
    check_value("n_product", n_product, int((run["step"] == 3).sum()), hint="Which step makes the product?")
    check_value("chain_length", chain_length, (run["step"] == 3).sum() / (run["step"] == 1).sum())
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- explore_average() ----
_CODE_explore_average = r'''
def _explore_average_plot(Cl2=200, VC=400, size=1):
    k = {"k1": K["k1"], "k2": K["k2"] / size, "k3": K["k3"] / size, "k4": K["k4"] / size}
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.2))
    rng = np.random.default_rng(4)
    for i in range(6):
        run = _CHAIN.kmc({"Cl2": Cl2 * size, "VC": VC * size}, k, t_end=20, rng=rng)
        for ax, s in ((ax1, "P"), (ax2, "R")):
            ax.step(run["t (s)"], run[s] / size, where="post", color=_COLORS[s], alpha=0.35, lw=1.2, label="kinetic Monte Carlo (6 runs)" if i == 0 else None)
    ode = _CHAIN.simulate({"Cl2": Cl2, "VC": VC}, K, t_end=20)
    for ax, s in ((ax1, "P"), (ax2, "R")):
        ax.plot(ode.index, ode[s], "k--", lw=2.5, label="rate equations")
        ax.set_xlabel("time (s)"); ax.legend(loc="upper left", fontsize=11)
    ax1.set_ylabel(_NAMES["P"] + " (relative amount)"); ax2.set_ylabel(_NAMES["R"] + " (relative amount)")
    ax1.set_ylim(0, 180); ax2.set_ylim(0, 14)
    slope = np.gradient(ode["P"], ode.index).max()
    plot_note(ax1, f"fastest rate = {slope:.2f} s$^{{-1}}$", loc="lower right")
    plt.tight_layout(); plt.show()

interact(_explore_average_plot, Cl2=Dropdown(options=[50, 100, 200, 400], value=200, description="Cl₂"),
         VC=Dropdown(options=[200, 400, 800], value=400, description="C₂H₃Cl"),
         size=Dropdown(options=[("1×", 1), ("5×", 5), ("20×", 20)], value=1, description="sample size"));
'''

def explore_average():
    _run_in_notebook(_CODE_explore_average)


def show_kmc(mechanism, start, k, t_end=np.inf, species=None, seed=None):
    """Run a mechanism written as text, molecule by molecule, and plot the counts."""
    mech = Mechanism(mechanism)
    run = mech.kmc(start, k, t_end, np.random.default_rng(seed), max_events=20_000)
    fig, ax = plt.subplots()
    for s in species or mech.species:
        ax.step(run["t (s)"], run[s], where="post", lw=2, label=chem(s))
    ax.set_xlabel("time (s)"); ax.set_ylabel("number of molecules"); ax.legend()
    plt.show()
    return run


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["03c"] = [
    quiz_number("Three steps have rates of 2.0, 5.0 and 1.0 per second. What is the average waiting time until the next event, in seconds?"),
    quiz_number("In question 1, what is the probability that the next event is the second step (as a number from 0 to 1)?"),
    quiz_number("In a run of the chain reaction, step 1 happened 12 times and step 3 happened 300 times. How many product molecules formed for each Cl₂ that split in step 1?"),
    quiz_choice("Why does one kinetic Monte Carlo run look smoother when it has more molecules?",
                "Each molecule reacts more slowly", "Random differences between events average out",
                "The rate constants become more accurate", "Fewer events happen"),
]
