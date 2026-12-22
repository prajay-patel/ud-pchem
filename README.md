# ud-pchem
Physical Chemistry at the University of Dallas

Interactive Jupyter notebooks for the physical chemistry lecture sequence. The lab notebooks live in the separate CHE-3131 and CHE-3132 lab repositories.

| Folder | Course | Contents |
|---|---|---|
| [`CHE-3331/`](CHE-3331/) | CHE 3331: thermodynamics, gas laws, quantum, MO theory, statistical mechanics | 18 topic notebooks (T1–T3, T1b and T2b gas laws, work, engines and kinetic theory; Q1–Q4, Q6–Q8, Q2b, Q4b, Q6b and Q8b quantum and MO theory; S1 and S1b statistical mechanics) and the course scripts in `scripts/` that the notebooks download at run time |
| [`CHE-3332/Homework-Notebooks/`](CHE-3332/Homework-Notebooks/) | CHE 3332: kinetics, phase equilibria, solutions and materials, symmetry, group theory, spectroscopy | 18 homework companion notebooks, with course scripts |
| [`CHE-3332/Homework-Notebooks/`](CHE-3332/Homework-Notebooks/) | CHE 3332: kinetics, phase equilibria, solutions and materials, symmetry, group theory, spectroscopy | 17 homework companion notebooks, with course scripts for 01 to 10 |
| [`CHE-3332/Topic-Notebooks/`](CHE-3332/Topic-Notebooks/) | CHE 3332 | Q5 rotational spectroscopy, with its course script |
| [`CHE-3332/Computational-Chemistry/`](CHE-3332/Computational-Chemistry/) | Computational chemistry | Basis sets, ab initio methods and DFT notebooks (Psi4 or ChemCompute), plus the scripts that build them |

Each folder has its own README with topics, requirements and run instructions. Only student versions are published here; instructor keys are kept elsewhere.

## Running the notebooks

Open a notebook in JupyterLab, ChemCompute JupyterHub or Google Colab and run the cells from the top with **Shift + Enter**. Most notebooks need `numpy`, `scipy`, `pandas`, `matplotlib` and `ipywidgets`; the symmetry notebooks also need `ase`, the notebooks with a graded quiz install `jupyterquiz` themselves, and the MO, MP2 and computational chemistry notebooks use `psi4`. The boxed text uses MyST admonitions, which render with the `jupyterlab-myst` extension.
