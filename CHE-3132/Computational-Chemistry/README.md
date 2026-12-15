# Computational Chemistry Notebooks

| # | Notebook | Topics |
|---|---|---|
| 01 | [Basis Sets](notebooks/01_Basis_Sets.ipynb) | Hartree–Fock energy of H vs. basis set, basis-set size and run time, convergence toward the CBS limit |
| 02 | [Ab Initio Methods](notebooks/02_Ab_Initio_Methods.ipynb) | correlation energy recovered by post-HF methods, cost scaling vs. accuracy |
| 03 | [Density Functional Theory](notebooks/03_Density_Functional_Theory.ipynb) | dipole moments up Jacob's ladder of functionals, comparison with ab initio results |

Every exercise can be done by running Psi4 inside the notebook, or by running the job on the ChemCompute website and uploading the output file or typing in the numbers.

`builder/` holds the scripts that generate the notebooks (`python nb01_basis_sets.py` writes to `notebooks/`). The helper files are pasted into each notebook's setup cell.
