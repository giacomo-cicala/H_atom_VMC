# Hydrogen Atom with Variational Monte Carlo

This project uses variational Monte Carlo (VMC) to estimate the hydrogen
ground-state energy with the trial wave function $\psi_\alpha(r)=e^{-\alpha r}$.
It scans the variational parameter $\alpha$ and compares Metropolis sampling
in two forms: a 1-D radial sampler that uses spherical symmetry and a 3-D
Cartesian sampler. The simulation evaluates the mean energy and quantum
variance; for the exact ground state it recovers $\alpha=1$ Bohr$^{-1}$ and
$E=-0.5$ Hartree.

## Repository structure

```text
.
├── .gitignore
├── README.md
├── requirements.txt       # Python dependencies
├── simulation/
│   ├── H_VMC.py           # VMC sampling and energy calculations
│   └── H_VMC.ipynb        # simulation, plots, and analysis
└── report/
    ├── .latexmkrc         # LaTeX output configuration
    ├── images/            # Generated plots included in the report
    └── report.tex         # Report source
```

## Set up the environment

From the repository root, create the virtual environment and install the
dependencies:

```sh
python3 -m venv env
env/bin/python -m pip install -r requirements.txt
```

Run the notebook cells to generate the plot PDFs in `report/images/`. Compile
the report from its directory with:

```sh
cd report
latexmk -pdf report.tex
```

