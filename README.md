# Hydrogen Atom with Variational Monte Carlo

This project estimates the hydrogen ground-state energy using variational Monte
Carlo. It scans the exponential trial wave function over its variational
parameter and compares radial 1-D and Cartesian 3-D Metropolis sampling.

## Repository structure

```text
.
├── requirements.txt       # Python dependencies
├── simulation/
│   ├── H_VMC.py           # VMC methods and estimators
│   └── H_VMC.ipynb        # Parameter scans and plots
└── report/
    ├── report.tex         # Report source
    └── images/            # Generated plots
```

## Set up the environment

From the repository root, create the virtual environment and install the
dependencies:

```sh
python3 -m venv env
env/bin/python -m pip install -r requirements.txt
```
