# Hydrogen atom with Variational Monte Carlo

This project estimates the hydrogen ground-state energy using variational Monte
Carlo. It scans the exponential trial wave function over its variational
parameter and compares radial 1-D and Cartesian 3-D Metropolis sampling.

## Repository structure

- `simulation/H_VMC.py` contains the trial wave function, Metropolis samplers,
  local-energy calculation, and energy estimators.
- `simulation/H_VMC.ipynb` runs the parameter scan, compares the two sampling
  methods, and generates the plots.
- `report/images/` stores the generated plots.
- `requirements.txt` lists the Python dependencies.

## Set up the environment

From the repository root, create and activate a virtual environment, then
install the project dependencies and Jupyter:

```sh
python3 -m venv env
source env/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt jupyter ipykernel
python -m ipykernel install --user --name hydrogen-vmc --display-name "Python (Hydrogen VMC)"
```

## Run the analysis

With the environment activated, launch the notebook from `simulation/` so its
imports and relative output path resolve correctly:

```sh
cd simulation
jupyter lab H_VMC.ipynb
```

Run the notebook cells in order. The comparison plots are saved under
`report/images/`.
