import numpy as np
from numba import njit


@njit
def psi_0(r, a):
    return np.exp(-a * r)


@njit(fastmath=True)
def metropolis_1d(trial_wf, par, rng, nmc_steps=1000, verbose=False):
    xi = np.zeros(nmc_steps, dtype=np.float64)
    xi[0] = par
    delta = 1 / par * 2.5
    accepted = 0

    for n in range(nmc_steps - 1):
        x_curr = xi[n]
        x_trial = x_curr + rng.uniform(-delta, delta)
        if x_trial < 0.0:
            xi[n + 1] = xi[n]
        else:
            psi_curr = trial_wf(xi[n], par)
            psi_trial = trial_wf(x_trial, par)
            w = (x_trial / x_curr) ** 2 * (psi_trial / psi_curr) ** 2

            if w >= 1.0 or rng.random() < w:
                xi[n + 1] = x_trial
                accepted += 1
            else:
                xi[n + 1] = xi[n]

    if verbose:
        acc_ratio = accepted / (nmc_steps - 1)
        print("Acceptance ratio:", acc_ratio)

    return xi


@njit(fastmath=True)
def metropolis_3d(trial_wf, par, rng, nmc_steps=1000, verbose=False):
    xi = np.zeros((nmc_steps, 3), dtype=np.float64)
    xi[0] = np.array([par, 0.0, 0.0])
    delta = 1 / par * 1.5
    accepted = 0

    for n in range(nmc_steps - 1):
        x_curr = xi[n]
        x_trial = x_curr + rng.uniform(-delta, delta, size=3)
        r_trial = np.linalg.norm(x_trial)
        psi_curr = trial_wf(np.linalg.norm(x_curr), par)
        psi_trial = trial_wf(r_trial, par)
        w = ((psi_trial) / (psi_curr)) ** 2

        if w >= 1.0 or rng.random() < w:
            xi[n + 1] = x_trial
            accepted += 1
        else:
            xi[n + 1] = xi[n]

    if verbose:
        acc_ratio = accepted / (nmc_steps - 1)
        print("Acceptance ratio:", acc_ratio)

    return xi


@njit
def local_energy(par, r):
    return -0.5 * par**2 + (par - 1.0) / r


@njit
def energy(trial_wf, par, nmc_steps, n_eq, n_walkers, rng, radial=True):
    n_samples = nmc_steps - n_eq
    walker_means = np.empty(n_walkers, dtype=np.float64)
    walker_e2 = np.empty(n_walkers, dtype=np.float64)

    if radial:
        for w in range(n_walkers):
            xi = metropolis_1d(trial_wf, par, rng, nmc_steps)
            e_acc = 0.0
            e2_acc = 0.0
            for i in range(n_eq, nmc_steps):
                el = local_energy(par, xi[i])
                e_acc += el
                e2_acc += el**2
            walker_means[w] = e_acc / n_samples
            walker_e2[w] = e2_acc / n_samples
    else:
        for w in range(n_walkers):
            xi_3d = metropolis_3d(trial_wf, par, rng, nmc_steps)
            e_acc = 0.0
            e2_acc = 0.0
            for i in range(n_eq, nmc_steps):
                el = local_energy(par, np.linalg.norm(xi_3d[i]))
                e_acc += el
                e2_acc += el**2
            walker_means[w] = e_acc / n_samples
            walker_e2[w] = e2_acc / n_samples

    mean_energy = np.mean(walker_means)
    mean_e2 = np.mean(walker_e2)
    quantum_var = mean_e2 - mean_energy**2

    if n_walkers > 1:
        sq_diff = 0.0
        for w in range(n_walkers):
            sq_diff += (walker_means[w] - mean_energy) ** 2
        std_energy = np.sqrt(sq_diff / (n_walkers * (n_walkers - 1)))
    else:
        std_energy = 0.0

    return mean_energy, std_energy, quantum_var


@njit(fastmath=True)
def energy_par(trial_wf, par, nmc_steps, n_walkers, rng, n_eq=0, radial=True):
    n_par = par.shape[0]
    energies = np.empty(n_par, dtype=np.float64)
    stds_energy = np.empty(n_par, dtype=np.float64)
    quantum_variances = np.empty(n_par, dtype=np.float64)
    for i in range(n_par):
        energies[i], stds_energy[i], quantum_variances[i] = energy(
            trial_wf, par[i], nmc_steps, n_eq, n_walkers, rng, radial
        )
    return (energies, stds_energy, quantum_variances)
