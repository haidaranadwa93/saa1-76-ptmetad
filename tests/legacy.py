"""The calculations of the ORIGINAL scripts, copied as closely as possible.

The tests check that the new code gives the same numbers, i.e. that the
refactoring did not change the published analysis.
"""
import numpy as np
from scipy import linalg


def weights_1d_fes(bias, kbt):                      # 1d_FES-final.py L21-23
    weights = np.exp(bias / kbt)
    weights /= weights.sum()
    return weights


def fes_1d(combCV, weights, eq_steps, small_value=1e-10):   # 1d_FES-final.py L28-29
    value, bins = np.histogram(combCV[eq_steps:-1], bins=30, weights=weights[eq_steps:-1], density=True)
    return -np.log(np.where(value == 0, small_value, value)), bins


def fes_1d_upto(combCV, weights, eq_steps, end, small_value=1e-10):  # L65-87
    value, bins = np.histogram(combCV[eq_steps:end], bins=30, weights=weights[eq_steps:end], density=True)
    return -np.log(np.where(value == 0, small_value, value)), bins


def fes_2d(alpha, combCV, weights, eq_steps, bin_count=30):  # 2d_FES.py L33-35
    hist2, xedges, yedges = np.histogram2d(alpha[eq_steps:-1], combCV[eq_steps:-1],
                                           bins=[bin_count, bin_count],
                                           weights=weights[eq_steps:-1], density=True)
    with np.errstate(divide="ignore"):
        free_energy2 = -np.log(hist2)
    free_energy2 -= np.min(free_energy2)
    return free_energy2, xedges, yedges


def select(comb_values, a_values, r):               # select-conformers.py L22-25
    return np.where((comb_values >= r["comb_min"]) & (comb_values <= r["comb_max"]) &
                    (a_values >= r["alpha_min"]) & (a_values <= r["alpha_max"]))[0]


def round_trips(replica_temp):                      # num_round_trips_in_temp_space.py
    nrep = replica_temp.shape[1] - 1
    nframes = replica_temp.shape[0]
    states = np.zeros((nframes, nrep))
    up = np.zeros(nrep)
    down = np.zeros(nrep)
    for j in range(nframes):
        for k in range(1, nrep + 1):
            if int(replica_temp[j, k]) == 0:
                states[j, k - 1] = -1
                if states[j - 1, k - 1] == 1:
                    down[k - 1] += 1
            elif int(replica_temp[j, k]) == (replica_temp.shape[1] - 2):
                states[j, k - 1] = 1
                if states[j - 1, k - 1] == -1:
                    up[k - 1] += 1
            else:
                states[j, k - 1] = states[j - 1, k - 1]
    return up, down


def hlda(data1, data2, N=6, Npoints=10):            # 2_class_HLDA.py
    out = []
    for j in range(1, Npoints + 1):
        mu1 = np.zeros(N)
        Nstep1 = int(len(data1) / Npoints)
        for i in range(0, N):
            mu1[i] = np.mean(data1[0:j * Nstep1, i])
        Cov1 = np.cov(np.transpose(data1))
        mu2 = np.zeros(N)
        Nstep2 = int(len(data2) / Npoints)
        for i in range(0, N):
            mu2[i] = np.mean(data2[0:j * Nstep2, i])
        Cov2 = np.cov(np.transpose(data2))
        Cov_inv = np.linalg.inv(Cov1) + np.linalg.inv(Cov2)
        mutot = (mu1 + mu2) / 2.0
        between_class = np.outer((mu1 - mutot), (mu1 - mutot)) + np.outer((mu2 - mutot), (mu2 - mutot))
        tot_class = np.dot(Cov_inv, between_class)
        wt, vt = linalg.eig(tot_class)
        sidx = wt.argsort()[::-1]
        wt = np.real(wt[sidx])
        vt = np.real(vt[:, sidx])
        out.append((j * Nstep1, wt, np.transpose(vt)))
    return out


def averages(data):                                 # calculate_averages.py L13
    return np.mean(data, axis=0)
