
import numpy as np
import itertools

import src.unit_conv as conv
from src.plt_setup import def_mplt_style
from src.simple import evalVdd

import matplotlib.pyplot as plt
from pathlib import Path
import pickle
import argparse

def_mplt_style()

parser = argparse.ArgumentParser()
parser.add_argument("input_file_gs", type=Path)
parser.add_argument("input_file_re", type=Path)
parser.add_argument("output_dir", type=Path)
parser.add_argument("droplet_height", type=float)
parser.add_argument("n_part", type=float)
parser.add_argument("-v", "--verbose", action="store_true")
args = parser.parse_args()

proj_root = Path(__file__).parents[1]
fname_gs = args.input_file_gs
fname_re = args.input_file_re
out_name = args.output_dir
droplet_height = args.droplet_height
n_part = args.n_part
verbose = args.verbose

with open(fname_gs, "rb") as f:
    gsruns = pickle.load(f)
with open(fname_re, "rb") as f:
    reruns = pickle.load(f)

# ====================================================
# energies
# ====================================================
xr = [run["r_right"][0][:] for run in reruns]
xr = list(itertools.chain.from_iterable(xr))
xr = np.array(xr)
xl = [run["r_left"][0][:] for run in reruns]
xl = list(itertools.chain.from_iterable(xl))
xl = np.array(xl)

vdd_quant = [run["energies"]["dipole"] for run in reruns]
vdd_quant = list(itertools.chain.from_iterable(vdd_quant))
vdd_quant = np.array(vdd_quant)
vdd_quant = np.real(vdd_quant)*conv.hartree_to_nK/n_part

vdd_quant_left = [run["energies"]["dipole_left"] for run in reruns]
if vdd_quant_left[0] is not None:
    vdd_quant_left = list(itertools.chain.from_iterable(vdd_quant_left))
    vdd_quant_left = np.array(vdd_quant_left)
    vdd_quant_left = np.real(vdd_quant_left)*conv.hartree_to_nK/n_part
    left_present = True
else:
    left_present = False

vdd_quant_right = [run["energies"]["dipole_right"] for run in reruns]
if vdd_quant_right[0] is not None:
    vdd_quant_right = list(itertools.chain.from_iterable(vdd_quant_right))
    vdd_quant_right = np.array(vdd_quant_right)
    vdd_quant_right = np.real(vdd_quant_right)*conv.hartree_to_nK/n_part
    right_present = True
else:
    right_present = False

if left_present and right_present:
    vdd_quant_inner = vdd_quant_left + vdd_quant_right
    vdd_quant_inter = vdd_quant - vdd_quant[0] -\
        vdd_quant_inner + vdd_quant_inner[0]

# add zero timestep at [0] for loop simplicity then ignore later
timestamps = [[0]]
for run in reruns:
    timestamps.append(np.arange(run["n_steps"] + 1)*run["timestep"]
                      + timestamps[-1][-1])

timestamps = timestamps[1:]
timestamps = np.concatenate(timestamps)*conv.jat_to_ms

# ===================================================
# psi final cross-sectoins
# ===================================================
psi_final = gsruns[-1]["psi_final"]
rho_final = np.abs(psi_final.values)**2*conv.dens2mum

leftx = slice(None, int(rho_final.shape[0]/2), None)

rho_left = rho_final[leftx, :, :]

l_max_loc = np.argmax(rho_left)
l_max_loc = np.unravel_index(l_max_loc, rho_left.shape)

n_core = 0
n_slice = (1+2*n_core)**2
left_core = [slice(x-n_core, x+n_core+1, None) for x in l_max_loc[:2]]

left_max = l_max_loc[:2]

lmaxx1 = np.zeros(rho_left.shape[2])
lmax1 = np.zeros(rho_left.shape[2])
lfull1 = np.zeros(rho_left.shape[2])
nl = rho_left.shape[0]*rho_left.shape[1]

for i in range(rho_left.shape[2]):
    lmaxx1[i] = rho_left[*left_max, i]
    lmax1[i] = 1./n_slice*np.sum(rho_left[*left_core, i])

z_left = psi_final.blc[2] +\
    psi_final.dr[2]*np.arange(1, 1 + rho_left.shape[2])

if left_present and right_present:
    # ===========================================================
    # dd dopas
    # ===========================================================
    dt = timestamps[4] - timestamps[3]
    test_heights = np.linspace(0.7*droplet_height, 1.3*droplet_height, 100)
    norms = np.zeros_like(test_heights)

    for i, h_eff in enumerate(test_heights):
        vdd_classic = evalVdd(xr - xl, h_eff, n_part)/n_part
        vdd_classic -= vdd_classic[0]
        norms[i] = np.sqrt(1/vdd_classic.shape[0] *
                           np.sum((vdd_classic - vdd_quant_inter)**2))

    # second step of finding min
    minloc = np.argmin(norms)
    minh = test_heights[minloc]
    test_heights2 = np.linspace(0.9*minh, 1.1*minh, 100)
    norms2 = np.zeros_like(test_heights2)
    for i, h_eff in enumerate(test_heights2):
        vdd_classic = evalVdd(xr - xl, h_eff, n_part)/n_part
        vdd_classic -= vdd_classic[0]
        norms2[i] = 1/vdd_classic.shape[0] *\
            np.sum((vdd_classic - vdd_quant_inter)**2)

    minloc2 = np.argmin(norms2)
    minh2 = test_heights2[minloc2]
    minnorm2 = np.sqrt(norms2[minloc2])

    # ======================================================
    # corresponding points on the droplets's cross section
    # ======================================================
    profile_peak = int(np.argmax(lmax1))

    def get_points(rho_value):
        def crossing(values, positions):
            low = np.minimum(values[:-1], values[1:])
            high = np.maximum(values[:-1], values[1:])
            indices = np.flatnonzero((low <= rho_value) & (rho_value <= high))
            if indices.size == 0:
                raise ValueError(
                    f"No profile crossing at density {rho_value:g}")

            i = indices[0]
            value1, value2 = values[i:i + 2]
            if value1 == value2:
                return positions[i]
            fraction = (rho_value - value1) / (value2 - value1)
            return positions[i] + fraction * (positions[i + 1] - positions[i])

        return (
            crossing(lmax1[profile_peak::-1], z_left[profile_peak::-1]),
            crossing(lmax1[profile_peak:], z_left[profile_peak:]),
        )

    # -----------------------------------------
    # FWHM
    rho_halfmax = 0.5*np.max(lmax1)
    minz_left, minz_right = get_points(rho_halfmax)
    FWHM = minz_right - minz_left
    # ------------------------------------------------------------
    # fitted width
    min_rho = max(lmax1[0], lmax1[-1])
    rhos = np.linspace(min_rho, lmax1[profile_peak], 1000)
    widths_diffs = np.zeros_like(rhos)
    for i, rho in enumerate(rhos):
        z_left_loc, z_right_loc = get_points(rho)
        widths_diffs[i] = np.abs(z_right_loc - z_left_loc - minh2)

    fitted_rho = rhos[np.argmin(widths_diffs)]
    fitted_zleft, fitted_zright = get_points(fitted_rho)

    fig, ax = plt.subplots(1, 2)
    ax = ax.ravel()
    ax[0].plot(test_heights, norms)
    ax[0].set(xlabel=r"efektywna wysokość dropletu [$\mu$m]",
              ylabel="RMSE [nK]")
    bot, top = ax[0].get_ylim()
    ax[0].set_ylim(0, top)

    ax[1].plot(z_left, lmax1,
               label=fr"$<\rho>_{{{2*n_core + 1}\times{2*n_core + 1}}}(z)$")
    ax[1].plot([minz_left, minz_right],
               [rho_halfmax, rho_halfmax],
               linestyle="-", color="black",
               label=fr"FWHM: {FWHM:.2f}$~\mu\text{{m}}$")

    ax[1].plot([fitted_zleft, fitted_zright],
               [fitted_rho, fitted_rho],
               linestyle="-", color="red",
               label=fr"$h_\text{{fit}}: {minh2:.2f}~\mu\text{{m}}$")

    ax[1].legend(loc="upper right")
    ax[1].set(xlabel=r"z [$\mu$m]",
              ylabel=r"$\rho~[1/\mu\text{m}^3]$")
    bot, top = ax[1].get_ylim()
    ax[1].set_ylim(0, top)

    print(f"FWHM is: {FWHM}")
    plt.savefig(out_name / "dd_dopas.pdf")
    if verbose:
        plt.show()

    # ============================================
    # FWHMs
    # ============================================
    rho_max = np.max(rho_final)
    with open(out_name / "rho_fit_result.txt", "w") as f:
        f.write(f"rho max: {rho_max}\n")
        f.write(f"fitted rho: {fitted_rho}\n")
        f.write(f"fitted rho: {fitted_rho/rho_max}")
        f.write(" of rho max\n")
        mask = rho_final > fitted_rho
        n_percent = np.sum(rho_final, where=mask)/np.sum(rho_final)
        f.write(f"fraction of captured n: {n_percent}\n")
        f.write("--------------------------------\n")
        f.write(f"fitted_height: {minh2}\n")

    # ============================================
    # FWHMs
    # ============================================
    collumns = []
    ns = [0, 1, 2, 3, 4, 5, 6, 7]
    for n in ns:
        left_core = [slice(x-n, x+n+1, None) for x in l_max_loc[:2]]
        n_core = (2*n+1)**2
        collumn = np.zeros(rho_left.shape[2])
        for i in range(rho_left.shape[2]):
            collumn[i] = 1./n_core*np.sum(rho_left[*left_core, i])
        collumns.append(collumn)

    FWHMS = []
    for cullum in collumns:

        rho_halfmax = 0.5*np.max(collumn)

        diff_val = rho_halfmax - collumn

        halfx = collumn.shape[0]//2
        left = slice(None, halfx, None)
        right = slice(halfx, None, None)

        minloc_left = np.argmin(np.abs(diff_val[left]))
        minloc_right = np.argmin(np.abs(diff_val[right]))

        val1_left = collumn[left][minloc_left]
        sign_left = 1 if val1_left > 0 else -1
        val2_left = collumn[left][minloc_left - sign_left]
        z1_left = z_left[left][minloc_left]
        z2_left = z_left[left][minloc_left - sign_left]

        # z_left slightly misleading it's about the droplet
        val1_right = collumn[right][minloc_right]
        sign_right = 1 if val1_right > 0 else -1
        val2_right = collumn[right][minloc_right + sign_right]
        z1_right = z_left[left][minloc_right]
        z2_right = z_left[left][minloc_right + sign_right]

        point_left = (z1_left*np.abs(val2_left) +
                      z2_left*np.abs(val1_left)) /\
            (np.abs(val2_left) + np.abs(val1_left))

        point_right = (z1_right*np.abs(val2_right) +
                       z2_right*np.abs(val1_right)) /\
            (np.abs(val2_right) + np.abs(val1_right))

        FWHMS.append(point_right - point_left)
        if verbose:
            fig, ax = plt.subplots()
            ax.plot(z_left, collumn)
            ax.plot([point_right, point_left],
                    [rho_halfmax, rho_halfmax])
            plt.show()

