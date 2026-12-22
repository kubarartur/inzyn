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
parser.add_argument("input_dir", type=Path)
parser.add_argument("output_dir", type=Path)
parser.add_argument("droplet_height", type=float)
parser.add_argument("n_part", type=float)
parser.add_argument("-v", "--verbose", action="store_true")
args = parser.parse_args()

proj_root = Path(__file__).parents[1]
fname = args.input_dir
out_name = args.output_dir
droplet_height = args.droplet_height
n_part = args.n_part
verbose = args.verbose

with open(fname, "rb") as f:
    runs = pickle.load(f)

xr = [run["r_right"][0][:] for run in runs]
xr = list(itertools.chain.from_iterable(xr))
xr = np.array(xr)
xl = [run["r_left"][0][:] for run in runs]
xl = list(itertools.chain.from_iterable(xl))
xl = np.array(xl)

vdd_quant = [run["energies"]["dipole"] for run in runs]
vdd_quant = list(itertools.chain.from_iterable(vdd_quant))
vdd_quant = np.array(vdd_quant)
vdd_quant = np.real(vdd_quant)*conv.hartree_to_nK/n_part

vdd_quant_left = [run["energies"]["dipole_left"] for run in runs]
if vdd_quant_left[0] is not None:
    vdd_quant_left = list(itertools.chain.from_iterable(vdd_quant_left))
    vdd_quant_left = np.array(vdd_quant_left)
    vdd_quant_left = np.real(vdd_quant_left)*conv.hartree_to_nK/n_part
    left_present = True
else:
    left_present = False

vdd_quant_right = [run["energies"]["dipole_right"] for run in runs]
if vdd_quant_right[0] is not None:
    vdd_quant_right = list(itertools.chain.from_iterable(vdd_quant_right))
    vdd_quant_right = np.array(vdd_quant_right)
    vdd_quant_right = np.real(vdd_quant_right)*conv.hartree_to_nK/n_part
    right_present = True
else:
    right_present = False

if left_present and right_present:
    vdd_quant_inner = vdd_quant_left + vdd_quant_right

vcont_quant = [run["energies"]["contact"] for run in runs]
vcont_quant = list(itertools.chain.from_iterable(vcont_quant))
vcont_quant = np.array(vcont_quant)
vcont_quant = np.real(vcont_quant)*conv.hartree_to_nK/n_part

vcont_ext_quant = [run["energies"]["contact_ext"] for run in runs]
vcont_ext_quant = list(itertools.chain.from_iterable(vcont_ext_quant))
vcont_ext_quant = np.array(vcont_ext_quant)
vcont_ext_quant = np.real(vcont_ext_quant)*conv.hartree_to_nK/n_part

v_kin_quant = [run["energies"]["kinetic"] for run in runs]
v_kin_quant = list(itertools.chain.from_iterable(v_kin_quant))
v_kin_quant = np.array(v_kin_quant)
v_kin_quant = np.real(v_kin_quant)*conv.hartree_to_nK/n_part

vdd_classic = \
    evalVdd(xr - xl, droplet_height, n_part)/n_part

# add zero timestep at [0] for loop simplicity then ignore later
timestamps = [[0]]
for run in runs:
    timestamps.append(np.arange(run["n_steps"] + 1)*run["timestep"]
                      + timestamps[-1][-1])

timestamps = timestamps[1:]
timestamps = np.concatenate(timestamps)*conv.jat_to_ms

print(f"timestapms are: {timestamps}")
print(f"shape of timestapms is: {timestamps.shape}")
print(f"shape of Vdd is: {vdd_quant.shape}")

# ==========================================
# plot quantum vdd against contact
# ==========================================
fig, ax = plt.subplots()
ax.plot(timestamps, vdd_quant - vdd_quant[0],
        label=r"$E_\text{{dd}}$")
ax.plot(timestamps, vcont_quant - vcont_quant[0],
        label=r"$E_\text{{kont.}}$")
ax.plot(timestamps, vcont_ext_quant - vcont_ext_quant[0],
        label=r"$E_\text{{kont. ext.}}$")

plt.legend(loc="lower left")
ax.set(xlabel="czas [ms]", ylabel="E / liczba cząstek [nK]")

ax2 = ax.twinx()
ax2.plot(timestamps, xr - xl, linestyle="--", color="gray")
ax2.set_ylabel(r"Odległość między dropletami $[\mu m]$")

# make the y axis gray
ax2.grid(False)
ax2.tick_params(axis="y", colors="gray")
ax2.spines["right"].set_color("gray")
ax2.yaxis.label.set_color("gray")
plt.savefig(out_name / "vdd_vs_cont_cont_ext.pdf")
if verbose:
    plt.show()

# ===============================================
# plot classical vdd against quantum (unused)
# ===============================================
fig, ax = plt.subplots()
ax.plot(np.arange(xr.shape[0]), vdd_classic - vdd_classic[0],
        label="klasycznie")
ax.plot(np.arange(xr.shape[0]), vdd_quant - vdd_quant[0],
        label="kwantowo")

plt.legend()
plt.savefig(out_name / "vdd_classic_vs_quant_vdd.pdf")
if verbose:
    plt.show()

# ===========================================================
# dd dopas
# ===========================================================
if left_present and right_present:

    vdd_quant_inter = vdd_quant - vdd_quant[0] -\
        vdd_quant_inner + vdd_quant_inner[0]

    dt = timestamps[4] - timestamps[3]
    test_heights = np.linspace(0.7*droplet_height, 1.3*droplet_height, 100)
    norms = np.zeros_like(test_heights)

    for i, h_eff in enumerate(test_heights):
        vdd_classic = evalVdd(xr - xl, h_eff, n_part)/n_part
        vdd_classic -= vdd_classic[0]
        norms[i] = np.sqrt(dt*np.sum((vdd_classic - vdd_quant_inter)**2))

    # second step of finding min
    minloc = np.argmin(norms)
    minh = test_heights[minloc]
    test_heights2 = np.linspace(0.9*minh, 1.1*minh, 100)
    norms2 = np.zeros_like(test_heights2)
    for i, h_eff in enumerate(test_heights2):
        vdd_classic = evalVdd(xr - xl, h_eff, n_part)/n_part
        vdd_classic -= vdd_classic[0]
        norms2[i] = dt*np.sum((vdd_classic - vdd_quant_inter)**2)

    minloc2 = np.argmin(norms2)
    minh2 = test_heights2[minloc2]
    minnorm2 = np.sqrt(norms2[minloc2])

    fig, ax = plt.subplots()
    ax.plot(test_heights, norms)
    ax.plot(minh2, minnorm2, color="black",
            linestyle=None, marker="x", markersize=4)
    ax.set(xlabel=r"efektywna wysokość dropletu [$\mu$m]",
           ylabel=r"norma różnicy [$\text{nK}\cdot\text{ms}$]")

    plt.savefig(out_name / "dd_dopas.pdf")
    if verbose:
        plt.show()

# ===============================================
# plot classical vdd against quantum vdd+cont+cont_ext
# ===============================================
fig, ax = plt.subplots()
ax.plot(timestamps,
        vdd_quant - vdd_quant[0],
        label=r"$E_\text{dd}$")
ax.plot(timestamps,
        vdd_quant - vdd_quant[0] + vcont_quant - vcont_quant[0],
        label=r"$E_\text{dd} + E_\text{kont. full}$")

if left_present and right_present:
    ax.plot(timestamps,
            vdd_quant_inter,
            label=r"$E_\text{dd, inter}$")

    vdd_classic = evalVdd(xr - xl, minh2, n_part)/n_part
    ax.plot(timestamps,
            vdd_classic - vdd_classic[0],
            label=fr"$E_{{\text{{dd, classic;}} h={minh2:.2f}}}$",
            color="black", linestyle="--")
else:
    ax.plot(timestamps,
            vdd_classic - vdd_classic[0],
            label=fr"$E_{{\text{{dd, classic;}} h={droplet_height}}}$",
            color="black", linestyle="--")

plt.legend(loc="upper left")
ax.set(xlabel="czas [ms]", ylabel="E / liczba cząstek [nK]")
plt.savefig(out_name / "vdd_classic_vs_quant_both.pdf")
if verbose:
    plt.show()

# =========================================
# kinetic eneryg visualization
# =========================================
# xr and xl are in \mu m
Mass = 163.929/5.486e-4     # dysporsium mass
dta = runs[-1]["timestep"]  # timestep in atomic units

vr = (xr[1:] - xr[:-1])*conv.mum_to_atm / dta
vl = (xl[1:] - xl[:-1])*conv.mum_to_atm / dta

ekk = 0.25*Mass*vl*vl + 0.25*Mass*vr*vr

ekk *= conv.hartree_to_nK

fig, ax = plt.subplots()
ax.plot()
# ax.plot(xr[:-1] - xl[:-1], ekk, color="black",
#        linestyle="-", label="analogia klasyczna")

quantum_scatter = ax.scatter(
    xr - xl,
    v_kin_quant,
    c=timestamps,
    cmap="viridis",
    s=5,
    zorder=3,
    label="wynik kwantowy",
)
fig.colorbar(quantum_scatter, ax=ax, label="czas [ms]")

ax.set(xlabel=r"odległość między dropletami $[\mu$m]",
       ylabel="energia na cząsteczkę [nK]")

# ax.legend()
plt.savefig(out_name / "Ek_compar_spatial.pdf")
if verbose:
    plt.show()
