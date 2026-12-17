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
vdd_quant = np.real(vdd_quant*conv.hartree_to_nK)

vcont_quant = [run["energies"]["contact"] for run in runs]
vcont_quant = list(itertools.chain.from_iterable(vcont_quant))
vcont_quant = np.array(vcont_quant)
vcont_quant = np.real(vcont_quant*conv.hartree_to_nK)

vcont_ext_quant = [run["energies"]["contact_ext"] for run in runs]
vcont_ext_quant = list(itertools.chain.from_iterable(vcont_ext_quant))
vcont_ext_quant = np.array(vcont_ext_quant)
vcont_ext_quant = np.real(vcont_ext_quant*conv.hartree_to_nK)

vdd_classic = evalVdd(xr - xl, droplet_height, n_part)

# ==========================================
# plot quantum vdd against contact
# ==========================================

fig, ax = plt.subplots()
ax.plot(np.arange(xr.shape[0]), vdd_quant - vdd_quant[0],
        label="vdd")
ax.plot(np.arange(xr.shape[0]), vcont_quant - vcont_quant[0],
        label="kontakt")
ax.plot(np.arange(xr.shape[0]), vcont_ext_quant - vcont_ext_quant[0],
        label="kontakt ext")

plt.legend()
plt.savefig(out_name / "vdd_vs_cont_cont_ext.pdf")
if verbose:
    plt.show()

# ===============================================
# plot classical vdd against quantum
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

# ===============================================
# plot classical vdd against quantum vdd+cont
# ===============================================
fig, ax = plt.subplots()
ax.plot(np.arange(xr.shape[0]), vdd_classic - vdd_classic[0],
        label="klasycznie")
ax.plot(np.arange(xr.shape[0]),
        vdd_quant - vdd_quant[0] + vcont_quant - vcont_quant[0],
        label="kwantowo")

plt.legend()
plt.savefig(out_name / "vdd_classic_vs_quant_vdd_vcont.pdf")
if verbose:
    plt.show()

# ===============================================
# plot classical vdd against quantum vdd+cont+cont_ext
# ===============================================
fig, ax = plt.subplots()
ax.plot(np.arange(xr.shape[0]), vdd_classic - vdd_classic[0],
        label="klasycznie")
ax.plot(np.arange(xr.shape[0]),
        vdd_quant - vdd_quant[0] + vcont_quant - vcont_quant[0],
        label="kwantowo")

plt.legend()
plt.savefig(out_name / "vdd_classic_vs_quant_vdd_vcont.pdf")
if verbose:
    plt.show()
