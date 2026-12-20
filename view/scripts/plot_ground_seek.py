import src.read_util as prs
import src.plot_util as mplt
import src.unit_conv as conv
from src.plt_setup import def_mplt_style

import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
import pickle
import argparse

def_mplt_style()

parser = argparse.ArgumentParser()
parser.add_argument("input_file", type=Path)
parser.add_argument("output_dir", type=Path)
parser.add_argument("-v", "--verbose", action="store_true")
args = parser.parse_args()

proj_root = Path(__file__).parents[1]
fname = args.input_file
out_name = args.output_dir
verbose = args.verbose

with open(fname, "rb") as f:
    runs = pickle.load(f)

psi_final = runs[-1]["psi_final"]
rho_final = np.abs(psi_final.values)**2

leftx = slice(None, int(rho_final.shape[0]/2), None)
rightx = slice(int(rho_final.shape[0]/2), None, None)
rho_left = rho_final[leftx, :, :]
rho_right = rho_final[rightx, :, :]

r_max_loc = np.argmax(rho_left)
r_max_loc = np.unravel_index(r_max_loc, rho_right.shape)
l_max_loc = np.argmax(rho_right)
l_max_loc = np.unravel_index(l_max_loc, rho_left.shape)

right_core = [slice(x-1, x+2, None) for x in r_max_loc[:2]]
left_core = [slice(x-1, x+2, None) for x in l_max_loc[:2]]

lmax1 = np.zeros(rho_left.shape[2])
rmax1 = np.zeros(rho_right.shape[2])
lfull1 = np.zeros(rho_left.shape[2])
rfull1 = np.zeros(rho_right.shape[2])

nr = rho_right.shape[0]*rho_right.shape[1]
nl = rho_left.shape[0]*rho_left.shape[1]

for i in range(rho_left.shape[2]):
    lmax1[i] = 1./9.*np.sum(rho_left[*left_core, i])
    rmax1[i] = 1./9.*np.sum(rho_right[*right_core, i])

    lfull1[i] = 1./nl*np.sum(rho_left[:, :, i])
    rfull1[i] = 1./nr*np.sum(rho_right[:, :, i])


fig, ax = plt.subplots()
ax.plot(np.arange(rho_left.shape[2]), lmax1)
ax.plot(np.arange(rho_left.shape[2]), lfull1, linestyle="--")

plt.show()

print(r_max_loc)
print(l_max_loc)
