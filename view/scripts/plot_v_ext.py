import numpy as np

from skimage import measure
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import src.unit_conv as conv
from src.plt_setup import def_mplt_style

import matplotlib.pyplot as plt
from pathlib import Path
import pickle
import argparse

epsilon = 1e-12
def_mplt_style()

parser = argparse.ArgumentParser()
parser.add_argument("input_dir_gs", type=Path)
parser.add_argument("input_dir_re", type=Path)
parser.add_argument("output_dir", type=Path)
parser.add_argument("-v", "--verbose", action="store_true")
args = parser.parse_args()

proj_root = Path(__file__).parents[1]
fname_gs = args.input_dir_gs
fname_re = args.input_dir_re
out_name = args.output_dir

verbose = args.verbose

# ===================================================================
# load the potential for ground seek and do some compliance tests
# ===================================================================
with open(fname_gs, "rb") as f:
    runs_gs = pickle.load(f)

V_ext_gs = runs_gs[0]["V_ext"]
V_ext_gs.values = V_ext_gs.values*conv.hartree_to_nK
box_gs = runs_gs[0]["box_size"]
grid_gs = runs_gs[0]["grid_dims"]

for run in runs_gs[1:]:
    V_ext_test = run["V_ext"]
    box_test = run["box_size"]
    grid_test = run["grid_dims"]

del runs_gs

# ===================================================================
# load the potential for time evol and do some compliance tests
# ===================================================================
with open(fname_re, "rb") as f:
    runs_re = pickle.load(f)

V_ext_re = runs_re[0]["V_ext"]
V_ext_re.values = V_ext_re.values*conv.hartree_to_nK
box_re = runs_re[0]["box_size"]
grid_re = runs_re[0]["grid_dims"]

for run in runs_re[1:]:
    V_ext_test = run["V_ext"]
    box_test = run["box_size"]
    grid_test = run["grid_dims"]

del runs_re

# ===================================================================
# plot cross sections
# ===================================================================
x_lim_top = 3
x_lim_bot = -3
x = []
middles = []
masks = []
for i, dim in enumerate(grid_gs):
    shap = V_ext_gs.values.shape[i]
    x.append(np.linspace(-0.5*box_gs[i], 0.5*box_gs[i], shap))
    masks.append((x[-1] > x_lim_bot) & (x[-1] < x_lim_top))
    x[-1] = x[-1][masks[-1]]

    if shap % 2 == 0:
        middles.append(slice(int(shap/2) - 1, int(shap/2) + 1, None))
    else:
        middles.append(slice(int(shap/2), int(shap/2)+1, None))

labels = [r"$V_{x;~t<0}$", r"$V_y$", r"$V_z$"]
fig, ax = plt.subplots()
for i in range(3):
    reduced = V_ext_gs.values[*middles[:i], :, *middles[i+1:]]
    for ii in range(i):
        reduced = np.mean(reduced, axis=ii, keepdims=True)
    for ii in range(i+1, 3):
        reduced = np.mean(reduced, axis=ii, keepdims=True)

    reduced = reduced.reshape(-1)
    ax.plot(x[i], reduced[masks[i]], label=labels[i])

# potential in x in the real time evolution
middles = []
for i in range(1, 3):
    shap = V_ext_re.values.shape[i]
    if shap % 2 == 0:
        middles.append(slice(int(shap/2) - 1, int(shap/2) + 1, None))
    else:
        middles.append(slice(int(shap/2), int(shap/2)+1, None))

reduced = np.mean(V_ext_re.values[:, middles[0], :], axis=1)
reduced = np.mean(reduced[:, middles[1]], axis=1)

ax.plot(x[0], reduced[masks[0]], color="black", linestyle="--",
        label=r"$V_{x;~t\geq 0}$")


ax.set(xlabel=r"wartość składowej położenia w odpowiednim kierunku [$\mu$m]",
       ylabel="potencjał [nK]")
plt.legend()
plt.savefig(out_name / "V_ext_crosses.pdf")
if verbose:
    plt.show()

# ===================================================================
# plot pancake
# ===================================================================
isov = 10
dr = V_ext_gs.dr
r0 = V_ext_gs.blc

# V_ext_gs
fig = plt.figure()
ax = fig.add_subplot(111, projection="3d")
verts, faces, normals, values =\
        measure.marching_cubes(
                V_ext_gs.values,
                level=isov,
                spacing=dr
            )
verts_phys = verts + r0

mesh = Poly3DCollection(verts_phys[faces],
                        alpha=0.7, color="blue", edgecolor=None)

ax.add_collection3d(mesh)
ax.set(
    aspect="equal", xlim=(-3.5, 3.5), ylim=(-3.5, 3.5), zlim=(-3.5, 3.5)
)
ax.tick_params(axis="x", pad=-4)
ax.tick_params(axis="y", pad=-4)
ax.tick_params(axis="z", pad=-4)
ax.set_xlabel(r"x [$\mu$m]", labelpad=-6)
ax.set_ylabel(r"y [$\mu$m]", labelpad=-6)
ax.set_zlabel(r"z [$\mu$m]", labelpad=-6)
ax.margins(0)

ax.set_box_aspect((7, 7, 7))
plt.savefig(out_name / "pancakeV.pdf")
if verbose:
    plt.show()
