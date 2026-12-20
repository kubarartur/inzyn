from src.plt_setup import def_mplt_style

import numpy as np
from pathlib import Path
import pickle
import argparse
import matplotlib.pyplot as plt
from skimage import measure
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from matplotlib.patches import Patch

def_mplt_style()

parser = argparse.ArgumentParser()
parser.add_argument("input_dir", type=Path)
parser.add_argument("output_dir", type=Path)
parser.add_argument("-v", "--verbose", action="store_true")
args = parser.parse_args()

proj_root = Path(__file__).parents[1]
fname = args.input_dir
out_name = args.output_dir
verbose = args.verbose

with open(fname, "rb") as f:
    runs = pickle.load(f)

initial_state = runs[0]["psi_init"]

rho_init = np.abs(initial_state.values)**2
final_state = runs[0]["psi_final"]
rho_final = np.abs(final_state.values)**2

alphas = [0.2, 0.4, 1]
colors = ["blue", "red", "black"]
multips = [0.2, 0.6, 0.9]
names = [out_name / "psi_init.pdf",
         out_name / "psi_final.pdf"]
titles = ["warunek początkowy", "otrzymany stan"]

# =========================================================
# plot in 3D
# =========================================================
fig = plt.figure()
for i, rho, state in\
        zip((1, 2), (rho_init, rho_final), (initial_state, final_state)):

    ax = fig.add_subplot(1, 2, i, projection="3d")
    max_rho = np.max(rho)

    rhos = [multip*max_rho for multip in multips]
    dr = state.dr

    for rho_test, alpha, color in zip(rhos, alphas, colors):

        verts, faces, normals, values =\
            measure.marching_cubes(
                rho_init,
                level=rho_test,
                spacing=dr
            )
        verts_phys = verts + initial_state.blc
        mesh = Poly3DCollection(verts_phys[faces],
                                alpha=alpha, color=color, edgecolor=None)
        ax.add_collection3d(mesh)

    ax.set_xlabel(r"x [$\mu$m]", labelpad=-12)
    ax.set_ylabel(r"y [$\mu$m]", labelpad=-12)
    ax.set_zlabel(r"z [$\mu$m]", labelpad=-14)
    ax.set(
        aspect="equal", xlim=(-3, 3), ylim=(-3, 3), zlim=(-3, 2),
        xticks=[-2, 0, 2], xticklabels=[-2, 0, 2],
        yticks=[-2, 0, 2], yticklabels=[-2, 0, 2],
        zticks=[-2, 0, 2], zticklabels=[-2, 0, 2],
    )
    ax.tick_params(axis="x", pad=-6)
    ax.tick_params(axis="y", pad=-6)
    ax.tick_params(axis="z", pad=-6)
    ax.margins(0)

    ax.set_box_aspect((6, 6, 5))

    ax.set_title(titles[i-1], pad=-10)


handles = [
    Patch(facecolor="#9d9dfa", edgecolor="none", label=r"$0.2\rho_{\max}$"),
    Patch(facecolor="#9f338f", edgecolor="none", label=r"$0.6\rho_{\max}$"),
    Patch(facecolor="#68005b", edgecolor="none", label=r"$0.9\rho_{\max}$"),
]

fig.legend(
    handles,
    [r"0.2$\rho_\text{max}$",
     r"0.6$\rho_\text{max}$",
     r"0.9$\rho_\text{max}$"],
    loc="upper center",
    ncol=1,
    frameon=False,
)

plt.savefig(out_name / "psi_compar.pdf")
if verbose:
    plt.show()



