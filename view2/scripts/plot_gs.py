from src.plt_setup import def_mplt_style

import numpy as np
from pathlib import Path
import pickle
import argparse
import matplotlib.pyplot as plt
from skimage import measure
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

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

rho = rho_init
alphas = [0.2, 0.4, 1]
colors = ["blue", "red", "black"]
multips = [0.2, 0.6, 0.9]
names = [out_name / "psi_init.pdf",
         out_name / "psi_final.pdf"]

for i, rho, state in\
        zip((1, 2), (rho_init, rho_final), (initial_state, final_state)):

    fig = plt.figure()
    ax = fig.add_subplot(111, projection="3d")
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

    ax.set(xlabel=r"x [$\mu$m]", ylabel=r"y [$\mu$m]", zlabel=r"z [$\mu$m]",
           aspect="equal", xlim=(-3, 3), ylim=(-3, 3), zlim=(-3, 2),
           xticks=[-2, 0, 2], xticklabels=[-2, 0, 2],
           yticks=[-2, 0, 2], yticklabels=[-2, 0, 2],
           zticks=[-2, 0, 2], zticklabels=[-2, 0, 2],
           )
    ax.set_box_aspect((6, 6, 5))
    ax.legend([fr"{multip}$\rho_\text{{max}}$" for multip in multips])
    plt.savefig(names[i-1])
    if verbose:
        plt.show()
