import src.unit_conv as conv
from src.plt_setup import def_mplt_style

import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
import pickle
import argparse

from matplotlib.lines import Line2D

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
rho_final = np.abs(psi_final.values)**2*conv.dens2mum
rho_max = np.max(rho_final)

leftx = slice(None, int(rho_final.shape[0]/2), None)
rightx = slice(int(rho_final.shape[0]/2), None, None)

rho_left = rho_final[leftx, :, :]
rho_right = rho_final[rightx, :, :]

r_max_loc = np.argmax(rho_right)
r_max_loc = np.unravel_index(r_max_loc, rho_right.shape)

l_max_loc = np.argmax(rho_left)
l_max_loc = np.unravel_index(l_max_loc, rho_left.shape)

right_core = [slice(x-1, x+2, None) for x in r_max_loc[:2]]
left_core = [slice(x-1, x+2, None) for x in l_max_loc[:2]]

left_max = l_max_loc[:2]
right_max = r_max_loc[:2]

lmaxx1 = np.zeros(rho_left.shape[2])
rmaxx1 = np.zeros(rho_left.shape[2])

lmax1 = np.zeros(rho_left.shape[2])
rmax1 = np.zeros(rho_right.shape[2])

lfull1 = np.zeros(rho_left.shape[2])
rfull1 = np.zeros(rho_right.shape[2])

nr = rho_right.shape[0]*rho_right.shape[1]
nl = rho_left.shape[0]*rho_left.shape[1]

for i in range(rho_left.shape[2]):

    lmaxx1[i] = rho_left[*left_max, i]
    rmaxx1[i] = rho_left[*left_max, i]

    lmax1[i] = 1./9.*np.sum(rho_left[*left_core, i])
    rmax1[i] = 1./9.*np.sum(rho_right[*right_core, i])

z_left = psi_final.blc[2] +\
    psi_final.dr[2]*np.arange(1, 1 + rho_left.shape[2])
z_right = psi_final.blc[2] +\
    psi_final.dr[2]*np.arange(1, 1 + rho_right.shape[2])

fig, ax = plt.subplots()
ax.plot(z_left, lmax1, linestyle="-", color="blue")
ax.plot(z_left, lmaxx1, linestyle="-.", color="blue")
ax.plot(z_left, lfull1, linestyle="--", color="blue")

ax.plot(z_right, rmax1, linestyle="-", color="red")
ax.plot(z_right, rmaxx1, linestyle="-.", color="red")
ax.plot(z_right, rfull1, linestyle="--", color="red")


ax.set(xlabel=r"z [$\mu$ m]", ylabel=r"$\rho$ [1/$\mu m^3$]")

custom_lines = [Line2D([0], [0], color="black", linestyle="-"),
                Line2D([0], [0], color="black", linestyle="-."),
                Line2D([0], [0], color="black", linestyle="--")]
ax.legend(custom_lines, [
    r"$<\rho>_{3x3}(z)$",
    r"$<\rho>_{1x1}(z)$",
    r"$<\rho>_{N/2xN/2}(z)$",
])

plt.savefig(out_name / "psi_final_zcross.pdf")
if verbose:
    plt.show()


# ======================================================================
# more collumns
# ======================================================================
collumns = []
ns = [0, 1, 2, 3]
for n in ns:
    left_core = [slice(x-n, x+n+1, None) for x in l_max_loc[:2]]
    n_core = (2*n+1)**2
    collumn = np.zeros(rho_left.shape[2])
    for i in range(rho_left.shape[2]):
        collumn[i] = 1./n_core*np.sum(rho_left[*left_core, i])
    collumns.append(collumn)

fig, ax = plt.subplots()
for collumn, n in zip(collumns, ns):
    ax.plot(z_left, collumn,
            label=fr"$<\rho>_{{{2*n+1}\times{2*n+1}}}(z)$")

ax.set(xlabel=r"z [$\mu$ m]", ylabel=r"$\rho$ [1/$\mu m^3$]")
ax.legend()
plt.savefig(out_name / "psi_final_zcross_many.pdf")
if verbose:
    plt.show()

# ======================================================================
# text file with results
# ======================================================================
with open(out_name / "results.txt", "w") as f:
    n_part = runs[0]["n_part"]
    f.write("===============================================\n")
    f.write(f"Maksymalna gęstość: {rho_max}\n")
    f.write("===============================================\n")
    f.write("Końcowa energia:\n")
    for key in runs[-1]["energies"]:
        f.write(f"\t {key}:" +
                f"{runs[-1]["energies"][key][-1]*conv.hartree_to_nK/n_part}\n"
                )
    f.write("===============================================\n")
    f.write("Zmiana gęstości w ostatnim kroku: " +
            str(runs[-1]["delta_ns"][-1]*conv.dens2mum) + "\n"
            )
    f.write("===============================================\n")
    f.write("Zmiana energii w ostatnim kroku: " +
            str((runs[-1]["energies"]["total"][-1] -
                runs[-1]["energies"]["total"][-2])*conv.hartree_to_nK/n_part)
            + "\n"
            )
    f.write("===============================================")
    f.write("Całkowita liczba kroków: " +
            str(sum([run["n_steps"] for run in runs])) + "\n"
            )

fig, ax = plt.subplots(1, 2)
ax = ax.ravel()
for run in runs:
    ax[0].plot(np.arange(run["energies"]["total"].shape[0]),
               np.real(run["energies"]["total"])*conv.hartree_to_nK/n_part)

ax[0].set_title("Energia całkowita")

for run in runs:
    ax[1].plot(np.arange(run["delta_ns"].shape[0]),
               run["delta_ns"]*conv.dens2mum)

ax[1].set_title("Zmiana gęstości")

plt.savefig(out_name / "converg.pdf")
if verbose:
    plt.show()
