import numpy as np
import matplotlib.pyplot as plt
from math import pi

import pickle
import argparse
import itertools
from pathlib import Path

import src.unit_conv as conv

parser = argparse.ArgumentParser()
parser.add_argument("input_file_re", type=Path)
parser.add_argument("-v", "--verbose", action="store_true")
parser.add_argument("-n", "--notrap", action="store_true")
args = parser.parse_args()

proj_root = Path(__file__).parents[1]
fname_re = args.input_file_re
verbose = args.verbose
notrap = args.notrap

with open(fname_re, "rb") as f:
    reruns = pickle.load(f)

timestamps = [[0]]
for run in reruns:
    timestamps.append(np.arange(run["n_steps"] + 1)*run["timestep"]
                      + timestamps[-1][-1])

timestamps = timestamps[1:]
timestamps = np.concatenate(timestamps)*conv.jat_to_ms

xr = [run["r_right"][0] for run in reruns]
xr = list(itertools.chain.from_iterable(xr))
xr = np.array(xr)

xl = [run["r_left"][0] for run in reruns]
xl = list(itertools.chain.from_iterable(xl))
xl = np.array(xl)

dens_init = reruns[0]["saved_states"][0]
dens_init = np.abs(dens_init.values)**2
dens_init *= conv.dens2mum


dr = [x/y for x, y in zip(reruns[0]["box_size"], reruns[0]["grid_dims"])]
dV = dr[0]*dr[1]*dr[2]

counts_init = dens_init*dV

halfx = dens_init.shape[0]//2
half = slice(None, halfx, None)
counts_init = np.sum(counts_init[half, :, :], axis=2)

fig, ax = plt.subplots()
ax.imshow(counts_init)
plt.show()

counts_init = np.sum(counts_init[half, :], axis=1)

max_count_loc = np.argmax(counts_init)

min_num = min(max_count_loc, counts_init.shape[0] - max_count_loc)
counts_init = counts_init[max_count_loc - min_num:
                          max_count_loc + min_num + 1]

fig, ax = plt.subplots()
x_counts = np.linspace(-0.5*counts_init.shape[0]*dr[0],
                       0.5*counts_init.shape[0]*dr[0], counts_init.shape[0])

ax.plot(x_counts, counts_init)
plt.show()

print(f"total number of counts is: {np.sum(counts_init)}")
d_quant = xr - xl
if verbose:
    fig, ax = plt.subplots()
    ax.plot(np.arange(d_quant.shape[0]), d_quant)
    plt.show()

dalton_to_kg = 1.6605390689e-27
a0_to_meter = 5.2917721054e-11

h_dd = 5.36  # micrometers
h_trap = 8.36  # micrometers

m = 163.929  # dalton
m_intert = 120  # dalton

N = 9000
add = 131  # atomic length units

h_si = 6.62607e-34

# add is in a_0, so hbar includes sqrt(a_0 / \mu m)
hbar = 0.5/pi*h_si*1e9/dalton_to_kg*np.sqrt(a0_to_meter/1e-6)

# Cdd has units of dalton*(\mu m)^5/ms^2
cdd = 12*pi*add/m*hbar**2

omega = 0.12  # 120 Hz in 1/ms
d_well = 1.5  # in m\mu m
alpha = m*(omega/d_well)**2


def trap_force(d):
    return -np.sum(counts_init*alpha*(d + x_counts)**3)


def dd_force(d):
    rho2 = (N/h_dd)**2

    return cdd/2/pi*rho2*(1/d**2 - d/(h_dd**2 + d**2)**1.5)


def accel(d):
    force = dd_force(d)

    if not notrap:
        force += 2*trap_force(d)

    return force/N/m_intert


t_final = 15
nstep = 10000
timestep = t_final/nstep

ds = np.empty(nstep)
ds[0] = d_quant[0]
dt = reruns[0]["timestep"]*conv.jat_to_ms
velocity = (d_quant[1] - d_quant[0])/dt

print(f"timestep is {dt}")
print(f"velocity is {velocity}")

for i in range(nstep - 1):

    ds[i+1] = ds[i] + velocity*timestep + 0.5*accel(ds[i])*timestep**2
    velocity += (accel(ds[i]) + accel(ds[i+1]))*timestep/2

fig, ax = plt.subplots()
ax.plot(np.linspace(0, t_final, ds.shape[0]),
        ds, linestyle="--", color="black")

ax.plot(timestamps,
        d_quant, linestyle="-", color="blue")
plt.show()
