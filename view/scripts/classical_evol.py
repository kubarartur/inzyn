import numpy as np
import matplotlib.pyplot as plt
from math import pi

import pickle
import argparse
import itertools
from pathlib import Path

import src.unit_conv as conv
from src.plt_setup import def_mplt_style

def_mplt_style()

dalton_to_kg = 1.6605390689e-27
dalton_to_me = dalton_to_kg/9.1093837139e-31
a0_to_meter = 5.2917721054e-11

h_dd = 5.36  # micrometers

m = 163.929  # dalton
m_intert = 163.929  # dalton

N = 9000
add = 131  # atomic length units

h_si = 6.62607e-34

# add is in a_0, so hbar includes sqrt(a_0 / \mu m)
hbar = 0.5/pi*h_si*1e9/dalton_to_kg*np.sqrt(a0_to_meter/1e-6)

# Cdd has units of dalton*(\mu m)^5/ms^2
cdd = 12*pi*add/m*hbar**2

omega = 0.06*2*pi  # 120 Hz in 1/ms
d_well = 1.5  # in m\mu m
alpha = 0.25*m*(omega/d_well)**2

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

ekin_quant = [run["energies"]["kinetic"] for run in reruns]
ekin_quant = list(itertools.chain.from_iterable(ekin_quant))
ekin_quant = np.array(np.real(ekin_quant))*conv.hartree_to_nK/N

dens_init = reruns[0]["saved_states"][0]
dens_init = np.abs(dens_init.values)**2
dens_init *= conv.dens2mum

dr = [x/y for x, y in zip(reruns[0]["box_size"], reruns[0]["grid_dims"])]
dV = dr[0]*dr[1]*dr[2]

halfx = dens_init.shape[0]//2
half = slice(None, halfx, None)
counts_init = dens_init[half, :, :]*dV
counts_init = np.sum(counts_init, axis=2)

fig, ax = plt.subplots()
ax.imshow(counts_init)
if verbose:
    plt.show()

counts_init = np.sum(counts_init, axis=1)
max_count_loc = np.argmax(counts_init)

min_num = min(max_count_loc, counts_init.shape[0] - max_count_loc)
counts_init = counts_init[max_count_loc - min_num:
                          max_count_loc + min_num + 1]

fig, ax = plt.subplots()
x_counts = np.linspace(-0.5*counts_init.shape[0]*dr[0],
                       0.5*counts_init.shape[0]*dr[0], counts_init.shape[0])

ax.plot(x_counts, counts_init)
if verbose:
    plt.show()

print(f"total number of counts is: {np.sum(counts_init)}")
d_quant = xr - xl
if verbose:
    fig, ax = plt.subplots()
    ax.plot(np.arange(d_quant.shape[0]), d_quant)
    plt.show()


def trap_force(d):
    # counts init correspond to a single droplet
    r"""
    F_\text{ext. x}(x) =
        -\int_{\Omega_x}\text{d}x\frac{\partial Vx}{\partial x}\eta_x(x)
    """
    f1 = -4*alpha*np.sum(counts_init*(d + x_counts)**3)
    return f1


def dd_force(d):
    rho2 = (0.5*N/h_dd)**2
    return cdd/2/pi*rho2*(1/d**2 - d/(h_dd**2 + d**2)**1.5)


def accel(d, x):
    force = dd_force(d)

    if not notrap:
        force += trap_force(x)

    return force/(N/2)/m_intert


def ekin(d, timestep):
    mass_intert_rescale = m*dalton_to_me
    # might be messed up
    velocity = ((d[1:] - d[:-1])*conv.mum_to_atm)/(timestep/conv.jat_to_ms)

    ek = 0.5*mass_intert_rescale*velocity**2
    ek = ek*conv.hartree_to_nK
    return ek


t_final = 15
nstep = 10000
timestep = t_final/nstep

ds = np.empty(nstep)
xs = np.empty(nstep)

ds[0] = d_quant[0]
xs[0] = d_quant[0]/2

dt = reruns[0]["timestep"]*conv.jat_to_ms
velocity = 0.5*(d_quant[1] - d_quant[0])/dt

print(f"timestep is {dt}")
print(f"velocity is {velocity}")

for i in range(nstep - 1):
    xs[i+1] = xs[i] + velocity*timestep + 0.5*accel(ds[i], xs[i])*timestep**2
    # symetry
    ds[i+1] = 2*xs[i+1]
    velocity += (accel(ds[i], xs[i]) + accel(ds[i+1], xs[i+1]))*timestep/2

fig, ax = plt.subplots()
ax.plot(np.linspace(0, t_final, ds.shape[0]),
        ds, linestyle="--", color="black", label="rachunek klasyczny")

ax.plot(timestamps,
        d_quant, linestyle="-", color="blue", label="rachunek kwantowy")

ax.set(xlabel="czas [ms]",
       ylabel=r"odległość między dropletami [$\mu\text{m}$]")
plt.show()

kin_classic = ekin(ds, timestep)
fig, ax = plt.subplots()
ax.plot(timestamps, ekin_quant - ekin_quant[0], color="blue", linestyle="-")
ax.plot(np.linspace(0, t_final, kin_classic.shape[0]),
        kin_classic, color="black", linestyle="--")
plt.show()
