from src.plt_setup import def_mplt_style

import src.read_util as prs
import src.plot_util as mplt
import src.unit_conv as conv

import argparse

import imageio.v3 as iio
import matplotlib.pyplot as plt
import numpy as np
import pickle

from pathlib import Path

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

images = []
t_start = [0]

for run in runs[:-1]:
    t_start.append(t_start[-1] + run["timestep"]*run["n_steps"])

t_end = t_start[-1] + runs[-1]["timestep"]*runs[-1]["n_steps"]

t_start = [x*conv.jat_to_ms for x in t_start]
t_end = t_end*conv.jat_to_ms

for run_num, run in enumerate(runs):
    timestep = run["timestep"]*conv.jat_to_ms
    for state_num in sorted(run["saved_states"])[1:]:
        time = state_num*timestep + t_start[run_num]

        state = run["saved_states"][state_num]
        state.values = np.abs(state.values)**2
        state.values *= conv.dens2mum
        xy = prs.Spatial_quantity2D(state, (0, 1))

        fig, ax = plt.subplots()
        ax.grid(False)
        ax = mplt.plot2D(xy, ax=ax)

        x_low = ax.xaxis.get_data_interval()[0]
        y_high = ax.yaxis.get_data_interval()[1]

        ax.annotate(f"time {time:.4f}/{t_end:.4f}", (x_low, y_high))
        fig.canvas.draw()
        images.append(np.asarray(fig.canvas.buffer_rgba()))
        plt.close(fig)

iio.imwrite(out_name / "system_evolutionxy.gif", images,
            duration=200, loop=0)

images = []
for run in runs:
    for state_num in sorted(run["saved_states"]):
        print("state_num ", state_num, " ----------------")
        state = run["saved_states"][state_num]

        state.values = np.abs(state.values)**2
        state.values *= conv.dens2mum
        xz = prs.Spatial_quantity2D(state, (0, 2))

        fig, ax = plt.subplots()
        ax = mplt.plot2D(xz, ax=ax)

        x_low = ax.xaxis.get_data_interval()[0]
        y_high = ax.yaxis.get_data_interval()[1]

        ax.annotate(f"time {time:.4f}/{t_end:.4f}", (x_low, y_high))
        fig.canvas.draw()
        images.append(np.asarray(fig.canvas.buffer_rgba()))
        plt.close(fig)

iio.imwrite(out_name / "system_evolutionxz.gif", images,
            duration=200, loop=0)
