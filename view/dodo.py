"""Build parsed datasets and plots with doit.

Run ``doit list`` to see the available per-dataset tasks. For example,
``doit plot_time_evol:set1`` builds only the time-evolution plots for set1.
"""

from pathlib import Path
import subprocess
import sys
import json


PROJECT_DIR = Path(__file__).resolve().parent
RAW_DIR = PROJECT_DIR / "data" / "raw"
PARSED_DIR = PROJECT_DIR / "data" / "parsed"
IMAGE_DIR = PROJECT_DIR / "img"
SCRIPTS_DIR = PROJECT_DIR / "scripts"
DEFAULT_HEIGHT = 5
DEFAULT_NPART = 9000

DATASETS = sorted(path.name for path in RAW_DIR.iterdir() if path.is_dir())
TIME_EVOL_DATASETS = [
    dataset
    for dataset in DATASETS
    if (RAW_DIR / dataset / "time_evol").is_dir()
    and any(
        path.is_dir()
        for path in (RAW_DIR / dataset / "time_evol").iterdir()
    )
]
GROUND_SEEK_DATASETS = [
    dataset
    for dataset in DATASETS
    if (RAW_DIR / dataset / "ground_seek").is_dir()
    and any(
        path.is_dir()
        for path in (RAW_DIR / dataset / "ground_seek").iterdir()
    )
]

DOIT_CONFIG = {
    "default_tasks": [f"plot_all:{dataset}" for dataset in DATASETS],
}

PLOTTER_PARAMS = [
    {
        "name": "verbose",
        "short": "v",
        "long": "verbose",
        "default": False,
        "type": bool,
        "help": "Pass -v to the plotter.",
    }
]


def _run_directories(dataset: str, kind: str) -> list[Path]:
    run_root = RAW_DIR / dataset / kind
    runs = sorted(path for path in run_root.iterdir() if path.is_dir())
    if not runs:
        raise ValueError(f"No {kind} run directories found in {run_root}")
    return runs


def _input_files(run_directories: list[Path]) -> list[Path]:
    return sorted(
        file
        for run_directory in run_directories
        for file in run_directory.rglob("*")
        if file.is_file()
    )


def _script_dependencies(script: str, *modules: str) -> list[Path]:
    return [
        SCRIPTS_DIR / script,
        *(SCRIPTS_DIR / "src" / module for module in modules),
    ]


def _output_directory(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def _command(script: str, *arguments: str) -> list[str]:
    return [sys.executable, str(SCRIPTS_DIR / script), *arguments]


def _run_plotter(script: str, *arguments: str, verbose: bool = False) -> None:
    command = _command(script, *arguments)
    if verbose:
        command.append("-v")

    result = subprocess.run(command, capture_output=True, text=True)
    sys.stdout.write(result.stdout)
    sys.stderr.write(result.stderr)
    if result.returncode:
        raise subprocess.CalledProcessError(result.returncode, command)


def _plot_parameters(dataset: str) -> tuple[float, float, Path | None]:
    config_directory = PROJECT_DIR / "config"
    config_file = config_directory / f"{dataset}.conf"

    values = {"HEIGHT": DEFAULT_HEIGHT,
              "NPART": DEFAULT_NPART,
              "DESCRIPTION": "No description for this set"}

    if config_file.is_file():
        with open(config_file, "r") as f:
            values = json.load(f)

    if config_file.is_file():
        return values, config_file
    else:
        return values, None


def task_parse_time_evol():
    """Parse each dataset's raw time-evolution runs."""
    for dataset in TIME_EVOL_DATASETS:
        runs = _run_directories(dataset, "time_evol")
        output = PARSED_DIR / dataset
        target = output / "time_evol_runs.pickle"
        yield {
            "name": dataset,
            "actions": [
                (_output_directory, [output]),
                _command(
                    "parse_time_evol.py",
                    *(str(path) for path in runs),
                    str(output),
                ),
            ],
            "file_dep": [
                *_script_dependencies(
                    "parse_time_evol.py",
                    "read_util.py",
                    "custom_load.py",
                    "unit_conv.py",
                ),
                *_input_files(runs),
            ],
            "targets": [target],
        }


def task_parse_ground_seek():
    """Parse each dataset's raw ground-seek runs."""
    for dataset in GROUND_SEEK_DATASETS:
        runs = _run_directories(dataset, "ground_seek")
        output = PARSED_DIR / dataset
        target = output / "ground_seek_runs.pickle"
        yield {
            "name": dataset,
            "actions": [
                (_output_directory, [output]),
                _command(
                    "parse_ground_seek.py",
                    *(str(path) for path in runs),
                    str(output),
                ),
            ],
            "file_dep": [
                *_script_dependencies(
                    "parse_ground_seek.py",
                    "read_util.py",
                    "custom_load.py",
                ),
                *_input_files(runs),
            ],
            "targets": [target],
        }


def task_plot_time_evol():
    """Plot time-evolution data for one selected dataset."""
    for dataset in TIME_EVOL_DATASETS:
        parsed = PARSED_DIR / dataset / "time_evol_runs.pickle"
        output = IMAGE_DIR / dataset / "re"
        yield {
            "name": dataset,
            "actions": [
                (_output_directory, [output]),
                (_run_plotter, ["plot_time_evol.py",
                 str(parsed), str(output)]),
            ],
            "params": PLOTTER_PARAMS,
            "file_dep": [
                parsed,
                *_script_dependencies(
                    "plot_time_evol.py", "unit_conv.py", "plt_setup.py"
                ),
            ],
            "targets": [output / "E_of_t.pdf", output / "rs_of_t.pdf"],
            "task_dep": [f"parse_time_evol:{dataset}"],
        }


def task_plot_ground_seek():
    """Plot ground-seek convergence data for one selected dataset."""
    for dataset in DATASETS:
        parsed = PARSED_DIR / dataset / "ground_seek_runs.pickle"
        output = IMAGE_DIR / dataset / "gs"
        yield {
            "name": dataset,
            "actions": [
                (_output_directory, [output]),
                (_run_plotter, ["plot_ground_seek.py",
                 str(parsed), str(output)]),
            ],
            "params": PLOTTER_PARAMS,
            "file_dep": [
                parsed,
                *_script_dependencies(
                    "plot_ground_seek.py",
                    "read_util.py",
                    "plot_util.py",
                    "unit_conv.py",
                    "plt_setup.py",
                ),
            ],
            "targets": [
                output / "results.txt",
                output / "psi_final_zcross.pdf",
                output / "converg.pdf",
            ],
            "task_dep": [f"parse_ground_seek:{dataset}"],
        }


def task_plot_gs3D():
    """Plot 3D ground-seek states for one selected dataset."""
    for dataset in DATASETS:
        parsed = PARSED_DIR / dataset / "ground_seek_runs.pickle"
        output = IMAGE_DIR / dataset / "gs3D"
        yield {
            "name": dataset,
            "actions": [
                (_output_directory, [output]),
                (_run_plotter, ["plot_gs3D.py", str(parsed), str(output)]),
            ],
            "params": PLOTTER_PARAMS,
            "file_dep": [
                parsed,
                *_script_dependencies(
                    "plot_gs3D.py",
                    "read_util.py",
                    "plot_util.py",
                    "unit_conv.py",
                    "plt_setup.py",
                ),
            ],
            "targets": [output / "psi_compar.pdf"],
            "task_dep": [f"parse_ground_seek:{dataset}"],
        }


def task_plot_vdd_compar():
    """Compare classical and quantum dipole energies for one dataset."""
    for dataset in TIME_EVOL_DATASETS:
        parsed = PARSED_DIR / dataset / "time_evol_runs.pickle"
        output = IMAGE_DIR / dataset / "comp"
        config, config_path = _plot_parameters(dataset)

        file_dep = [
            parsed,
            *_script_dependencies(
                "plot_vdd_compar.py",
                "unit_conv.py",
                "plt_setup.py",
                "simple.py",
            ),
        ]
        if config_path is not None:
            file_dep.append(config_path)
        yield {
            "name": dataset,
            "actions": [
                (_output_directory, [output]),
                (_run_plotter, [
                    "plot_vdd_compar.py",
                    str(parsed),
                    str(output),
                    str(config["HEIGHT"]),
                    str(config["NPART"]),
                ]),
            ],
            "params": PLOTTER_PARAMS,
            "file_dep": file_dep,
            "targets": [
                output / "vdd_vs_cont_cont_ext.pdf",
                output / "vdd_classic_vs_quant_vdd.pdf",
                output / "vdd_classic_vs_quant_both.pdf",
            ],
            "task_dep": [f"parse_time_evol:{dataset}"],
        }


def task_plot_v_ext():
    """Compare ground-seek and time-evolution external potentials."""
    for dataset in DATASETS:
        if ((dataset in TIME_EVOL_DATASETS)
            and
                (dataset in GROUND_SEEK_DATASETS)):

            parsed_gs = PARSED_DIR / dataset / "ground_seek_runs.pickle"
            parsed_re = PARSED_DIR / dataset / "time_evol_runs.pickle"
            output = IMAGE_DIR / dataset / "pot"
            yield {
                "name": dataset,
                "actions": [
                    (_output_directory, [output]),
                    (_run_plotter, [
                        "plot_v_ext.py",
                        str(parsed_gs),
                        str(parsed_re),
                        str(output),
                    ]),
                ],
                "params": PLOTTER_PARAMS,
                "file_dep": [
                    parsed_gs,
                    parsed_re,
                    *_script_dependencies("plot_v_ext.py",
                                          "unit_conv.py", "plt_setup.py"),
                ],
                "targets": [output / "V_ext_crosses.pdf",
                            output / "pancakeV.pdf"],
                "task_dep": [
                    f"parse_ground_seek:{dataset}",
                    f"parse_time_evol:{dataset}",
                ],
            }


def task_plot_dd_dopas():
    """Fit the height to the dd pot and plot h on cross section"""
    for dataset in DATASETS:
        if ((dataset in TIME_EVOL_DATASETS)
            and
                (dataset in GROUND_SEEK_DATASETS)):

            parsed_gs = PARSED_DIR / dataset / "ground_seek_runs.pickle"
            parsed_re = PARSED_DIR / dataset / "time_evol_runs.pickle"
            output = IMAGE_DIR / dataset / "dd_dopas"

            config, config_file = _plot_parameters(dataset)
            yield {
                "name": dataset,
                "actions": [
                    (_output_directory, [output]),
                    (_run_plotter, [
                        "plot_dd_dopas.py",
                        str(parsed_gs),
                        str(parsed_re),
                        str(output),
                        str(config["HEIGHT"]),
                        str(config["NPART"]),
                    ]),
                ],
                "params": PLOTTER_PARAMS,
                "file_dep": [
                    parsed_gs,
                    parsed_re,
                    *_script_dependencies("plot_dd_dopas.py",
                                          "unit_conv.py", "plt_setup.py"),
                    config_file,
                ],
                "targets": [output / "dd_dopas.pdf"],
                "task_dep": [
                    f"parse_ground_seek:{dataset}",
                    f"parse_time_evol:{dataset}",
                ],
            }


def task_plot_re_gif():
    """Make gif of the real time evolution"""
    for dataset in TIME_EVOL_DATASETS:
        parsed_re = PARSED_DIR / dataset / "time_evol_runs.pickle"
        output = IMAGE_DIR / dataset / "re"
        yield {
            "name": dataset,
            "actions": [
                (_output_directory, [output]),
                (_run_plotter, [
                    "plot_re_gif.py",
                    str(parsed_re),
                    str(output),
                ]),
            ],
            "params": PLOTTER_PARAMS,
            "file_dep": [
                parsed_re,
                *_script_dependencies("plot_re_gif.py",
                                      "unit_conv.py", "plt_setup.py"),
            ],
            "targets": [output / "system_evolutionxz.gif",
                        output / "system_evolutionxy.gif"],
            "task_dep": [
                f"parse_time_evol:{dataset}",
            ],
        }


def task_plot_dyn_compar():
    """Plot the manually configured classical-vs-quantum dynamics comparison."""
    config_file = PROJECT_DIR / "config" / "dyn_comp.conf"
    config = json.loads(config_file.read_text(encoding="utf-8"))
    input_files = [
        Path(item["fname_re"])
        if Path(item["fname_re"]).is_absolute()
        else PROJECT_DIR / item["fname_re"]
        for item in config["input_files"]
    ]
    output = Path(config["out_name"])
    if not output.is_absolute():
        output = PROJECT_DIR / output

    task_dep = []
    for path in input_files:
        if (
            path.name == "time_evol_runs.pickle"
            and path.parent.parent == PARSED_DIR
            and path.parent.name in TIME_EVOL_DATASETS
        ):
            task = f"parse_time_evol:{path.parent.name}"
            if task not in task_dep:
                task_dep.append(task)

    return {
        "actions": [
            (_output_directory, [output]),
            (_run_plotter, ["classical_evol.py", str(config_file)]),
        ],
        "params": PLOTTER_PARAMS,
        "file_dep": [
            config_file,
            *input_files,
            *_script_dependencies(
                "classical_evol.py", "unit_conv.py", "plt_setup.py"
            ),
        ],
        "targets": [output / "dyn_compar.pdf"],
        "task_dep": task_dep,
    }


def task_plot_dyn_compar_notrap():
    """Plot the manually configured classical-vs-quantum dynamics comparison
    for the evolution withut V_x."""
    config_file = PROJECT_DIR / "config" / "dyn_comp_notrap.conf"
    config = json.loads(config_file.read_text(encoding="utf-8"))
    input_files = [
        Path(item["fname_re"])
        if Path(item["fname_re"]).is_absolute()
        else PROJECT_DIR / item["fname_re"]
        for item in config["input_files"]
    ]
    output = Path(config["out_name"])
    if not output.is_absolute():
        output = PROJECT_DIR / output

    options = list(dict.fromkeys(
        option
        for item in config["input_files"]
        for option in item.get("options", [])
    ))

    task_dep = []
    for path in input_files:
        if (
            path.name == "time_evol_runs.pickle"
            and path.parent.parent == PARSED_DIR
            and path.parent.name in TIME_EVOL_DATASETS
        ):
            task = f"parse_time_evol:{path.parent.name}"
            if task not in task_dep:
                task_dep.append(task)

    return {
        "actions": [
            (_output_directory, [output]),
            (_run_plotter, [
                "classical_evol.py", str(config_file), *options
            ]),
        ],
        "params": PLOTTER_PARAMS,
        "file_dep": [
            config_file,
            *input_files,
            *_script_dependencies(
                "classical_evol.py", "unit_conv.py", "plt_setup.py"
            ),
        ],
        "targets": [output / "dyn_compar.pdf"],
        "task_dep": task_dep,
    }


def task_describe():
    "Describe currently visible datasets"
    for dataset in DATASETS:
        config, _ = _plot_parameters(dataset)
        descr = config["DESCRIPTION"]

        yield {
            "name": f"describe {dataset}",
            "actions": [lambda x=key, d=descr: print(f"\t {x}, {d[x]}")
                        for key in descr.keys()],
            "verbosity": 2,
        }


def task_plot_all():
    """Build every parser and plotter output for each dataset."""
    for dataset in DATASETS:
        task_dep = []

        if dataset in GROUND_SEEK_DATASETS:
            task_dep.extend([
                f"plot_ground_seek:{dataset}",
                f"plot_gs3D:{dataset}",
            ])
        if dataset in TIME_EVOL_DATASETS:
            task_dep.extend([
                f"plot_time_evol:{dataset}",
                f"plot_vdd_compar:{dataset}",
            ])
        if ((dataset in TIME_EVOL_DATASETS)
            and
                (dataset in GROUND_SEEK_DATASETS)):
            task_dep.extend([
                f"plot_v_ext:{dataset}",
                f"plot_dd_dopas:{dataset}"
            ])

        yield {
            "name": dataset,
            "actions": None,
            "task_dep": task_dep,
        }


def task_clean_all():
    """Remove all the files created by doit"""
    return {
        "actions": [f"rm -r {IMAGE_DIR} {PARSED_DIR}"]
    }
