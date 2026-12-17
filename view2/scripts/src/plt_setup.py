import matplotlib as mpl


def def_mplt_style():
    # for some unknown to me reason the font gets upscaled,
    # compared to what I want to have in pdf
    # I set smaller fornt for this reason
    mpl.rcParams.update({
        # Physical figure size in inches (match final placed size in document)
        "figure.figsize": (5.514094, 3.2),
        "figure.constrained_layout.use": True,

        "font.family": "serif",
        # Typography (in points, matching document body/caption text)
        "font.size": 10,
        "axes.labelsize": 10,
        # slightly smaller than body/axis labels often looks cleaner
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        # or 12 if you want legend text equal to body text
        "legend.fontsize": 9,
        "figure.titlesize": 11,

        # Lines and markers (in points)
        "lines.linewidth": 0.8,
        # default is 6.0, which can look chunky on compact plots
        "lines.markersize": 1.2,

        # grid
        "axes.grid": "on",
    })
