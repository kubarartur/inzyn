import matplotlib as mpl


def def_mplt_style():
    mpl.rcParams.update({
        # Physical figure size in inches (match final placed size in document)
        "figure.figsize": (6.3, 3.2),
        "figure.constrained_layout.use": True,

        # Typography (in points, matching document body/caption text)
        "font.size": 12,
        "axes.labelsize": 12,
        "xtick.labelsize": 10,      # slightly smaller than body/axis labels often looks cleaner
        "ytick.labelsize": 10,
        "legend.fontsize": 10,      # or 12 if you want legend text equal to body text
        "figure.titlesize": 12,

        # Lines and markers (in points)
        "lines.linewidth": 1.2,
        "lines.markersize": 4.0,    # default is 6.0, which can look chunky on compact plots
    })
