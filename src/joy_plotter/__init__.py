"""Joy Division *Unknown Pleasures* like plots of dynamic spectra."""

from importlib.metadata import version

from joy_plotter.plotting import joy_plot
from joy_plotter.processing import load_candidate, prepare, smad, smooth_time

__all__ = ["joy_plot", "load_candidate", "prepare", "smad", "smooth_time"]
__version__ = version("joy-plotter")
