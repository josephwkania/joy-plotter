"""Draw dynamic spectra as stacked lines."""

import numpy as np
from matplotlib import colormaps
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure

BACKGROUND = "black"
MARGIN = 0.05


def _steps(x: np.ndarray, z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Hold each value until the next sample."""
    return np.repeat(x, 2)[1:], np.repeat(z, 2)[:-1]


def _segments(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Split a line into (n - 1, 2, 2) segments, so each can be styled."""
    points = np.column_stack([x, y])
    return np.stack([points[:-1], points[1:]], axis=1)


def joy_plot(
    freq_time: np.ndarray,
    *,
    z_frac: float = 10,
    taper: float = 0.8,
    digital: bool = False,
    fill: bool = True,
    n_lines: int = 256,
) -> Figure:
    """
    Plot each channel as a line, with brighter samples brighter and thicker.

    Args:
        freq_time: dynamic spectrum (frequency, time), row 0 is at the bottom
        z_frac: height of the lines, in channels per unit intensity
        taper: illumination taper, 0=no taper, 1=full taper
        digital: draw discrete levels
        fill: hide the lines that are behind a peak
        n_lines: maximum number of lines to draw

    Returns:
        The figure
    """
    n_chans, n_samples = freq_time.shape
    rows = np.linspace(0, n_chans - 1, min(n_lines, n_chans), dtype=int)
    peak = np.max(freq_time)
    scale = 1 / peak if peak > 0 else 0.0
    cmap = colormaps["binary_r"]

    heights = rows[:, None] + z_frac * freq_time[rows]
    bottom, top = heights.min(), heights.max()

    fig = Figure(figsize=(5, 5), facecolor=BACKGROUND)
    ax = fig.add_subplot()
    ax.set_axis_off()

    # Start at the back (top), so that nearer lines are drawn over farther ones
    for order, (row, height) in enumerate(
        zip(rows[::-1], heights[::-1], strict=True), start=1
    ):
        x, z = np.arange(n_samples), freq_time[row]
        if digital:
            (x, z), height = _steps(x, z), _steps(x, height)[1]
        if fill:
            ax.fill_between(
                x, height, bottom, color=BACKGROUND, linewidth=0, zorder=order
            )
        level = z[:-1] * scale
        ax.add_collection(
            LineCollection(
                _segments(x, height),
                colors=cmap(1 - taper + taper * level),
                linewidths=np.clip(0.2 + 0.2 * level, 0, None),
                capstyle="round",
                zorder=order,
            )
        )

    x_pad = MARGIN * (n_samples - 1)
    y_pad = MARGIN * (top - bottom)
    ax.set_xlim(-x_pad, n_samples - 1 + x_pad)
    ax.set_ylim(bottom - y_pad, top + y_pad)
    ax.set_aspect("equal")
    return fig
