import numpy as np
import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection

from joy_plotter import joy_plot


def lines(fig):
    return [c for c in fig.axes[0].collections if isinstance(c, LineCollection)]


def render(fig):
    canvas = FigureCanvasAgg(fig)
    canvas.draw()
    return np.asarray(canvas.buffer_rgba())[..., 0].astype(int)


def test_geometry():
    data = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 2.0]])
    drawn = lines(joy_plot(data, z_frac=10))
    # back (last row) first
    np.testing.assert_allclose(
        drawn[0].get_segments(), [[[0, 1], [1, 1]], [[1, 1], [2, 21]]]
    )
    np.testing.assert_allclose(
        drawn[1].get_segments(), [[[0, 0], [1, 10]], [[1, 10], [2, 0]]]
    )


def test_digital_draws_steps():
    (line,) = lines(joy_plot(np.array([[0.0, 1.0]]), z_frac=1, digital=True))
    np.testing.assert_allclose(
        line.get_segments(), [[[0, 0], [1, 0]], [[1, 0], [1, 1]]]
    )


def test_peak_is_brightest_and_thickest():
    (line,) = lines(joy_plot(np.array([[0.0, 2.0, 1.0, 0.0]])))
    assert np.argmax(line.get_colors()[:, 0]) == 1
    assert np.argmax(line.get_linewidths()) == 1


@pytest.mark.parametrize(("n_chans", "expected"), [(10, 10), (300, 256)])
def test_number_of_lines(n_chans, expected):
    assert len(lines(joy_plot(np.ones((n_chans, 4))))) == expected


def test_fill_hides_lines_behind_peak():
    """A tall front peak should cover the flat line behind it."""
    data = np.zeros((2, 101))
    data[0, 30:71] = 10
    filled = render(joy_plot(data, z_frac=5, taper=0))
    see_through = render(joy_plot(data, z_frac=5, taper=0, fill=False))
    assert filled.sum() < see_through.sum()


@pytest.mark.parametrize("value", [0.0, -5.0])
def test_no_positive_data(value):
    render(joy_plot(np.full((4, 8), value)))
