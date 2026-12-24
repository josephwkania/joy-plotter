import h5py
import numpy as np
import pytest

from joy_plotter import load_candidate, prepare, smad, smooth_time


def test_load_orientation(cand_file, freq_time):
    np.testing.assert_array_equal(load_candidate(cand_file), freq_time)


@pytest.mark.parametrize(
    ("name", "shape", "message"),
    [("other", (4, 4), "no 'data_freq_time'"), ("data_freq_time", (4,), "2D")],
)
def test_load_rejects_bad_files(tmp_path, name, shape, message):
    path = tmp_path / "bad.h5"
    with h5py.File(path, "w") as f:
        f[name] = np.zeros(shape)
    with pytest.raises(ValueError, match=message):
        load_candidate(path)


@pytest.mark.parametrize("clip", [True, False])
def test_smad_removes_only_the_outlier(clip):
    data = np.random.default_rng(1).uniform(-1, 1, (101, 8))
    data[5, 3] = 1000
    original = data.copy()

    out = smad(data, sigma=3, clip=clip)

    np.testing.assert_array_equal(data, original)  # input is untouched
    changed = np.argwhere(out != data)
    np.testing.assert_array_equal(changed, [[5, 3]])
    if clip:
        assert 1 < out[5, 3] < 5
    else:
        assert out[5, 3] == 0


def test_smad_keeps_broadband_pulse(freq_time):
    out = smad(freq_time)
    assert out[:, 40].mean() - out[:, 10].mean() == pytest.approx(60, abs=5)


def test_smooth_time_only_smooths_time():
    data = np.zeros((5, 21), dtype=np.float32)
    data[2, 10] = 1
    out = smooth_time(data, 7)
    assert out.dtype == data.dtype
    assert 0 < out[2, 10] < 1
    assert not out[[0, 1, 3, 4]].any()


def test_smooth_time_preserves_quadratic():
    data = np.arange(30.0)[None] ** 2
    np.testing.assert_allclose(smooth_time(data, 7), data, atol=1e-9)


def test_prepare_removes_channel_slopes_and_finds_pulse(freq_time):
    slopes = np.linspace(-3, 3, 32)[:, None] * np.arange(64)
    out = prepare(freq_time + slopes)
    assert abs(out.mean(axis=0).argmax() - 40) <= 1
    assert abs(np.median(out)) < 0.5


def test_prepare_handles_non_finite_and_constant_data(freq_time):
    freq_time[3, 7] = np.nan
    freq_time[4] = np.inf
    assert np.isfinite(prepare(freq_time)).all()
    assert not prepare(np.zeros((8, 16))).any()
