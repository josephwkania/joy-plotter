import h5py
import numpy as np
import pytest


@pytest.fixture
def freq_time():
    """(frequency, time) noise with a pulse at sample 40."""
    data = np.random.default_rng(42).normal(100, 5, (32, 64)).astype(np.float32)
    data[:, 38:43] += 60
    return data


@pytest.fixture
def cand_file(tmp_path, freq_time):
    path = tmp_path / "cand_tstart_59014.45_snr_147.73700.h5"
    with h5py.File(path, "w") as f:
        f["data_freq_time"] = freq_time[::-1].T
    return path
