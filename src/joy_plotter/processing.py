"""Load and clean candidate dynamic spectra."""

from pathlib import Path

import h5py
import numpy as np
from scipy.signal import detrend, savgol_filter
from scipy.stats import median_abs_deviation


def load_candidate(path: str | Path) -> np.ndarray:
    """
    Read the dedispersed dynamic spectrum from a ``your`` style .h5 candidate.

    Args:
        path: .h5 file with a (time, frequency) ``data_freq_time`` dataset

    Returns:
        Dynamic spectrum with shape (frequency, time), channel order reversed
    """
    # Locking fails on some network filesystems, and we only read.
    with h5py.File(path, "r", locking=False) as cand:
        if "data_freq_time" not in cand:
            raise ValueError(f"{path} has no 'data_freq_time' dataset")
        freq_time = cand["data_freq_time"][()]
    if freq_time.ndim != 2:
        raise ValueError(f"data_freq_time must be 2D, got shape {freq_time.shape}")
    return freq_time[:, ::-1].T


def smad(freq_time: np.ndarray, sigma: float = 3, clip: bool = True) -> np.ndarray:
    """
    Spectral Median Absolute Deviation filter to remove RFI.

    The statistics are calculated over frequency, for each time sample.

    Args:
        freq_time: dynamic spectrum with shape (frequency, time)
        sigma: sigma to cut at
        clip: clip outliers to the given sigma; if False, set them to zero

    Returns:
        Filtered copy of the dynamic spectrum
    """
    medians = np.median(freq_time, axis=0)
    limits = sigma * median_abs_deviation(freq_time, axis=0, scale="normal")
    if clip:
        return np.clip(freq_time, medians - limits, medians + limits)
    return np.where(np.abs(freq_time - medians) > limits, 0, freq_time)


def smooth_time(freq_time: np.ndarray, window: int = 7) -> np.ndarray:
    """
    Smooth along the time axis with a quadratic Savitzky-Golay filter.

    Args:
        freq_time: dynamic spectrum with shape (frequency, time)
        window: number of samples to smooth over, at least 3

    Returns:
        Smoothed dynamic spectrum
    """
    return savgol_filter(freq_time, window, 2, axis=1).astype(freq_time.dtype)


def prepare(freq_time: np.ndarray, smooth: int = 7, sigma: float = 3) -> np.ndarray:
    """
    Detrend, normalize, RFI clip and smooth a dynamic spectrum.

    Non-finite samples are set to zero before detrending.

    Args:
        freq_time: dynamic spectrum with shape (frequency, time)
        smooth: number of time samples to smooth over
        sigma: sigma for the MAD clipping

    Returns:
        Cleaned dynamic spectrum
    """
    cleaned = detrend(np.where(np.isfinite(freq_time), freq_time, 0))
    cleaned -= np.median(cleaned)
    std = np.std(cleaned)
    if std > 0:
        cleaned /= std
    return smooth_time(smad(cleaned, sigma=sigma), window=smooth)
