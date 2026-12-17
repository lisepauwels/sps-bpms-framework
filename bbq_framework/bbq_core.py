"""
Shared helpers of the BBQ framework: paths, loading one acquisition, turn <-> time, FFT spectra.

BBQ data = SPS.BQ.CONT / ContinuousAcquisition (beam-in-gap tune pickup, raw turn-by-turn H and V for the whole cycle):
one parquet per shot, data/<md_date>/<group>/<name>/bbq_<local ts>.parquet (next to the bpms_H/V and bct parquets of the
same shot), columns cyclestamp, acqStamp, selector, firstMS, msTags, rawDataH, rawDataV (NXCALS structs with 'elements').
msTags[k] = turn index of millisecond k after firstMS (cycle time [ms] of the first sample).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent              # bbq_framework/
sys.path.insert(0, str(ROOT.parent / "bpm_framework"))
from bpm_core import io_data  # noqa: E402  (data paths, timestamp conventions of the bpm framework)

DATA_ROOT = io_data.DATA_ROOT
FIGURES_ROOT = io_data.FIGURES_ROOT
DEVICE, PROPERTY = "SPS.BQ.CONT", "ContinuousAcquisition"
COLUMNS = ["cyclestamp", "acqStamp", "selector", "firstMS", "msTags", "rawDataH", "rawDataV"]


def bbq_path(md_date: str, group: str, name: str, local_ts: str) -> Path:
    return io_data.data_dir(md_date, group, name) / f"bbq_{local_ts}.parquet"


def shots(table: Path) -> tuple[str, str, pd.DataFrame]:
    """(md_date, group, table rows with a 'local_ts' column) of a timestamp table"""
    md_date, group = io_data.md_group_from_table(table)
    t = pd.read_csv(table)
    t["local_ts"] = [io_data.local_timestamp_from_utc(x) for x in t.timestamp]
    return md_date, group, t


class Acquisition:
    """One BBQ acquisition: raw H/V per turn, and the turn <-> cycle-time [ms] map."""

    def __init__(self, path: Path):
        r = pd.read_parquet(path).iloc[0]
        self.path = path
        self.cyclestamp = int(r.cyclestamp)
        self.first_ms = float(r.firstMS)
        self.ms_tags = np.asarray(r.msTags["elements"], float)
        self.raw = {"H": np.asarray(r.rawDataH["elements"], float), "V": np.asarray(r.rawDataV["elements"], float)}
        self.n_turns = len(self.raw["H"])
        self.frev_hz = float((self.ms_tags[-1] - self.ms_tags[0]) / (len(self.ms_tags) - 1)) * 1e3

    def time_of_turn(self, turn):
        """cycle time [ms] of turn index(es)"""
        return self.first_ms + np.interp(turn, self.ms_tags, np.arange(len(self.ms_tags)))

    def turn_of_time(self, t_ms):
        return np.interp(np.asarray(t_ms, float) - self.first_ms, np.arange(len(self.ms_tags)), self.ms_tags).astype(int)

    def windows(self, window_turns: int, interval_ms: float, t_range_ms: tuple[float, float] | None = None):
        """start turns of windows every interval_ms, and the cycle time [ms] of their centre"""
        step = max(1, int(round(interval_ms * self.frev_hz / 1e3)))
        starts = np.arange(0, self.n_turns - window_turns, step)
        t_ms = self.time_of_turn(starts + window_turns // 2)
        if t_range_ms is not None:
            keep = (t_ms >= t_range_ms[0]) & (t_ms <= t_range_ms[1])
            starts, t_ms = starts[keep], t_ms[keep]
        return starts, t_ms


def fft_waterfall(acq: Acquisition, plane: str, window_turns: int = 2048, interval_ms: float = 25.0):
    """FFT waterfall as the CCC BBQ / MultiQ application: Hann window, DC removed. Returns t_ms, tunes, |spectra|."""
    raw = acq.raw[plane]
    hann = np.hanning(window_turns)
    starts, t_ms = acq.windows(window_turns, interval_ms)
    spectra = np.empty((len(starts), window_turns // 2 + 1))
    for i, s in enumerate(starts):
        w = raw[s:s + window_turns]
        spectra[i] = np.abs(np.fft.rfft((w - w.mean()) * hann))
    return t_ms, np.fft.rfftfreq(window_turns), spectra


# ------------------------------------------------------------------ Frederik's clustering (Prototyping.ipynb, verbatim)
def closest_cluster_dbscan_1d(
    all_values,
    input_mask,
    previous_value,
    eps,
    min_points=2,
    majority_fraction=0.75,
    direction=None,   # None, "larger", or "smaller"
):
    all_values = np.asarray(all_values)
    input_mask = np.asarray(input_mask, dtype=bool)

    selected_values = all_values[input_mask]

    if selected_values.size == 0:
        return np.zeros(all_values.size, dtype=bool)

    if selected_values.size == 1:
        output_mask = np.zeros(all_values.size, dtype=bool)
        output_mask[np.where(input_mask)[0][0]] = True
        return output_mask

    sort_idx = np.argsort(selected_values)
    sorted_values = selected_values[sort_idx]

    gaps = np.diff(sorted_values)
    split_idx = np.where(gaps > eps)[0] + 1

    cluster_indices = np.split(
        np.arange(selected_values.size),
        split_idx,
    )

    valid_clusters = [
        cluster for cluster in cluster_indices
        if cluster.size >= min_points
    ]

    if len(valid_clusters) == 0:
        valid_clusters = cluster_indices

    sizes = np.array([cluster.size for cluster in valid_clusters])

    # Majority cluster wins, regardless of direction
    dominant_idx = np.argmax(sizes)
    if sizes[dominant_idx] >= majority_fraction * selected_values.size:
        best_cluster = valid_clusters[dominant_idx]

    else:
        centres = np.array([
            np.median(sorted_values[cluster])
            for cluster in valid_clusters
        ])

        if direction == "larger":
            candidates = centres >= previous_value
        elif direction == "smaller":
            candidates = centres <= previous_value
        elif direction is None:
            candidates = np.ones(centres.size, dtype=bool)
        else:
            raise ValueError("direction must be None, 'larger', or 'smaller'")

        # If no cluster exists on the preferred side, fall back to all clusters
        if not np.any(candidates):
            candidates = np.ones(centres.size, dtype=bool)

        distances = np.abs(centres - previous_value)
        distances[~candidates] = np.inf

        best_idx = np.argmin(distances)
        best_cluster = valid_clusters[best_idx]

    selected_subset_idx = sort_idx[best_cluster]
    original_idx = np.where(input_mask)[0][selected_subset_idx]

    output_mask = np.zeros(all_values.size, dtype=bool)
    output_mask[original_idx] = True

    return output_mask
