"""Unit tests for the error models and helpers.  Run: pytest tests/"""
import math
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "bin"))
from mrdlib import bem_cutoff, keep_read, loo_mean_cutoff  # noqa: E402


def test_bem_too_few_background():
    cut, model = bem_cutoff([0.0] * 9)
    assert math.isinf(cut) and model == "too_few_background"


def test_bem_mostly_zero_gives_zero_cutoff():
    # 80% zeros: the 75th percentile of the background is 0
    bg = [0.0] * 40 + list(np.linspace(1e-4, 5e-4, 10))
    cut, model = bem_cutoff(bg)
    assert cut == 0.0 and model.startswith("weibull")


def test_bem_weibull_zero_correction():
    # 27% zeros, as in the ALK example of Lazare et al.: q = (0.75 - p0) / (1 - p0)
    rng = np.random.default_rng(1)
    nz = rng.weibull(1.5, 52) * 2e-4
    bg = np.concatenate([np.zeros(19), nz])
    cut, model = bem_cutoff(bg)
    p0 = 19 / 71
    q = (0.75 - p0) / (1 - p0)
    assert f"q={q:.2f}" in model
    # the cutoff sits near the empirical 75th percentile of all values
    assert 0.5 * np.quantile(bg, 0.75) < cut < 2 * np.quantile(bg, 0.75)


def test_bem_normal_fallback():
    bg = [0.0] * 20 + [1e-4, 2e-4, 3e-4]
    cut, model = bem_cutoff(bg)
    assert model.startswith("normal") and cut >= 0


def test_loo_mean():
    assert math.isclose(loo_mean_cutoff([1e-4, 3e-4])[0], 2e-4)
    assert loo_mean_cutoff([])[0] == 0.0


def test_keep_read_deterministic_and_fraction():
    names = [f"read{i}" for i in range(20000)]
    kept = [keep_read(n, 1, 0.3) for n in names]
    assert kept == [keep_read(n, 1, 0.3) for n in names]
    assert abs(sum(kept) / len(kept) - 0.3) < 0.02
    assert sum(keep_read(n, 2, 0.3) for n in names) != sum(kept)  # different seed, different draw
