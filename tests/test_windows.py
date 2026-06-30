import pytest

from amplicon_primer_design.config import ConfigError, DesignConfig
from amplicon_primer_design.coverage import coverage_array
from amplicon_primer_design.windows import plan_amplicon_windows


def _config(**kwargs):
    values = {"fasta": "target.fasta"}
    values.update(kwargs)
    return DesignConfig(**values)


def test_windows_cover_first_and_last_base():
    config = _config(
        num_amplicons=5,
        target_amplicon_size=500,
        min_amplicon_size=400,
        max_amplicon_size=650,
        min_coverage=1,
    )
    windows = plan_amplicon_windows(2000, config)
    assert windows[0].start == 0
    assert windows[-1].end == 2000
    assert all(window.end > window.start for window in windows)


def test_internal_windows_are_evenly_distributed():
    config = _config(
        num_amplicons=5,
        target_amplicon_size=500,
        min_amplicon_size=400,
        max_amplicon_size=650,
        min_coverage=1,
    )
    windows = plan_amplicon_windows(2000, config)
    starts = [window.start for window in windows]
    steps = [b - a for a, b in zip(starts, starts[1:])]
    assert max(steps) - min(steps) <= 1


def test_too_few_amplicons_raises_clear_error():
    config = _config(
        num_amplicons=2,
        target_amplicon_size=500,
        min_amplicon_size=400,
        max_amplicon_size=650,
        min_coverage=1,
    )
    with pytest.raises(ConfigError, match="cannot physically cover"):
        plan_amplicon_windows(5000, config)


def test_short_target_gets_full_target_windows():
    config = _config(
        num_amplicons=3,
        target_amplicon_size=500,
        min_amplicon_size=400,
        max_amplicon_size=650,
        min_coverage=1,
    )
    windows = plan_amplicon_windows(250, config)
    assert len(windows) == 3
    assert all(window.start == 0 for window in windows)
    assert all(window.end == 250 for window in windows)
    assert all("target_shorter" in window.notes for window in windows)


def test_default_two_x_windows_cover_every_base_including_ends_twice():
    config = _config(num_amplicons=25, target_amplicon_size=1000, min_amplicon_size=800, max_amplicon_size=1200)
    windows = plan_amplicon_windows(11118, config)
    coverage = coverage_array(11118, [(window.start, window.end) for window in windows])
    assert len(windows) == 25
    assert coverage.min() >= 2
    assert coverage[0] >= 2
    assert coverage[-1] >= 2
    assert sum(1 for window in windows if window.start == 0) >= 2
    assert sum(1 for window in windows if window.end == 11118) >= 2
