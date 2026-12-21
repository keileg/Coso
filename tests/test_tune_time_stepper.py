"""Tests for tune_time_stepper.py on a hand-made run folder.

The synthetic run is built so that each rule fires with a known suggestion. A smoke
test on the finished standalone run is skipped when that folder is absent.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import tune_time_stepper as tts

SCHEDULE = [0.0, 100.0, 1000.0]
IS_WELL_EVENT = [True, False, True]
TIME_STEPPING = {
    # The legacy key name, which load() must translate.
    "dt_start_transition": 1.0,
    "dt_min": 0.01,
    "dt_max_divisor": 2.0,
    "target_iterations": 6,
    "retry_factor": 0.2,
    "max_attempts": 10,
}
# (start time, dt, Newton iterations, converged).
ATTEMPTS = [
    # Interval 0, a well event: the first attempt takes 3 of 6 iterations, so a
    # start step of 1 * 6 / 3 = 2 is suggested.
    (0.0, 1.0, 3, True),
    (1.0, 2.0, 5, True),
    # Fails right after a step at 5 <= 6 iterations: the growth rule overshoots.
    (3.0, 4.0, 20, False),
    # The retry takes 4 iterations; 6 would need 0.8 * 6 / 4 = 1.2 = 0.3 * 4.
    (3.0, 0.8, 4, True),
    (3.8, 1.0, 4, True),
    # Interval 1 (dt_max = 450): at dt_max, with 2 <= 6 / 2 iterations.
    (100.0, 450.0, 2, True),
    (550.0, 450.0, 2, True),
]


@pytest.fixture
def run_dir(tmp_path):
    (tmp_path / "run_config.json").write_text(
        json.dumps(
            {
                "schedule": SCHEDULE,
                "is_well_event": IS_WELL_EVENT,
                "time_stepping": TIME_STEPPING,
            }
        )
    )
    rows = ["time,dt,newton_iterations,outcome"]
    rows += [
        f"{start + dt!r},{dt!r},{n},{'converged' if ok else 'failed'}"
        for start, dt, n, ok in ATTEMPTS
    ]
    (tmp_path / "steps.csv").write_text("\n".join(rows) + "\n")
    return tmp_path


def test_load(run_dir):
    attempts, ts, _, _ = tts.load(run_dir)
    assert ts["dt_start_well_event"] == 1.0
    assert [a.start for a in attempts] == pytest.approx([a[0] for a in ATTEMPTS])
    assert [a.interval for a in attempts] == [0, 0, 0, 0, 0, 1, 1]
    assert [a.first for a in attempts] == [True] + [False] * 4 + [True, False]
    assert [a.at_dt_max for a in attempts] == [False] * 5 + [True, True]
    assert len(tts.failures_with_retry(attempts)) == 1
    assert tts.max_consecutive_failures(attempts) == 1


def test_suggestions(run_dir):
    suggestions, warnings = tts.suggest(*tts.load(run_dir))
    by_name = {s.name: s.suggested for s in suggestions}
    assert by_name == pytest.approx(
        {
            "DT_START_WELL_EVENT": 2.0,
            "RETRY_FACTOR": 0.3,
            "TARGET_ITERATIONS": 5,
            "DT_MAX_DIVISOR": 1.0,
        }
    )
    assert warnings == []


def test_reference_run_smoke():
    run = Path(__file__).resolve().parent.parent / "runscript_4_standalone"
    if not (run / "steps.csv").exists():
        pytest.skip("no finished standalone run")
    lines = tts.report(run)
    assert any(line.startswith("RETRY_FACTOR =") for line in lines)
