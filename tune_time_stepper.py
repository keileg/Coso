"""Suggest time-stepper settings for runscript_4_standalone.py from a finished run.

Reads ``steps.csv`` (one row per nonlinear solve attempt: end time, dt, Newton
iterations, outcome) and ``run_config.json`` (schedule, well events, time-stepping
constants) from a run folder, prints a summary per schedule interval and one
suggestion per setting, each with its reason. The rules are simple heuristics, not a
replay of the time stepper: check each suggestion with the next run.

Usage:
    python tune_time_stepper.py RUN_DIR
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

# Clamps for the suggested retry factor, and the largest increase of dt_start that
# the well-event rule suggests from iteration counts alone.
RETRY_FACTOR_RANGE = (0.1, 0.7)
MAX_DT_START_GROWTH = 10.0


@dataclass
class Attempt:
    start: float
    dt: float
    newton: int
    ok: bool
    interval: int
    first: bool  # First attempt of its schedule interval.
    at_dt_max: bool


@dataclass
class Suggestion:
    name: str
    current: float
    suggested: float
    reason: str


def _same(t1: float, t2: float) -> bool:
    return math.isclose(t1, t2, rel_tol=1e-9, abs_tol=1e-6)


def load(run_dir: Path) -> tuple[list[Attempt], dict, np.ndarray, np.ndarray]:
    """The attempts of a run, its time-stepping constants, schedule and well events."""
    cfg = json.loads((run_dir / "run_config.json").read_text())
    ts = dict(cfg["time_stepping"])
    # Older runs called dt_start_well_event dt_start_transition.
    ts.setdefault("dt_start_well_event", ts.pop("dt_start_transition", None))
    schedule = np.asarray(cfg["schedule"], dtype=float)
    is_well_event = np.asarray(cfg["is_well_event"], dtype=bool)
    dt_max = np.diff(schedule) / ts["dt_max_divisor"]

    attempts: list[Attempt] = []
    with (run_dir / "steps.csv").open() as f:
        for row in csv.DictReader(f):
            dt = float(row["dt"])
            start = float(row["time"]) - dt  # The logged time is the end time.
            i = int(np.searchsorted(schedule, start, side="right")) - 1
            i = min(max(i, 0), len(dt_max) - 1)
            if _same(start, schedule[i + 1]):  # Rounding at the interval end.
                i += 1
            attempts.append(
                Attempt(
                    start=start,
                    dt=dt,
                    newton=int(row["newton_iterations"]),
                    ok=row["outcome"] == "converged",
                    interval=i,
                    first=_same(start, schedule[i]),
                    at_dt_max=dt >= 0.99 * dt_max[i],
                )
            )
    return attempts, ts, schedule, is_well_event


def failures_with_retry(attempts: list[Attempt]) -> list[tuple[Attempt, Attempt]]:
    """Each failed attempt paired with the attempt that followed from the same start."""
    return [
        (a, b)
        for a, b in zip(attempts, attempts[1:])
        if not a.ok and _same(a.start, b.start)
    ]


def max_consecutive_failures(attempts: list[Attempt]) -> int:
    longest = current = 0
    for a in attempts:
        current = 0 if a.ok else current + 1
        longest = max(longest, current)
    return longest


def interval_table(attempts: list[Attempt], schedule: np.ndarray) -> list[str]:
    lines = [
        f"{'int':>3} {'start [s]':>11} {'length [s]':>11} {'tries':>5} {'fail':>4} "
        f"{'newton':>6} {'wasted':>6} {'@dt_max':>7} {'n@max':>5}"
    ]
    for i, (t0, length) in enumerate(zip(schedule[:-1], np.diff(schedule))):
        ai = [a for a in attempts if a.interval == i]
        if not ai:
            continue
        newton = sum(a.newton for a in ai)
        wasted = sum(a.newton for a in ai if not a.ok)
        at_max = [a for a in ai if a.ok and a.at_dt_max]
        n_max = f"{np.mean([a.newton for a in at_max]):.1f}" if at_max else "-"
        lines.append(
            f"{i:>3} {t0:>11.4g} {length:>11.4g} {len(ai):>5} "
            f"{sum(not a.ok for a in ai):>4} {newton:>6} "
            f"{wasted / newton:>6.0%} {len(at_max):>7} {n_max:>5}"
        )
    return lines


def suggest(
    attempts: list[Attempt],
    ts: dict,
    schedule: np.ndarray,
    is_well_event: np.ndarray,
) -> tuple[list[Suggestion], list[str]]:
    """One suggestion per tuned setting, and warnings about DT_MIN and MAX_ATTEMPTS."""
    target = ts["target_iterations"]
    retries = failures_with_retry(attempts)
    out: list[Suggestion] = []

    # DT_START_WELL_EVENT: the smallest dt that is safe at every well event. If the
    # first attempt failed, that is the first accepted dt from the event; otherwise
    # scale dt_start towards the target iteration count.
    dt_start = ts["dt_start_well_event"]
    safe = []
    for i in np.flatnonzero(is_well_event[:-1]):
        first = [a for a in attempts if a.interval == i and a.first]
        if not first:
            continue
        accepted = next((a for a in first if a.ok), None)
        if not first[0].ok:
            if accepted is not None:
                safe.append(accepted.dt)
        else:
            growth = min(target / max(first[0].newton, 1), MAX_DT_START_GROWTH)
            safe.append(first[0].dt * growth)
    if safe:
        failed_events = sum(
            1
            for i in np.flatnonzero(is_well_event[:-1])
            if any(a.interval == i and a.first and not a.ok for a in attempts)
        )
        out.append(
            Suggestion(
                "DT_START_WELL_EVENT",
                dt_start,
                float(min(safe)),
                f"{len(safe)} well events, {failed_events} failed their first "
                "attempt; smallest safe start step",
            )
        )

    # RETRY_FACTOR: the retry that would have hit the target, as a fraction of the
    # failed dt, assuming iterations scale linearly with dt.
    rf = ts["retry_factor"]
    ratios = [(b.dt * target / max(b.newton, 1)) / a.dt for a, b in retries if b.ok]
    if ratios:
        r = float(np.clip(np.median(ratios), *RETRY_FACTOR_RANGE))
        repeated = sum(1 for a, b in retries if not b.ok)
        reason = (
            f"median of {len(ratios)} retries: retry dt that would take {target} "
            f"iterations / failed dt = {np.median(ratios):.2f}"
        )
        if repeated:
            r = min(r, rf)
            reason += f"; {repeated} retries failed again, so not milder than now"
        out.append(Suggestion("RETRY_FACTOR", rf, r, reason))

    # TARGET_ITERATIONS: failures right after a step that converged at or below the
    # target mean the growth rule overshoots; no failures away from well events mean
    # there is room to grow faster.
    prev_ok = {
        id(a): p
        for p, a in zip(attempts, attempts[1:])
        if not a.ok and p.ok and not a.first
    }
    overshoots = [p.newton for p in prev_ok.values() if p.newton <= target]
    mid_failures = sum(1 for a in attempts if not a.ok and not a.first)
    if overshoots and 2 * len(overshoots) >= mid_failures:
        out.append(
            Suggestion(
                "TARGET_ITERATIONS",
                target,
                max(target - 1, 1),
                f"{len(overshoots)} of {mid_failures} failures came right after a "
                f"step that converged in {sorted(set(overshoots))} <= {target} "
                "iterations",
            )
        )
    elif mid_failures == 0:
        out.append(
            Suggestion(
                "TARGET_ITERATIONS",
                target,
                target + 1,
                "no failures away from the start of an interval",
            )
        )
    else:
        out.append(
            Suggestion(
                "TARGET_ITERATIONS",
                target,
                target,
                f"{len(overshoots)} of {mid_failures} failures came right after a "
                f"step that converged at or below {target} iterations: too few to "
                "blame the growth rule",
            )
        )

    # DT_MAX_DIVISOR (used to compute max size from interval length): lower it if steps
    # sit at dt_max with few iterations, raise it if attempts fail at dt_max.
    div = ts["dt_max_divisor"]
    capped = [a for a in attempts if a.ok and a.at_dt_max and not a.first]
    failed_at_max = sum(1 for a in attempts if not a.ok and a.at_dt_max)
    easy = [a for a in capped if a.newton <= target / 2]
    if failed_at_max:
        out.append(
            Suggestion(
                "DT_MAX_DIVISOR",
                div,
                2 * div,
                f"{failed_at_max} attempts failed at dt_max",
            )
        )
    elif capped and len(easy) > len(capped) / 2:
        out.append(
            Suggestion(
                "DT_MAX_DIVISOR",
                div,
                max(div / 2, 1.0),
                f"{len(easy)} of {len(capped)} steps at dt_max took <= "
                f"{target / 2:g} iterations",
            )
        )
    else:
        out.append(
            Suggestion(
                "DT_MAX_DIVISOR",
                div,
                div,
                f"{len(capped)} steps at dt_max, mostly near the target",
            )
        )

    warnings = []
    min_dt = min((a.dt for a in attempts if a.ok), default=math.inf)
    if min_dt < 10 * ts["dt_min"]:
        warnings.append(
            f"smallest accepted dt {min_dt:.3g} s is within 10x of "
            f"DT_MIN = {ts['dt_min']:g} s"
        )
    longest = max_consecutive_failures(attempts)
    if longest >= ts["max_attempts"] - 2:
        warnings.append(
            f"{longest} failures in a row, MAX_ATTEMPTS = {ts['max_attempts']}"
        )
    return out, warnings


def report(run_dir: Path) -> list[str]:
    attempts, ts, schedule, is_well_event = load(run_dir)
    newton = sum(a.newton for a in attempts)
    wasted = sum(a.newton for a in attempts if not a.ok)
    end = max((a.start + a.dt for a in attempts if a.ok), default=schedule[0])
    lines = [
        f"{run_dir}: {len(attempts)} attempts, "
        f"{sum(not a.ok for a in attempts)} failed, {newton} Newton iterations "
        f"({wasted / max(newton, 1):.0%} in failed attempts), reached t = {end:.4g} s "
        f"of {schedule[-1]:.4g} s",
        "",
        *interval_table(attempts, schedule),
        "",
    ]
    suggestions, warnings = suggest(attempts, ts, schedule, is_well_event)
    for s in suggestions:
        lines.append(f"# {s.reason}")
        changed = "" if s.suggested == s.current else f"  # was {s.current:g}"
        lines.append(f"{s.name} = {s.suggested:.3g}{changed}")
    lines += [f"WARNING: {w}" for w in warnings]
    return lines


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("run_dir", type=Path, help="run output folder")
    print("\n".join(report(parser.parse_args(argv).run_dir)))


if __name__ == "__main__":
    main()
