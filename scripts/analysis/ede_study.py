#!/usr/bin/env python3
"""Run and report the four-model EDE convergence study."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import fcntl
from itertools import islice
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from time import sleep

import ede_analysis as analysis
import hubble_analysis as base
import numpy as np
from emcee.autocorr import integrated_time


BASELINE = "lcdm"
MODELS = {
    BASELINE: ("baseline", "3", "ΛCDM", r"$\Lambda$CDM"),
    "n2": ("ede", "2", "EDE n=2", r"$\Lambda$CDM + EDE ($n=2$)"),
    "n3": ("ede", "3", "EDE n=3", r"$\Lambda$CDM + EDE ($n=3$)"),
    "ninf": ("ede", "inf", "EDE n=∞ (stiff fluid)", r"$\Lambda$CDM + EDE ($n\to\infty$)"),
}
DEFAULT_PROBES = ("planck-lite", "des-y3", "desi", "pantheon")
PROBES = (*DEFAULT_PROBES, "planck-compressed")
BURN = 0.30
MIN_LENGTH_OVER_TAU = 50
MIN_ESS = 1000
MAX_TAU_CHANGE = 0.20
PARAMETERS = {
    "h0": (analysis.COSMO + "--h0", 100, r"$H_0$ [km s$^{-1}$ Mpc$^{-1}$]"),
    "omega_m": (analysis.COSMO + "--omega_m", 1, r"$\Omega_m$"),
    "rd_mpc": ("distances--rs_zdrag", 1, r"$r_d$ [Mpc]"),
    "f_ede": (analysis.COSMO + "--f_ede", 1, r"$f_{\rm EDE}$"),
}


def fit_run_dir(args, probe):
    if probe == "planck-lite" and args.planck_nz != 150:
        return args.run_dir / f"planck-nz{args.planck_nz}"
    return args.run_dir


def job_directory(args, probe, variant):
    model, exponent, _, _ = MODELS[variant]
    settings = argparse.Namespace(curved=False, ombh2=0.0224, free_shape=False,
                                  exponent=exponent, run_dir=fit_run_dir(args, probe))
    return analysis.run_directory(settings, probe, model)


def atomic_json(path, record):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def audit_chain(directory, previous):
    path = directory / "chain.txt"
    header, chain = base.read_chain(path)
    header = [name.lower() for name in header]
    _, _, blocks = base._chain_preamble(path)
    varied = analysis.sampled_parameters(base._read_config(blocks["VALUES"]))
    monitored = [*varied, "distances--rs_zdrag"]
    draws = chain[int(BURN * len(chain)):, :, [header.index(name) for name in monitored]]
    if not np.isfinite(draws).all():
        raise RuntimeError(f"Non-finite samples in {path}")
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = np.asarray(integrated_time(draws, tol=0, quiet=True), dtype=float)
        ratios = len(draws) / tau
        ess = draws.shape[1] * ratios
    usable = bool(np.all(np.isfinite(tau) & (tau > 0)))
    stable = False
    if usable and previous and previous["steps_per_walker"] < len(chain):
        prior_tau = np.array([previous["tau"][name] or np.nan for name in monitored])
        stable = bool(np.all(np.abs(tau - prior_tau) / tau <= MAX_TAU_CHANGE))
    ratios_ok = usable and min(ratios) >= MIN_LENGTH_OVER_TAU and min(ess) >= MIN_ESS
    return {
        "steps_per_walker": len(chain), "walkers": int(chain.shape[1]),
        "post_burn_steps": len(draws), "burn_fraction": BURN,
        "tau": {name: float(value) if np.isfinite(value) and value > 0 else None
                for name, value in zip(monitored, tau)},
        "min_steps_per_tau": float(min(ratios)) if usable else None,
        "min_ess": float(min(ess)) if usable else None,
        "previous_check_steps": previous["steps_per_walker"] if previous else None,
        "tau_stable": stable, "converged": bool(ratios_ok and stable),
    }


def next_target(record, max_steps, first_steps):
    if not record:
        return min(first_steps, max_steps)
    current = record["steps_per_walker"]
    if record["converged"] or current >= max_steps:
        return None
    times = list(record["tau"].values())
    floor = 1.3 * current
    if None not in times:
        required = max(MIN_LENGTH_OVER_TAU, MIN_ESS / record["walkers"]) * max(times) / (1 - BURN)
        floor = max(floor, min(2 * current, 1.15 * required))
    return min(max_steps, 20 * math.ceil(floor / 20))


def advance(args, probe, variant):
    directory = job_directory(args, probe, variant)
    record_path = directory / "study_convergence.json"
    previous = json.loads(record_path.read_text()) if record_path.exists() else None
    # A short first pass makes sure all four models reach the likelihoods
    # before spending most of the compute budget extending any one chain.
    initial = min(args.first_steps, 40) if probe == "planck-lite" else args.first_steps
    target = next_target(previous, args.max_steps, initial)
    if target is None:
        return previous
    model, exponent, _, _ = MODELS[variant]
    command = [
        sys.executable, str(Path(analysis.__file__)), "fit", "--probe", probe, "--model", model,
        "--exponent", exponent, "--fluid", "--run-dir", str(fit_run_dir(args, probe)), "--steps", str(target),
        "--walkers", str(args.planck_walkers if probe == "planck-lite" else args.walkers),
        "--workers", str(args.workers),
        "--accuracy", str(args.accuracy), "--ell-accuracy", str(args.ell_accuracy),
        "--ell-sampling", str(args.ell_sampling),
    ]
    if probe == "planck-lite" and args.planck_nz != 150:
        command += ["--cmb-nz", str(args.planck_nz)]
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / "fit.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
    print(f"{probe} {variant}: target {target} steps per walker", flush=True)
    with (directory / "study.log").open("a") as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
    if result.returncode:
        raise RuntimeError(f"{probe} {variant} failed. See {directory / 'study.log'}.")
    record = audit_chain(directory, previous)
    atomic_json(record_path, record)
    failure_path = directory / "study_failure.json"
    if failure_path.exists():
        failure_path.unlink()
    history_path = directory / "study_history.jsonl"
    with history_path.open("a") as history:
        history.write(json.dumps(record, allow_nan=False) + "\n")
    print(f"{probe} {variant}: {record['steps_per_walker']} steps, "
          f"min N/τ={record['min_steps_per_tau']}, min ESS={record['min_ess']}, "
          f"converged={record['converged']}", flush=True)
    return record


def checked_draws(directory, record):
    """Read exactly the audited prefix, even if a later check is in progress."""
    path = directory / "chain.txt"
    header, metadata, _ = base._chain_preamble(path)
    walkers = int(metadata["walkers"])
    steps = record["steps_per_walker"]
    with path.open() as stream:
        numeric_rows = (line for line in stream if line.strip() and not line.startswith("#"))
        samples = np.loadtxt(islice(numeric_rows, steps * walkers), ndmin=2)
    posterior = samples.reshape(steps, walkers, len(header))[int(BURN * steps):].reshape(-1, len(header))
    header = [name.lower() for name in header]
    return {name: (posterior[:, header.index(column)] * factor
                   if column in header else np.zeros(len(posterior)))
            for name, (column, factor, _) in PARAMETERS.items()}


def reports(args, jobs):
    scripts_root = str(Path(__file__).resolve().parents[1])
    if scripts_root not in sys.path:
        sys.path.insert(0, scripts_root)
    from plotting.ede_study_plot import plot_corners

    records, draws = {}, {}
    rows = []
    for probe, variant in jobs:
        directory = job_directory(args, probe, variant)
        path = directory / "study_convergence.json"
        record = json.loads(path.read_text()) if path.exists() else {}
        failed = (directory / "study_failure.json").exists()
        records[probe, variant] = record
        row = {"dataset": analysis.LABELS[probe], "model": MODELS[variant][2],
               "steps_per_walker": record.get("steps_per_walker"),
               "min_steps_per_tau": record.get("min_steps_per_tau"),
               "min_ess": record.get("min_ess"), "tau_stable": record.get("tau_stable"),
               "converged": record.get("converged", False), "failed": failed}
        if record:
            draws[probe, variant] = checked_draws(directory, record)
        for name in PARAMETERS:
            values = draws.get((probe, variant), {}).get(name)
            quantiles = [None] * 3 if values is None else np.quantile(values, (0.16, 0.5, 0.84))
            for suffix, value in zip(("p16", "median", "p84"), quantiles):
                row[f"{name}_{suffix}"] = value
        for name in ("h0", "omega_m", "rd_mpc"):
            control = draws.get((probe, BASELINE), {}).get(name)
            median = row[f"{name}_median"]
            row[f"delta_{name}"] = median - np.median(control) if control is not None and median is not None else None
        rows.append(row)
    args.output.mkdir(parents=True, exist_ok=True)
    analysis.write_csv(args.output / "posteriors.csv", rows)
    write_table(args.output / "posteriors.md", rows)
    if draws:
        plot_corners(args.output, draws, records)
    print(f"Saved {sum(bool(record.get('converged')) for record in records.values())}/{len(jobs)} "
          f"converged fits to {args.output}", flush=True)


def write_table(path, rows):
    def interval(row, name, digits):
        center = row[f"{name}_median"]
        if center is None:
            return "—"
        return (f"{center:.{digits}f} "
                f"[{row[f'{name}_p16']:.{digits}f}, {row[f'{name}_p84']:.{digits}f}]")

    lines = ["# ΛCDM and EDE exponent comparison", "",
             "Values are medians with central 68% intervals. Shifts are relative to the same probe’s ΛCDM fit.",
             "Any row marked provisional represents an unconverged checkpoint. Missing rows are awaiting a checkpoint.",
             "", "| Dataset | Model | H₀ (km/s/Mpc) | Ωₘ | r_d (Mpc) | Peak EDE fraction | ΔH₀ | ΔΩₘ | Δr_d (Mpc) | Status |",
             "|---|---|---:|---:|---:|---:|---:|---:|---:|---|"]
    for row in rows:
        effects = [f"{row[f'delta_{name}']:+.{digits}f}" if row[f"delta_{name}"] is not None else "—"
                   for name, digits in (("h0", 2), ("omega_m", 3), ("rd_mpc", 2))]
        status = "Converged" if row["converged"] else "Provisional" if row["steps_per_walker"] else "Pending"
        if row["failed"]:
            status = "Fit failed"
        if row["steps_per_walker"]:
            status += f" ({row['steps_per_walker']} steps/walker)"
        cells = [row["dataset"], row["model"], interval(row, "h0", 2), interval(row, "omega_m", 3),
                 interval(row, "rd_mpc", 2), interval(row, "f_ede", 3), *effects, status]
        lines.append("| " + " | ".join(cells) + " |")
    path.write_text("\n".join(lines) + "\n")


def watch(args, jobs):
    paths = [job_directory(args, *job) / "study_convergence.json" for job in jobs]
    error_paths = [path.with_name("study_failure.json") for path in paths]
    stamps = None
    while True:
        records = [json.loads(path.read_text()) if path.exists() else {} for path in paths]
        current = tuple(path.stat().st_mtime_ns if path.exists() else None for path in (*paths, *error_paths))
        if current != stamps:
            reports(args, jobs)
            stamps = current
        if all(record.get("converged") for record in records):
            return
        if all(record.get("converged") or record.get("steps_per_walker", 0) >= args.max_steps
               or error_path.exists() for record, error_path in zip(records, error_paths)):
            raise SystemExit("Some fits failed or reached the step budget before convergence.")
        sleep(30)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=base.HERE / ".run-data/ede/exponent-fluid-study")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--probe", choices=PROBES, action="append")
    report_mode = parser.add_mutually_exclusive_group()
    report_mode.add_argument("--report-only", action="store_true")
    report_mode.add_argument("--watch", action="store_true", help="refresh the combined report as fits are audited")
    parser.add_argument("--first-steps", type=int, default=100)
    parser.add_argument("--max-steps", type=int, default=12000)
    parser.add_argument("--walkers", type=int, default=24)
    parser.add_argument("--planck-walkers", type=int, default=16)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--accuracy", type=float, default=1.1)
    parser.add_argument("--ell-accuracy", type=float, default=1.0)
    parser.add_argument("--ell-sampling", type=float, default=1.0)
    parser.add_argument("--planck-nz", type=int, default=25,
                        help="CAMB transfer redshift grid for Planck Lite (150 reproduces the pilot setting)")
    args = parser.parse_args()
    args.run_dir = args.run_dir.resolve()
    args.output = args.output or args.run_dir / "report"
    if min(args.first_steps, args.max_steps) < 4 or min(args.jobs, args.workers, args.planck_nz) < 1:
        parser.error("step budgets must be at least four and worker counts must be positive")
    probes = tuple(dict.fromkeys(args.probe or DEFAULT_PROBES))
    jobs = [(probe, variant) for probe in probes for variant in MODELS]
    if args.watch:
        watch(args, jobs)
        return
    if args.report_only:
        reports(args, jobs)
        return

    pending = jobs.copy()
    failures = {}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        while pending:
            futures = {pool.submit(advance, args, *job): job for job in pending}
            pending = []
            try:
                for future in as_completed(futures):
                    job = futures[future]
                    try:
                        record = future.result()
                    except (RuntimeError, ValueError) as error:
                        failures["/".join(job)] = str(error)
                        directory = job_directory(args, *job)
                        failed = directory / "study_failure.json"
                        atomic_json(failed, {"error": str(error)})
                        print(error, file=sys.stderr, flush=True)
                        continue
                    if next_target(record, args.max_steps, args.first_steps) is not None:
                        pending.append(job)
            except KeyboardInterrupt:
                for future in futures:
                    future.cancel()
                raise
            reports(args, jobs)
    if failures:
        raise SystemExit(json.dumps(failures, indent=2))
    if any(not json.loads((job_directory(args, *job) / "study_convergence.json").read_text())["converged"]
           for job in jobs):
        raise SystemExit("Some fits reached the step budget before convergence.")


if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    main()
