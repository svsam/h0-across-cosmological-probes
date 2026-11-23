#!/usr/bin/env python3
"""Run matched ΛCDM and axion-like EDE CosmoSIS comparisons."""

import argparse
import csv
import fcntl
from io import StringIO
import json
from math import gcd, log10
import os
from pathlib import Path
import subprocess
import sys
from time import time_ns

import hubble_analysis as base

os.environ.setdefault("OMP_NUM_THREADS", "1")
import camb
import numpy as np
from matplotlib import pyplot as plt


PROBES = {
    "des-y3": ("continuous_des_y3_bao", "des_y3_bao"),
    "desi": ("continuous_desi_dr2_bao", "desi_bao"),
    "pantheon": ("continuous_pantheon", "pantheon"),
    "planck-lite": ("continuous_planck_lite", "planck"),
    "planck-compressed": ("continuous_planck_compressed", "planck_compressed"),
    "planck-full": ("continuous_planck_lite", "planck2018"),
}
DEFAULT_PROBES = ("des-y3", "desi", "pantheon", "planck-lite")
LABELS = {
    "des-y3": "DES-Y3 BAO", "desi": "DESI DR2 BAO", "pantheon": "Pantheon+SH0ES",
    "planck-lite": "Planck Lite", "planck-compressed": "Planck compressed",
    "planck-full": "Planck 2018 TTTEEE + lowT + lowE",
}
COSMO = "cosmological_parameters"
CAMB_WRAPPER = base.ROOT / "boltzmann/camb/camb_interface.py"
PLANCK_LITE = base.ROOT / "likelihood/planck_py"
PLANCK_FILES = (
    "hi_l/plik/plik_rd12_HM_v22b_TTTEEE.clik",
    "low_l/commander/commander_dx12_v3_2_29.clik",
    "low_l/simall/simall_100x143_offlike5_EE_Aplanck_B.clik",
)


def configure(probe, model, args, directory):
    template, likelihood = PROBES[probe]
    cfg = base._read_config(base.CONFIGS / f"{template}.ini", preserve_case=True)
    values = base._read_config(base.CONFIGS / f"{template}_values.ini", preserve_case=True)
    cp = values[COSMO]
    cp.update(h0="0.45 0.674 1.10", omega_m="0.20 0.31346 0.40",
              w="-1.0", wa="0.0", omega_k="-0.01 0.0 0.01" if args.curved else "0.0")
    cp.pop("omega_b", None)
    cp["ombh2"] = "0.018 0.0224 0.027" if probe.startswith("planck-") else str(args.ombh2)
    if probe == "pantheon" and model != "scan":
        cp["h0"] = "0.45 0.7336 1.10"
    cp["f_ede"] = "0.0" if model == "baseline" else "0.0 0.05 0.15"
    if probe.startswith("planck-") and model == "ede":
        # Start near the acoustic-scale degeneracy without changing the priors.
        cp.update(h0="0.45 0.687 1.10", omega_m="0.20 0.302 0.40", f_ede="0.0 0.02 0.15")
    cp["log10_zc"] = str(log10(args.zc))
    cp["theta_i"] = str(args.theta_i)
    if model == "ede" and args.free_shape:
        cp["log10_zc"] = f"{log10(args.zc_range[0])} {log10(args.zc)} {log10(args.zc_range[1])}"
        cp["theta_i"] = f"{args.theta_range[0]} {args.theta_i} {args.theta_range[1]}"

    if probe == "pantheon":
        cfg.remove_section("curved_astropy_background")
        cfg["camb"] = {"mode": "thermal", "do_reionization": "F",
                       "zmax_background": "3.0", "nz_background": "501", "use_ppf_w": "T"}
    cfg["camb"]["file"] = str(base.HERE / "scripts/modules/camb_ede.py")
    cfg["camb"]["AccuracyBoost"] = str(args.accuracy)
    if model != "baseline":
        if args.fluid and args.exponent != "inf":
            cfg["camb"]["ede_model"] = f"fluid-n{args.exponent}"
        elif args.exponent != "3":
            cfg["camb"]["ede_model"] = f"n{args.exponent}"
    if cfg["camb"]["mode"] == "cmb":
        if args.cmb_nz is not None:
            cfg["camb"]["nz"] = str(args.cmb_nz)
        if args.ell_accuracy != 1.0:
            cfg["camb"]["lAccuracyBoost"] = str(args.ell_accuracy)
        if args.ell_sampling != 1.0:
            cfg["camb"]["lSampleBoost"] = str(args.ell_sampling)
    # CAMB 1.6.5 get_BAO reinitializes the already initialized scalar field.
    # These likelihoods consume r_drag and distances from the first calculation.
    cfg["camb"]["do_bao"] = "F"
    module_name = cfg["pipeline"]["modules"].split()[-1]
    if probe == "planck-full":
        module_name = "planck2018"
    cfg["pipeline"]["modules"] = f"consistency camb {module_name}"
    cfg["pipeline"]["likelihoods"] = likelihood
    cfg["pipeline"]["extra_output"] = (
        f"distances/rs_zdrag distances/thetastar likelihoods/{likelihood}_like"
    )
    if probe == "planck-full":
        if args.planck_data is None:
            raise ValueError("--planck-data must point to the Planck 2018 plc_3.0 data directory")
        paths = [args.planck_data.resolve() / name for name in PLANCK_FILES]
        module = base.ROOT / "likelihood/planck2018/planck_interface.so"
        for path in [module, *paths]:
            if not path.exists():
                raise FileNotFoundError(path)
        cfg.remove_section("planck_lite")
        cfg["planck2018"] = {"file": str(module)}
        for index, path in enumerate(paths, 1):
            cfg["planck2018"][f"data_{index}"] = str(path)
        nuisance = base._read_config(args.planck_nuisance_values.resolve(), preserve_case=True)
        values["planck"] = dict(nuisance["planck"])
        cfg["pipeline"]["priors"] = str(args.planck_nuisance_priors.resolve())

    directory.mkdir(parents=True, exist_ok=True)
    cfg.remove_section("test")
    cfg["runtime"].update(root=str(base.ROOT), verbosity="quiet")
    cfg["emcee"].update(walkers=str(args.walkers), random_start="F")
    cfg["output"]["filename"] = str(directory / "chain.txt")
    cfg["pipeline"]["values"] = str(directory / "values.ini")
    if args.action == "fit" and args.walkers < 2 * len(sampled_parameters(values)):
        raise ValueError(f"{probe} {model} requires at least twice as many walkers as sampled parameters")
    ini = directory / "pipeline.ini"
    write_configs(((directory / "values.ini", values), (ini, cfg)),
                  preserve=(directory / "chain.txt").exists())
    return ini


def write_configs(configs, *, preserve):
    rendered = {}
    for path, config in configs:
        stream = StringIO()
        config.write(stream)
        rendered[path] = stream.getvalue()
    if preserve:
        for path, content in rendered.items():
            if not path.exists() or path.read_text() != content:
                raise RuntimeError(f"Configuration changed for {path}. Choose a new --run-dir.")
    else:
        for path, content in rendered.items():
            path.write_text(content)


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sampled_parameters(values):
    return [f"{section.lower()}--{name.lower()}" for section in values.sections()
            for name, val in values.items(section) if len(val.split()) == 3]


def scan(args, probes):
    from cosmosis.runtime.pipeline import LikelihoodPipeline

    os.chdir(base.ROOT)
    rows = []
    for probe in probes:
        ini = configure(probe, "scan", args, args.run_dir / "scan" / probe)
        pipeline = LikelihoodPipeline(str(ini))
        try:
            start = pipeline.start_vector()
            index = next(i for i, param in enumerate(pipeline.varied_params) if param.name == "f_ede")
            for fraction in args.fractions:
                start[index] = fraction
                like, extra = pipeline.likelihood(start)
                rd, theta, _ = extra
                if not np.all(np.isfinite([like, rd, theta])):
                    raise RuntimeError(f"{probe}: invalid result at f_ede={fraction}")
                rows.append({"probe": probe, "f_ede": fraction, "rd_mpc": rd,
                             "100theta_star": theta, "minus_2_loglike": -2 * like})
        finally:
            pipeline.cleanup()
    write_csv(args.run_dir / "scan.csv", rows)
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.7), layout="constrained")
    for axis, field, label in zip(axes, ("rd_mpc", "100theta_star"),
                                  (r"Drag sound horizon $r_d$ (Mpc)", r"CMB acoustic scale $100\theta_*$")):
        points = sorted((r["f_ede"], r[field]) for r in rows if r["probe"] == probes[0])
        axis.plot(*zip(*points), color="#246290", marker="o")
        axis.set(xlabel=r"Peak EDE fraction $f_{\rm EDE}$", ylabel=label)
        axis.grid(alpha=0.2)
    fig.suptitle("CAMB predictions at fixed cosmological parameters", fontsize=13)
    fig.savefig(args.run_dir / "scan.png", dpi=160)
    plt.close(fig)
    print(f"Wrote {args.run_dir / 'scan.csv'}")


def run_directory(args, probe, model):
    geometry = "curved" if args.curved else "flat"
    calibration = f"ombh2-{args.ombh2}" if not probe.startswith("planck-") else "ombh2-sampled"
    shape = "free-shape" if model == "ede" and args.free_shape else "fixed-shape"
    model_directory = f"ede-n{args.exponent}" if model == "ede" and args.exponent != "3" else model
    return args.run_dir / geometry / calibration / probe / shape / model_directory


def fingerprint(ini, probe, args):
    paths = [CAMB_WRAPPER, Path(camb.baseconfig.camblib._name)]
    if probe == "planck-lite":
        paths.append(PLANCK_LITE / "planck_lite_py.py")
        paths.extend(sorted((PLANCK_LITE / "data/2018").glob("*")))
        paths.extend(sorted((PLANCK_LITE / "data/2018_low_ell").glob("*")))
    if probe == "planck-full":
        for name in PLANCK_FILES:
            path = args.planck_data.resolve() / name
            paths.extend(sorted(p for p in path.rglob("*") if p.is_file()) if path.is_dir() else [path])
    return {"pipeline_sha256": base._source_fingerprint(ini, None), "camb_version": camb.__version__,
            "files": {str(p): base._file_hash(p) for p in paths if p.is_file()}}


def fit(args, probe, model):
    directory = run_directory(args, probe, model)
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / "fit.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError(f"A fit is already running in {directory}") from error
        fit_chain(args, probe, model, directory)


def fit_chain(args, probe, model, directory):
    ini = configure(probe, model, args, directory)
    chain_path = directory / "chain.txt"
    stamp = directory / "inputs.json"
    current = fingerprint(ini, probe, args)
    existing_steps = 0
    if chain_path.exists():
        if not stamp.exists() or json.loads(stamp.read_text()) != current:
            raise RuntimeError(f"Inputs changed for {chain_path}. Choose a new --run-dir.")
        with chain_path.open() as stream:
            has_samples = any(line.strip() and not line.startswith("#") for line in stream)
        if has_samples:
            base.validate_chain_settings(chain_path, ini)
            existing_steps = len(base.read_chain(chain_path)[1])
        else:
            # CosmoSIS emcee cannot resume an interrupted run with just a header.
            chain_path.rename(directory / f"chain-empty-{time_ns()}.txt")
    else:
        stamp.write_text(json.dumps(current, indent=2) + "\n")

    if existing_steps < args.steps:
        command = [sys.executable, str(base.HERE / "scripts/runtime/run_cosmosis_fork.py"), str(ini)]
        if args.workers > 1:
            command += ["--smp", str(args.workers)]
        command += ["-p", f"emcee.samples={args.steps}", f"emcee.nsteps={gcd(args.steps - existing_steps, 20)}"]
        env = {**os.environ, "PWD": str(base.ROOT), "OMP_NUM_THREADS": "1",
               "OPENBLAS_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"}
        with (directory / "run.log").open("a") as log:
            completed = subprocess.run(command, cwd=base.ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
        if completed.returncode:
            raise RuntimeError(f"CosmoSIS exited with code {completed.returncode}. See {directory / 'run.log'}.")

    header, chain = base.read_chain(chain_path)
    header = [name.lower() for name in header]
    if len(chain) < args.steps:
        raise RuntimeError(f"Expected at least {args.steps} steps per walker in {chain_path}")
    _, _, blocks = base._chain_preamble(chain_path)
    values = base._read_config(blocks["VALUES"])
    varied = sampled_parameters(values)
    required = (*varied, "post", "distances--rs_zdrag", "distances--thetastar",
                f"likelihoods--{PROBES[probe][1]}_like")
    indices = [header.index(name) for name in required]
    if not np.isfinite(chain[:, :, indices]).all():
        raise RuntimeError(f"Non-finite samples in {chain_path}. Check the run log and walker initialization.")
    with np.errstate(divide="ignore", invalid="ignore"):
        audit = base.convergence_record(chain, [header.index(name) for name in varied])
    for key in ("tau", "steps_per_tau", "effective_sample_size"):
        if audit[key] is not None:
            audit[key] = [value if np.isfinite(value) else None for value in audit[key]]
    (directory / "convergence.json").write_text(json.dumps(
        dict(audit, steps_per_walker=len(chain), sampled_parameters=varied), indent=2, allow_nan=False) + "\n")
    print(f"{probe} {model}: {len(chain)} steps/walker, converged={audit['converged']}", flush=True)


def summarize(args, probes):
    rows, pairs = [], []
    for probe in probes:
        by_model = {}
        for model in ("baseline", "ede"):
            directory = run_directory(args, probe, model)
            header, chain = base.read_chain(directory / "chain.txt")
            header = [name.lower() for name in header]
            audit = json.loads((directory / "convergence.json").read_text())
            if audit["steps_per_walker"] != len(chain):
                raise RuntimeError(f"Convergence audit is stale for {directory}")
            posterior = chain[int(0.3 * len(chain)):].reshape(-1, len(header))
            row = {"probe": probe, "model": model, "steps_per_walker": len(chain),
                   "converged": audit["converged"]}
            for label, key, scale in (
                ("h0", COSMO + "--h0", 100), ("rd_mpc", "distances--rs_zdrag", 1),
                ("f_ede", COSMO + "--f_ede", 1),
            ):
                draws = scale * posterior[:, header.index(key)] if key in header else np.zeros(len(posterior))
                for suffix, number in zip(("p16", "median", "p84"), np.quantile(draws, (0.16, 0.5, 0.84))):
                    row[f"{label}_{suffix}"] = number
            row["min_sampled_minus_2_loglike"] = -2 * np.max(
                posterior[:, header.index(f"likelihoods--{PROBES[probe][1]}_like")])
            rows.append(row)
            by_model[model] = row
        baseline, ede = by_model["baseline"], by_model["ede"]
        pairs.append({"probe": probe, "both_converged": baseline["converged"] and ede["converged"],
                      "delta_h0_median": ede["h0_median"] - baseline["h0_median"],
                      "delta_rd_mpc_median": ede["rd_mpc_median"] - baseline["rd_mpc_median"],
                      "delta_min_sampled_minus_2_loglike": (
                          ede["min_sampled_minus_2_loglike"] - baseline["min_sampled_minus_2_loglike"])})
    geometry = "curved" if args.curved else "flat"
    shape = "free-shape" if args.free_shape else "fixed-shape"
    report = args.run_dir / f"{geometry}-{shape}-ombh2-{args.ombh2}"
    report.mkdir(parents=True, exist_ok=True)
    write_csv(report / "posteriors.csv", rows)
    write_csv(report / "shifts.csv", pairs)
    plot_posteriors(report, probes, rows)
    print(f"Wrote {report / 'posteriors.csv'} and {report / 'shifts.csv'}")


def plot_posteriors(report, probes, rows):
    fig, axes = plt.subplots(1, 2, figsize=(9, max(3.0, 0.62 * len(probes) + 1.25)),
                             sharey=True, layout="constrained")
    for axis, key, label in zip(axes, ("h0", "rd_mpc"),
                                (r"$H_0$ (km s$^{-1}$ Mpc$^{-1}$)", r"$r_d$ (Mpc)")):
        for model, offset, color, model_label in (
            ("baseline", -0.15, "#246290", r"$\Lambda$CDM"),
            ("ede", 0.15, "#A65331", r"$\Lambda$CDM + EDE"),
        ):
            selected = [r for r in rows if r["model"] == model]
            med = np.array([r[f"{key}_median"] for r in selected])
            bounds = ([r[f"{key}_p16"] for r in selected], [r[f"{key}_p84"] for r in selected])
            axis.errorbar(med, np.arange(len(probes)) + offset,
                          xerr=(med - bounds[0], bounds[1] - med), fmt="o",
                          color=color, capsize=3, label=model_label)
        axis.set_xlabel(label)
        axis.grid(axis="x", alpha=0.2)
    axes[0].set_yticks(range(len(probes)), [LABELS[probe] for probe in probes])
    axes[0].invert_yaxis()
    axes[1].legend()
    title = "Posterior medians and central 68% intervals"
    if any(not row["converged"] for row in rows):
        title += " · includes unconverged chains"
    fig.suptitle(title)
    fig.savefig(report / "h0_rd.png", dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("scan", "fit", "summarize"))
    parser.add_argument("--probe", action="append", choices=PROBES)
    parser.add_argument("--run-dir", type=Path, default=base.HERE / ".run-data/ede")
    parser.add_argument("--model", choices=("both", "baseline", "ede"), default="both")
    parser.add_argument("--exponent", choices=("2", "3", "inf"), default="3",
                        help="EDE potential exponent or its stiff-fluid limit")
    parser.add_argument("--fluid", action="store_true", help="use CAMB's effective fluid for finite exponents")
    parser.add_argument("--curved", action="store_true", help="sample spatial curvature in both models")
    parser.add_argument("--free-shape", action="store_true", help="also sample log10(zc) and theta_i in the EDE model")
    parser.add_argument("--zc", type=float, default=3500, help="fixed or initial redshift of peak EDE")
    parser.add_argument("--theta-i", type=float, default=2.8, help="fixed or initial field angle in radians")
    parser.add_argument("--zc-range", type=float, nargs=2, default=(2000, 6300), help="bounds when sampling log10(zc)")
    parser.add_argument("--theta-range", type=float, nargs=2, default=(0.2, 3.1), help="bounds when sampling theta_i")
    parser.add_argument("--ombh2", type=float, default=0.0224, help="fixed physical baryon density outside Planck")
    parser.add_argument("--accuracy", type=float, default=1.1, help="CAMB AccuracyBoost")
    parser.add_argument("--ell-accuracy", type=float, default=1.0, help="CAMB lAccuracyBoost for CMB spectra")
    parser.add_argument("--ell-sampling", type=float, default=1.0, help="CAMB lSampleBoost for CMB spectra")
    parser.add_argument("--cmb-nz", type=int, help="CAMB matter-transfer redshift grid size in CMB mode")
    parser.add_argument("--planck-data", type=Path, help="official Planck 2018 plc_3.0 likelihood data directory")
    parser.add_argument("--planck-nuisance-values", type=Path, help="values INI with full Plik [planck] parameters")
    parser.add_argument("--planck-nuisance-priors", type=Path, help="priors INI for the supplied Full Planck values")
    parser.add_argument("--fractions", type=float, nargs="+", default=(0, 0.02, 0.05, 0.10))
    parser.add_argument("--steps", type=int, help="target steps per walker for a new or resumed fit")
    parser.add_argument("--walkers", type=int, default=64)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    args.run_dir = args.run_dir.resolve()
    probes = list(dict.fromkeys(args.probe or DEFAULT_PROBES))
    if args.action != "summarize" and "planck-full" in probes and not all(
        (args.planck_data, args.planck_nuisance_values, args.planck_nuisance_priors)
    ):
        parser.error("planck-full requires --planck-data, --planck-nuisance-values and --planck-nuisance-priors")
    boosts = (args.accuracy, args.ell_accuracy, args.ell_sampling)
    if any(not np.isfinite(boost) or boost <= 0 for boost in boosts) or not 0 < args.ombh2 < 0.04:
        parser.error("CAMB accuracy boosts must be positive and --ombh2 must be between 0 and 0.04")
    if args.cmb_nz is not None and args.cmb_nz < 1:
        parser.error("--cmb-nz must be positive")
    if not (0 < args.zc_range[0] < args.zc < args.zc_range[1] < 1e7 - 1
            and 0 < args.theta_range[0] < args.theta_i < args.theta_range[1] < np.pi):
        parser.error("EDE shape starts must be inside their ranges with 0 < zc < 1e7 - 1 and 0 < theta_i < pi")
    if args.action == "scan" and any(not 0 <= f <= 0.15 for f in args.fractions):
        parser.error("--fractions must lie between 0 and 0.15")
    if args.free_shape and args.exponent == "inf":
        parser.error("the stiff-fluid limit has no field angle to sample")
    if args.action == "fit" and (not args.steps or args.steps < 4 or args.workers < 1 or args.walkers < 4):
        parser.error("fit requires --steps >= 4, --workers >= 1 and --walkers >= 4")
    if args.action == "scan":
        scan(args, probes)
    elif args.action == "fit":
        for probe in probes:
            for model in ("baseline", "ede") if args.model == "both" else (args.model,):
                fit(args, probe, model)
    else:
        summarize(args, probes)


if __name__ == "__main__":
    main()
