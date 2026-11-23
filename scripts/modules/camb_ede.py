"""Opt-in axion-like early dark energy for the CosmoSIS CAMB interface."""

from importlib.util import module_from_spec, spec_from_file_location
from math import isfinite, pi, sin, sqrt
from pathlib import Path

from cosmosis.datablock import names, option_section


_path = Path(__file__).resolve().parents[3] / "boltzmann/camb/camb_interface.py"
_spec = spec_from_file_location("_camb_interface_for_ede", _path)
_interface = module_from_spec(_spec)
_spec.loader.exec_module(_interface)
_standard_dark_energy = _interface.extract_dark_energy_params
_save_matter_power = _interface.save_matter_power


def setup(options):
    config, more_config = _interface.setup(options)
    model = options.get_string(option_section, "ede_model", default="n3")
    if model not in ("n2", "n3", "ninf", "fluid-n2", "fluid-n3"):
        raise ValueError("Unknown EDE model. Use n2, n3, ninf, fluid-n2, or fluid-n3.")
    more_config["ede_model"] = model
    return config, more_config


def effective_fluid(block, fraction, peak_redshift, model):
    """Convert peak EDE fraction and redshift to CAMB's transition inputs."""
    section = names.cosmological_parameters
    if block.get_double(section, "mnu", default=0.0) != 0.0:
        raise ValueError("The effective-fluid peak conversion assumes massless neutrinos")
    h = block[section, "h0"]
    matter = block[section, "omega_m"]
    curvature = block[section, "omega_k"]
    temperature = block.get_double(section, "tcmb", default=2.7255)
    neff = block.get_double(section, "nnu", default=3.046)
    radiation = 2.47298e-5 * (temperature / 2.7255) ** 4 / h ** 2
    radiation *= 1 + (7 / 8) * (4 / 11) ** (4 / 3) * neff
    vacuum = 1 - matter - curvature - radiation

    def background(a):
        return radiation / a ** 4 + matter / a ** 3 + curvature / a ** 2 + vacuum

    peak_a = 1 / (1 + peak_redshift)
    peak_background = background(peak_a)
    slope = (4 * radiation / peak_a ** 4 + 3 * matter / peak_a ** 3
             + 2 * curvature / peak_a ** 2) / peak_background
    w_osc = {"fluid-n2": 1 / 3, "fluid-n3": 1 / 2, "ninf": 1.0}[model]
    power = 3 * (1 + w_osc)
    # rho_EDE is proportional to 1/(1 + (a/a_transition)**power). The
    # fraction peaks where its log slope matches the other components.
    ratio = slope / (power - slope)
    transition_a = peak_a / ratio ** (1 / power)
    transition_density = peak_background * fraction / (1 - fraction) * (1 + ratio) / 2
    return _interface.camb.dark_energy.AxionEffectiveFluid(
        w_n=w_osc, zc=1 / transition_a - 1,
        fde_zc=transition_density / (background(transition_a) + transition_density),
        theta_i=block.get_double(section, "theta_i", default=2.8),
    )


def extract_dark_energy_params(block, config, more_config):
    section = names.cosmological_parameters
    fraction = block.get_double(section, "f_ede", default=0.0)
    if not 0 <= fraction < 1:
        raise ValueError("f_ede must lie in [0, 1)")
    if fraction == 0:
        return _standard_dark_energy(block, config, more_config)

    if (block.get_double(section, "w", default=-1.0) != -1.0
            or block.get_double(section, "wa", default=0.0) != 0.0
            or more_config["use_tabulated_w"]):
        raise ValueError("EarlyQuintessence requires a late-time cosmological constant")
    if block.has_value(section, "cosmomc_theta"):
        raise ValueError("Sample H0 directly when using EarlyQuintessence")
    if more_config["do_bao"]:
        raise ValueError("Set do_bao=F for EarlyQuintessence. CAMB still writes distances and r_drag.")

    zc = 10 ** block.get_double(section, "log10_zc")
    if not (isfinite(zc) and zc > 0):
        raise ValueError("EDE requires a positive peak redshift")
    model = more_config["ede_model"]
    if model in ("ninf", "fluid-n2", "fluid-n3"):
        return effective_fluid(block, fraction, zc, model)

    exponent = 2 if model == "n2" else 3
    theta_i = block.get_double(section, "theta_i")
    if not 0 < theta_i < pi:
        raise ValueError("EarlyQuintessence requires 0 < theta_i < pi")
    # Seed CAMB's peak solver near the fiducial solution. The mass scale
    # tracks H(zc) and the small-angle n=3 potential; f tracks sqrt(f_ede).
    # CAMB still solves for both parameters for every evaluation.
    angle_ratio = (sin(1.4) / sin(theta_i / 2)) ** 2
    mass_scale, decay_scale, npoints = more_config["ede_solver_seed"]
    mass_guess = mass_scale * 1.9e-55 * ((1 + zc) / 3501) ** 1.8 * angle_ratio ** ((exponent - 1) / 2)
    decay_guess = decay_scale * 0.15 * sqrt(fraction * angle_ratio / 0.10)
    return _interface.camb.dark_energy.EarlyQuintessence(
        n=exponent, f=decay_guess, m=mass_guess, theta_i=theta_i,
        use_zc=True, zc=zc, fde_zc=fraction, npoints=npoints,
    )


def save_matter_power(results, block, more_config):
    # CMB likelihoods only consume the spectra and distances. The optional
    # growth output calls get_BAO, which reinitializes EarlyQuintessence.
    if more_config["mode"] != _interface.MODE_CMB:
        _save_matter_power(results, block, more_config)


def execute(block, settings):
    config, more_config = settings
    if (block.get_double(names.cosmological_parameters, "f_ede", default=0.0) == 0
            or more_config["ede_model"] in ("ninf", "fluid-n2", "fluid-n3")):
        return _interface.execute(block, settings)

    # CAMB's numerical search for the peak is sensitive to its initial
    # point and the peak interpolation grid. Retry the same physical model.
    seeds = ((1.0, 1.0, 5000), (6.58, 1.13, 5000), (0.8, 1.4, 5500),
             (2.0, 0.8, 6000), (1.3, 1.0, 7000))
    for index, seed in enumerate(seeds):
        options = {**more_config, "ede_solver_seed": seed}
        if index < len(seeds) - 1:
            options["max_printed_errors"] = -1
        if _interface.execute(block, (config, options)) == 0:
            return 0
    raise RuntimeError("CAMB failed to evaluate an EDE point after retrying the scalar-field solver")


# Only this private copy of the interface is modified.
_interface.extract_dark_energy_params = extract_dark_energy_params
_interface.save_matter_power = save_matter_power
