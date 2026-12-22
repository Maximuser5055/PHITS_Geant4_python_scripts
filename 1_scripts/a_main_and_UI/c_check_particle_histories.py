"""Check photon and electron particle histories in generated PHITS/Geant4 inputs."""

import re

import b_config.a_config as config
from b_config.b_phantom_registry import get_phantom_group


def required_histories(energy_mev):
    """Return the required number of histories for a source energy in MeV."""
    if energy_mev < 0.08:
        return 1_000_000_000
    if 0.10 <= energy_mev <= 0.80:
        return 500_000_000
    if 1.0 <= energy_mev <= 10.0:
        return 100_000_000
    return None


def _energy_from_filename(path):
    match = re.search(r"energy_([0-9]+(?:\.[0-9]+)?(?:[eE][+-]?\d+)?)\.(?:inp|in)$",
                      path.name, re.IGNORECASE)
    if not match:
        return None
    try:
        return float(match.group(1))
    except ValueError:
        return None


def _is_supported_source_input(path, simulation_code):
    """Match generated input filenames for photon/gamma and electron sources."""
    name = path.name.lower()
    if simulation_code == "PHITS":
        return bool(re.search(r"_(?:photon|gamma|electron|e-)_energy_", name))
    return bool(re.search(r"_(?:gamma|e-)_energy_", name))


def _read_phits_histories(path):
    """PHITS total histories = maxcas (histories/batch) * maxbch (batches)."""
    text = path.read_text(encoding="utf-8", errors="replace")
    maxcas = re.search(r"(?im)^\s*maxcas\s*=\s*([0-9]+)\b", text)
    maxbch = re.search(r"(?im)^\s*maxbch\s*=\s*([0-9]+)\b", text)
    if not maxcas or not maxbch:
        return None
    return int(maxcas.group(1)) * int(maxbch.group(1))


def _read_geant4_histories(path):
    """Read the run particle count from a generated Geant4 .in file."""
    text = path.read_text(encoding="utf-8", errors="replace")

    # Support the common Geant4 macro command and NPS assignment styles.
    patterns = (
        r"(?im)^\s*/run/beamOn\s+([0-9]+)\b",
        r"(?im)^\s*(?:nps|number_of_particles|number_of_histories)\s*[:=]\s*([0-9]+)\b",
        r"(?im)^\s*(?:nps|number_of_particles|number_of_histories)\s+([0-9]+)\b",
    )
    for pattern in patterns:
        match = re.search(pattern, text)
        if match:
            return int(match.group(1))
    return None


def _collect_source_inputs(simulation_code, phantom_selection):
    phantoms = get_phantom_group(phantom_selection)

    if simulation_code == "PHITS":
        base_dir = config.GENERATED_INPUTS_DIR
        extensions = ("*.inp",)
    elif simulation_code == "GEANT4":
        base_dir = config.GEANT4_GENERATED_INPUTS_DIR
        extensions = ("*.in",)
    else:
        raise ValueError(f"Unsupported simulation code: {simulation_code}")

    files = []
    for phantom in phantoms:
        phantom_dir = base_dir / phantom
        if not phantom_dir.is_dir():
            continue
        for extension in extensions:
            files.extend(
                path for path in phantom_dir.rglob(extension)
                if _is_supported_source_input(path, simulation_code)
            )
    return sorted(set(files))


def check_source_particle_histories(params):
    """Warn about generated photon/electron inputs below their required histories.

    Returns True when simulations may proceed, and False when the user cancels.
    The check scans all matching generated inputs under the selected phantoms,
    including inputs that were present before the current input-generation run.
    """
    source_type = str(params.get("source_type", "")).lower()
    supported_source_types = {"photon", "gamma", "electron", "e-"}
    if source_type not in supported_source_types:
        print(f"\nParticle-history check skipped: unsupported source type {source_type!r}.")
        return True

    simulation_code = str(params["simulation_code"]).upper()
    input_files = _collect_source_inputs(simulation_code, params["phantom"])

    if not input_files:
        print("\nParticle-history check: No generated photon/electron input files were found.")
        return True

    below_requirement = []
    unreadable = []
    checked = 0

    for path in input_files:
        energy = _energy_from_filename(path)
        if energy is None:
            unreadable.append((path, "Could not determine source energy from filename."))
            continue

        required = required_histories(energy)
        if required is None:
            continue

        try:
            if simulation_code == "PHITS":
                actual = _read_phits_histories(path)
            else:
                actual = _read_geant4_histories(path)
        except OSError as exc:
            unreadable.append((path, f"Could not read input file: {exc}"))
            continue

        if actual is None:
            unreadable.append((path, "Could not determine particle histories from input contents."))
            continue

        checked += 1
        if actual < required:
            below_requirement.append((path, energy, actual, required))

    if not below_requirement and not unreadable:
        print(
            f"\nParticle-history check passed: {checked} photon/electron input file(s) "
            "meet the specified minimums."
        )
        return True

    print("\n" + "=" * 90)
    print("WARNING: SOURCE PARTICLE-HISTORY REQUIREMENTS NOT MET")
    print("=" * 90)

    if below_requirement:
        print("\nInputs below the required number of particle histories:")
        for path, energy, actual, required in below_requirement:
            print(f"\n  {path.name}")
            print(f"    Energy   : {energy:g} MeV")
            print(f"    Actual   : {actual:,}")
            print(f"    Required : {required:,}")

    if unreadable:
        print("\nInputs that could not be checked:")
        for path, reason in unreadable:
            print(f"\n  {path.name}")
            print(f"    {reason}")

    print("\nRequired histories:")
    print("  E < 0.08 MeV       : 1,000,000,000")
    print("  0.10–0.80 MeV       :   500,000,000")
    print("  1.00–10.00 MeV      :   100,000,000")
    print("  Other energy ranges : no minimum specified")

    while True:
        choice = input("\nProceed with the simulations anyway? [y/N]: ").strip().lower()
        if choice in {"y", "yes"}:
            print("\nProceeding despite the warning.")
            return True
        if choice in {"", "n", "no"}:
            print("\nSimulation cancelled by user.")
            return False
        print("Please enter y or n.")