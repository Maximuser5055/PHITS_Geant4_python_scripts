# This script automates input and macro file generation for Geant4.
# It creates one job per source-organ name and source energy. Multiple organ IDs
# assigned to the same source-organ name are written together to source_id.txt.

import b_config.a_config as config
from b_config.b_phantom_registry import get_phantom_group
from c_database.b_organ_database import SOURCE_ORGANS


def _group_source_regions(source_organs):
    """Group {organ_id: organ_name} entries into {organ_name: [organ_ids]}."""
    grouped = {}
    for organ_id, organ_name in source_organs.items():
        grouped.setdefault(organ_name, []).append(int(organ_id))

    # Stable ordering makes source_id.txt reproducible.
    return {
        organ_name: sorted(organ_ids)
        for organ_name, organ_ids in grouped.items()
    }


def geant4_generate_inputs(params):
    total_jobs = 0
    existing_files = 0
    missing_files = 0

    geant4_source_types = config.GEANT4_SOURCE_TYPES

    # Read templates.
    input_template = (config.GEANT4_BUILD_DIR / "example.in").read_text()
    source_template = (config.GEANT4_BUILD_DIR / "source.mac").read_text()

    base_output_dir = config.GEANT4_GENERATED_INPUTS_DIR
    base_output_dir.mkdir(parents=True, exist_ok=True)

    phantom_selection = params["phantom"]
    phantoms = get_phantom_group(phantom_selection)

    threads = params["threads"]
    nps = params["nps"]
    source_type = params["source_type"]
    source_energies = params["source_energies"]

    if source_type not in geant4_source_types:
        raise ValueError(
            f"Unsupported Geant4 source type {source_type!r}. "
            f"Supported source types: {geant4_source_types}"
        )

    # Check all planned input filenames before generating any files.
    planned_paths = []
    for phantom in phantoms:
        grouped = _group_source_regions(SOURCE_ORGANS[phantom])
        for energy in source_energies:
            for organ_name in grouped:
                safe_name = organ_name.replace(",", "").replace(" ", "_")
                basename = (
                    f"geant4_{phantom}_source_{safe_name}_"
                    f"{source_type}_energy_{energy}"
                )
                job_dir = base_output_dir / phantom / basename
                planned_paths.extend((
                    job_dir / f"{basename}.mac",
                    job_dir / f"{basename}.in",
                    job_dir / "source_id.txt",
                ))

    existing_planned_paths = [path for path in planned_paths if path.exists()]
    overwrite_existing = False
    if existing_planned_paths:
        print("\n" + "=" * 90)
        print("EXISTING GEANT4 INPUT FILES FOUND")
        print(f"{len(existing_planned_paths)} of {len(planned_paths)} planned files already exist.")
        while True:
            choice = input("Preserve existing files? [Y/n]: ").strip().lower()
            if choice in {"", "y", "yes"}:
                print("Preserving existing Geant4 input files.")
                break
            if choice in {"n", "no"}:
                overwrite_existing = True
                print("Overwriting existing Geant4 input files.")
                break
            print("Please enter Y or n.")

    for phantom in phantoms:
        if phantom not in SOURCE_ORGANS:
            raise KeyError(
                f"No SOURCE_ORGANS entry found for phantom {phantom!r}."
            )

        grouped_sources = _group_source_regions(SOURCE_ORGANS[phantom])

        for energy in source_energies:
            for organ_name, organ_ids in grouped_sources.items():
                safe_name = organ_name.replace(",", "").replace(" ", "_")

                basename = (
                    f"geant4_{phantom}_"
                    f"source_{safe_name}_"
                    f"{source_type}_"
                    f"energy_{energy}"
                )

                job_dir = base_output_dir / phantom / basename
                job_dir.mkdir(parents=True, exist_ok=True)

                # Generate source.mac.
                mac_text = source_template
                mac_text = mac_text.replace("{{PARTICLE}}", source_type)
                mac_text = mac_text.replace("{{ENERGY}}", str(energy))

                mac_filename = f"{basename}.mac"
                mac_path = job_dir / mac_filename
                existed = mac_path.exists()
                if existed and not overwrite_existing:
                    existing_files += 1
                else:
                    mac_path.write_text(mac_text)
                    if existed:
                        existing_files += 1
                    else:
                        missing_files += 1

                # Generate example.in.
                in_text = input_template
                in_text = in_text.replace("{{THREADS}}", str(threads))
                in_text = in_text.replace("{{NPS}}", str(nps))
                in_text = in_text.replace("{{SOURCE_MAC}}", mac_filename)

                in_filename = f"{basename}.in"
                in_path = job_dir / in_filename
                existed = in_path.exists()
                if existed and not overwrite_existing:
                    existing_files += 1
                else:
                    in_path.write_text(in_text)
                    if existed:
                        existing_files += 1
                    else:
                        missing_files += 1

                # Multiple IDs belonging to one named source organ are
                # comma-separated, e.g. "9700,9900" for both lungs.
                source_ids_text = ",".join(str(organ_id) for organ_id in organ_ids)
                source_id_path = job_dir / "source_id.txt"
                existed = source_id_path.exists()
                if existed and not overwrite_existing:
                    existing_files += 1
                else:
                    source_id_path.write_text(source_ids_text + "\n")
                    if existed:
                        existing_files += 1
                    else:
                        missing_files += 1

                total_jobs += 1

    print(f"\nGenerated Geant4 inputs in {base_output_dir}")

    if existing_files == 0:
        print("Generated-input check: No matching files existed; all planned files were generated.")
    elif overwrite_existing:
        print(f"Overwrote {existing_files} existing file(s) and generated {missing_files} missing file(s).")
    elif missing_files == 0:
        print("Generated-input check: All matching files exist.")
        print("All planned Geant4 input filenames were already present; no inputs were regenerated.")
    else:
        print("Generated-input check: Some matching files exist.")
        print("Preserved {} existing file(s) and generated {} missing file(s).".format(
            existing_files, missing_files
        ))


    num_phantoms = len(phantoms)
    num_source_organs = {
        phantom: len(_group_source_regions(SOURCE_ORGANS[phantom]))
        for phantom in phantoms
    }
    num_energies = len(source_energies)

    print(
        f"Total planned Geant4 jobs: {total_jobs} "
        f"({total_jobs} .in files, {total_jobs} .mac files, "
        f"and {total_jobs} source_id.txt files)."
    )
    print(f"Missing files generated: {missing_files}")
    print(
        f"Configuration: {num_phantoms} phantom type(s), "
        f"{sum(num_source_organs.values())} source-organ groups across selected "
        f"phantoms, {num_energies} energy bin(s)."
    )
