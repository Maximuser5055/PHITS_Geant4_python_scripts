# This script combines the target organs defined in the mapping file and calculates the true dose and SAFs for each target region.

# Import necessary libraries
import numpy as np
import pandas as pd
from pathlib import Path

from b_config import a_config as config


def normalize_source_organ_name(value):
    """Normalize source-organ names for matching across CSV files."""
    return " ".join(
        str(value).replace("_", " ").split()
    ).casefold()

from b_config.b_phantom_registry import get_phantom, get_phantom_group, get_target_region_file

def combine_target_organs_and_calculate_true_dose_and_SAFs(params):

    print("\nConfiguring target regions...")

    # ==========================================================
    # Determine input/output files
    # ==========================================================

    simulation = params["simulation_code"].upper()

    phantom_selection = params["phantom"]

    mapping = pd.read_csv(get_target_region_file(phantom_selection))

    if simulation == "PHITS":
        number_of_particles = params["maxcas"] * params["maxbch"]
    elif simulation == "GEANT4":
        number_of_particles = params["nps"]
    else:
        raise ValueError(f"Unsupported simulation code: {simulation}")

    results_phits_dir = config.RESULTS_PHITS_DIR
    results_geant4_dir = config.RESULTS_GEANT4_DIR
    
    RBM_REGION = "Red (active) marrow"
    ENDOSTEUM_REGION = "50-um endosteal region"

    # Skeletal mass tables are loaded from each phantom's registry entry.
    # Different phantom families use different reference CSV files.
    skeletal_mass_cache = {}

    # ==========================================================
    # Determine selected phantoms
    # ==========================================================

    phantom_selection = params["phantom"]
    selected_phantoms = get_phantom_group(phantom_selection)

    # ==========================================================
    # Determine input/output files
    # ==========================================================

    if simulation == "PHITS":

        input_csv = results_phits_dir / "c_phits_dose_and_SAFs.csv"
        fluence_csv = results_phits_dir / "d_phits_rbm_endosteum_icrp116.csv"
        output_csv = results_phits_dir / "e_phits_target_regions_dose_SAFs.csv"

    elif simulation == "GEANT4":

        input_csv = results_geant4_dir / "c_geant4_dose_and_SAFs.csv"
        fluence_csv = results_geant4_dir / "d_geant4_rbm_endosteum_icrp116.csv"
        output_csv = results_geant4_dir / "e_geant4_target_regions_dose_SAFs.csv"

    else:
        raise ValueError(f"Unsupported simulation code: {simulation}")
    
    # ==========================================================
    # Skip phantom if input file does not exist
    # ==========================================================

    if not input_csv.is_file():

        print(f"\n[SKIP] {phantom_selection} input file not found:")
        print(f"       {input_csv}")

        return pd.DataFrame()

    print(f"\nProcessing {phantom_selection}...")

    df = pd.read_csv(input_csv)

    df["Target Organ ID"] = df["Target Organ ID"].astype(int)

    fluence_df = pd.read_csv(fluence_csv) if fluence_csv.is_file() else pd.DataFrame()
    
    output_rows = []

    grouping_columns = [
        "Phantom",
        "Source Organ ID",
        "Source Organ Name",
        "Source Type",
        "Source Energy (MeV)"
    ]

    grouped = df.groupby(grouping_columns)

    # ==========================================================
    # Loop over every source organ / energy
    # ==========================================================

    for group_key, source_df in grouped:

        phantom_code = next(
            code
            for code in selected_phantoms
            if get_phantom(code).display_name == group_key[0]
        )

        phantom_spec = get_phantom(phantom_code)

        if phantom_spec.skeletal_mass_file is None:
            raise ValueError(
                f"No skeletal tissue mass CSV defined for "
                f"phantom '{phantom_code}'."
            )

        if phantom_spec.skeletal_mass_columns is None:
            raise ValueError(
                f"No skeletal mass columns defined for "
                f"phantom '{phantom_code}'."
            )

        skeletal_mass_file = phantom_spec.skeletal_mass_file

        if not skeletal_mass_file.is_file():
            raise FileNotFoundError(
                f"Skeletal tissue mass CSV not found for phantom "
                f"'{phantom_code}':\\n{skeletal_mass_file}"
            )

        cache_key = str(skeletal_mass_file.resolve())
        if cache_key not in skeletal_mass_cache:
            skeletal_table = pd.read_csv(skeletal_mass_file)

            required_columns = {
                "Organ ID",
                *phantom_spec.skeletal_mass_columns,
            }
            missing_columns = required_columns - set(skeletal_table.columns)
            if missing_columns:
                raise ValueError(
                    f"Skeletal tissue mass CSV for phantom '{phantom_code}' "
                    f"is missing column(s): {sorted(missing_columns)}\\n"
                    f"File: {skeletal_mass_file}"
                )

            skeletal_table["Organ ID"] = pd.to_numeric(
                skeletal_table["Organ ID"], errors="coerce"
            )
            skeletal_table = skeletal_table.dropna(
                subset=["Organ ID"]
            ).copy()
            skeletal_table["Organ ID"] = skeletal_table["Organ ID"].astype(int)

            if skeletal_table["Organ ID"].duplicated().any():
                duplicate_ids = sorted(
                    skeletal_table.loc[
                        skeletal_table["Organ ID"].duplicated(),
                        "Organ ID",
                    ].unique().tolist()
                )
                raise ValueError(
                    f"Duplicate Organ ID(s) in skeletal tissue mass CSV "
                    f"for phantom '{phantom_code}': {duplicate_ids}"
                )

            skeletal_mass_cache[cache_key] = skeletal_table.set_index("Organ ID")

        skeletal = skeletal_mass_cache[cache_key]
        marrow_column, endosteum_column = phantom_spec.skeletal_mass_columns

        marrow_lookup = skeletal[marrow_column]
        endosteum_lookup = skeletal[endosteum_column]
    
        # ------------------------------------------------------
        # Process every target region listed in mapping file
        # ------------------------------------------------------

        for _, region in mapping.iterrows():

            target_name = region["Target region"]

            ids = [int(x.strip()) for x in str(region["ID number(s)"]).split("_")]

            rows = source_df[
                source_df["Target Organ ID"].isin(ids)
            ].copy()

            if rows.empty:
                continue

            expected_ids = set(ids)
            found_ids = set(rows["Target Organ ID"])

            missing_ids = sorted(expected_ids - found_ids)

            if missing_ids:
                raise ValueError(
                    f"{target_name} for phantom {phantom_code} "
                    f"is missing Target Organ IDs: {missing_ids}"
                )

            # ======================================================
            # Determine masses used for weighting
            # ======================================================

            if target_name == RBM_REGION:

                mapped_masses = rows["Target Organ ID"].map(marrow_lookup)

                if mapped_masses.isna().any():
                    missing_ids = rows.loc[
                        mapped_masses.isna(),
                        "Target Organ ID"
                    ].tolist()

                    raise ValueError(
                        f"Missing marrow masses for Organ IDs: {missing_ids}"
                    )

                masses = mapped_masses.to_numpy(float)

            elif target_name == ENDOSTEUM_REGION:

                mapped_masses = rows["Target Organ ID"].map(endosteum_lookup)

                if mapped_masses.isna().any():
                    missing_ids = rows.loc[
                        mapped_masses.isna(),
                        "Target Organ ID"
                    ].tolist()

                    raise ValueError(
                        f"Missing endosteum masses for Organ IDs: {missing_ids}"
                    )

                masses = mapped_masses.to_numpy(float)

            else:

                masses = rows["Target Organ Mass (g)"].to_numpy(float)
            
            doses = rows["Dose (Gy/source)"].to_numpy(float)
            safs = rows["SAF (kg^-1)"].to_numpy(float)
            rel_errors = rows["Relative Error"].to_numpy(float)

            total_mass = masses.sum()

            if total_mass == 0:
                continue

            # ==================================================
            # Combined dose
            # ==================================================

            combined_dose = np.sum(
                masses * doses
            ) / total_mass

            # ==================================================
            # Combined SAF
            # ==================================================

            combined_saf = np.sum(
                masses * safs
            ) / total_mass

            # ==================================================
            # Combined uncertainty
            # ==================================================

            absolute_sigma = doses * rel_errors

            combined_sigma = (
                np.sqrt(
                    np.sum(
                        (masses * absolute_sigma) ** 2
                    )
                )
                / total_mass
            )

            if combined_dose > 0:

                combined_relative_error = (
                    combined_sigma /
                    combined_dose
                )

            else:

                combined_relative_error = 0.0

            statistical_uncertainty = (
                combined_relative_error * 100
            )

            row = {

                "Phantom":
                    group_key[0],

                "Source Organ ID":
                    group_key[1],

                "Source Organ Name":
                    group_key[2],

                "Source Type":
                    group_key[3],

                "Source Energy (MeV)":
                    group_key[4],

                "Number of Particles":
                    number_of_particles,

                "Target Organ IDs":
                    "_".join(map(str, ids)),

                "Target Region Name":
                    target_name,

                "Target Region Mass (g)":
                    total_mass,

                "Dose (Gy/source)":
                    combined_dose,

                "SAF (kg^-1)":
                    combined_saf,

                "Relative Error":
                    combined_relative_error,

                "Statistical Uncertainty (%)":
                    statistical_uncertainty,
            }

            # Add calculation method ONLY for RBM and endosteum
            if target_name in {
                RBM_REGION,
                ENDOSTEUM_REGION,
            }:
                row["Calculation Method"] = (
                    "Direct dose calculation"
                )

            output_rows.append(row)


    # ==========================================================
    # Append fluence-to-dose response-function results
    #
    # IMPORTANT:
    # Process the fluence file independently of c_geant4_dose_and_SAFs.csv.
    # A DRF result can exist even when the corresponding direct-dose source
    # simulation is absent from the current c file (e.g. a resumed run).
    # ==========================================================

    if not fluence_df.empty:

        source_csv = getattr(config, "SOURCE_CSV", None)
        if source_csv is None:
            raise AttributeError(
                "config.SOURCE_CSV is required to map fluence source names "
                "to source-organ IDs."
            )

        source_csv = Path(source_csv)
        source_mapping = pd.read_csv(source_csv, dtype=str).fillna("")

        required_source_columns = {"Acronym", "ID number(s)"}
        missing_source_columns = required_source_columns - set(source_mapping.columns)
        if missing_source_columns:
            raise ValueError(
                "Source-organ mapping CSV is missing required column(s): "
                f"{sorted(missing_source_columns)}. "
                f"Found columns: {list(source_mapping.columns)}"
            )

        # Map normalized source names to the canonical source name and ID.
        source_metadata = {}
        for _, source_row in source_mapping.iterrows():
            canonical_name = str(source_row["Acronym"]).strip()
            source_id = str(source_row["ID number(s)"]).strip()

            if not canonical_name or not source_id:
                continue

            source_metadata[normalize_source_organ_name(canonical_name)] = {
                "name": canonical_name,
                "id": source_id,
            }

            # Also accept the full source-region label when it differs
            # from the acronym used in the SAF database.
            if "Source region" in source_mapping.columns:
                source_region = str(source_row["Source region"]).strip()
                if source_region:
                    source_metadata[normalize_source_organ_name(source_region)] = {
                        "name": canonical_name,
                        "id": source_id,
                    }

        selected_phantom_names = {
            get_phantom(code).display_name for code in selected_phantoms
        }

        required_fluence_columns = {
            "Phantom",
            "Source Organ",
            "Source Type",
            "Source Energy (MeV)",
            "Number of Particles",
            "Organ ID",
            "Marrow mass (kg)",
            "Endosteum mass (kg)",
            "Marrow dose (Gy/source)",
            "Endosteum dose (Gy/source)",
            "RBM Dose (Gy/source)",
            "RBM SAF (kg^-1)",
            "RBM Relative Error",
            "RBM Statistical Uncertainty (%)",
            "Endosteum Dose (Gy/source)",
            "Endosteum SAF (kg^-1)",
            "Endosteum Relative Error",
            "Endosteum Statistical Uncertainty (%)",
            "Total Active Marrow Mass (kg)",
            "Total Endosteum Mass (kg)",
        }
        missing_fluence_columns = required_fluence_columns - set(fluence_df.columns)
        if missing_fluence_columns:
            raise ValueError(
                "Fluence-to-dose CSV is missing required column(s): "
                f"{sorted(missing_fluence_columns)}"
            )

        fluence_selected = fluence_df[
            fluence_df["Phantom"].astype(str).isin(selected_phantom_names)
        ].copy()

        fluence_group_columns = [
            "Phantom",
            "Source Organ",
            "Source Type",
            "Source Energy (MeV)",
        ]

        for fluence_key, source_fluence in fluence_selected.groupby(
            fluence_group_columns, dropna=False, sort=False
        ):

            phantom_name, source_organ, source_type, source_energy = fluence_key

            source_lookup_key = normalize_source_organ_name(source_organ)
            if source_lookup_key not in source_metadata:
                raise ValueError(
                    "Could not map fluence source organ to a source-organ ID: "
                    f"{source_organ!r}. Check config.SOURCE_CSV."
                )

            source_info = source_metadata[source_lookup_key]
            source_organ_id = source_info["id"]
            canonical_source_name = source_info["name"]

            # The aggregate RBM/endosteum results are stored once per
            # source simulation, alongside the skeletal-site rows.
            summary_mask = (
                source_fluence["RBM Dose (Gy/source)"].notna()
                | source_fluence["Endosteum Dose (Gy/source)"].notna()
            )
            summary_rows = source_fluence.loc[summary_mask]

            if summary_rows.empty:
                raise ValueError(
                    "No aggregate RBM/endosteum result row was found for "
                    f"{phantom_name} | {source_organ} | {source_type} | "
                    f"{source_energy} MeV."
                )

            # Ensure there is only one consistent aggregate result.
            summary_columns = [
                "RBM Dose (Gy/source)",
                "RBM SAF (kg^-1)",
                "RBM Relative Error",
                "RBM Statistical Uncertainty (%)",
                "Endosteum Dose (Gy/source)",
                "Endosteum SAF (kg^-1)",
                "Endosteum Relative Error",
                "Endosteum Statistical Uncertainty (%)",
                "Total Active Marrow Mass (kg)",
                "Total Endosteum Mass (kg)",
                "Number of Particles",
            ]
            for column in summary_columns:
                if summary_rows[column].dropna().nunique() > 1:
                    raise ValueError(
                        f"Inconsistent aggregate values in {column} for "
                        f"{phantom_name} | {source_organ} | {source_type} | "
                        f"{source_energy} MeV."
                    )

            fluence_result = summary_rows.iloc[0]

            particle_counts = source_fluence["Number of Particles"].dropna().unique()
            if len(particle_counts) != 1:
                raise ValueError(
                    "Inconsistent Number of Particles in fluence results for "
                    f"{phantom_name} | {source_organ} | {source_type} | "
                    f"{source_energy} MeV."
                )
            fluence_nps = particle_counts[0]

            # ------------------------------------------------------
            # Red (active) marrow
            # ------------------------------------------------------

            if pd.notna(fluence_result["RBM Dose (Gy/source)"]):

                marrow_site_mask = (
                    source_fluence["Marrow mass (kg)"].notna()
                    & source_fluence["Marrow dose (Gy/source)"].notna()
                )
                marrow_ids = (
                    source_fluence.loc[marrow_site_mask, "Organ ID"]
                    .dropna()
                    .astype(int)
                    .drop_duplicates()
                    .astype(str)
                    .tolist()
                )

                output_rows.append({
                    "Phantom": phantom_name,
                    "Source Organ ID": source_organ_id,
                    "Source Organ Name": canonical_source_name,
                    "Source Type": source_type,
                    "Source Energy (MeV)": source_energy,
                    "Number of Particles": fluence_nps,
                    "Target Organ IDs": "_".join(marrow_ids),
                    "Target Region Name": RBM_REGION,
                    "Target Region Mass (g)": (
                        fluence_result["Total Active Marrow Mass (kg)"] * 1000.0
                    ),
                    "Dose (Gy/source)": fluence_result["RBM Dose (Gy/source)"],
                    "SAF (kg^-1)": fluence_result["RBM SAF (kg^-1)"],
                    "Relative Error": fluence_result["RBM Relative Error"],
                    "Statistical Uncertainty (%)": (
                        fluence_result["RBM Statistical Uncertainty (%)"]
                    ),
                    "Calculation Method": (
                        "Fluence-to-dose response functions"
                    ),
                })

            # ------------------------------------------------------
            # 50-um endosteal region
            # ------------------------------------------------------

            if pd.notna(fluence_result["Endosteum Dose (Gy/source)"]):

                endosteum_site_mask = (
                    source_fluence["Endosteum mass (kg)"].notna()
                    & source_fluence["Endosteum dose (Gy/source)"].notna()
                )
                endosteum_ids = (
                    source_fluence.loc[endosteum_site_mask, "Organ ID"]
                    .dropna()
                    .astype(int)
                    .drop_duplicates()
                    .astype(str)
                    .tolist()
                )

                output_rows.append({
                    "Phantom": phantom_name,
                    "Source Organ ID": source_organ_id,
                    "Source Organ Name": canonical_source_name,
                    "Source Type": source_type,
                    "Source Energy (MeV)": source_energy,
                    "Number of Particles": fluence_nps,
                    "Target Organ IDs": "_".join(endosteum_ids),
                    "Target Region Name": ENDOSTEUM_REGION,
                    "Target Region Mass (g)": (
                        fluence_result["Total Endosteum Mass (kg)"] * 1000.0
                    ),
                    "Dose (Gy/source)": (
                        fluence_result["Endosteum Dose (Gy/source)"]
                    ),
                    "SAF (kg^-1)": fluence_result["Endosteum SAF (kg^-1)"],
                    "Relative Error": fluence_result["Endosteum Relative Error"],
                    "Statistical Uncertainty (%)": (
                        fluence_result["Endosteum Statistical Uncertainty (%)"]
                    ),
                    "Calculation Method": (
                        "Fluence-to-dose response functions"
                    ),
                })

    # ==========================================================
    # Save output
    # ==========================================================
    if not output_rows:

        print("\n[WARNING] No target-region data generated for {phantom_selection}.")

        return pd.DataFrame()

    output = pd.DataFrame(output_rows)

    # ==========================================================
    # Sort according to the order in target_regions_ICRP_145.csv
    # ==========================================================

    target_region_order = mapping["Target region"].tolist()

    output["Target Region Name"] = pd.Categorical(
        output["Target Region Name"],
        categories=target_region_order,
        ordered=True,
    )

    output["Calculation Method"] = pd.Categorical(
        output["Calculation Method"],
        categories=[
            "Direct dose calculation",
            "Fluence-to-dose response functions",
        ],
        ordered=True,
    )

    output.sort_values(
        [
            "Phantom",
            "Source Organ ID",
            "Source Type",
            "Source Energy (MeV)",
            "Target Region Name",
        ],
        inplace=True,
        ignore_index=True,
    )

    output.to_csv(output_csv, index=False)

    print(f"Target regions configured successfully.\n"f"Saved to:\n{output_csv}")

    return output