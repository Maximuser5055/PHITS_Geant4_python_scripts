# This script updates the persistent SAF database by concatenating
# the current PHITS or Geant4 SAF results with the existing database.
#
# The user is asked to inspect the updated database before the
# current result files are deleted.

from pathlib import Path
import shutil

import pandas as pd

import b_config.a_config as config
from b_config.b_phantom_registry import PHANTOMS, get_target_region_file

# ============================================================
# DATABASE FILES AND CONFIGS
# ============================================================

# Output files
PHITS_DATABASE_FILE = config.RESULTS_SAF_DATABASE_DIR / "a_phits_all_safs_and_uncertainties.csv"
GEANT4_DATABASE_FILE = config.RESULTS_SAF_DATABASE_DIR / "b_geant4_all_safs_and_uncertainties.csv"

phits_results_dir = config.RESULTS_PHITS_DIR
geant4_results_dir = config.RESULTS_GEANT4_DIR

# ============================================================
# EXPECTED COLUMNS
# ============================================================

REQUIRED_COLUMNS = [
    "Phantom",

    "Source Organ ID",
    "Source Organ Name",
    "Source Type",
    "Source Energy (MeV)",
    "Number of Particles",

    "Target Organ IDs",
    "Target Region Name",
    "Target Region Mass (g)",

    "Dose (Gy/source)",
    "SAF (kg^-1)",

    "Relative Error",
    "Statistical Uncertainty (%)",

    "Calculation Method",
]

# ============================================================
# CURRENT RESULT FILES
# ============================================================

def find_current_result_files(simulation_code):

    simulation_code = simulation_code.upper()

    if simulation_code == "PHITS":

        root = config.RESULTS_PHITS_DIR
        pattern = "e_phits_target_regions_dose_SAFs.csv"

    elif simulation_code == "GEANT4":

        root = config.RESULTS_GEANT4_DIR
        pattern = "e_geant4_target_regions_dose_SAFs.csv"

    else:

        raise ValueError(f"Unsupported simulation code: {simulation_code}")

    files = sorted(root.glob(pattern))

    return files

# ============================================================
# CHECK COLUMNS
# ============================================================

def validate_columns(df, filename):

    missing = [
        column
        for column in REQUIRED_COLUMNS
        if column not in df.columns
    ]

    if missing:

        raise ValueError(
            f"\nMissing columns in {filename}:\n"
            +
            "\n".join(
                f"  {column}"
                for column in missing
            )
        )

# ============================================================
# NORMALIZE PHANTOM IDENTIFIERS
# ============================================================

def normalize_source_organ_ids(dataframe):
    """Normalize source IDs so single- and multi-ID sources compare safely."""
    dataframe = dataframe.copy()

    def normalize_id(value):
        if pd.isna(value):
            return value

        value = str(value).strip()
        # Convert numeric-looking IDs such as 6100.0 to 6100, but
        # preserve multi-ID strings such as 9700_9900 exactly.
        if value.endswith(".0") and value[:-2].isdigit():
            value = value[:-2]
        return value

    dataframe["Source Organ ID"] = dataframe["Source Organ ID"].map(normalize_id)
    return dataframe


def normalize_source_organ_metadata(dataframe):
    """
    Canonicalize Source Organ ID and Source Organ Name using source_organs.csv.

    The CSV schema is:
        Source region | Acronym | ID number(s)

    Multi-organ source IDs (e.g. 9700_9900) are treated as one combined
    source-region identifier, with the corresponding acronym (e.g. Lungs).
    """
    dataframe = normalize_source_organ_ids(dataframe)

    source_csv = getattr(config, "SOURCE_CSV", None)
    if source_csv is None:
        raise AttributeError(
            "config.SOURCE_CSV is required to map source IDs and names."
        )

    source_csv = Path(source_csv)
    if not source_csv.exists():
        raise FileNotFoundError(f"Source-organ CSV was not found: {source_csv}")

    source_df = pd.read_csv(source_csv, dtype=str).fillna("")
    required = {"Source region", "Acronym", "ID number(s)"}
    missing = required - set(source_df.columns)
    if missing:
        raise ValueError(
            f"Source-organ CSV is missing required columns: {sorted(missing)}. "
            f"Found columns: {list(source_df.columns)}"
        )

    def clean(value):
        return str(value).strip()

    id_to_name = {}
    name_to_id = {}

    for _, row in source_df.iterrows():
        source_id = clean(row["ID number(s)"])
        source_name = clean(row["Acronym"])

        if not source_id or not source_name:
            continue

        # Keep the combined ID as a single string, not an integer/list.
        id_to_name[source_id] = source_name
        name_to_id[source_name.casefold()] = source_id

    # First map IDs to canonical acronyms. This fixes old result rows that
    # already contain a combined ID but have a missing/legacy source name.
    normalized_ids = dataframe["Source Organ ID"].map(clean)
    mapped_names = normalized_ids.map(id_to_name)

    existing_names = (
        dataframe["Source Organ Name"].fillna("").astype(str).str.strip()
        if "Source Organ Name" in dataframe.columns
        else pd.Series("", index=dataframe.index, dtype=str)
    )

    dataframe["Source Organ ID"] = normalized_ids
    dataframe["Source Organ Name"] = mapped_names.where(
        mapped_names.notna(), existing_names
    )

    # If an ID is absent but the name matches the source CSV, fill the ID
    # from the CSV. Do not split multi-organ IDs into separate organ IDs.
    blank_ids = dataframe["Source Organ ID"].eq("")
    if blank_ids.any():
        mapped_ids = dataframe.loc[blank_ids, "Source Organ Name"].str.casefold().map(
            name_to_id
        )
        dataframe.loc[blank_ids, "Source Organ ID"] = mapped_ids.fillna("")

    return dataframe


def normalize_phantom_codes(dataframe):

    dataframe = dataframe.copy()

    # --------------------------------------------------------
    # Create lookup from display name -> registry code
    # --------------------------------------------------------

    display_name_to_code = {
        phantom_spec.display_name: phantom_code
        for phantom_code, phantom_spec
        in PHANTOMS.items()
    }

    # --------------------------------------------------------
    # Convert every phantom identifier to its registry code
    # --------------------------------------------------------

    def normalize_phantom(value):

        value = str(value).strip()

        # Already a registry code
        if value in PHANTOMS:
            return value

        # Legacy display name
        if value in display_name_to_code:
            return display_name_to_code[value]

        raise ValueError(
            f"Unknown phantom identifier: {value}\n"
            "Expected a registered phantom code or "
            "registered phantom display name."
        )

    dataframe["Phantom"] = (
        dataframe["Phantom"]
        .apply(normalize_phantom)
    )

    return dataframe

# ============================================================
# REMOVE RESULTS ALREADY PRESENT IN DATABASE
# ============================================================

def filter_new_results(current_results, existing_database, override_duplicates=False):

    # --------------------------------------------------------
    # Columns that uniquely identify a source simulation
    # --------------------------------------------------------

    simulation_columns = [
        "Phantom",
        "Source Organ ID",
        "Source Type",
        "Source Energy (MeV)",
    ]

    # --------------------------------------------------------
    # If there is no existing database, everything is new
    # --------------------------------------------------------

    if existing_database.empty:

        current_source_sets = (
            current_results[
                [   
                    "Source Organ ID",
                    "Source Type",
                    "Source Energy (MeV)",
                ]
            ]
            .drop_duplicates()
            .shape[0]
        )

        current_phantom_types = (
            current_results[
                "Phantom"
            ]
            .nunique()
        )

        statistics = {

            "current_rows":
                len(current_results),

            "current_source_sets":
                current_source_sets,

            "current_phantom_types":
                current_phantom_types,

            "new_source_sets":
                current_source_sets,

            "partial_source_sets":
                0,

            "skipped_source_sets":
                0,

            "rows_to_append":
                len(current_results),
        }

        return current_results.copy(), statistics

    new_rows = []

    new_source_sets = set()
    partial_source_sets = set()
    skipped_source_sets = set()

    # --------------------------------------------------------
    # Group current results by source simulation
    # --------------------------------------------------------

    for group_key, current_group in current_results.groupby(simulation_columns, dropna=False):

        # ----------------------------------------------------
        # Find corresponding rows already in database
        # ----------------------------------------------------

        database_group = existing_database.copy()

        for column, value in zip(simulation_columns, group_key):

            if pd.isna(value):

                database_group = database_group[database_group[column].isna()]

            else:

                database_group = database_group[database_group[column] == value]

        # ----------------------------------------------------
        # No existing results for this source simulation
        # ----------------------------------------------------

        if database_group.empty:

            new_rows.append(current_group)
            source_set_key = (group_key[1], group_key[2], group_key[3],)
            new_source_sets.add(source_set_key)

            continue

        # ----------------------------------------------------
        # When replacing a duplicate, append the COMPLETE
        # current simulation group. The later database step
        # removes all old rows for this key; appending only
        # missing rows here would therefore discard valid rows.
        # ----------------------------------------------------
        if override_duplicates:
            source_set_key = (group_key[1], group_key[2], group_key[3])
            print(
                f"\\n[REPLACE] Replacing the full source simulation: "
                f"{group_key[0]} | {group_key[1]} | "
                f"{group_key[2]} | {group_key[3]} MeV"
            )
            new_rows.append(current_group.copy())
            partial_source_sets.add(source_set_key)
            continue

        # ====================================================
        # Determine whether the source + target-organ results
        # are already complete
        # ====================================================

        # ----------------------------------------------------
        # Target regions actually present in the CURRENT
        # result files for this source simulation
        # ----------------------------------------------------

        current_regions = set(
            current_group[
                "Target Region Name"
            ]
            .dropna()
            .astype(str)
        )

        # ----------------------------------------------------
        # Target regions already present in the DATABASE
        # for this same source simulation
        # ----------------------------------------------------

        existing_regions = set(
            database_group[
                "Target Region Name"
            ]
            .dropna()
            .astype(str)
        )

        # ----------------------------------------------------
        # Normal target regions that are present in the
        # current results but missing from the database
        # ----------------------------------------------------

        missing_normal_regions = (
            current_regions
            - {
                "Red (active) marrow",
                "50-um endosteal region",
            }
        ) - existing_regions

        # ----------------------------------------------------
        # RBM and endosteum:
        # check Target Region + Calculation Method
        # ----------------------------------------------------

        skeletal_regions = {
            "Red (active) marrow",
            "50-um endosteal region",
        }

        missing_skeletal_rows = []

        for region in skeletal_regions:

            region_current = current_group[
                current_group[
                    "Target Region Name"
                ].astype(str) == region
            ]

            # No current result for this skeletal region
            if region_current.empty:
                continue

            for method in (
                region_current[
                    "Calculation Method"
                ]
                .dropna()
                .astype(str)
                .unique()
            ):

                existing_method = database_group[
                    (
                        database_group[
                            "Target Region Name"
                        ].astype(str) == region
                    )
                    &
                    (
                        database_group[
                            "Calculation Method"
                        ].astype(str) == method
                    )
                ]

                if existing_method.empty:

                    missing_skeletal_rows.append(
                        region_current[
                            region_current[
                                "Calculation Method"
                            ].astype(str) == method
                        ]
                    )

        # ====================================================
        # Determine whether the entire source simulation
        # is already complete
        # ====================================================

        if (not missing_normal_regions and not missing_skeletal_rows):

            source_set_key = (
                group_key[1],
                group_key[2],
                group_key[3],
            )

            # --------------------------------------------------------
            # Duplicate exists
            #
            # Replace existing results if requested.
            # Otherwise keep the existing database results.
            # --------------------------------------------------------

            if override_duplicates:

                print(
                    f"\n[REPLACE] Existing results will be "
                    f"replaced:"
                )

                print(
                    f"          Phantom       : {group_key[0]}"
                )

                print(
                    f"          Source Organ  : {group_key[1]}"
                )

                print(
                    f"          Source Type   : {group_key[2]}"
                )

                print(
                    f"          Source Energy : {group_key[3]} MeV"
                )

                new_rows.append(
                    current_group
                )

                partial_source_sets.add(
                    source_set_key
                )

            else:

                print(
                    f"\n[SKIP] Keeping existing results:"
                )

                print(
                    f"       Phantom       : {group_key[0]}"
                )

                print(
                    f"       Source Organ  : {group_key[1]}"
                )

                print(
                    f"       Source Type   : {group_key[2]}"
                )

                print(
                    f"       Source Energy : {group_key[3]} MeV"
                )

                skipped_source_sets.add(
                    source_set_key
                )

            continue

        # ====================================================
        # Existing group is incomplete
        # ====================================================

        source_set_key = (group_key[1], group_key[2], group_key[3],)

        partial_source_sets.add(source_set_key)

        # ----------------------------------------------------
        # Add missing normal target regions
        # ----------------------------------------------------

        if missing_normal_regions:

            missing_normal_rows = current_group[
                current_group[
                    "Target Region Name"
                ].astype(str).isin(
                    missing_normal_regions
                )
            ]

            if not missing_normal_rows.empty:

                new_rows.append(
                    missing_normal_rows
                )

        # ----------------------------------------------------
        # Add missing RBM/endosteum calculation-method rows
        # ----------------------------------------------------

        if missing_skeletal_rows:

            new_rows.extend(
                missing_skeletal_rows
            )

    # --------------------------------------------------------
    # Combine new rows
    # --------------------------------------------------------

    if not new_rows:

        filtered_results = pd.DataFrame(
            columns=current_results.columns
        )

    else:

        filtered_results = pd.concat(
            new_rows,
            ignore_index=True
        )

    all_source_sets = (
        new_source_sets
        |
        partial_source_sets
        |
        skipped_source_sets
    )

    skipped_source_sets = skipped_source_sets - partial_source_sets

    new_source_sets = new_source_sets - partial_source_sets - skipped_source_sets

    statistics = {

        "current_rows": len(current_results),

        "current_source_sets": len(all_source_sets),

        "current_phantom_types": current_results["Phantom"].nunique(),

        "new_source_sets": len(new_source_sets),

        "partial_source_sets": len(partial_source_sets),

        "skipped_source_sets": len(skipped_source_sets),

        "rows_to_append": len(filtered_results),
    }

    return filtered_results, statistics

# ============================================================
# UPDATE SAF DATABASE
# ============================================================

def update_master_saf_database(params):

    simulation_code = (params["simulation_code"].upper())

    phantom_selection = params["phantom"]

    target_region_file = get_target_region_file(phantom_selection)
    target_region_mapping = pd.read_csv(target_region_file)

    # --------------------------------------------------------
    # Select current-results directory
    # and master database
    # --------------------------------------------------------

    if simulation_code == "PHITS":

        current_results_dir = phits_results_dir
        database_file = PHITS_DATABASE_FILE

    elif simulation_code == "GEANT4":

        current_results_dir = geant4_results_dir
        database_file = GEANT4_DATABASE_FILE

    else:

        raise ValueError(f"Unsupported simulation code: {simulation_code}")

    # --------------------------------------------------------
    # Find current result files
    # --------------------------------------------------------

    current_files = find_current_result_files(simulation_code)

    if not current_files:

        print()
        print(f"[WARNING] No current {simulation_code} SAF result files were found.")
        print(f"Search directory:\n{current_results_dir}")

        return None
    
    # --------------------------------------------------------
    # Print files being added
    # --------------------------------------------------------

    print()
    print("=" * 90)
    print(f"UPDATING {simulation_code} SAF DATABASE")
    print("=" * 90)
    print()
    print("Current result files:")

    for file in current_files:

        print(f"  {file.name}")

    # --------------------------------------------------------
    # Read current results
    # --------------------------------------------------------

    current_dataframes = []

    for file in current_files:

        df = pd.read_csv(file)

        validate_columns(df, file.name)

        current_dataframes.append(df)

    current_results = pd.concat(current_dataframes, ignore_index=True)
    current_results = normalize_phantom_codes(current_results)
    current_results = normalize_source_organ_metadata(current_results)
    current_results = normalize_source_organ_ids(current_results)

    # --------------------------------------------------------
    # Read existing database if it exists
    # --------------------------------------------------------

    if database_file.exists():

        print()
        print("Existing SAF database found:")

        print(f"  {database_file}")

        existing_database = pd.read_csv(database_file)

        validate_columns(existing_database, database_file.name)

        existing_database = normalize_phantom_codes(existing_database)
        existing_database = normalize_source_organ_metadata(existing_database)
        existing_database = normalize_source_organ_ids(existing_database)
    else:

        print()
        print("No existing SAF database found.")

        print("A new database will be created.")

        existing_database = pd.DataFrame(columns=REQUIRED_COLUMNS)
        existing_database = normalize_source_organ_ids(existing_database)

    # --------------------------------------------------------
    # Check whether any complete source simulations already
    # exist in the database.
    # --------------------------------------------------------

    simulation_columns = [
        "Phantom",
        "Source Organ ID",
        "Source Type",
        "Source Energy (MeV)",
    ]

    if not existing_database.empty:

        current_simulations = (
            current_results[
                simulation_columns
            ]
            .drop_duplicates()
        )

        existing_simulations = (
            existing_database[
                simulation_columns
            ]
            .drop_duplicates()
        )

        duplicate_simulations = (
            current_simulations.merge(
                existing_simulations,
                on=simulation_columns,
                how="inner"
            )
        )

    else:

        duplicate_simulations = pd.DataFrame(
            columns=simulation_columns
        )
        
    override_duplicates = False

    if not duplicate_simulations.empty:

        print()
        print("=" * 90)
        print("DUPLICATE SAF SIMULATIONS DETECTED")
        print("=" * 90)

        print()

        print(
            f"Found {len(duplicate_simulations)} "
            "source simulation(s) already in the database."
        )

        print()
        print(
            "These may be reruns intended to improve "
            "statistical uncertainty."
        )

        print()

        for _, row in duplicate_simulations.iterrows():

            print(
                f"  {row['Phantom']} | "
                f"{row['Source Organ ID']} | "
                f"{row['Source Type']} | "
                f"{row['Source Energy (MeV)']:g} MeV"
            )

        print()
        print(
            "[1] Keep existing database results"
        )

        print(
            "[2] Replace matching target-region/method rows with new results "
            "(preserve rows absent from the current batch)"
        )

        while True:

            choice = input(
                "\nEnter 1 or 2: "
            ).strip()

            if choice == "1":

                override_duplicates = False

                print(
                    "\nKeeping existing database results."
                )

                break

            elif choice == "2":

                override_duplicates = True

                print(
                    "\nNew results will replace "
                    "the existing duplicates."
                )

                break

            else:

                print(
                    "Invalid choice. "
                    "Please enter 1 or 2."
                )
                
    # --------------------------------------------------------
    # Remove results that are already represented in the
    # existing database.
    #
    # For RBM and endosteum, Calculation Method is also checked
    # because each can have:
    #   Direct dose calculation
    #   Fluence-to-dose response functions
    # --------------------------------------------------------

    filtered_current_results, filter_statistics = (
        filter_new_results(current_results, 
                           existing_database, 
                           override_duplicates)
    )

    # --------------------------------------------------------
    # Remove only existing rows that are actually being replaced.
    #
    # IMPORTANT:
    # A source simulation may be represented by multiple result
    # batches. For example, c_geant4_dose_and_SAFs.csv may contain
    # normal target-organ rows at 0.1 MeV, while the independently
    # generated fluence-to-dose file contributes only skeletal rows
    # at 10 MeV.
    #
    # Therefore, replacing an entire source simulation would delete
    # valid target regions that are absent from the current batch.
    # Replacement is performed at the row level:
    #   Phantom + Source Organ ID + Source Type + Energy
    #   + Target Region Name + Calculation Method
    #
    # For non-skeletal rows, Calculation Method is normally blank.
    # --------------------------------------------------------

    database_to_keep = existing_database.copy()

    if override_duplicates and not duplicate_simulations.empty:

        replacement_columns = [
            "Phantom",
            "Source Organ ID",
            "Source Type",
            "Source Energy (MeV)",
            "Target Region Name",
            "Calculation Method",
        ]

        # Build unique keys for rows supplied by the current batch.
        replacement_keys = (
            current_results[replacement_columns]
            .drop_duplicates()
            .copy()
        )

        # Use an explicit sentinel for missing calculation methods
        # so non-skeletal rows can be matched consistently.
        missing_method_sentinel = "__NO_CALCULATION_METHOD__"

        existing_keys = database_to_keep[replacement_columns].copy()
        current_keys = replacement_keys.copy()

        existing_keys["Calculation Method"] = (
            existing_keys["Calculation Method"]
            .fillna(missing_method_sentinel)
            .astype(str)
        )
        current_keys["Calculation Method"] = (
            current_keys["Calculation Method"]
            .fillna(missing_method_sentinel)
            .astype(str)
        )

        # Convert key rows to tuples. This avoids a merge that could
        # multiply rows if the incoming key table contains duplicates.
        keys_to_replace = set(
            current_keys.itertuples(index=False, name=None)
        )
        existing_row_keys = list(
            existing_keys.itertuples(index=False, name=None)
        )

        rows_to_remove = pd.Series(
            [key in keys_to_replace for key in existing_row_keys],
            index=database_to_keep.index,
        )

        removed_count = int(rows_to_remove.sum())
        database_to_keep = database_to_keep.loc[~rows_to_remove].copy()

        print(
            f"\\n[REPLACE] Replaced {removed_count} existing row(s) "
            "matching target region and calculation method. "
            "Existing rows absent from the current batch were preserved."
        )

    # --------------------------------------------------------
    # Concatenate existing + new results
    # --------------------------------------------------------

    combined_database = pd.concat(
        [
            database_to_keep,
            filtered_current_results
        ],
        ignore_index=True
    )

    # --------------------------------------------------------
    # Exact duplicate protection
    # --------------------------------------------------------

    rows_before = len(combined_database)

    combined_database = (
        combined_database
        .drop_duplicates()
        .copy()
    )

    duplicate_rows_removed = (
        rows_before
        - len(combined_database)
    )

    # --------------------------------------------------------
    # Sort database using the same target-region order as the
    # TARGET_REGION_CSV, matching the target-region
    # generation script.
    # --------------------------------------------------------

    target_region_order = (
        target_region_mapping[
            "Target region"
        ]
        .tolist()
    )

    combined_database["Target Region Name"] = pd.Categorical(
        combined_database["Target Region Name"],
        categories=target_region_order,
        ordered=True,
    )

    combined_database["Calculation Method"] = pd.Categorical(
        combined_database["Calculation Method"],
        categories=[
            "Direct dose calculation",
            "Fluence-to-dose response functions",
        ],
        ordered=True,
    )

    combined_database.sort_values(
        by=[
            "Phantom",
            "Source Organ ID",
            "Source Type",
            "Source Energy (MeV)",
            "Target Region Name",
            "Calculation Method",
        ],
        inplace=True,
        ignore_index=True,
    )

    # --------------------------------------------------------
    # Write database
    # --------------------------------------------------------

    # Preserve the previous master database before overwriting it.
    if database_file.exists():
        backup_file = database_file.with_suffix(
            database_file.suffix + ".bak"
        )
        shutil.copy2(database_file, backup_file)
        print(f"Previous master database backed up to:\\n  {backup_file}")

    combined_database.to_csv(database_file, index=False)

    # ========================================================
    # SUMMARY
    # ========================================================

    print()
    print("=" * 90)
    print("SAF DATABASE UPDATE SUMMARY")
    print("=" * 90)

    print()

    # --------------------------------------------------------
    # Current batch breakdown
    # --------------------------------------------------------

    print("Current batch:")

    batch_summary = (current_results[
            ["Phantom",
             "Source Type",
             "Source Energy (MeV)",
            ]
        ]
        .drop_duplicates()
        .sort_values(
            ["Phantom",
             "Source Type",
             "Source Energy (MeV)",
            ]
        )
    )

    for _, row in batch_summary.iterrows():

        mask = (
            (current_results["Phantom"] == row["Phantom"])
            &
            (current_results["Source Type"] == row["Source Type"])
            &
            (current_results["Source Energy (MeV)"] == row["Source Energy (MeV)"])
        )

        source_count = (current_results.loc[mask,"Source Organ ID"].nunique())
        row_count = (current_results.loc[mask].shape[0])

        print(f"  {row['Phantom']} | {row['Source Type']} | {row['Source Energy (MeV)']:g} MeV")

        print(f"      Source organs : {source_count}")

        print(f"      Result rows   : {row_count}")

    print()
    
    print(f"Current result rows       : {filter_statistics['current_rows']}")

    print(f"Current source sets       : {filter_statistics['current_source_sets']}")

    print(f"Phantom types             : {filter_statistics['current_phantom_types']}")

    print(f"Existing database rows    : {len(existing_database)}")

    print()

    print(f"New source sets           : {filter_statistics['new_source_sets']}")

    print(f"Partial source sets       : {filter_statistics['partial_source_sets']}")

    print(f"Skipped source sets       : {filter_statistics['skipped_source_sets']}")

    print()

    print(f"Rows to append            : {filter_statistics['rows_to_append']}")

    print(f"Exact duplicates removed  : {duplicate_rows_removed}")

    print(f"Final database rows       : {len(combined_database)}")
    print()

    print("Database:")

    print(f"  {database_file}")
      
    # --------------------------------------------------------
    # Basic database summary
    # --------------------------------------------------------

    print()
    print("Database summary:")

    print(f"  Phantoms           : "
          f"{combined_database['Phantom'].nunique()}"
    )

    print(f"  Source organs      : "
          f"{combined_database['Source Organ ID'].nunique()}"
    )

    print(f"  Source types       : "
          f"{combined_database['Source Type'].nunique()}"
    )

    print(f"  Energies           : "
          f"{combined_database['Source Energy (MeV)'].nunique()}"
    )

    print(f"  Particle history counts    : "
      f"{combined_database['Number of Particles'].nunique()}"
    )
    
    print(f"  Target regions     : "
          f"{combined_database['Target Region Name'].nunique()}"
    )

    print(f"  Total database rows: {len(combined_database)}")

    print()
    print("=" * 90)
    print(f"{simulation_code} SAF DATABASE UPDATE COMPLETE")
    print("=" * 90)

    return combined_database