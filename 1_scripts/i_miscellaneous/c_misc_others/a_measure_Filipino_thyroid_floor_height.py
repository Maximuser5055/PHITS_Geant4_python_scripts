from pathlib import Path
import numpy as np
import pandas as pd


# ============================================================
# USER CONFIGURATION
# ============================================================

# NODE coordinates are in centimeters.
NODE_UNIT = "cm"

# Adult Filipino phantom files
PHANTOMS = {
    "Male": {
        "node": Path(
            r"/home/clarence/Geant4_SAF_Calculations/"
            r"PHITS_Geant4_python_scripts/2_phits/phantoms/"
            r"Filipino-MRCP-AM.node"
        ),
        "ele": Path(
            r"/home/clarence/Geant4_SAF_Calculations/"
            r"PHITS_Geant4_python_scripts/2_phits/phantoms/"
            r"Filipino-MRCP-AM.ele"
        ),
    },
    "Female": {
        "node": Path(
            r"/home/clarence/Geant4_SAF_Calculations/"
            r"PHITS_Geant4_python_scripts/2_phits/phantoms/"
            r"Filipino-MRCP-AF.node"
        ),
        "ele": Path(
            r"/home/clarence/Geant4_SAF_Calculations/"
            r"PHITS_Geant4_python_scripts/2_phits/phantoms/"
            r"Filipino-MRCP-AF.ele"
        ),
    },
}

ORGAN_ID_NAMES_FILE = Path(
    r"/home/clarence/Geant4_SAF_Calculations/"
    r"PHITS_Geant4_python_scripts/5_other_input_files/"
    r"organ_ID_names.csv"
)

# Number of ELE records to process at a time.
CHUNK_SIZE = 500_000


# ============================================================
# INPUT READING
# ============================================================

def load_organ_ids(filename):
    """Return {organ_name: organ_id}, using the organ_ID_names.csv file."""
    df = pd.read_csv(filename)
    df.columns = [str(c).strip().lstrip("\ufeff") for c in df.columns]

    required = {"organ_id", "name"}
    if not required.issubset(df.columns):
        raise ValueError(
            f"{filename} must contain columns: {sorted(required)}"
        )

    matches = df[
        df["name"].astype(str).str.strip().str.casefold() == "thyroid"
    ]

    if matches.empty:
        raise ValueError(
            "Could not find an organ named 'Thyroid' in "
            f"{filename}. Check the organ-name entry."
        )

    if len(matches) > 1:
        raise ValueError(
            "More than one 'Thyroid' entry was found in "
            f"{filename}: {matches['organ_id'].tolist()}"
        )

    return int(matches.iloc[0]["organ_id"])


def read_node_file(filename):
    """Read the 3D NODE coordinates into an array indexed by node ID."""
    print(f"Reading NODE file: {filename}")

    with open(filename, "r") as file:
        for line in file:
            line = line.strip()
            if line and not line.startswith("#"):
                header = line.split()
                n_nodes = int(header[0])
                dimension = int(header[1])
                break
        else:
            raise ValueError(f"No NODE header found in {filename}")

        if dimension != 3:
            raise ValueError(f"{filename} is not a 3D NODE file.")

        coordinates = np.full((n_nodes + 1, 3), np.nan, dtype=np.float64)

        count = 0
        for line in file:
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split()
            node_id = int(parts[0])
            coordinates[node_id] = [
                float(parts[1]),
                float(parts[2]),
                float(parts[3]),
            ]
            count += 1

    if count != n_nodes:
        raise ValueError(
            f"Expected {n_nodes} nodes in {filename}, but read {count}."
        )

    if NODE_UNIT != "cm":
        raise ValueError("This script assumes NODE_UNIT = 'cm'.")

    return coordinates


def read_ele_header(file):
    """Read and return the number of elements and nodes per element."""
    for line in file:
        line = line.strip()
        if line and not line.startswith("#"):
            parts = line.split()
            return int(parts[0]), int(parts[1])

    raise ValueError("No ELE header found.")


# ============================================================
# MEASUREMENTS
# ============================================================

def calculate_phantom_measurements(node_file, ele_file, thyroid_id):
    coordinates = read_node_file(node_file)

    valid_coordinates = coordinates[~np.isnan(coordinates[:, 2])]
    z_min_cm = float(np.min(valid_coordinates[:, 2]))
    z_max_cm = float(np.max(valid_coordinates[:, 2]))

    # Assume the feet/floor are at maximum Z and the head is at minimum Z.
    floor_z_cm = z_max_cm
    top_z_cm = z_min_cm

    # Keep the total-height calculation unchanged.
    total_height_cm = z_max_cm - z_min_cm

    print(f"Reading ELE file: {ele_file}")
    thyroid_node_id_set = set()

    with open(ele_file, "r") as file:
        n_elements, nodes_per_element = read_ele_header(file)

        if nodes_per_element != 4:
            raise ValueError(
                f"{ele_file} contains {nodes_per_element} nodes per element; "
                "this script expects tetrahedral elements (4 nodes)."
            )

        chunk = []
        processed = 0

        def process_chunk(lines):
            if not lines:
                return

            # ELE columns: element_id, node_1, node_2, node_3, node_4,
            #              material_id
            data = np.fromstring(
                "\n".join(lines), sep=" ", dtype=np.int64
            ).reshape(-1, 6)

            thyroid_elements = data[data[:, 5] == thyroid_id]
            if thyroid_elements.size:
                thyroid_node_id_set.update(
                    thyroid_elements[:, 1:5].ravel().tolist()
                )

        for line in file:
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            chunk.append(line)

            if len(chunk) >= CHUNK_SIZE:
                process_chunk(chunk)
                processed += len(chunk)
                chunk.clear()

                if processed % 2_000_000 < CHUNK_SIZE:
                    print(f"  Processed {processed:,} / {n_elements:,} elements")

        process_chunk(chunk)

    if not thyroid_node_id_set:
        raise ValueError(
            f"No ELE elements were found for thyroid organ ID {thyroid_id} "
            f"in {ele_file}. Check the organ ID mapping."
        )

    thyroid_node_id_array = np.fromiter(
        sorted(thyroid_node_id_set), dtype=np.int64
    )
    thyroid_coordinates = coordinates[thyroid_node_id_array]

    if np.isnan(thyroid_coordinates).any():
        raise ValueError(
            "Some thyroid elements reference node IDs without coordinates."
        )

    # Mean Z coordinate of the unique nodes belonging to thyroid elements.
    # This represents the average vertical position of the thyroid mesh.
    mean_thyroid_z_cm = float(np.mean(thyroid_coordinates[:, 2]))

    # Distance from the thyroid's mean Z position to the floor at maximum Z.
    thyroid_to_floor_cm = floor_z_cm - mean_thyroid_z_cm

    return {
        "floor_z_cm": floor_z_cm,
        "top_z_cm": top_z_cm,
        "total_height_cm": total_height_cm,
        "mean_thyroid_z_cm": mean_thyroid_z_cm,
        "thyroid_to_floor_cm": thyroid_to_floor_cm,
        "thyroid_node_count": len(thyroid_node_id_array),
    }


# ============================================================
# MAIN
# ============================================================

def main():
    thyroid_id = load_organ_ids(ORGAN_ID_NAMES_FILE)

    print("=" * 72)
    print("ADULT FILIPINO PHANTOM: THYROID-TO-FLOOR HEIGHT AND TOTAL HEIGHT")
    print("=" * 72)
    print(f"Thyroid organ ID: {thyroid_id}")
    print("All measurements are in cm.\n")

    results = {}

    for sex, files in PHANTOMS.items():
        print("-" * 72)
        print(sex)
        print("-" * 72)

        result = calculate_phantom_measurements(
            files["node"],
            files["ele"],
            thyroid_id,
        )
        results[sex] = result

        print(f"Floor Z coordinate (maximum Z): {result['floor_z_cm']:.3f} cm")
        print(f"Head Z coordinate (minimum Z):  {result['top_z_cm']:.3f} cm")
        print(f"Average total phantom height:   {result['total_height_cm']:.3f} cm")
        print(f"Mean thyroid Z coordinate:      {result['mean_thyroid_z_cm']:.3f} cm")
        print(f"Average thyroid-to-floor height:{result['thyroid_to_floor_cm']:8.3f} cm")
        print(f"Unique thyroid mesh nodes:      {result['thyroid_node_count']:,}")

    print("\n" + "=" * 72)
    print("SUMMARY")
    print("=" * 72)
    print(f"{'Phantom':<12}{'Thyroid-to-floor (cm)':>24}{'Total height (cm)':>22}")
    print("-" * 58)

    for sex in ("Male", "Female"):
        result = results[sex]
        print(
            f"{sex:<12}"
            f"{result['thyroid_to_floor_cm']:>24.3f}"
            f"{result['total_height_cm']:>22.3f}"
        )

    # Arithmetic mean of the male and female phantom measurements.
    average_thyroid_floor_cm = np.mean([
        results["Male"]["thyroid_to_floor_cm"],
        results["Female"]["thyroid_to_floor_cm"],
    ])
    average_total_height_cm = np.mean([
        results["Male"]["total_height_cm"],
        results["Female"]["total_height_cm"],
    ])

    print("-" * 58)
    print(
        f"{'Average':<12}"
        f"{average_thyroid_floor_cm:>24.3f}"
        f"{average_total_height_cm:>22.3f}"
    )

    print("\nNote:")
    print(
        "Thyroid-to-floor height is calculated as the maximum Z coordinate "
        "(feet/floor, assumed) minus the mean Z coordinate of the unique "
        "nodes belonging to thyroid tetrahedral elements."
    )
    print(
        "Total phantom height is the maximum Z coordinate minus the "
        "minimum Z coordinate of all phantom nodes."
    )


if __name__ == "__main__":
    main()
