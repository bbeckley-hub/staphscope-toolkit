#!/usr/bin/env python3
"""
staphscope_itol.py

Generate iTOL annotation datasets from StaphScope final report outputs.

Author: Brown Beckley <brownbeckley94@gmail.com>
Have an idea to support RESEARCH? Let's discuss!

This script reads the CSV files produced by StaphScope (sample_overview.csv,
amr_genes.csv, virulence_genes.csv, mutations.csv, bacmet_genes.csv,
plasmid_replicons.csv) and creates iTOL-ready colour strip and binary
dataset files that can be dragged directly into iTOL for tree annotation.

All binary datasets auto‑select the top N most frequent entries (by the
'Count' column) unless overridden by custom lists. This ensures that the
output always contains meaningful data, even if the user does not provide
a specific gene list.

Configuration can be provided via command‑line arguments or a YAML/JSON
config file (--config). Command‑line arguments take precedence over the
config file, which takes precedence over built‑in defaults.

Paths in the config file can use '~' for the home directory, or be relative
to the current working directory.

EXAMPLES
--------

1. Generate all datasets with default settings (auto‑select top 10 per
   binary category):
   $ python staphscope_itol.py --input_dir /path/to/Staphscope_final_report

2. Generate only colour strips, skipping all binary datasets:
   $ python staphscope_itol.py --input_dir ./ --skip_amr --skip_vir \\
       --skip_mut --skip_bac --skip_plasmid

3. Limit the ST colour strip to the top 15 most frequent ST types
   (all others are grouped into "Other"):
   $ python staphscope_itol.py --input_dir ./ --top_st 15

4. Limit the spa colour strip to the top 5 spa types:
   $ python staphscope_itol.py --input_dir ./ --top_spa 5

5. Use a custom list of AMR genes (exact names from amr_genes.csv,
   including parentheses). Note the quotes to protect parentheses:
   $ python staphscope_itol.py --input_dir ./ 
       --custom_amr "mecA,blaZ,ermA,ermC,tet(M),tet(K)"

6. Use a custom list of mutations (Gene_Mutation format from mutations.csv):
   $ python staphscope_itol.py --input_dir ./ 
       --custom_mut gyrA_S84L,parC_S80Y,rpoB_H481N

7. Use custom bacmet genes (exact names from bacmet_genes.csv,
   including suffixes like -BAC0078):
   $ python staphscope_itol.py --input_dir ./ 
       --custom_bac copA-BAC0078,norB-BAC0283,fecD-BAC0163

8. Use custom plasmid replicons (exact names from plasmid_replicons.csv,
   including the full identifiers):
   $ python staphscope_itol.py --input_dir ./ 
       --custom_plasmid "rep22_1b_repB(pAMalpha1),rep20_3_rep(pTW20)"

9. Change the number of auto‑selected items for all binary datasets
   (default is 10):
   $ python staphscope_itol.py --input_dir ./ --n_top 15

10. Use a configuration file (YAML or JSON) to store all settings.
    Example YAML file (my_config.yaml):
    ------------------------------
    input_dir: /path/to/report
    output_dir: my_itol_output
    top_st: 15
    top_spa: 10
    n_top: 12
    custom_amr: "mecA,blaZ,ermA,ermC,tet(M),tet(K),aac(6')-Ie/aph(2'')-Ia"
    skip_vir: true
    skip_plasmid: true
    ------------------------------
    Then run:
    $ python staphscope_itol.py --config my_config.yaml

11. Combine command‑line and config: command‑line overrides config.
    For example, if the config sets top_st: 20 and you run
    $ python staphscope_itol.py --config my_config.yaml --top_st 5
    then top_st will be 5.

12. Skip a specific category by setting its skip flag to true in the config
    or using --skip_<category> on the command line.

For full details on each argument, see the help output:
$ python staphscope_itol.py --help
"""

import argparse
import pandas as pd
import sys
import json
from pathlib import Path
from collections import defaultdict
import itertools

# ----------------------------------------------------------------------
# Colour palettes
# ----------------------------------------------------------------------

CATEGORICAL_COLOURS = [
    "#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a",
    "#d62728", "#ff9896", "#9467bd", "#c5b0d5", "#8c564b", "#c49c94",
    "#e377c2", "#f7b6d2", "#7f7f7f", "#c7c7c7", "#bcbd22", "#dbdb8d",
    "#17becf", "#9edae5",
    "#8dd3c7", "#ffffb3", "#bebada", "#fb8072", "#80b1d3", "#fdb462",
    "#b3de69", "#fccde5", "#d9d9d9", "#bc80bd", "#ccebc5", "#ffed6f",
    "#a6cee3", "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99", "#e31a1c",
    "#fdbf6f", "#ff7f00", "#cab2d6", "#6a3d9a", "#ffff99", "#b15928",
    "#fbb4ae", "#b3cde3", "#ccebc5", "#decbe4", "#fed9a6", "#ffffcc",
    "#e5d8bd", "#fddaec", "#f2f2f2", "#b3e2cd", "#fdcdac", "#cbd5e8",
    "#f4cae4", "#e6f5c9", "#fff2ae", "#f1e2cc", "#cccccc", "#88dbf2",
    "#9e9ac8", "#c7e9c0", "#fdc086", "#ffff99", "#386cb0", "#beaed4",
    "#f0027f", "#bf5b17", "#666666", "#1b9e77", "#d95f02", "#7570b3",
    "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#b3b3b3", "#8c8c8c"
]

BINARY_FIELD_COLOURS = [
    "#e6194b", "#3cb44b", "#ffe119", "#4363d8", "#f58231",
    "#911eb4", "#46f0f0", "#f032e6", "#bcf60c", "#fabebe",
    "#008080", "#e6beff", "#9a6324", "#aaffc3", "#ffd8b1",
    "#800000", "#aaaaaa", "#ff69b4", "#00ced1", "#ffb6c1",
    "#dda0dd", "#b0c4de", "#6b8e23", "#ff4500", "#00ff7f",
    "#8b0000", "#20b2aa", "#ff6f00", "#7b2d8b", "#6e6e6e"
]

UNKNOWN_COLOUR = "#aaaaaa"
OTHER_COLOUR = "#d3d3d3"

# ----------------------------------------------------------------------
# Configuration loader
# ----------------------------------------------------------------------

def load_config(filepath):
    """
    Load a YAML or JSON configuration file.

    Args:
        filepath (str): Path to the configuration file.

    Returns:
        dict: Configuration dictionary.

    Raises:
        SystemExit: If the file cannot be parsed or does not exist.
    """
    path = Path(filepath)
    if not path.exists():
        sys.exit(f"Error: Config file '{filepath}' not found.")

    with open(path, 'r') as f:
        content = f.read()

    # Try YAML first (requires pyyaml)
    try:
        import yaml
        config = yaml.safe_load(content)
        if config is None:
            return {}
        return config
    except ImportError:
        # Fallback to JSON
        try:
            config = json.loads(content)
            return config
        except json.JSONDecodeError as e:
            sys.exit(f"Error: Could not parse config file '{filepath}' as JSON: {e}")
    except Exception as e:
        sys.exit(f"Error parsing config file '{filepath}': {e}")

# ----------------------------------------------------------------------
# CSV loading helpers
# ----------------------------------------------------------------------

def load_csv_safe(filepath, required_cols=None):
    """
    Load a CSV file with error handling.

    Args:
        filepath (Path): Path to the CSV file.
        required_cols (list, optional): List of columns that must exist.

    Returns:
        pandas.DataFrame or None: The loaded DataFrame, or None if the file
        does not exist or is invalid.
    """
    if not filepath.exists():
        return None
    try:
        df = pd.read_csv(filepath)
        if required_cols:
            missing = [c for c in required_cols if c not in df.columns]
            if missing:
                print(f"Warning: {filepath.name} missing columns: {missing}")
                return None
        return df
    except Exception as e:
        print(f"Error reading {filepath.name}: {e}")
        return None

# ----------------------------------------------------------------------
# iTOL writers
# ----------------------------------------------------------------------

def write_itol_colourstrip(sample_ids, category_values, dataset_label, outfile,
                           palette, top_n=None, group_other_label="Other",
                           unknown_label="Unknown"):
    """
    Write an iTOL colour strip dataset.

    Args:
        sample_ids (list): List of sample identifiers (order preserved).
        category_values (dict): Mapping from sample ID to category string.
        dataset_label (str): Label for the dataset (appears in iTOL legend).
        outfile (Path): Output file path.
        palette (list): List of hex colour codes.
        top_n (int, optional): Keep only the top N categories; others become
            'Other'. If 0 or None, keep all.
        group_other_label (str): Label for grouped 'Other' category.
        unknown_label (str): Label for unknown/missing values.
    """
    freq = defaultdict(int)
    for v in category_values.values():
        if pd.isna(v) or str(v).strip() in ("", "-", "Not Assigned"):
            freq[unknown_label] += 1
        else:
            freq[str(v)] += 1

    if top_n and top_n > 0 and len(freq) > top_n:
        sorted_items = sorted(freq.items(), key=lambda x: x[1], reverse=True)
        top_vals = [item[0] for item in sorted_items[:top_n]]
        other_count = sum(count for val, count in sorted_items[top_n:])
        new_freq = {}
        for val, count in sorted_items[:top_n]:
            new_freq[val] = count
        if other_count > 0:
            new_freq[group_other_label] = other_count
        freq = new_freq

    unique_vals = list(freq.keys())
    colour_map = {}
    palette_iter = iter(palette)
    for val in unique_vals:
        if val in (unknown_label, group_other_label):
            continue
        colour_map[val] = next(palette_iter, UNKNOWN_COLOUR)
    colour_map[unknown_label] = UNKNOWN_COLOUR
    colour_map[group_other_label] = OTHER_COLOUR

    legend_vals = [val for val, cnt in sorted(freq.items(), key=lambda x: x[1], reverse=True)]
    legend_shapes = ["1"] * len(legend_vals)
    legend_colours = [colour_map[val] for val in legend_vals]
    legend_labels = legend_vals

    with open(outfile, 'w') as f:
        f.write("DATASET_COLORSTRIP\n")
        f.write("SEPARATOR TAB\n")
        f.write(f"DATASET_LABEL\t{dataset_label}\n")
        f.write("COLOR\t#ffcc00\n")
        f.write("STRIP_WIDTH\t50\n")
        f.write("MARGIN\t5\n")
        f.write("BORDER_WIDTH\t1\n")
        f.write("BORDER_COLOR\t#000000\n")
        f.write("SHOW_INTERNAL\t0\n")
        f.write("\n")
        f.write(f"LEGEND_TITLE\t{dataset_label}\n")
        f.write("LEGEND_SHAPES\t" + "\t".join(legend_shapes) + "\n")
        f.write("LEGEND_COLORS\t" + "\t".join(legend_colours) + "\n")
        f.write("LEGEND_LABELS\t" + "\t".join(legend_labels) + "\n")
        f.write("\n")
        f.write("DATA\n")
        for sample in sample_ids:
            val = category_values.get(sample, unknown_label)
            if pd.isna(val):
                val = unknown_label
            else:
                val = str(val).strip()
                if val in ("", "-", "Not Assigned"):
                    val = unknown_label
                if val not in colour_map:
                    val = group_other_label
            colour = colour_map.get(val, UNKNOWN_COLOUR)
            f.write(f"{sample}\t{colour}\n")

def write_itol_binary(sample_ids, field_data, dataset_label, outfile,
                      field_colours=None):
    """
    Write an iTOL binary dataset.

    Args:
        sample_ids (list): List of sample identifiers (order preserved).
        field_data (dict): Mapping from sample ID to a dict of {field: 0/1}.
        dataset_label (str): Label for the dataset.
        outfile (Path): Output file path.
        field_colours (list, optional): List of hex colours for each field.
            If None, a default palette is used cyclically.
    """
    fields = []
    for sample in sample_ids:
        if sample in field_data:
            fields = list(field_data[sample].keys())
            break
    if not fields:
        print(f"Warning: No data to write for {dataset_label}. Skipping.")
        return

    if field_colours is None:
        field_colours = BINARY_FIELD_COLOURS[:len(fields)]
        if len(fields) > len(BINARY_FIELD_COLOURS):
            field_colours = list(itertools.islice(
                itertools.cycle(BINARY_FIELD_COLOURS), len(fields)
            ))
    else:
        if len(field_colours) < len(fields):
            field_colours = field_colours + BINARY_FIELD_COLOURS[:len(fields)-len(field_colours)]

    with open(outfile, 'w') as f:
        f.write("DATASET_BINARY\n")
        f.write("SEPARATOR\tTAB\n")
        f.write(f"DATASET_LABEL\t{dataset_label}\n")
        f.write("COLOR\t#ff0000\n")
        f.write("\n")
        f.write("FIELD_LABELS\t" + "\t".join(fields) + "\n")
        f.write("FIELD_COLORS\t" + "\t".join(field_colours) + "\n")
        f.write("FIELD_SHAPES\t" + "\t".join(["1"] * len(fields)) + "\n")
        f.write("\n")
        f.write(f"LEGEND_TITLE\t{dataset_label}\n")
        f.write("LEGEND_LABELS\t" + "\t".join(fields) + "\n")
        f.write("LEGEND_COLORS\t" + "\t".join(field_colours) + "\n")
        f.write("LEGEND_SHAPES\t" + "\t".join(["1"] * len(fields)) + "\n")
        f.write("\n")
        f.write("DATA\n")
        for sample in sample_ids:
            row = field_data.get(sample, {})
            values = [str(row.get(f, 0)) for f in fields]
            f.write(sample + "\t" + "\t".join(values) + "\n")

# ----------------------------------------------------------------------
# Binary matrix builders
# ----------------------------------------------------------------------

def build_gene_presence_matrix(sample_ids, gene_csv, gene_list=None, n_top=10,
                               gene_col="Gene", genomes_col="Genomes",
                               count_col="Count"):
    """
    Build a presence/absence matrix for genes.

    If gene_list is None, the top n_top genes by Count are selected.

    Args:
        sample_ids (list): List of all sample IDs.
        gene_csv (pandas.DataFrame): The gene-centric CSV (e.g., amr_genes.csv).
        gene_list (list, optional): Specific genes to include.
        n_top (int): Number of top genes to select if gene_list is None.
        gene_col (str): Column name for gene identifiers.
        genomes_col (str): Column name containing semicolon-separated genome IDs.
        count_col (str): Column name for frequency count.

    Returns:
        dict: {sample_id: {gene: 0/1}} or None if no data.
    """
    if gene_csv is None:
        return None

    if gene_list is None:
        gene_csv_sorted = gene_csv.sort_values(by=count_col, ascending=False)
        selected = gene_csv_sorted[gene_col].head(n_top).tolist()
        gene_list = list(dict.fromkeys(selected))
        if not gene_list:
            print(f"Warning: No genes found in {gene_csv} to select.")
            return None
        print(f"Auto-selected top {len(gene_list)} genes: {', '.join(gene_list)}")
    else:
        gene_list = [g.strip() for g in gene_list]

    gene_to_samples = {}
    for _, row in gene_csv.iterrows():
        gene = str(row[gene_col]).strip()
        if gene not in gene_list:
            continue
        genomes = row[genomes_col]
        if pd.isna(genomes) or genomes == "":
            continue
        samples = set([s.strip() for s in str(genomes).split(';') if s.strip()])
        gene_to_samples[gene] = samples

    matrix = {}
    for sample in sample_ids:
        row = {}
        for gene in gene_list:
            if gene in gene_to_samples:
                row[gene] = 1 if sample in gene_to_samples[gene] else 0
            else:
                row[gene] = 0
        matrix[sample] = row
    return matrix

def build_mutation_presence_matrix(sample_ids, mutations_csv, mutation_list=None,
                                   n_top=10, gene_col="Gene", mut_col="Mutation",
                                   genomes_col="Genomes", count_col="Count"):
    """
    Build a presence/absence matrix for mutations.

    Mutation IDs are created as Gene_Mutation (e.g., gyrA_S84L).
    If mutation_list is None, the top n_top mutations by Count are selected.

    Args:
        sample_ids (list): List of all sample IDs.
        mutations_csv (pandas.DataFrame): The mutations.csv DataFrame.
        mutation_list (list, optional): Specific mutation IDs to include.
        n_top (int): Number of top mutations to select if mutation_list is None.
        gene_col (str): Column name for gene.
        mut_col (str): Column name for mutation.
        genomes_col (str): Column name containing semicolon-separated genome IDs.
        count_col (str): Column name for frequency count.

    Returns:
        dict: {sample_id: {mutation_id: 0/1}} or None if no data.
    """
    if mutations_csv is None:
        return None

    df = mutations_csv.copy()
    df['mutation_id'] = df[gene_col].astype(str) + "_" + df[mut_col].astype(str)

    if mutation_list is None:
        df_sorted = df.sort_values(by=count_col, ascending=False)
        selected = df_sorted['mutation_id'].head(n_top).tolist()
        mutation_list = list(dict.fromkeys(selected))
        if not mutation_list:
            print("Warning: No mutations found to select.")
            return None
        print(f"Auto-selected top {len(mutation_list)} mutations: {', '.join(mutation_list)}")
    else:
        mutation_list = [m.strip() for m in mutation_list]

    mut_to_samples = {}
    for _, row in df.iterrows():
        mut_id = row['mutation_id']
        if mut_id not in mutation_list:
            continue
        genomes = row[genomes_col]
        if pd.isna(genomes) or genomes == "":
            continue
        samples = set([s.strip() for s in str(genomes).split(';') if s.strip()])
        mut_to_samples[mut_id] = samples

    matrix = {}
    for sample in sample_ids:
        row = {}
        for mut_id in mutation_list:
            if mut_id in mut_to_samples:
                row[mut_id] = 1 if sample in mut_to_samples[mut_id] else 0
            else:
                row[mut_id] = 0
        matrix[sample] = row
    return matrix

# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------

def main():
    # Define built-in defaults (used if not provided by config or command-line)
    DEFAULTS = {
        'input_dir': '.',
        'output_dir': 'StaphScope_itol_data',
        'top_st': 0,
        'top_spa': 0,
        'skip_st': False,
        'skip_spa': False,
        'skip_sccmec': False,
        'skip_agr': False,
        'skip_mrsa': False,
        'skip_amr': False,
        'skip_vir': False,
        'skip_mut': False,
        'skip_bac': False,
        'skip_plasmid': False,
        'custom_amr': None,
        'custom_vir': None,
        'custom_mut': None,
        'custom_bac': None,
        'custom_plasmid': None,
        'n_top': 10,
    }

    parser = argparse.ArgumentParser(
        description=(
            "Generate iTOL annotation datasets from StaphScope reports. "
            "See the module docstring for detailed examples."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__  # Use the module docstring as epilog
    )

    # Use argparse.SUPPRESS for all arguments so we can detect which were provided.
    parser.add_argument("--config", help="Path to a YAML or JSON configuration file.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--input_dir", help="Path to StaphScope final report directory.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--output_dir", help="Output directory for iTOL files.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--top_st", type=int,
                        help="Keep top N STs, group rest as 'Other' (0 = all).",
                        default=argparse.SUPPRESS)
    parser.add_argument("--top_spa", type=int,
                        help="Keep top N spa types, group rest as 'Other' (0 = all).",
                        default=argparse.SUPPRESS)

    # Skip flags (store_true)
    parser.add_argument("--skip_st", action="store_true", help="Skip ST colour strip.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--skip_spa", action="store_true", help="Skip spa colour strip.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--skip_sccmec", action="store_true", help="Skip SCCmec colour strip.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--skip_agr", action="store_true", help="Skip agr colour strip.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--skip_mrsa", action="store_true", help="Skip MRSA status colour strip.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--skip_amr", action="store_true", help="Skip AMR binary dataset.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--skip_vir", action="store_true", help="Skip virulence binary dataset.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--skip_mut", action="store_true", help="Skip mutations binary dataset.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--skip_bac", action="store_true", help="Skip bacmet binary dataset.",
                        default=argparse.SUPPRESS)
    parser.add_argument("--skip_plasmid", action="store_true", help="Skip plasmid replicon binary dataset.",
                        default=argparse.SUPPRESS)

    parser.add_argument("--custom_amr", type=str,
                        help="Comma-separated list of AMR genes (exact names).",
                        default=argparse.SUPPRESS)
    parser.add_argument("--custom_vir", type=str,
                        help="Comma-separated list of virulence genes (exact names).",
                        default=argparse.SUPPRESS)
    parser.add_argument("--custom_mut", type=str,
                        help="Comma-separated list of mutation IDs (e.g., gyrA_S84L).",
                        default=argparse.SUPPRESS)
    parser.add_argument("--custom_bac", type=str,
                        help="Comma-separated list of bacmet genes (exact names).",
                        default=argparse.SUPPRESS)
    parser.add_argument("--custom_plasmid", type=str,
                        help="Comma-separated list of plasmid replicons (exact names).",
                        default=argparse.SUPPRESS)

    parser.add_argument("--n_top", type=int,
                        help="Number of top genes/mutations to select for auto-selection.",
                        default=argparse.SUPPRESS)

    args = parser.parse_args()

    # Load config if provided
    config = {}
    if hasattr(args, 'config'):
        config = load_config(args.config)
        print(f"Loaded config from: {args.config}")

    # Merge: start with DEFAULTS, update with config, then with command-line
    final = DEFAULTS.copy()

    # Update with config (handle lists by joining with commas)
    for key, value in config.items():
        if key in final:
            if isinstance(value, list):
                final[key] = ','.join(str(v) for v in value)
            else:
                final[key] = value
        else:
            print(f"Warning: Unknown config key '{key}' ignored.")

    # Override with command-line arguments (only those that were provided)
    for key, value in vars(args).items():
        if key == 'config':
            continue
        if hasattr(args, key):
            final[key] = value

    # Now final contains all settings.
    # Expand user home directory (e.g., ~/) for input_dir and output_dir
    input_dir = Path(final['input_dir']).expanduser()
    if not input_dir.exists():
        sys.exit(f"Error: Input directory '{input_dir}' does not exist.")

    out_dir = Path(final['output_dir']).expanduser()
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load sample overview (required)
    sample_csv = input_dir / "sample_overview.csv"
    if not sample_csv.exists():
        sys.exit(f"Error: {sample_csv} not found. This file is required.")
    df_samples = pd.read_csv(sample_csv)
    if 'Sample' not in df_samples.columns:
        sys.exit("Error: sample_overview.csv missing 'Sample' column.")
    sample_ids = df_samples['Sample'].tolist()
    print(f"Loaded {len(sample_ids)} samples from {sample_csv}")

    # Load optional CSVs
    amr_csv = load_csv_safe(input_dir / "amr_genes.csv",
                            required_cols=["Gene", "Genomes", "Count"])
    vir_csv = load_csv_safe(input_dir / "virulence_genes.csv",
                            required_cols=["Gene", "Genomes", "Count"])
    mut_csv = load_csv_safe(input_dir / "mutations.csv",
                            required_cols=["Gene", "Mutation", "Genomes", "Count"])
    bac_csv = load_csv_safe(input_dir / "bacmet_genes.csv",
                            required_cols=["Gene", "Genomes", "Count"])
    plasmid_csv = load_csv_safe(input_dir / "plasmid_replicons.csv",
                                required_cols=["Gene", "Genomes", "Count"])

    # ------------------------------------------------------------------
    # Colour strips
    # ------------------------------------------------------------------
    if not final['skip_st']:
        print("Generating ST colour strip...")
        st_values = {row['Sample']: str(row.get('MLST', '')) for _, row in df_samples.iterrows()}
        outfile = out_dir / "StaphScope_ST.txt"
        write_itol_colourstrip(
            sample_ids, st_values, "ST Types", outfile,
            CATEGORICAL_COLOURS, top_n=final['top_st'],
            group_other_label="Other", unknown_label="Unknown"
        )
        print(f"  -> {outfile}")

    if not final['skip_spa']:
        print("Generating spa colour strip...")
        spa_values = {}
        for _, row in df_samples.iterrows():
            spa = str(row.get('spa_Type', ''))
            if not spa.startswith('t') or spa == '-' or spa == '':
                spa = "Others"
            spa_values[row['Sample']] = spa
        outfile = out_dir / "StaphScope_spa.txt"
        write_itol_colourstrip(
            sample_ids, spa_values, "Spa Types", outfile,
            CATEGORICAL_COLOURS, top_n=final['top_spa'],
            group_other_label="Others", unknown_label="Unknown"
        )
        print(f"  -> {outfile}")

    if not final['skip_sccmec']:
        print("Generating SCCmec colour strip...")
        sccmec_values = {row['Sample']: str(row.get('SCCmec_Type', '')) for _, row in df_samples.iterrows()}
        outfile = out_dir / "StaphScope_SCCmec.txt"
        write_itol_colourstrip(
            sample_ids, sccmec_values, "SCCmec Types", outfile,
            CATEGORICAL_COLOURS, top_n=0,
            group_other_label="Other", unknown_label="Unknown"
        )
        print(f"  -> {outfile}")

    if not final['skip_agr']:
        print("Generating agr colour strip...")
        agr_values = {row['Sample']: str(row.get('agr_Type', '')) for _, row in df_samples.iterrows()}
        outfile = out_dir / "StaphScope_agr.txt"
        write_itol_colourstrip(
            sample_ids, agr_values, "agr Types", outfile,
            CATEGORICAL_COLOURS, top_n=0,
            group_other_label="Other", unknown_label="Unknown"
        )
        print(f"  -> {outfile}")

    if not final['skip_mrsa']:
        print("Generating MRSA status colour strip...")
        mrsa_values = {row['Sample']: str(row.get('MRSA_Status', '')) for _, row in df_samples.iterrows()}
        outfile = out_dir / "StaphScope_MRSA.txt"
        write_itol_colourstrip(
            sample_ids, mrsa_values, "MRSA Status", outfile,
            CATEGORICAL_COLOURS, top_n=0,
            group_other_label="Other", unknown_label="Unknown"
        )
        print(f"  -> {outfile}")

    # ------------------------------------------------------------------
    # Binary datasets
    # ------------------------------------------------------------------
    n_top = final['n_top']

    if not final['skip_amr'] and amr_csv is not None:
        print("Generating AMR binary dataset...")
        gene_list = final['custom_amr'].split(',') if final['custom_amr'] else None
        matrix = build_gene_presence_matrix(sample_ids, amr_csv, gene_list, n_top=n_top)
        if matrix:
            outfile = out_dir / "StaphScope_AMR_binary.txt"
            write_itol_binary(sample_ids, matrix, "AMR Genes", outfile)
            print(f"  -> {outfile}")
        else:
            print("  No AMR data generated.")
    elif not final['skip_amr']:
        print("AMR CSV not found. Skipping.")

    if not final['skip_vir'] and vir_csv is not None:
        print("Generating virulence binary dataset...")
        gene_list = final['custom_vir'].split(',') if final['custom_vir'] else None
        matrix = build_gene_presence_matrix(sample_ids, vir_csv, gene_list, n_top=n_top)
        if matrix:
            outfile = out_dir / "StaphScope_Virulence_binary.txt"
            write_itol_binary(sample_ids, matrix, "Virulence Genes", outfile)
            print(f"  -> {outfile}")
        else:
            print("  No virulence data generated.")
    elif not final['skip_vir']:
        print("Virulence CSV not found. Skipping.")

    if not final['skip_mut'] and mut_csv is not None:
        print("Generating mutations binary dataset...")
        mut_list = final['custom_mut'].split(',') if final['custom_mut'] else None
        matrix = build_mutation_presence_matrix(sample_ids, mut_csv, mut_list, n_top=n_top)
        if matrix:
            outfile = out_dir / "StaphScope_Mutations_binary.txt"
            write_itol_binary(sample_ids, matrix, "Mutations", outfile)
            print(f"  -> {outfile}")
        else:
            print("  No mutation data generated.")
    elif not final['skip_mut']:
        print("Mutations CSV not found. Skipping.")

    if not final['skip_bac'] and bac_csv is not None:
        print("Generating bacmet binary dataset...")
        gene_list = final['custom_bac'].split(',') if final['custom_bac'] else None
        matrix = build_gene_presence_matrix(sample_ids, bac_csv, gene_list, n_top=n_top)
        if matrix:
            outfile = out_dir / "StaphScope_Bacmet_binary.txt"
            write_itol_binary(sample_ids, matrix, "Bacmet Genes", outfile)
            print(f"  -> {outfile}")
        else:
            print("  No bacmet data generated.")
    elif not final['skip_bac']:
        print("Bacmet CSV not found. Skipping.")

    if not final['skip_plasmid'] and plasmid_csv is not None:
        print("Generating plasmid replicon binary dataset...")
        gene_list = final['custom_plasmid'].split(',') if final['custom_plasmid'] else None
        matrix = build_gene_presence_matrix(sample_ids, plasmid_csv, gene_list, n_top=n_top)
        if matrix:
            outfile = out_dir / "StaphScope_Plasmid_binary.txt"
            write_itol_binary(sample_ids, matrix, "Plasmid Replicons", outfile)
            print(f"  -> {outfile}")
        else:
            print("  No plasmid data generated.")
    elif not final['skip_plasmid']:
        print("Plasmid CSV not found. Skipping.")

    print("\nAll requested annotations generated successfully!")
    print(f"Output directory: {out_dir}")

if __name__ == "__main__":
    main()