# StaphScope iTOL Annotation Wrapper

**Author:** Brown Beckley  
**Email:** brownbeckley94@gmail.com  
**Have an idea to support research? Let's discuss!**

---

## Overview

This repository provides a **Python script** that automatically generates **iTOL-ready annotation files** from StaphScope output reports. It reads the CSV files produced by StaphScope (`sample_overview.csv`, `amr_genes.csv`, `virulence_genes.csv`, `mutations.csv`, `bacmet_genes.csv`, `plasmid_replicons.csv`) and creates colour strips and binary datasets that can be directly uploaded to [iTOL](https://itol.embl.de/) for annotating phylogenetic trees.

**Key features:**
- **Colour strips** for ST types, spa types, SCCmec types, agr types, and MRSA status.
- **Binary datasets** for AMR genes, virulence genes, mutations, bacmet genes, and plasmid replicons.
- **Auto‑selection** of the top N most frequent genes/mutations (by Count), so your output is always populated with meaningful data.
- **Custom gene lists** – override auto‑selection with your own curated lists.
- **Configuration file support** – save your settings in a YAML or JSON file for reproducibility.
- **Flexible skipping** – generate only the files you need.

---

## Input Data (StaphScope CSV Files)

StaphScope produces several CSV files in the `STAPHSCOPE_ULTIMATE_GENE_CENTRIC_REPORTS/` directory. Below is a description of each file and what it contains.

### Required files

| File | Description | Key columns |
|------|-------------|-------------|
| **`sample_overview.csv`** | Per‑sample metadata. This file is **required** (the script will exit if it's missing). | `Sample` (sample ID), `MLST`, `spa_Type`, `SCCmec_Type`, `agr_Type`, `MRSA_Status`, `Total_AMR_Genes`, `Critical_AMR_Genes`, `VFDB_Genes` |

### Optional files (if present, the script can generate binary datasets)

| File | Description | Key columns | Used for |
|------|-------------|-------------|----------|
| **`amr_genes.csv`** | Antimicrobial resistance gene presence across samples. | `Gene`, `Count`, `Genomes` (semicolon‑separated sample IDs) | AMR binary dataset |
| **`virulence_genes.csv`** | Virulence factor gene presence. | `Gene`, `Count`, `Genomes` | Virulence binary dataset |
| **`mutations.csv`** | Resistance‑associated mutations. | `Gene`, `Mutation`, `Count`, `Genomes` | Mutations binary dataset (Gene_Mutation format) |
| **`bacmet_genes.csv`** | Metal resistance genes (BACMET). | `Gene` (e.g., `copA-BAC0078`), `Count`, `Genomes` | Bacmet binary dataset |
| **`plasmid_replicons.csv`** | Plasmid replicon types. | `Gene` (e.g., `rep22_1b_repB(pAMalpha1)`), `Count`, `Genomes` | Plasmid binary dataset |

> **Note:** For bacmet and plasmid files, the `Gene` column contains **full names including suffixes** (e.g., `copA-BAC0078`, `rep22_1b_repB(pAMalpha1)`). When using `--custom_bac` or `--custom_plasmid`, you must provide the **exact names** as they appear in the CSV.

---

## What the Script Does

### Colour strips (from `sample_overview.csv`)

For each category, the script generates a separate iTOL colour strip file:

| Output file | Source column | Behaviour |
|-------------|---------------|-----------|
| `StaphScope_ST.txt` | `MLST` | Missing/empty values → `Unknown`; uses `--top_st` to limit number of STs. |
| `StaphScope_spa.txt` | `spa_Type` | Missing/empty → `Unknown`; values not starting with `t` → `Others`; uses `--top_spa` to limit. |
| `StaphScope_SCCmec.txt` | `SCCmec_Type` | Missing or `Not Assigned` → `Unknown`. |
| `StaphScope_agr.txt` | `agr_Type` | Missing/empty → `Unknown`. |
| `StaphScope_MRSA.txt` | `MRSA_Status` | MRSA/MSSA are shown; other values → `Unknown`. |

### Binary datasets (from gene‑centric CSVs)

For each binary category, the script:

1. Reads the corresponding CSV file.
2. If you provided a custom gene list (e.g., `--custom_amr`), it uses that list.
3. Otherwise, it **auto‑selects the top N genes/mutations** by the `Count` column (default N = 10).
4. For each sample, it marks presence (1) or absence (0) for each selected gene/mutation.
5. Writes an iTOL binary dataset file.

| Output file | Source | Field labels |
|-------------|--------|--------------|
| `StaphScope_AMR_binary.txt` | `amr_genes.csv` | Selected AMR genes |
| `StaphScope_Virulence_binary.txt` | `virulence_genes.csv` | Selected virulence genes |
| `StaphScope_Mutations_binary.txt` | `mutations.csv` | Selected mutations (format: `Gene_Mutation`) |
| `StaphScope_Bacmet_binary.txt` | `bacmet_genes.csv` | Selected bacmet genes (exact names) |
| `StaphScope_Plasmid_binary.txt` | `plasmid_replicons.csv` | Selected plasmid replicons (exact names) |

---

## User Workflow

### Step 1: Run StaphScope
Obtain the StaphScope final report, which contains the CSV files in the `STAPHSCOPE_ULTIMATE_GENE_CENTRIC_REPORTS/` directory.

### Step 2: Generate phylogenetic tree (for iTOL upload)
You need a phylogenetic tree (Newick format) to annotate in iTOL. If you don't have one, follow the brief workflow below.

#### Suggested workflow: From FASTA to Newick tree

1. **Prokka annotation** – Annotate your assemblies:
   ```bash
   prokka --outdir prokka_out --prefix sample sample.fasta
   ```
   This generates GFF files needed for pangenome analysis.

2. **Roary pan‑genome analysis** – Identify core genes:
   ```bash
   roary -p 8 *.gff
   ```
   This creates a core‑gene alignment (`core_gene_alignment.aln`).

3. **IQ‑TREE phylogenetic inference** – Build the tree from the core alignment:
   ```bash
   iqtree -s core_gene_alignment.aln -m MFP -B 1000 -nt AUTO
   ```
   The output tree file is `core_gene_alignment.aln.treefile` (Newick format).

4. **Optional**: If you have a SNP‑based tree from `snippy` or other tools, you can use that instead.

### Step 3: Run the iTOL wrapper script

Navigate to your StaphScope gene‑centric reports directory and run the script.

**Basic usage (auto‑select top 10 for each binary category):**
```bash
python staphscope_itol.py --input_dir .
```

**With a configuration file:**
```bash
python staphscope_itol.py --config my_config.yaml
```

**With custom AMR genes (using the 15 clinically relevant genes):**
```bash
python staphscope_itol.py --input_dir ./ --custom_amr "mecA,blaZ,ermA,ermC,tet(M),tet(K),aac(6')-Ie/aph(2'')-Ia,ant(9)-Ia,dfrG,fusB,qacA,cat,ermB,msr(A),vanA"
```

**Only generate colour strips (skip all binary datasets):**
```bash
python staphscope_itol.py --input_dir ./ --skip_amr --skip_vir --skip_mut --skip_bac --skip_plasmid
```

**Limit ST types to the top 15 (others become "Other"):**
```bash
python staphscope_itol.py --input_dir ./ --top_st 15
```

### Step 4: Upload to iTOL

1. Go to [iTOL](https://itol.embl.de/).
2. **Upload your tree** – Click "Upload" and select your Newick tree file (e.g., `core_gene_alignment.aln.treefile`).
3. Once the tree loads, click the **"Datasets"** tab.
4. **Drag and drop** each generated `.txt` file from the `StaphScope_itol_data/` folder into the iTOL upload area.
5. Each dataset will appear as a separate annotation track.
6. **Important**: The sample IDs in your tree's tip labels **must exactly match** the sample IDs in StaphScope's `Sample` column. If they differ, iTOL won't be able to map the annotations. Check your tree labels and StaphScope sample names to ensure consistency.
7. Customise colours, widths, and legend positions using iTOL's interactive controls.
8. Export your annotated tree as a publication‑ready image or interactive HTML.

---

## Configuration File (YAML/JSON)

You can save your settings in a YAML file to avoid typing long commands.

**Example `my_config.yaml`:**
```yaml
input_dir: ~/Staphscope_final_report/STAPHSCOPE_ULTIMATE_GENE_CENTRIC_REPORTS
output_dir: my_itol_output
top_st: 15
top_spa: 10
n_top: 12
custom_amr: "mecA,blaZ,ermA,ermC,tet(M),tet(K),aac(6')-Ie/aph(2'')-Ia"
skip_vir: true
skip_plasmid: true
```

Then run:
```bash
python staphscope_itol.py --config my_config.yaml
```

> **Note:** Paths in the config can use `~` (home directory) or be relative to the current directory.

---

## Command‑Line Options

| Option | Description |
|--------|-------------|
| `--input_dir` | Path to StaphScope report directory (default: current dir). |
| `--output_dir` | Output directory for iTOL files (default: `StaphScope_itol_data`). |
| `--top_st N` | Keep top N ST types; others become "Other" (0 = all). |
| `--top_spa N` | Keep top N spa types; others become "Other" (0 = all). |
| `--skip_st` | Skip ST colour strip. |
| `--skip_spa` | Skip spa colour strip. |
| `--skip_sccmec` | Skip SCCmec colour strip. |
| `--skip_agr` | Skip agr colour strip. |
| `--skip_mrsa` | Skip MRSA status colour strip. |
| `--skip_amr` | Skip AMR binary dataset. |
| `--skip_vir` | Skip virulence binary dataset. |
| `--skip_mut` | Skip mutations binary dataset. |
| `--skip_bac` | Skip bacmet binary dataset. |
| `--skip_plasmid` | Skip plasmid replicon binary dataset. |
| `--custom_amr "gene1,gene2,..."` | Comma‑separated list of AMR genes (exact names). |
| `--custom_vir "gene1,gene2,..."` | Comma‑separated list of virulence genes. |
| `--custom_mut "mut1,mut2,..."` | Comma‑separated list of mutation IDs (e.g., `gyrA_S84L`). |
| `--custom_bac "gene1,gene2,..."` | Comma‑separated list of bacmet genes (exact names with suffixes). |
| `--custom_plasmid "gene1,gene2,..."` | Comma‑separated list of plasmid replicons (exact names). |
| `--n_top N` | Number of top genes/mutations to auto‑select (default: 10). |
| `--config` | Path to YAML or JSON configuration file. |

---

## Tips for a Great Experience

1. **Check sample name consistency** – Ensure the sample IDs in your tree file exactly match the `Sample` column in `sample_overview.csv`. If they differ, iTOL won't be able to map annotations.

2. **Use quotes for gene lists with parentheses** – Shell special characters like `(` and `)` need to be quoted. Use double quotes around the entire list:
   ```bash
   --custom_amr "mecA,blaZ,tet(M),aac(6')-Ie/aph(2'')-Ia"
   ```

3. **Start with auto‑selection** – If you're unsure which genes to include, run without custom lists first. The script will show you which genes/mutations it auto‑selected, and you can refine later.

4. **Use the config file** – Once you find settings you like, save them in a YAML file for reproducibility and to avoid typing long commands.

5. **Multiple runs** – The script will overwrite existing files in the output directory. If you want to keep previous results, use a different `--output_dir`.

6. **Missing CSVs** – If a particular CSV file is not present, the script will skip that category with a message. This is not an error; it simply means you have no data for that category.

7. **iTOL upload order** – Drag and drop files in any order. iTOL will add them as separate tracks. You can reorder and customise each track within iTOL.

8. **Large datasets** – If you have hundreds of samples, the binary matrices can become large. Use `--n_top 15` or `--n_top 20` to keep the matrix manageable and the legend readable.

---

## Example Output

After running the script, you will have a directory (default: `StaphScope_itol_data/`) containing files like:

```
StaphScope_itol_data/
├── StaphScope_ST.txt
├── StaphScope_spa.txt
├── StaphScope_SCCmec.txt
├── StaphScope_agr.txt
├── StaphScope_MRSA.txt
├── StaphScope_AMR_binary.txt
├── StaphScope_Virulence_binary.txt
├── StaphScope_Mutations_binary.txt
├── StaphScope_Bacmet_binary.txt
└── StaphScope_Plasmid_binary.txt
```

Each file is a **tab‑delimited iTOL dataset** with a full header, legend, and data rows. You can open any file to verify the content, but the easiest way is to drag and drop them into iTOL.

---

## Dependencies

- Python 3.6+
- pandas
- PyYAML (optional, for YAML config support; falls back to JSON if not available)

Install dependencies:
```bash
pip install pandas pyyaml
```

---

## Troubleshooting

### "Input directory does not exist"
- Check that the path is correct and accessible. Use `~` or `$HOME` in the config file for home directory paths.

### "No data generated" for a binary category
- The script auto‑selects the top N genes/mutations by `Count`. If your CSV has a very small number of entries, you may need to lower `--n_top` or provide a custom list.

### Gene names with parentheses not recognised
- Ensure you are using the **exact names** from the CSV. For example, `tet(M)` and `aac(6')-Ie/aph(2'')-Ia` must include the parentheses and punctuation exactly as shown.

### iTOL upload fails or annotations don't appear
- Check that your tree tip labels exactly match the sample IDs in the `Sample` column of `sample_overview.csv`.
- Ensure the files have the correct header (start with `DATASET_...`). The script writes valid iTOL format, but if you edited the files, re‑run the script.

### YAML config file not loading
- Install PyYAML: `pip install pyyaml`
- Alternatively, use JSON format for the config file.

---

## Future Work

This repository is intended to grow with community needs. Planned extensions include:

- **Phylogenetic tree generation wrapper** – Automatically run Prokka → Roary → IQ‑TREE for users who provide assemblies.
- **Statistical association testing** – Identify genes/mutations significantly associated with MRSA status or specific STs.
- **Gene co‑occurrence network** – Visualise which genes tend to appear together.
- **Interactive heatmap with metadata** – A standalone HTML heatmap with sample filtering.
- **Comprehensive PDF report** – One‑click generation of a publication‑ready supplementary report.

If you have ideas for additional features, please open an issue or reach out!

---

## License

This project is open‑source and free to use for research purposes. Please cite StaphScope if you use this tool in your publications.

---

## Contact

**Author:** Brown Beckley  
**Email:** brownbeckley94@gmail.com

Have an idea to support research? Let's discuss! I'm always open to collaboration and new ideas that advance microbial genomics research.

---

**Happy annotating!** 🌳🔬
