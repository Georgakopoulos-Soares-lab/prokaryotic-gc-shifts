# Code and data: Bidirectional shifts in prokaryotic genome composition are associated with mutation bias and MutY-mediated DNA repair

This archive accompanies the manuscript of the same title.

## Contents

| Folder or file | What it holds |
| --- | --- |
| `source_data/` | The values plotted in every figure panel, one CSV per panel |
| `code/make_figures.py` | Draws Figures 1–4 and Supplementary Figures 1–3 from `source_data/` |
| `code/gcshift.py` | Core methods: tree parsing, shift detection, species pairs, phylogenetic regression |
| `code/run_null_calibration.py`, `code/null_calibration.c` | Simulates gradual evolution on the trees 1,000 times per model and reruns the whole shift detection on each |
| `code/reproduce_key_results.py` | Recomputes the main results from `data/` and the GTDB trees, and compares them with the manuscript |
| `code/download_trees.sh` | Downloads the two GTDB release 232 trees into `data/` |
| `code/pipeline/` | C source and worker scripts used on the full data set |
| `code/analysis_record.ipynb` | The code of the analysis steps, in the order they were run, without outputs |
| `code/environment.lock.json` | Exact package versions |
| `data/species_table.csv.gz` | GC content, GC4, genome size and quality for all 199,923 species representatives |
| `data/shifts.csv` | The 1,587 shifts, with their branch in the tree |
| `data/repair_gene_pairs.csv` | Presence of 37 repair and replication genes in 507 shifted and 166 control genome pairs |
| `data/cog_presence.npz` | Presence of COG 2024 families in 2,273 species |
| `data/manifests/` | Accession lists and download addresses for the input data (see below) |
| `Supplementary_Tables.xlsx` | Supplementary Tables 1–19 |

GC4 is GC content at fourfold-degenerate third codon positions of conserved genes.

## Input data manifests

| File in `data/manifests/` | What it lists |
| --- | --- |
| `input_files.csv` | Download addresses and MD5 checksums of the GTDB, COG and NCBI files |
| `gtdb_r232_assemblies.csv.gz` | All 901,341 assemblies, with their species cluster |
| `repair_gene_assemblies.csv` | Genomes searched for repair and replication genes |
| `kegg_genomes.csv` | KEGG genomes matched to GTDB |
| `cog2024_species.csv` | COG 2024 genomes matched to GTDB |
| `symbiont_assemblies.csv` | *Hodgkinia*, *Vidania* and *Tremblaya* assemblies |
| `eukaryote_genomes.csv` | The 706 eukaryotic genomes, with GC values and the mutY call |
| `sequencing_runs.csv` | Sequencing runs used in the raw-read checks |
| `ncbi_protein_family_models.csv` | NCBI protein family models used in the gene searches |

## Redraw the figures

```
pip install numpy pandas matplotlib
python code/make_figures.py
```

Figures are written to `figures/` as PDF and PNG.

## Recompute the main results

```
pip install numpy pandas scipy
sh code/download_trees.sh
python code/reproduce_key_results.py
```

The run takes 10–20 minutes on one core. It checks the number of shifts on GC and on logit-transformed GC, the mutY counts, the scan of all COG families in species pairs, the phylogenetic regression and the *Malassezia* comparison.

To repeat the calibration of shift detection (about 10 minutes, needs gcc):

```
python code/run_null_calibration.py
```

## Notes

- Branches in `data/shifts.csv` are numbered in the order produced by `gcshift.parse_newick`.
- Two sister branches sometimes fit a shift equally well. The published list resolved these ties by numerical rounding. `gcshift.py` resolves them explicitly and finds 1,626 shifts, of which 1,565 are among the 1,587 published. On logit-transformed GC the two versions find 1,319 and 1,373 shifts.
- `analysis_record.ipynb` and `code/pipeline/` document the full analysis. They need the GTDB sequence files (tens of gigabytes), NCBI genomes and KEGG access, and were not designed to run unattended.
- In `analysis_record.ipynb`, GC4 is called neutral-site GC.
- KEGG orthology assignments are not redistributed. Results derived from them are in `source_data/` and the supplementary tables.

## License

[To be chosen by the authors.]
