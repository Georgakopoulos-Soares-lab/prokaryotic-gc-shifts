# Bidirectional shifts in prokaryotic genome composition

Code and data for:

> Georgakopoulos-Soares I. *Bidirectional shifts in prokaryotic genome composition are associated with mutation bias and MutY-mediated DNA repair.* Manuscript submitted for publication, 2026.

We surveyed GC content in 901,341 bacterial and archaeal genome assemblies (GTDB release 232), identified 1,587 candidate shifts in composition on the reference trees, and tested which genes accompany them. This repository holds the data behind every figure, the scripts that redraw the figures and recompute the main results, and a record of the full analysis.

## Quick start

Python 3.12 or later is needed. The versions in `requirements.txt` are the ones used for the paper.

```
git clone https://github.com/Georgakopoulos-Soares-lab/prokaryotic-gc-shifts.git
cd prokaryotic-gc-shifts
pip install -r requirements.txt
python code/make_figures.py
```

This redraws Figures 1–4 and Supplementary Figures 1–3 into `figures/` in under a minute.

## Reproduce the results

| What | Command | Time | Also needs |
| --- | --- | --- | --- |
| All figures | `python code/make_figures.py` | under 1 min | – |
| Main results, compared with the manuscript | `sh code/download_trees.sh` then `python code/reproduce_key_results.py` | 10–20 min | internet access for the trees |
| Calibration of shift detection (1,000 simulations per model) | `python code/run_null_calibration.py` | about 10 min | the trees, `gcc` |
| Mutation rates in BXD mice | `python code/mouse_mutation_rates.py BXD_DIR` | under 1 min | a copy of the [BXD data](https://github.com/tomsasani/bxd_mutator_manuscript) |

`reproduce_key_results.py` checks the shifts detected on GC and on logit-transformed GC, the counts of *mutY* gain and loss, the scan of 3,503 gene families, the phylogenetic regression, the outgroup comparison, the equilibrium test and the *Malassezia* comparison. It prints each value beside the one in the manuscript.

For the mouse data, use the version we analyzed:

```
git clone https://github.com/tomsasani/bxd_mutator_manuscript.git BXD_DIR
git -C BXD_DIR checkout 8f705d59d94b9a4d753f4fbd702e4b82e755b681
```

## Contents

| Path | What it holds |
| --- | --- |
| `source_data/` | Values plotted in every figure panel, one file per panel ([column guide](source_data/README.md)) |
| `data/species_table.csv.gz` | GC content, GC4, genome size and quality for 199,923 species representatives |
| `data/shifts.csv` | The 1,587 shifts, with their branch in the tree |
| `data/repair_gene_pairs.csv` | Presence of 37 repair and replication genes in 507 shifted and 166 control genome pairs |
| `data/cog_presence.npz` | Presence of COG 2024 gene families in 2,273 species |
| `data/equilibrium_gap_triplets.csv` | Present and equilibrium GC in 962 species triplets with known *mutY* state |
| `data/manifests/` | Accession lists, download addresses and checksums of the input data |
| `code/gcshift.py` | Core methods: tree parsing, shift detection, species pairs, phylogenetic regression |
| `code/make_figures.py` | Draws all figures from `source_data/` |
| `code/reproduce_key_results.py` | Recomputes the main results from `data/` and the GTDB trees |
| `code/run_null_calibration.py`, `code/null_calibration.c` | Simulate gradual evolution and rerun the whole detection on each data set |
| `code/mouse_mutation_rates.py` | Mutation rates in BXD mice by *Mutyh* haplotype |
| `code/pipeline/` | Programs run on the full sequence data ([details](code/pipeline/README.md)) |
| `code/analysis_record.ipynb` | Code of the full analysis, in the order it was run |
| `Supplementary_Tables.xlsx` | Supplementary Tables 1–19 |
| `environment.yml` | All software used in the full analysis, with exact versions |

GC4 is GC content at fourfold-degenerate third codon positions of conserved genes.

### Input data

| File in `data/manifests/` | What it lists |
| --- | --- |
| `input_files.csv` | Download addresses and MD5 checksums |
| `gtdb_r232_assemblies.csv.gz` | All 901,341 assemblies, with their species cluster |
| `repair_gene_assemblies.csv` | Genomes searched for repair and replication genes |
| `kegg_genomes.csv` | KEGG genomes matched to GTDB |
| `cog2024_species.csv` | COG 2024 genomes matched to GTDB |
| `symbiont_assemblies.csv` | *Hodgkinia*, *Vidania* and *Tremblaya* assemblies |
| `eukaryote_genomes.csv` | The 706 eukaryotic genomes, with GC values and the *mutY* call |
| `sequencing_runs.csv` | Sequencing runs used in the raw-read checks |
| `ncbi_protein_family_models.csv` | NCBI protein family models used in the gene searches |

## Notes on reproducibility

- **Tied branches.** Two sister branches sometimes fit a shift equally well. In the published list these ties were resolved by numerical rounding. `gcshift.py` resolves them explicitly and finds 1,626 shifts, of which 1,565 are among the 1,587 published. On logit-transformed GC the two rules find 1,373 and 1,319 shifts. The conclusions are the same.
- **Branch numbers** in `data/shifts.csv` follow the order produced by `gcshift.parse_newick`.
- **Full analysis.** `analysis_record.ipynb` and `code/pipeline/` document every step from the raw sequence files. They need tens of gigabytes of GTDB files, NCBI genomes and access to KEGG, and are a record rather than an automated workflow.
- **KEGG** orthology assignments are not redistributed. Results derived from them are in `source_data/`, `data/` and the supplementary tables.
- **Use of AI.** Analysis code was generated and run with Claude (Anthropic) and ChatGPT (OpenAI) under the author's direction, as stated in the manuscript.

## License

- **Code** (`code/`): [MIT License](LICENSE).
- **Data** (`data/`, `source_data/`, `Supplementary_Tables.xlsx`): [CC BY-SA 4.0](LICENSE-DATA.md). Most tables are derived from the Genome Taxonomy Database, which is released under that license.

## Citation

Please cite the manuscript above. The **Cite this repository** button on GitHub gives a reference to the code. Please also cite the sources of the data you use, in particular [GTDB](https://doi.org/10.1093/nar/gkaf1040), the [COG database](https://doi.org/10.1093/nar/gkae983) and, for the mouse data, [Sasani et al. 2022](https://doi.org/10.1038/s41586-022-04701-5).

## Contact

Ilias Georgakopoulos-Soares, The University of Texas at Austin, ilias@austin.utexas.edu
