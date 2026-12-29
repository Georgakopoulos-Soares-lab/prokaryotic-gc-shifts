# Source data

One file per figure panel. GC values are in %, differences in percentage points and genome sizes in Mb, unless the column name says otherwise. `ci95_low` and `ci95_high` are the limits of the 95% confidence interval. GC4 is GC content at fourfold-degenerate sites of conserved genes.

| File | Panel | Each row is |
| --- | --- | --- |
| `fig1a_shifts.csv` | Fig. 1a | One of 1,587 shifts, with the medians of its unshifted relatives. `large` marks the 694 large, well-supported shifts drawn in the panel. |
| `fig1b_sister_species.csv` | Fig. 1b | A pair of sister species |
| `fig1c_within_species.csv.gz` | Fig. 1c | A genome compared with its species median. `genome_GC_outlier` marks genomes that differ by more than 3 points. |
| `fig1d_symbionts.csv` | Fig. 1d | A symbiont genome |
| `fig2a_substitution_classes.csv` | Fig. 2a | A substitution class on GC-losing or GC-gaining branches, relative to unshifted relatives |
| `fig2b_triplets.csv` | Fig. 2b | A species triplet. `GC_heading_toward_pct` is the GC toward which recent substitutions lead. |
| `fig2c_repair_genes.csv` | Fig. 2c | A gene in one group of genome pairs. `lacks` and `uniquely_has` refer to the shifted genome. |
| `fig2d_genome_size.csv` | Fig. 2d | A large shift |
| `fig3a_ecoli_knockouts.csv` | Fig. 3a | An *E. coli* strain, with mutation counts from Foster et al. 2015 |
| `fig3b_rare_variants.csv` | Fig. 3b | A species, with counts of variants found in single genomes |
| `fig3c_kegg_genes.csv` | Fig. 3c | A gene compared across KEGG species pairs. `set` is `random` for the comparison genes. |
| `fig3d_mutY_spectrum.csv` | Fig. 3d | A variant class in species without *mutY* relative to species with it |
| `fig4a_scan_shifted_lineages.csv` | Fig. 4a | A COG family in 507 shifted lineages |
| `fig4b_scan_species_pairs.csv` | Fig. 4b | A COG family in species pairs |
| `fig4c_mutY_gain_loss.csv` | Fig. 4c | A species pair that differs in *mutY*. Pairs marked `unclear` are not drawn. |
| `fig4d_gap_by_divergence.csv` | Fig. 4d | A range of protein divergence (substitutions per site) |
| `fig4e_amino_acids.csv` | Fig. 4e | An amino acid |
| `fig4f_evolutionary_rate.csv` | Fig. 4f | A group of shifts |
| `suppfig1a_mutY_subsets.csv` | Supplementary Fig. 1a | A subset of shifts |
| `suppfig1b_oxygen.csv` | Supplementary Fig. 1b | A subset of species pairs, by oxygen-related genes |
| `suppfig1c_phylogenetic_regression.csv` | Supplementary Fig. 1c | A COG family |
| `suppfig1d_shift_size.csv` | Supplementary Fig. 1d | A range of shift sizes |
| `suppfig2a_malassezia.csv` | Supplementary Fig. 2a | A *Malassezia* species |
| `suppfig2b_mutY_losses.csv` | Supplementary Fig. 2b | A eukaryotic species without *mutY* |
| `suppfig2c_mouse_rates.csv`, `suppfig2c_mouse_equilibrium.csv` | Supplementary Fig. 2c | A mutation class, and a group of mouse lines |
| `suppfig3ab_null_calibration.csv` | Supplementary Fig. 3a,b | One simulation at one threshold |
| `suppfig3c_logit_detection.csv` | Supplementary Fig. 3c | One of 1,587 shifts, with its size on both scales |
