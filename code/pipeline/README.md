# Programs run on the full sequence data

These programs were called from the steps recorded in [`analysis_record.ipynb`](../analysis_record.ipynb). They read the GTDB files listed in `data/manifests/input_files.csv` from the `.cache` folder of a working folder, given by the environment variable `CS_WORKDIR`.

| File | What it does | Name in the record |
| --- | --- | --- |
| `count_codons_and_contrasts.c` | Counts codons of conserved genes in all genomes, and computes contrasts on the trees | `c.c` |
| `species_triplet_substitutions.c` | Assigns substitutions at fourfold-degenerate sites in species triplets by parsimony | `c2.c` |
| `shifted_branch_substitutions.c` | Assigns substitutions to the branches of shifted lineages | `c3.c` |
| `within_species_variants.c` | Counts single-genome, rare and common variants within species | `c4.c` |
| `search_repair_genes.py` | Predicts genes and searches them for repair and replication genes | `worker.py`, `worker2.py`, `worker3.py` |

The first four are C libraries called from Python with `ctypes`. The gene search was run in several batches, by versions of one script that differ only in the files they read and write, so one version is included.
