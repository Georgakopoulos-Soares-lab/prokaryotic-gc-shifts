"""Compare inherited mutation rates of BXD mouse lines by haplotype at Mutyh (Supplementary Fig. 2c, Supplementary Table 17).

Usage: python mouse_mutation_rates.py BXD_DIR [output_dir]
BXD_DIR is a copy of https://github.com/tomsasani/bxd_mutator_manuscript (Sasani et al. 2022), used here at commit
8f705d59d94b9a4d753f4fbd702e4b82e755b681. Needs numpy, pandas, scipy and openpyxl. Runs in under a minute.

Rates are mutations per generation and callable base pair. Lines with the D haplotype are compared with lines with the
B haplotype. Line BXD68 carries a further Mutyh mutation and is analyzed separately.
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

GENOMIC_GC, RESAMPLES = 0.423, 5000
MARKER = "rs52263933"  # genotype marker at the Mutyh locus
CLASSES = {"C>A": "G:C>T:A", "C>T": "G:C>A:T (not CpG)", "CpG>TpG": "G:C>A:T (CpG)", "C>G": "G:C>C:G", "A>G": "A:T>G:C", "A>C": "A:T>C:G", "A>T": "A:T>T:A"}
rng = np.random.default_rng(1)


def inbreeding_generations(label):
    """Generations of inbreeding from labels such as F24F20. Backcrossed lines (N in the label) return -1."""
    if not isinstance(label, str):
        return np.nan
    parts, total = re.split(r"(\d+)", label), 0
    for i, part in enumerate(parts):
        if "F" in part:
            total += int(parts[i + 1])
        elif "N" in part:
            return -1
    return total


def line_name(bam):
    parts = bam.split("_phased")[0].split("_")
    return "_".join(parts[1:]) + "_" + parts[0].split("-")[-1]


def effective_generations(n):
    """Generations in which a mutation can arise and be fixed by sib mating within n generations of inbreeding."""
    p = {1: 0.0, 2: 0.25}
    for k in range(3, n + 1):
        p[k] = p[k - 1] / 2 + p[k - 2] / 4
    return sum((n - k) * p[k] for k in range(1, n + 1))


def equilibrium_gc(rate):
    """GC content (%) at which losses and gains of G:C pairs balance."""
    r = dict(zip(CLASSES, rate))
    loss = (r["C>A"] + r["C>T"] + r["CpG>TpG"]) / GENOMIC_GC
    gain = (r["A>G"] + r["A>C"]) / (1 - GENOMIC_GC)
    return 100 * gain / (gain + loss)


def load(bxd):
    """Return the mutation counts per line and class, the exposure of each line, and the table of lines."""
    files = [f for f in sorted((bxd / "data/singleton_vars").glob("chr*_singleton_vars.exclude.csv")) if "wild" not in f.name]
    variants = pd.concat([pd.read_csv(f, index_col=False) for f in files], ignore_index=True)
    lines = pd.read_excel(bxd / "data/bam_names_to_metadata.xlsx")
    lines = lines[lines.bam_name.notna()].copy()
    lines["generations"] = lines["Generation at sequencing"].map(inbreeding_generations)
    lines["name"] = lines.bam_name.map(line_name)
    lines["bp"] = lines.name.map(pd.read_csv(bxd / "data/smp2denominator.csv", header=None, names=["name", "bp"]).set_index("name").bp)
    genotypes = pd.read_csv(bxd / "Rqtl_data/bxd.geno.new")
    marker = genotypes[genotypes.marker == MARKER].iloc[0]
    lines["haplotype"] = lines.name.map(lambda n: marker.get(n))
    lines = lines[(lines.generations >= 20) & lines.haplotype.isin(["B", "D", "H"]) & lines.bam_name.isin(variants.bxd_strain)].set_index("bam_name")
    variants = variants[variants.bxd_strain.isin(lines.index)].copy()
    variants["cls"] = variants.kmer.str[1] + ">" + variants.kmer.str[5]
    variants.loc[(variants.cls == "C>T") & (variants.kmer.str[1:3] == "CG"), "cls"] = "CpG>TpG"
    counts = variants.groupby(["bxd_strain", "cls"]).size().unstack(fill_value=0).reindex(lines.index).fillna(0)[list(CLASSES)].values
    exposure = np.array([effective_generations(int(g)) for g in lines.generations]) * lines.bp.values
    return counts, exposure, lines


def main(bxd, out):
    counts, exposure, lines = load(bxd)
    is68 = np.array(["BXD68" in i for i in lines.index]); hap = lines.haplotype.values
    B, D = np.where(hap == "B")[0], np.where((hap == "D") & ~is68)[0]; one = np.where(is68)[0][0]
    print(f"{int(counts.sum()):,} mutations in {len(lines)} lines: {len(B)} with the B haplotype, {len(D)} with D, and BXD68")

    def pooled(index):
        return counts[index].sum(0) / exposure[index].sum()

    def resample(index):
        return pooled(rng.choice(index, len(index)))

    ci = [0.025, 0.975]
    low, high = np.quantile([resample(D) / resample(B) for _ in range(RESAMPLES)], ci, axis=0)
    n68 = counts[one]; scale = 1 / exposure[one] / pooled(B)  # exact Poisson limits for the single line
    rates = pd.DataFrame({
        "mutation": list(CLASSES.values()), "rate_ratio_D_vs_B": pooled(D) / pooled(B), "D_ci95_low": low, "D_ci95_high": high,
        "rate_ratio_BXD68_vs_B": n68 * scale, "BXD68_ci95_low": stats.chi2.ppf(0.025, 2 * n68) / 2 * scale,
        "BXD68_ci95_high": stats.chi2.ppf(0.975, 2 * n68 + 2) / 2 * scale, "mutations_B": counts[B].sum(0).astype(int),
        "mutations_D": counts[D].sum(0).astype(int), "mutations_BXD68": n68.astype(int)})
    rows = [(f"{name} haplotype", len(i), equilibrium_gc(pooled(i)), *np.quantile([equilibrium_gc(resample(i)) for _ in range(RESAMPLES)], ci)) for name, i in (("B", B), ("D", D))]
    rows.append(("BXD68", 1, equilibrium_gc(n68), *np.quantile([equilibrium_gc(rng.poisson(n68)) for _ in range(RESAMPLES)], ci)))
    equilibrium = pd.DataFrame(rows, columns=["group", "lines", "equilibrium_GC_pct", "ci95_low", "ci95_high"])
    out.mkdir(parents=True, exist_ok=True)
    rates.round(5).to_csv(out / "mouse_rates.csv", index=False); equilibrium.round(4).to_csv(out / "mouse_equilibrium.csv", index=False)
    print(rates.round(3).to_string(index=False)); print(equilibrium.round(2).to_string(index=False))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else Path("."))
