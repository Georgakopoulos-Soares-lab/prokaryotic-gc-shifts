"""Draw Figures 1-4 and Supplementary Figures 1-3 from the source-data tables.

Usage: python make_figures.py [source_data_dir] [output_dir]
Needs: numpy, pandas, matplotlib
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
SD = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "source_data"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "figures"
OUT.mkdir(parents=True, exist_ok=True)

# ColorBrewer "Paired": the light shade is the unshifted member of a pair, the dark shade the shifted one
LOSS, GAIN, LOSS_L, GAIN_L, GREY, DARK = "#E31A1C", "#1F78B4", "#FB9A99", "#A6CEE3", "#B8B8B8", "#5A5A5A"
W = 7.05  # inches, just under 180 mm
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7, "legend.frameon": False, "mathtext.fontset": "custom",
    "mathtext.it": "sans:italic", "mathtext.rm": "sans", "mathtext.cal": "sans", "pdf.fonttype": 42, "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.pad_inches": 0.03})
rd = lambda n: pd.read_csv(SD / n)
it = lambda s: r"$\it{%s}$" % s


def letters(axs, dx=-0.2, dy=1.05):
    for a, l in zip(np.ravel(axs), "abcdef"):
        a.text(dx, dy, l, transform=a.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def note(a, text, xy, xytext, ha="left", color="k"):
    a.annotate(text, xy, xytext=xytext, fontsize=7, ha=ha, va="center", color=color, arrowprops=dict(arrowstyle="-", lw=0.6, color=color, shrinkB=1))


def paired(a, x, left, right, light, dark, marker, middle, alpha=0.2):
    """Join each left value to its right value, and draw the middle (median or mean) as a thick line."""
    left, right = np.asarray(left, float), np.asarray(right, float)
    a.plot([[x] * len(left), [x + 1] * len(left)], [left, right], color=dark, lw=0.35, alpha=alpha, zorder=1, rasterized=True)
    a.scatter([x] * len(left), left, s=6, color=light, lw=0, alpha=0.6, zorder=2, rasterized=True); a.scatter([x + 1] * len(left), right, s=6, marker=marker, color=dark, lw=0, alpha=0.4, zorder=2, rasterized=True)
    m = middle(left), middle(right)
    a.plot([x, x + 1], m, color="w", lw=3.4, zorder=4); a.plot([x, x + 1], m, color="k", lw=1.8, zorder=4); a.scatter([x], m[:1], s=34, color=light, edgecolor="k", lw=1, zorder=5); a.scatter([x + 1], m[1:], s=38, marker=marker, color=dark, edgecolor="k", lw=1, zorder=5)
    return m


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf")
    fig.savefig(OUT / f"{name}.png")
    return fig


def fig1():
    fig, ax = plt.subplots(2, 2, figsize=(W, 7.1)); fig.subplots_adjust(hspace=0.62, wspace=0.36)
    d = rd("fig1a_shifts.csv"); a = ax[0, 0]; d = d[d.large]; up = 3.3
    for s, x, l, c, m in ((-1, 0, LOSS_L, LOSS, "v"), (1, up, GAIN_L, GAIN, "^")):
        b = d[np.sign(d.GC_change_points) == s]; paired(a, x, b.GC_relatives_pct, b.GC_shifted_pct, l, c, m, np.median)
        a.text(x + 0.5, 81, f"{'Loss' if s < 0 else 'Gain'} ({len(b)})", ha="center", va="bottom", color=c)
    for sp, t, y in (("Burkholderia sp032470195", it("Burkholderia") + "\n(scale insects)", 47), ("Butyricicoccus_B sp944376065", it("Butyricicoccus"), 37), ("Thalassobaculum faulkneri", "Endolissoclinum", 31), ("Tremblaya phenacola_D", "Insect-symbiont\ngroup", 22.5), ("JAPOPJ01 sp963662625", "JAPOPJ01\n(archaeon)", 67)):
        r = d[d.gtdb_species == sp].iloc[0]; x, c = (0, "#67000D") if r.GC_change_points < 0 else (up, "#08306B")
        a.plot([x, x + 1], [r.GC_relatives_pct, r.GC_shifted_pct], color=c, lw=0.9, ls=(0, (4, 1.5)), zorder=3); a.annotate(t, (x + 1.04, r.GC_shifted_pct), xytext=(x + 1.33, y), fontsize=7, va="center", color=c, arrowprops=dict(arrowstyle="-", lw=0.6, color=c, shrinkA=1, shrinkB=1, relpos=(0, 0.5)))
    a.set(xlim=(-0.3, up + 2.3), ylim=(14, 85), yticks=[20, 40, 60, 80], ylabel="Genomic GC (%)"); a.set_title("Large shifts between lineages", pad=9)
    a.set_xticks([0, 1, up, up + 1]); a.set_xticklabels(["Relatives", "Shifted"] * 2)
    d = rd("fig1b_sister_species.csv"); a = ax[0, 1]; x, y = d.protein_divergence_per_100_sites, d.GC4_difference_points
    a.scatter(x, y, s=1.2, color=GREY, alpha=0.35, lw=0, rasterized=True)
    g = d.groupby(pd.cut(x, [0.05, 0.2, 0.5, 1, 2, 3, 5, 8, 12]), observed=True)
    mx = g.protein_divergence_per_100_sites.median()
    a.plot(mx, g.GC4_difference_points.quantile(0.99), "-s", color=DARK, ms=3.5, lw=1.2, label="99th percentile"); a.plot(mx, g.GC4_difference_points.median(), "-o", color="k", ms=3.5, lw=1.2, label="Median")
    a.set_xscale("log"); a.minorticks_off()
    for A, B, t, xy in (("Butyricicoccus_B sp900604335", "Butyricicoccus_B sp944376065", "Butyricicoccus", (0.35, 58)), ("Photobacterium damselae", "Photobacterium sp037389125", "Photobacterium", (0.2, 46)), ("Prevotella histicola", "Prevotella denticola", "Prevotella", (0.12, 34))):
        k = d[((d.species_A == A) & (d.species_B == B)) | ((d.species_A == B) & (d.species_B == A))].iloc[0]
        a.plot(k.iloc[2], k.iloc[3], "o", ms=3.5, color="k", mfc="none"); note(a, it(t), (k.iloc[2], k.iloc[3]), xy)
    a.set(xlim=(0.05, 14), ylim=(-1.5, 76), xticks=[0.1, 0.2, 0.5, 1, 2, 5, 10], xlabel="Protein divergence of sister species\n(substitutions per 100 sites)", ylabel="GC4 difference (points)", title=f"Sister species ({len(d):,} pairs)")
    a.set_xticklabels(["0.1", "0.2", "0.5", "1", "2", "5", "10"]); a.legend(loc="upper left", handlelength=1.6)
    d = rd("fig1c_within_species.csv.gz"); a = ax[1, 0]; o = d[d.genome_GC_outlier]; s = d.sample(60000, random_state=1)
    a.scatter(s.iloc[:, 2], s.iloc[:, 3], s=1.2, color="#8C8C8C", alpha=0.4, lw=0, rasterized=True); a.scatter([], [], s=8, color="#8C8C8C", label="Genomes (random 60,000 shown)")
    a.scatter(o.iloc[:, 2], o.iloc[:, 3], s=12, marker="D", color="#6A3D9A", lw=0, label=f"Genomic GC differs by >3 points ({len(o)})")
    a.set(xlim=(-17, 20), ylim=(-10.6, 10.6), yticks=range(-10, 11, 5), xticks=[-15, -10, -5, 0, 5, 10, 15], xlabel="Genomic GC minus species median (points)", ylabel="Core-gene GC4\nminus species median (points)", title=f"Within species ({len(d):,} genomes)"); a.legend(loc="upper left", handletextpad=0.3)
    d = rd("fig1d_symbionts.csv"); a = ax[1, 1]; r = np.random.default_rng(4)
    for k, s in enumerate(("Hodgkinia", "Vidania", "Tremblaya")):
        z = d[d.symbiont == s].core_gene_GC4_pct; a.scatter(k + r.uniform(-0.16, 0.16, len(z)), z, s=11, color="#4D7C4A", alpha=0.75, lw=0); a.plot([k - 0.25, k + 0.25], [z.median()] * 2, color="k", lw=1.6)
    a.set_xticks(range(3)); a.set_xticklabels([f"{it(s)}\n({(d.symbiont == s).sum()} genomes)" for s in ("Hodgkinia", "Vidania", "Tremblaya")])
    a.set(xlim=(-0.5, 2.5), ylim=(-2, 72), ylabel="Core-gene GC4 (%)", title="Symbionts without mismatch repair")
    letters(ax); return save(fig, "Figure_1")


def fig2():
    fig, ax = plt.subplots(2, 2, figsize=(W, 7.7)); fig.subplots_adjust(hspace=0.62, wspace=0.45)
    d = rd("fig2a_substitution_classes.csv"); a = ax[0, 0]; cl = ["G:C>A:T", "G:C>T:A", "A:T>G:C", "A:T>C:G", "G:C>C:G", "A:T>T:A"]
    for s, c, m, of in (("GC-losing", LOSS, "v", -0.16), ("GC-gaining", GAIN, "^", 0.16)):
        w = d[d.direction == s].set_index("substitution").loc[cl]; v = np.log2(w[["relative_rate_median", "ci95_low", "ci95_high"]].values)
        a.errorbar(v[:, 0], np.arange(6) + of, xerr=[v[:, 0] - v[:, 1], v[:, 2] - v[:, 0]], fmt=m, color=c, ms=5, lw=1.2, label=f"{s} branches ({w.branches.iloc[0]})")
    a.axvline(0, color="k", lw=0.7); a.set_yticks(range(6)); a.set_yticklabels([c.replace(">", "\u2192") for c in cl]); a.invert_yaxis(); a.set_xlim(-2.5, 2.5); a.set_xticks([-2, -1, 0, 1, 2]); a.set_xticklabels(["1/4", "1/2", "1", "2", "4"])
    a.set_xlabel("Substitution rate relative to\nunshifted relatives (fold)"); a.set_title("Substitution classes"); a.legend(loc="upper center", bbox_to_anchor=(0.45, -0.22), handletextpad=0.3)
    d = rd("fig2b_triplets.csv"); a = ax[0, 1]; x, y = d.present_GC4_pct, d.GC_heading_toward_pct
    a.scatter(x, y, s=1.2, color=GREY, alpha=0.35, lw=0, rasterized=True); a.plot([0, 100], [0, 100], color=DARK, ls="--", lw=0.8)
    m = y.groupby(pd.cut(x, range(0, 101, 10)), observed=True).median(); a.plot([i.mid for i in m.index], m.values, "-o", color="k", ms=3.5, lw=1.2)
    f = d[d.far_below_trend]; a.scatter(f.iloc[:, 2], f.iloc[:, 3], s=11, marker="v", color=LOSS, lw=0)
    for k, t, xy in (("Sodalis", "Sodalis", (66, 5)), ("lepromatosis", "Mycobacterium\\ lepromatosis", (70, -2)), ("Serratia symbiotica (Peri", "Serratia\\ symbiotica", (4, -2))):
        r = f[f.ncbi_organism.str.contains(k, regex=False)].sort_values("GC_heading_toward_pct").iloc[0]; note(a, it(t), (r.iloc[2], r.iloc[3]), xy)
    a.set(xlim=(0, 118), ylim=(-6, 102), xticks=range(0, 101, 20), yticks=range(0, 101, 20), xlabel="Present GC4 (%)", ylabel="GC toward which recent\nsubstitutions lead (%)", title=f"Recent change ({len(d):,} species triplets)")
    a.legend(handles=[Line2D([], [], marker="o", color="k", ms=3.5, label="Median"), Line2D([], [], marker="v", color=LOSS, ls="", ms=4, label=f"Far below the trend ({len(f)})")], loc="upper center", bbox_to_anchor=(0.45, -0.17))
    d = rd("fig2c_repair_genes.csv"); a = ax[1, 0]; ge = list(dict.fromkeys(d.gene)); role = dict(mutY="8-oxoG", mutM="8-oxoG", mutT="8-oxoG", ogt="alkylation", vsr="T:G repair", ung="uracil", mutS="mismatch", ku="end joining", ligD="end joining", dnaE2="error-prone pol.", dinB="error-prone pol.", dnaE="main polymerase")
    for s, c, m_, of in (("GC-losing", LOSS, "v", -0.22), ("GC-gaining", GAIN, "^", 0), ("Unshifted controls", DARK, "o", 0.22)):
        w = d[d.group == s].set_index("gene").loc[ge]
        a.errorbar(w.net_change_pct, np.arange(len(ge)) + of, xerr=[w.net_change_pct - w.ci95_low, w.ci95_high - w.net_change_pct], fmt=m_, color=c, ms=4, lw=1, mfc="white" if s[0] == "U" else c, label=f"{s} ({w.genome_pairs.iloc[0]} pairs)")
    a.axvline(0, color="k", lw=0.7); a.set_yticks(range(len(ge))); a.set_yticklabels([f"{it(g)} ({role[g]})" for g in ge]); a.invert_yaxis(); a.set_xlim(-30, 32); a.set_xticks([-20, -10, 0, 10, 20, 30])
    a.set_xlabel("Net change in gene presence\n(% of genome pairs)"); a.set_title("Repair and replication genes"); a.legend(loc="upper center", bbox_to_anchor=(0.35, -0.2), handletextpad=0.3)
    d = rd("fig2d_genome_size.csv"); a = ax[1, 1]
    for s, x, l, c, m, n in ((-1, 0, LOSS_L, LOSS, "v", "GC-losing"), (1, 1.75, GAIN_L, GAIN, "^", "GC-gaining")):
        b = d[np.sign(d.GC_change_points) == s]; paired(a, x, np.log2(b.size_relatives_Mb), np.log2(b.size_shifted_Mb), l, c, m, np.median)
        a.text(x + 0.5, 3.85, f"{n} ({len(b)})\nmedian change\n{b.size_ratio.median():.2f}-fold", ha="center", va="bottom", color=c, fontsize=7)
    a.set(xlim=(-0.25, 3), ylim=(-2.1, 5.1), yticks=range(-2, 4), ylabel="Genome size (Mb)", title="Genome size"); a.set_yticklabels(["0.25", "0.5", "1", "2", "4", "8"])
    a.set_xticks([0, 1, 1.75, 2.75]); a.set_xticklabels(["Relatives", "Shifted"] * 2)
    letters(ax, dx=-0.26); return save(fig, "Figure_2")


def fig3():
    fig, ax = plt.subplots(2, 2, figsize=(W, 6.3)); fig.subplots_adjust(hspace=0.52, wspace=0.46)
    d = rd("fig3a_ecoli_knockouts.csv").set_index("strain"); a = ax[0, 0]
    for k, (s, t, c, m) in enumerate((("Wild type", "Wild type", DARK, "o"), ("mutT removed", it("mutT") + " removed", GAIN, "^"), ("mutY removed", it("mutY") + " removed", LOSS, "v"), ("mutM and mutY removed", it("mutM") + " and " + it("mutY") + "\nremoved", LOSS, "v"))):
        r = d.loc[s]; a.errorbar(r.equilibrium_GC_pct, k, xerr=[[r.equilibrium_GC_pct - r.ci95_low], [r.ci95_high - r.equilibrium_GC_pct]], fmt=m, color=c, ms=6, lw=1.4)
    a.set_yticks(range(4)); a.set_yticklabels(["Wild type", it("mutT") + " removed", it("mutY") + " removed", it("mutM") + " and " + it("mutY") + "\nremoved"])
    a.axvline(50.8, color=DARK, ls="--", lw=0.8); a.text(53, -0.62, "present GC", fontsize=7, va="center", color=DARK)
    a.set(xlim=(-4, 104), ylim=(3.5, -0.95), xlabel="Equilibrium GC implied by mutation (%)"); a.set_title(it("E.\\,coli") + " mutation accumulation")
    d = rd("fig3b_rare_variants.csv"); a = ax[0, 1]; x, y = d.present_GC4_pct, d.mutation_implied_GC_pct; g = d.groupby(pd.cut(x, range(0, 101, 10)), observed=True)
    a.plot([0, 100], [0, 100], color=DARK, ls="--", lw=0.8); a.scatter(x, y, s=2.5, color=GREY, alpha=0.5, lw=0, rasterized=True); a.plot(g.present_GC4_pct.median(), g.mutation_implied_GC_pct.median(), "-o", color="k", ms=4, lw=1.2, label="Median"); a.legend(loc="upper left")
    a.set(xlim=(0, 101), ylim=(0, 101), xticks=range(0, 101, 20), yticks=range(0, 101, 20), xlabel="Present GC4 (%)", ylabel="GC implied by\nsingle-genome variants (%)", title=f"Rare variants ({len(d):,} species)")
    d = rd("fig3c_kegg_genes.csv"); a = ax[1, 0]; n = d[d.set == "random"].size_adjusted_GC_difference; h = d[d.set != "random"].set_index("gene_or_KO").size_adjusted_GC_difference
    a.hist(n, bins=np.arange(-3.25, 3.3, 0.25), color=GREY, label=f"Random genes ({len(n)})")
    for s, t, c in (("mutY", 20, LOSS), ("dnaE2", 17, "k"), ("ung", 17, "k")):
        a.annotate(it(s), (h[s], 0), xytext=(h[s], t), ha="center", fontsize=8, color=c, arrowprops=dict(arrowstyle="-|>", lw=0.9, color=c, shrinkB=0))
    a.set(xlim=(-3.4, 3.7), xlabel="GC difference, with gene minus without\n(points, adjusted for genome size)", ylabel="Number of genes", title="KEGG species pairs"); a.set_ylim(0, a.get_ylim()[1] * 1.18); a.legend(loc="upper left")
    d = rd("fig3d_mutY_spectrum.csv"); a = ax[1, 1]; v = np.log2(d[["rate_ratio_without_vs_with_mutY", "ci95_low", "ci95_high"]].values)
    for k in range(6):
        c = LOSS if k == 0 else DARK; a.errorbar(v[k, 0], k, xerr=[[v[k, 0] - v[k, 1]], [v[k, 2] - v[k, 0]]], fmt="D" if k == 0 else "o", color=c, ms=5, lw=1.3)
    a.axvline(0, color="k", lw=0.7); a.set_yticks(range(6)); a.set_yticklabels([s.replace(">", "\u2192") for s in d.substitution]); a.invert_yaxis(); a.set_xticks(np.log2([0.75, 1, 1.5, 2])); a.set_xticklabels(["0.75", "1", "1.5", "2"]); a.set_xlim(-0.55, 1.15)
    a.set_xlabel("Rare-variant rate, without " + it("mutY") + " / with (fold)"); a.set_title(f"Variant classes ({d.species_pairs.iloc[0]} species pairs)")
    letters(ax, dx=-0.26); return save(fig, "Figure_3")


def fig4():
    fig, ax = plt.subplots(3, 2, figsize=(W, 8.6)); fig.subplots_adjust(hspace=0.58, wspace=0.5); r = np.random.default_rng(2)
    d = rd("fig4a_scan_shifted_lineages.csv").set_index("cog"); a = ax[0, 0]; a.axhline(0, color=DARK, lw=0.6); a.axvline(0, color=DARK, lw=0.6)
    a.scatter(d.score_missing_from_losers + r.uniform(-0.06, 0.06, len(d)), d.score_present_in_gainers + r.uniform(-0.06, 0.06, len(d)), s=3.5, color=GREY, alpha=0.6, lw=0, rasterized=True)
    for c, n, col, dx, dy, m in (("COG1194", "mutY", LOSS, -0.5, 0, "D"), ("COG3727", "vsr", "k", 1.3, -3.6, "o"), ("COG1054", "trhO", GAIN, 0.75, -0.25, "s")):
        x, y = d.score_missing_from_losers[c], d.score_present_in_gainers[c]; a.scatter([x], [y], s=28, color=col, marker=m, zorder=5, edgecolor="w", lw=0.6)
        a.annotate(it(n), (x, y), xytext=(x + dx, y + dy), ha="right" if dx < 0 else "left", va="center", color=col, fontsize=8, arrowprops=dict(arrowstyle="-", lw=0.6, color=col, shrinkB=3) if n == "vsr" else None)
    a.set(xlim=(-5, 9.2), ylim=(-4.6, 7), xticks=range(-4, 9, 2), yticks=range(-4, 7, 2), xlabel="Missing from GC-losing lineages (score)", ylabel="Present in GC-gaining\nlineages (score)", title=f"Shifted lineages ({len(d):,} families)")
    d = rd("fig4b_scan_species_pairs.csv").set_index("cog"); a = ax[0, 1]; a.hist(d.size_adjusted_t, bins=np.arange(-6, 6.3, 0.25), color=GREY)
    for c, n, col, h in (("COG1194", "mutY", LOSS, 95), ("COG3727", "vsr", "k", 150), ("COG1054", "trhO", GAIN, 95)):
        a.annotate(it(n), (d.size_adjusted_t[c], 2), xytext=(d.size_adjusted_t[c], h), ha="center", color=col, fontsize=8, arrowprops=dict(arrowstyle="-|>", lw=0.8, color=col, shrinkB=0))
    a.set(xlim=(-6.4, 6.6), xlabel="GC, species with gene versus without\n(size-adjusted t)", ylabel="Gene families", title=f"COG 2024 species pairs ({len(d):,} families)")
    d = rd("fig4c_mutY_gain_loss.csv"); a = ax[1, 0]; a.axhline(0, color=DARK, lw=0.7, zorder=0); w_, l_ = "GC_minus_outgroup_with_mutY", "GC_minus_outgroup_without_mutY"
    for x, ch, first, second, l, c, m in ((0, "loss", w_, l_, LOSS_L, LOSS, "v"), (1.8, "gain", l_, w_, GAIN_L, GAIN, "^")):
        q = d[d.inferred_mutY_change == ch]; paired(a, x, q[first], q[second], l, c, m, np.mean)
        for col, X, k in ((first, x - 0.17, l), (second, x + 1.17, c)):
            v = q[col].values; b = v[r.integers(0, len(v), (4000, len(v)))].mean(1); lo, hi = np.quantile(b, [0.025, 0.975])
            a.errorbar(X, v.mean(), yerr=[[v.mean() - lo], [hi - v.mean()]], fmt="none", ecolor="k", lw=1.4, capsize=2, zorder=5)
        a.text(x + 0.5, 45, f"{'Lost' if ch == 'loss' else 'Gained'} ({len(q)} pairs)", ha="center", va="bottom", color=c)
    a.set(xlim=(-0.4, 3.2), ylim=(-56, 54), yticks=[-40, -20, 0, 20, 40], ylabel="GC relative to outgroup (points)"); a.set_xticks([0, 1, 1.8, 2.8]); a.set_xticklabels(["Kept it", "Lost it", "Lacks it", "Gained it"]); a.set_title("Inferred loss and gain of " + it("mutY"))
    d = rd("fig4d_gap_by_divergence.csv"); a = ax[1, 1]; x = d.median_divergence; a.fill_between(x, d["random_genes_2.5pct"], d["random_genes_97.5pct"], color=GREY, alpha=0.45, lw=0); a.plot(x, d.random_genes_median, color=DARK, lw=1, ls="--")
    a.errorbar(x, d.mutY_GC_gap_mean, yerr=[d.mutY_GC_gap_mean - d.ci95_low, d.ci95_high - d.mutY_GC_gap_mean], fmt="-D", color=LOSS, ms=4, lw=1.3); a.text(0.31, 12.6, it("mutY"), color=LOSS, fontsize=8, ha="right"); a.text(0.44, -4.3, "151 random genes\n(middle 95%)", color=DARK, fontsize=7, ha="center", va="center")
    a.set(xlim=(-0.02, 0.8), ylim=(-13, 17), xticks=[0, 0.2, 0.4, 0.6, 0.8], yticks=[-10, -5, 0, 5, 10, 15], xlabel="Protein divergence of species pair\n(substitutions per site)", ylabel="GC, with gene minus\nwithout (points)", title="Divergence of species pairs")
    d = rd("fig4e_amino_acids.csv").sort_values("change_per_10_GC_points_pct", ascending=False); a = ax[2, 0]
    t3 = dict(A="Ala", R="Arg", G="Gly", P="Pro", V="Val", L="Leu", D="Asp", H="His", W="Trp", E="Glu", M="Met", C="Cys", T="Thr", Q="Gln", Y="Tyr", F="Phe", S="Ser", N="Asn", I="Ile", K="Lys")
    a.bar(range(20), d.iloc[:, 1], yerr=d.iloc[:, 2], color=[GAIN if v > 0 else LOSS for v in d.iloc[:, 1]], width=0.75, error_kw=dict(lw=0.7)); a.axhline(0, color="k", lw=0.6); a.set_xticks(range(20)); a.set_xticklabels([t3[s] for s in d.amino_acid], rotation=90)
    a.set(xlim=(-0.7, 19.7), ylim=(-1.1, 1.3), ylabel="Change in share of residues\nper +10 GC points (%)", title="Amino-acid composition")
    d = rd("fig4f_evolutionary_rate.csv").set_index("group"); a = ax[2, 1]; sets = [("GC loss", "GC loss, all"), ("loss, size kept", "GC loss,\nsize kept"), ("loss, genome shrunk >30%", "GC loss,\nshrunk >30%"), ("GC gain", "GC gain, all"), ("gain, size kept", "GC gain,\nsize kept")]
    for k, (s, _) in enumerate(sets):
        q = d.loc[s]; c = LOSS if "loss" in s else GAIN; a.errorbar(q.rate_ratio, k, xerr=[[q.rate_ratio - q.ci95_low], [q.ci95_high - q.rate_ratio]], fmt="D" if c == LOSS else "o", color=c, ms=5, lw=1.3)
    a.axvline(1, color=DARK, lw=0.8, ls="--"); a.set_yticks(range(5)); a.set_yticklabels([f"{t} ({int(d.n[s])})" for s, t in sets]); a.set(ylim=(4.5, -0.5), xlim=(0.85, 1.7), xticks=[1, 1.2, 1.4, 1.6], xlabel="Rate of protein evolution relative to\nmatched unshifted lineages (fold)", title="Protein evolution")
    letters(ax, dx=-0.24); return save(fig, "Figure_4")


def figS1():
    fig, ax = plt.subplots(2, 2, figsize=(W, 7.2), gridspec_kw=dict(height_ratios=[1.35, 1])); fig.subplots_adjust(hspace=0.42, wspace=0.5)
    d = rd("suppfig1a_mutY_subsets.csv"); a = ax[0, 0]; sub = list(dict.fromkeys(d.subset))
    short = {"Similar genome size (0.8-1.25x)": "Similar genome size", "Same five oxygen-related genes": "Same oxygen genes", "Genomes at least 99% complete, at most 1% contaminated": "Highest-quality genomes", "Complete or chromosome-level assemblies": "Complete assemblies", "Recovered on normalized branch lengths": "Normalized tree"}
    for s, c, m, of in (("GC-losing", LOSS, "v", -0.17), ("GC-gaining", GAIN, "^", 0.17)):
        w = d[d.direction == s].set_index("subset").loc[sub]; v = 100 * w[["share_in_expected_direction", "ci95_low", "ci95_high"]].values
        a.errorbar(v[:, 0], np.arange(len(sub)) + of, xerr=[np.maximum(v[:, 0] - v[:, 1], 0), np.maximum(v[:, 2] - v[:, 0], 0)], fmt=m, color=c, ms=4, lw=1, label=s)
    a.axvline(50, color=DARK, lw=0.8, ls="--"); a.set_yticks(range(len(sub))); a.set_yticklabels([short.get(s, s) for s in sub]); a.invert_yaxis(); a.set(xlim=(15, 103), xticks=[25, 50, 75, 100], xlabel=it("mutY") + " differences in the\nexpected direction (%)"); a.set_title("Subsets of shifts"); a.legend(loc="lower left", bbox_to_anchor=(-0.02, 0.0), handletextpad=0.2)
    d = rd("suppfig1b_oxygen.csv"); a = ax[0, 1]; a.errorbar(d.mean_GC_difference, range(len(d)), xerr=[d.mean_GC_difference - d.ci95_low, d.ci95_high - d.mean_GC_difference], fmt="D", color=LOSS, ms=5, lw=1.3); a.axvline(0, color="k", lw=0.7); a.set_yticks(range(len(d)))
    a.set_yticklabels([f"{t}\n({n})" for t, n in zip(["All pairs", "Same terminal\noxidases", "Same oxygen\ngenes", "Both with heme-\ncopper oxidase", "Neither oxidase"], d.species_pairs)]); a.set(ylim=(len(d) - 0.5, -0.5), xlim=(-1, 9), xlabel="GC, with " + it("mutY") + " minus\nwithout (points)"); a.set_title("Oxygen-related genes")
    d = rd("suppfig1c_phylogenetic_regression.csv").set_index("cog"); a = ax[1, 0]; a.hist(d.t, bins=np.arange(-7, 9.3, 0.25), color=GREY); rk = int((d.t > d.t["COG1194"]).sum()) + 1
    a.annotate(f"{it('mutY')}\n(rank {rk})", (d.t["COG1194"], 3), xytext=(d.t["COG1194"], 75), ha="center", fontsize=7, color=LOSS, arrowprops=dict(arrowstyle="-|>", lw=0.8, color=LOSS, shrinkB=0)); a.set(xlabel="t, phylogenetic regression of GC on gene", ylabel="Gene families", title=f"Phylogenetic regression ({len(d):,} families)")
    d = rd("suppfig1d_shift_size.csv"); a = ax[1, 1]; l = list(dict.fromkeys(d.GC_change_points))
    for s, c, m, of, t in (("GC-losing", LOSS, "v", -0.1, "lost by GC-losing lineages"), ("GC-gaining", GAIN, "^", 0.1, "gained by GC-gaining lineages")):
        w = d[d.direction == s]; v = 100 * w[["share_with_expected_change", "ci95_low", "ci95_high"]].values; a.errorbar(np.arange(4) + of, v[:, 0], yerr=[v[:, 0] - v[:, 1], v[:, 2] - v[:, 0]], fmt=m, color=c, ms=5, lw=1.2, label=f"{it('mutY')} {t}")
    a.set_xticks(range(4)); a.set_xticklabels([s.replace("-", "\u2013").replace("20 or more", "\u226520") for s in l]); a.set(ylim=(0, 66), xlim=(-0.4, 3.4), xlabel="Size of GC shift (points)", ylabel="Share of shifts (%)", title="Size of shift"); a.legend(loc="upper left", handletextpad=0.2)
    letters(ax, dx=-0.3); return save(fig, "Supplementary_Figure_1")


def figS3():
    fig, ax = plt.subplots(1, 3, figsize=(W, 2.5)); fig.subplots_adjust(wspace=0.5)
    d = rd("suppfig3ab_null_calibration.csv"); a = ax[0]; five = d[d.threshold_SD == 5]
    models = (("Brownian motion in GC", "GC", "GC simulated, GC tested", GREY), ("Brownian motion in logit GC", "logit GC", "Logit simulated, logit tested", GAIN), ("Brownian motion in logit GC", "GC", "Logit simulated, GC tested", LOSS))
    for k, (m, t, l, c) in enumerate(models):
        v = five[(five.simulated_model == m) & (five.detection_scale == t)].false_shifts.value_counts().reindex(range(5), fill_value=0)
        a.bar(v.index + (k - 1) * 0.27, v.values, 0.25, color=c, label=l)
    a.set(xlabel="False shifts per simulation", ylabel="Simulations (of 1,000)", title="Threshold of 5 SD", xticks=range(5), ylim=(0, 1000), yticks=range(0, 1001, 250)); a.set_yticklabels(["0", "250", "500", "750", "1,000"]); a.legend(loc="upper center", bbox_to_anchor=(0.4, -0.24), handlelength=0.9, handletextpad=0.4)
    a = ax[1]; real = {4: 3560, 5: 1587, 6: 681}; g = d[(d.simulated_model == "Brownian motion in GC")].groupby("threshold_SD").false_shifts.agg(["mean", "max"])
    a.axhline(0, color=GREY, lw=0.6); a.plot(list(real), list(real.values()), "o-", color=DARK, ms=4, lw=1); a.plot(g.index, g["mean"], "s--", color=LOSS, ms=4, lw=1); a.vlines(g.index, 0, g["max"], color=LOSS, lw=1)
    a.set_yscale("symlog", linthresh=1, linscale=0.6); a.set_yticks([0, 1, 10, 100, 1000]); a.set_yticklabels(["0", "1", "10", "100", "1,000"]); a.minorticks_off(); a.set(xlim=(3.6, 6.4), ylim=(-0.15, 9000), xticks=[4, 5, 6], xlabel="Threshold (robust SD)", ylabel="Shifts detected", title="Real and simulated data")
    a.text(4.35, 4300, "Real data", color=DARK, fontsize=7, va="bottom"); a.text(4.25, 14, "Simulations\n(mean, maximum)", color=LOSS, fontsize=7, va="bottom")
    d = rd("suppfig3c_logit_detection.csv"); a = ax[2]; x, y = d.SD_on_GC.abs(), d.SD_on_logit_GC.abs(); b = d.large_well_supported; h = d.detected_on_logit_GC
    a.plot([4, 17], [4, 17], color=DARK, lw=0.7, ls="--")
    for q, c, l in ((~b, GREY, "Other"), (b, LOSS, "Large")):
        a.scatter(x[q], y[q], s=5, color=c, alpha=0.6, lw=0, label=f"{l} ({h[q].sum():,} of {q.sum():,} found)", rasterized=True)
    a.axhline(5, color="k", lw=0.6); a.set(xlabel="Shift size on GC (SD)", ylabel="Shift size on logit GC (SD)", title="1,587 reported shifts", xlim=(4.5, 17), ylim=(-0.4, 17)); a.legend(loc="upper center", bbox_to_anchor=(0.45, -0.24), handletextpad=0.1)
    letters(ax, dx=-0.3); return save(fig, "Supplementary_Figure_3")


def figS2():
    fig, ax = plt.subplots(1, 3, figsize=(W, 2.6), width_ratios=[1.05, 1, 0.95]); fig.subplots_adjust(wspace=0.95)
    d = rd("suppfig2a_malassezia.csv"); a = ax[0]; k = d.mutY_present == 1; x, y = d.twofold_GC_pct, d.fourfold_GC_pct; co = np.polyfit(x[k], y[k], 2); g = np.linspace(44, 88, 100)
    A = np.vander(x[k], 3); e = y[k] - A @ co; V = np.vander(g, 3); se = np.sqrt(e @ e / (k.sum() - 3) * (1 + np.einsum("ij,jk,ik->i", V, np.linalg.inv(A.T @ A), V))); t = 2.1199  # t quantile, 16 degrees of freedom
    a.fill_between(g, V @ co - t * se, V @ co + t * se, color="#DDDDDD", lw=0); a.plot(g, V @ co, color=DARK, lw=0.9); a.scatter(x[k], y[k], s=11, marker="s", color=DARK, lw=0, zorder=2)
    c = d[~k].iloc[0]; p = np.polyval(co, c.twofold_GC_pct); a.plot([c.twofold_GC_pct] * 2, [c.fourfold_GC_pct + 1, p], color=LOSS, lw=1, ls=":"); a.scatter(c.twofold_GC_pct, c.fourfold_GC_pct, s=24, color=LOSS, zorder=3)
    a.text(c.twofold_GC_pct + 1.5, c.fourfold_GC_pct - 1.5, it("M. cuniculi") + "\n(no " + it("mutY") + ")", color=LOSS, fontsize=7, va="top", ha="center"); a.text(45, 92, "19 species\nwith " + it("mutY"), color=DARK, fontsize=7, va="top")
    a.set(xlabel="GC at twofold sites (%)", ylabel="GC at fourfold sites (%)", title=it("Malassezia") + " yeasts", xticks=[50, 60, 70, 80], xlim=(43, 90), ylim=(42, 93))
    d = rd("suppfig2b_mutY_losses.csv"); a = ax[1]; col = "fourfold_GC_relative_to_relatives_points"; m = d.groupby("lineage_without_mutY")[col].agg(["median", "size"]).sort_values("median", ascending=False); r = np.random.default_rng(3); a.axvline(0, color="k", lw=0.7)
    nice = {"Malassezia cuniculi": it("M. cuniculi"), "Acytostelium": it("Acytostelium"), "Babesia and Theileria": it("Babesia, Theileria"), "Cryptosporidium and gregarines": it("Cryptosporidium") + ",\ngregarines", "Heterogastridium": it("Heterogastridium")}
    for i, (n, w) in enumerate(m.iterrows()):
        v = d[d.lineage_without_mutY == n][col].values
        if len(v) > 1:
            a.scatter(v, i + r.uniform(-0.22, 0.22, len(v)), s=4, color=LOSS, alpha=0.35, lw=0, rasterized=True); a.plot([w["median"]] * 2, [i - 0.34, i + 0.34], color="k", lw=1.5)
        else:
            a.scatter(v, [i], s=18, color=LOSS, lw=0)
    a.set_yticks(range(len(m))); a.set_yticklabels([f"{nice.get(n, n)} ({int(w['size'])})" for n, w in m.iterrows()]); a.set(xlabel="Fourfold GC relative to\nrelatives with " + it("mutY") + " (points)", title="Eight losses of " + it("mutY"), xticks=[-20, -10, 0, 10], xlim=(-23, 11))
    d = rd("suppfig2c_mouse_rates.csv"); q = rd("suppfig2c_mouse_equilibrium.csv").set_index("group").equilibrium_GC_pct; a = ax[2]; a.axvline(1, color="k", lw=0.7); P = "#7A2E8E"
    for i, w in d.iterrows():
        a.errorbar(w.rate_ratio_D_vs_B, i - 0.16, xerr=[[w.rate_ratio_D_vs_B - w.D_ci95_low], [w.D_ci95_high - w.rate_ratio_D_vs_B]], fmt="o", ms=3.2, lw=1, color=LOSS)
        a.errorbar(w.rate_ratio_BXD68_vs_B, i + 0.17, xerr=[[w.rate_ratio_BXD68_vs_B - w.BXD68_ci95_low], [w.BXD68_ci95_high - w.rate_ratio_BXD68_vs_B]], fmt="D", ms=2.8, lw=1, color=P)
    a.set_xscale("log", base=2); a.set_xticks([1, 2, 4, 8]); a.set_xticklabels(["1", "2", "4", "8"]); a.minorticks_off(); a.set_xlim(0.8, 24); a.set_yticks(range(len(d))); a.set_yticklabels([s.replace(">", "\u2192") for s in d.mutation]); a.invert_yaxis()
    for y0, l, c in ((2.35, "Equilibrium GC", "k"), (3.2, f"{q['B haplotype']:.1f}%  B", DARK), (3.95, f"{q['D haplotype']:.1f}%  D", LOSS), (4.7, f"{q['BXD68']:.1f}%  BXD68", P)):
        a.text(3.4, y0, l, fontsize=6.5, color=c, va="center")
    a.set(xlabel="Mutation rate relative to\nB haplotype (fold)", title="Mouse " + it("Mutyh"))
    letters(ax[:1], dx=-0.34); ax[1].text(-0.9, 1.05, "b", transform=ax[1].transAxes, fontsize=10, fontweight="bold", va="bottom"); ax[2].text(-0.8, 1.05, "c", transform=ax[2].transAxes, fontsize=10, fontweight="bold", va="bottom")
    return save(fig, "Supplementary_Figure_2")


if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4, figS1, figS2, figS3):
        plt.close(f()); print("drawn", f.__name__)
