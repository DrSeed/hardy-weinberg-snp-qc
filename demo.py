# Self-contained demo: clean SNPs, rare SNPs, het-dropout artefacts and a hidden two-population mix.
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from hwe import genotype_counts, hwe_chisq, hwe_exact, inbreeding_f

N = 1000


def snp(cls, rng):
    if cls == "clean":
        return rng.binomial(2, rng.uniform(0.05, 0.5), N)
    if cls == "rare (clean)":
        return rng.binomial(2, rng.uniform(0.002, 0.01), N)
    if cls == "het dropout artefact":
        g = rng.binomial(2, rng.uniform(0.1, 0.5), N)
        drop = (g == 1) & (rng.random(N) < 0.15)
        g[drop] = rng.choice([0, 2], drop.sum())
        return g
    p1 = rng.uniform(0.05, 0.3)
    return np.concatenate([rng.binomial(2, p1, N // 2), rng.binomial(2, min(p1 + 0.4, 0.95), N // 2)])


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(13)
    design = {"clean": 1500, "rare (clean)": 400, "het dropout artefact": 100, "two populations mixed": 100}
    rows = []
    for cls, n in design.items():
        for _ in range(n):
            hom_ref, het, hom_alt = genotype_counts(snp(cls, rng))
            rows.append({"class": cls, "het": het, "p_exact": hwe_exact(hom_ref, het, hom_alt),
                         "p_chisq": hwe_chisq(hom_ref, het, hom_alt), "F": inbreeding_f(hom_ref, het, hom_alt)})
    df = pd.DataFrame(rows)
    summary = df.groupby("class", sort=False).agg(
        n=("p_exact", "size"),
        pct_flag_exact_1e6=("p_exact", lambda p: round(100 * np.mean(p < 1e-6), 1)),
        pct_flag_chisq_1e6=("p_chisq", lambda p: round(100 * np.mean(p < 1e-6), 1)),
        pct_flag_exact_1e3=("p_exact", lambda p: round(100 * np.mean(p < 1e-3), 1)),
        pct_flag_chisq_1e3=("p_chisq", lambda p: round(100 * np.mean(p < 1e-3), 1)),
        median_F=("F", lambda f: round(float(np.median(f)), 3))).reset_index()
    summary.to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(17, 4.8))
    colours = {"clean": "#999999", "rare (clean)": "#1f77b4", "het dropout artefact": "#d62728", "two populations mixed": "#ff7f0e"}
    for cls, c in colours.items():
        p = np.sort(df.loc[df["class"] == cls, "p_exact"].values)
        exp = (np.arange(1, len(p) + 1) - 0.5) / len(p)
        axes[0].plot(-np.log10(exp), -np.log10(p), ".", ms=4, color=c, label=cls)
    lim = axes[0].get_xlim()[1]
    axes[0].plot([0, lim], [0, lim], "k--", lw=1)
    axes[0].axhline(6, color="k", ls=":", lw=1, label="p = 1e-6")
    axes[0].set_xlabel("expected -log10 p")
    axes[0].set_ylabel("observed -log10 p (exact test)")
    axes[0].set_title("QQ plot of HWE tests")
    axes[0].legend(fontsize=8)

    for cls, c in colours.items():
        axes[1].hist(df.loc[df["class"] == cls, "F"], bins=np.linspace(-0.3, 0.6, 46), alpha=0.6, color=c, label=cls, density=True)
    axes[1].set_xlabel("inbreeding coefficient F (positive = too few heterozygotes)")
    axes[1].set_ylabel("density")
    axes[1].set_title("Both failure modes look like het deficit")
    axes[1].legend(fontsize=8)

    rare = df[df["class"] == "rare (clean)"]
    axes[2].scatter(-np.log10(rare["p_exact"]), -np.log10(rare["p_chisq"]), s=10, color="#1f77b4")
    m = max(-np.log10(rare["p_chisq"]).max(), 4)
    axes[2].plot([0, m], [0, m], "k--", lw=1)
    axes[2].set_xlabel("-log10 p, exact test")
    axes[2].set_ylabel("-log10 p, chi-square")
    axes[2].set_title("Rare SNPs: chi-square cries wolf")
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=120)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
