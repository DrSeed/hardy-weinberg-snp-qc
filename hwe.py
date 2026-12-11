# Hardy-Weinberg equilibrium tests for biallelic SNPs: chi-square and exact.
import math
import numpy as np


def genotype_counts(genotypes):
    g = np.asarray(genotypes)
    return int((g == 0).sum()), int((g == 1).sum()), int((g == 2).sum())


def hwe_chisq(n_hom1, n_het, n_hom2):
    n = n_hom1 + n_het + n_hom2
    p = (2 * n_hom1 + n_het) / (2 * n)
    exp = np.array([p * p, 2 * p * (1 - p), (1 - p) ** 2]) * n
    if np.any(exp == 0):
        return 1.0
    stat = float(np.sum((np.array([n_hom1, n_het, n_hom2]) - exp) ** 2 / exp))
    return math.erfc(math.sqrt(stat / 2))  # chi-square survival function, 1 df


def hwe_exact(n_hom1, n_het, n_hom2):
    """Exact test (Wigginton, Cutler & Abecasis 2005): sum P of tables no more likely than observed."""
    n_rare_hom, n_common_hom = sorted((n_hom1, n_hom2))
    n = n_hom1 + n_het + n_hom2
    rare = 2 * n_rare_hom + n_het
    if rare == 0:
        return 1.0
    probs = np.zeros(rare + 1)
    mid = rare * (2 * n - rare) // (2 * n)
    if (rare - mid) % 2:
        mid += 1
    probs[mid] = 1.0
    het, homr = mid, (rare - mid) // 2
    homc = n - het - homr
    while het >= 2:
        probs[het - 2] = probs[het] * het * (het - 1) / (4 * (homr + 1) * (homc + 1))
        het, homr, homc = het - 2, homr + 1, homc + 1
    het, homr = mid, (rare - mid) // 2
    homc = n - het - homr
    while het <= rare - 2:
        probs[het + 2] = probs[het] * 4 * homr * homc / ((het + 2) * (het + 1))
        het, homr, homc = het + 2, homr - 1, homc - 1
    probs /= probs.sum()
    return float(min(1.0, probs[probs <= probs[n_het] * (1 + 1e-9)].sum()))


def inbreeding_f(n_hom1, n_het, n_hom2):
    # F = 1 - observed / expected heterozygosity. Positive means a heterozygote deficit.
    n = n_hom1 + n_het + n_hom2
    p = (2 * n_hom1 + n_het) / (2 * n)
    h_exp = 2 * p * (1 - p)
    return 1 - (n_het / n) / h_exp if h_exp > 0 else 0.0
