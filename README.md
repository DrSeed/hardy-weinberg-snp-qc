# Hardy-Weinberg SNP QC

> A SNP that fails Hardy-Weinberg is either a genotyping error, a hidden population structure, or real biology. The test can't tell you which.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated genotypes by `demo.py`: a QQ plot of exact HWE tests by SNP class, inbreeding coefficients, and chi-square against exact p-values for rare variants.

## Why This Exists

Every GWAS QC pipeline has a line like `--hwe 1e-6`. Few people know what it's catching, or what it's quietly letting through. This repo simulates the usual suspects (clean SNPs, rare SNPs, heterozygote dropout from a bad cluster plot, and two populations analysed as one) and runs both the textbook chi-square test and the exact test that PLINK actually uses.

## What's Inside

| Function | Purpose |
|----------|---------|
| `hwe_exact` | Exact test of Wigginton et al. Valid at any allele frequency |
| `hwe_chisq` | Pearson chi-square, 1 df. Fine for common SNPs, misleading for rare ones |
| `inbreeding_f` | 1 - observed/expected heterozygosity. Shows the *direction* of a deviation |

## Interpreting Failures

| Pattern | Likely cause | What to do |
|---------|--------------|------------|
| Het deficit at one SNP, controls fine | Genotype calling (het dropout) | Check the cluster plot, drop the SNP |
| Het deficit across many SNPs | Population structure (Wahlund effect) or relatedness | Stratify by ancestry, run PCA |
| Het excess | Paralogous or duplicated region, or contamination | Drop, or check copy number |
| Fails in cases only | Possibly real association | Test HWE in controls only |

## When NOT to Use This

- **Cases only.** A true disease association can push cases out of equilibrium. Apply the filter to controls.
- **Admixed or mixed-ancestry cohorts** without stratification. You'll throw away good SNPs.
- **Multi-allelic sites or sex chromosomes.** These tests assume biallelic, autosomal loci.

## The Uncomfortable Truth

An HWE filter doesn't remove *errors*. It removes *het deficits*, whatever caused them. Check what you drop.

## Further Reading

- Wigginton J. E., Cutler D. J. & Abecasis G. R. "A note on exact tests of Hardy-Weinberg equilibrium." American Journal of Human Genetics (2005).
- Anderson C. A. et al. "Data quality control in genetic case-control association studies." Nature Protocols (2010).
- Hardy G. H. "Mendelian proportions in a mixed population." Science (1908).
