# Tree-aware posterior predictive plots

`plot_posterior_predictive.py` simulates the same CpG loci across an inferred rooted tree using the original PHYFUM model. It reads the cell replacement, methylation, and demethylation rates plus the stem-cell count and beta observation parameters from each posterior draw. The latent states track the counts of heterozygous and fully methylated cells. Each tip's methylated allele fraction is passed through the fitted beta observation model before comparison with the observed beta CSV.

Each locus starts fully methylated or unmethylated with equal probability at the cenancestor. The stem leading to the tree root and the descendant branches use the same three-rate transition matrix. The stem length comes from the draw's `luca_branch`, with the tree's root branch length as the fallback when the column is absent. Use `--luca-branch` to supply one length for all draws. The script scales the branch lengths in years by the logged strict-clock rate, which defaults to one when omitted.

The Snakemake rules for fixed stem-cell counts and for integration over stem-cell counts each pass their consensus tree. The simulation holds the supplied topology and descendant branch lengths fixed across draws. The PDF shows observed and predicted beta histograms for each matched sample, plus a pairwise page when at least two samples are available. Each predictive pair uses the same posterior draw and CpG locus for both tips.

## Standalone use

```sh
python3 src/phyfum/workflow/aux/plot_posterior_predictive.py \
    --betas observed.csv --log posterior.log --tree consensus.tree \
    --output posterior.pdf --seed 123
```

Supply a single rooted NEXUS or Newick tree. Beta CSV columns identify samples and the first column identifies loci. The input beta values are on the 0–1 scale. The script uses all log rows by default. Pass `--burnin N` to discard the first `N` rows when using an untrimmed log.

## Verification

The regression tests compare the generator with the original Java test fixture and verify evolution along the stem and descendant branches, shared locus states, and independent beta observation noise. Both Snakemake plotting rules produced six-page PDFs from the five-sample repository fixtures.
