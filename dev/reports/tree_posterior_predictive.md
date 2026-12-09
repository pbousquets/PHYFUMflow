# Tree-aware posterior predictive plots

`plot_posterior_predictive.py` simulates the same CpG loci across an inferred rooted tree using PHYFUM's three- or five-rate strict-clock model. It reads the cell replacement, methylation, and demethylation rates plus the stem-cell count and beta observation parameters from each posterior draw. When present, `flipflop.nu` and `flipflop.zeta` supply the rates for hemimethylated cells. An omitted rate shares `flipflop.mu` or `flipflop.gamma`, respectively. The plotter uses the unnormalized PHYFUM niche generator and passes each tip's methylated allele fraction through the fitted beta observation model.

In regular PHYFUM, each locus starts fully methylated or unmethylated with equal probability at the LCA. A log with `founder.duration` enables the separate origin-to-LCA phase. A single founder cell evolves in absolute time over that duration and then expands clonally at the LCA. An unmethylated, hemimethylated, or fully methylated founder produces a niche entirely in that corresponding cell state. The founder uses the four methylation and demethylation rates and evolves independently of the niche clock.

The LCA-to-MRCA stem and the descendant branches use the niche generator and the logged `clock.rate`, which defaults to one when omitted. The stem length comes from the draw's `lca.branch` or the legacy `luca_branch`. The tree's root branch length supplies the LCA-to-MRCA duration when neither column is present. Use `--lca-branch` to supply one stem length for all draws. The previous `--luca-branch` and `--luca_branch` spellings are also accepted.

The Snakemake rules for fixed stem-cell counts and for integration over stem-cell counts each pass their consensus tree. The simulation holds the supplied topology and descendant branch lengths fixed across draws. The PDF shows observed and predicted beta histograms for each matched sample, plus a pairwise page when at least two samples are available. Each predictive pair uses the same posterior draw and CpG locus for both tips.

## Standalone use

```sh
python3 src/phyfum/workflow/aux/plot_posterior_predictive.py \
    --betas observed.csv --log posterior.log --tree consensus.tree \
    --output posterior.pdf --seed 123
```

Supply a single rooted NEXUS or Newick tree. Beta CSV columns identify samples and the first column identifies loci. The input beta values are on the 0–1 scale. The script uses all log rows by default. Pass `--burnin N` to discard the first `N` rows when using an untrimmed log.

Logs generated with PHYFUM's `--four-rates` and `--neoplasm` can use the same command. The standard generator shares founder and niche rates and defaults to origin frequencies `0.5 0 0.5`. If the fitted model used different origin frequencies, pass `--origin-frequencies U H M` with the fitted unmethylated, hemimethylated, and methylated probabilities. If it used separately configured founder rates, pass `--founder-rates MU GAMMA NU ZETA`. For either option, supply fixed numbers or the exact column names of logged draws.

## Verification

The regression tests compare the three- and five-rate generators with the Java test fixtures. They also check the founder transition, clonal expansion, separate clock scaling, shared locus states, and beta observation noise. Short fits generated with the local PHYFUM build produced six-page PDFs for five-rate PHYFUM and for the founder model with either tied or independent rates. The original fixed-cell and integrated fixtures reproduced the previous version's histograms and paired simulations with the same seed.
