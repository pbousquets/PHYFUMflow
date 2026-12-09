# Tree-aware posterior predictive plots

`plot_posterior_predictive.py` simulates the same CpG loci across an inferred rooted tree using PHYFUM's three- or five-rate strict-clock model. It reads the cell replacement, methylation, and demethylation rates plus the stem-cell count and beta observation parameters from each posterior draw. When present, `flipflop.nu` and `flipflop.zeta` supply the rates for hemimethylated cells. An omitted rate shares `flipflop.mu` or `flipflop.gamma`, respectively. The plotter uses the unnormalized PHYFUM niche generator and passes each tip's methylated allele fraction through the fitted beta observation model.

In regular PHYFUM, the origin frequencies give the distribution over niche states at the LCA. A log with `founder.duration` gives the frequencies over three states of a single founder cell. The founder evolves in absolute time over that duration and then expands clonally at the LCA. An unmethylated, hemimethylated, or fully methylated founder produces a niche entirely in that corresponding cell state. The founder uses the four methylation and demethylation rates and evolves independently of the niche clock. Both models default to probability 0.5 on each of the fully unmethylated and fully methylated states.

The LCA-to-MRCA stem and the descendant branches use the niche generator and the logged `clock.rate`, which defaults to one when omitted. The stem length comes from the draw's `lca.branch` or the legacy `luca_branch`. The tree's root branch length supplies the LCA-to-MRCA duration when neither column is present. Use `--lca-branch` to supply one stem length for all draws. The previous `--luca-branch` and `--luca_branch` spellings are also accepted.

The Snakemake rules for fixed stem-cell counts and for integration over stem-cell counts each pass their consensus tree. The simulation holds the supplied topology and descendant branch lengths fixed across draws. The PDF shows observed and predicted beta histograms for each matched sample, plus a pairwise page when at least two samples are available. Each predictive pair uses the same posterior draw and CpG locus for both tips.

## Standalone use

```sh
python3 src/phyfum/workflow/aux/plot_posterior_predictive.py \
    --betas observed.csv --log posterior.log --tree consensus.tree \
    --output posterior.pdf --seed 123
```

Supply a single rooted NEXUS or Newick tree. Beta CSV columns identify samples and the first column identifies loci. The input beta values are on the 0–1 scale. The script uses all log rows by default. Pass `--burnin N` to discard the first `N` rows when using an untrimmed log.

Use `--origin-frequencies` followed by space-separated values or a single comma-separated vector. With `founder.duration`, supply three values in unmethylated, hemimethylated, and fully methylated order. For regular PHYFUM with `S` stem cells, supply `(S+1)(S+2)/2` values in PHYFUM state order. The number of fully methylated cells increases in the outer loop and the number of hemimethylated cells increases within each group. For example, two cells give six states, so the default is `0.5 0 0 0 0 0.5`. A custom niche vector requires one stem-cell count across the retained draws. The default applies to each draw's own state space when stem-cell counts vary.

Values can be fixed probabilities or the exact column names of logged probabilities. They must sum to one for each draw. If the fitted neoplasm model used separate founder rates, supply numbers or log column names with `--founder-rates MU GAMMA NU ZETA`. The standard generator shares founder and niche rates.

## Verification

The regression tests compare the three- and five-rate generators with the Java test fixtures. They also check the founder transition, clonal expansion, separate clock scaling, shared locus states, and beta observation noise. Short fits generated with the local PHYFUM build produced six-page PDFs for five-rate PHYFUM and for the founder model with either tied or independent rates. The original fixed-cell and integrated fixtures reproduced the previous version's histograms and paired simulations with the same seed.

Custom origin vectors were verified through the CLI for both tree models. The regression tests cover vector lengths, probability validation, PHYFUM state order, and draws with different stem-cell counts.
