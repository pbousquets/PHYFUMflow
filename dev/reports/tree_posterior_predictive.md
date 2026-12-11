# Tree-aware posterior predictive plots

`plot_posterior_predictive.py` simulates the same CpG loci across the tips of each sampled rooted tree using PHYFUM's three- or five-rate strict-clock model. It reads the cell replacement, methylation, and demethylation rates plus the stem-cell count and beta observation parameters from the corresponding posterior draw. When present, `flipflop.nu` and `flipflop.zeta` supply the rates for hemimethylated cells. An omitted rate shares `flipflop.mu` or `flipflop.gamma`, respectively. The plotter uses the unnormalized PHYFUM niche generator and passes each tip's methylated allele fraction through the fitted beta observation model.

In regular PHYFUM, the origin frequencies give the distribution over niche states at the LCA. A log with `founder.duration` gives the frequencies over three states of a single founder cell. The founder evolves in absolute time over that duration and then expands clonally at the LCA. An unmethylated, hemimethylated, or fully methylated founder produces a niche entirely in that corresponding cell state. The founder uses the four methylation and demethylation rates and evolves independently of the niche clock. Both models default to probability 0.5 on each of the fully unmethylated and fully methylated states.

The LCA-to-MRCA stem and the descendant branches use the niche generator and the logged `clock.rate`, which defaults to one when omitted. The stem length comes from the draw's `lca.branch` or the legacy `luca_branch`. The matched tree's root branch length supplies the LCA-to-MRCA duration when neither column is present. Use `--lca-branch` to supply one stem length for all draws. The previous `--luca-branch` and `--luca_branch` spellings are also accepted.

Pass `--force-no-origin` to simulate the regular PHYFUM model from the origin even when the log comes from a neoplasm fit. The plotter adds each draw's `founder.duration` to its LCA-to-MRCA stem length and evolves the niche over that full interval using the fitted niche rates and clock. It starts at the origin with the regular niche state distribution. By default, neoplasm logs use the separate founder phase.

The fixed-cell and integrated Snakemake rules pass their posterior `.trees` files with the corresponding logs. This carries uncertainty in tree topology and branch lengths into the predictions. The PDF shows observed and predicted beta histograms for each matched sample, plus a pairwise page when at least two samples are available. Each predictive pair uses the same posterior draw, tree, and CpG locus for both tips.

Each beta histogram includes the pooled predictive density and a shaded pointwise 95% band. In each bin, the band runs from the 2.5th to the 97.5th percentile of the densities across simulated datasets. The diagonals of the pairwise page show the same histograms and bands.

The upper triangle shows blue observed density contours over red predictive hexagons. When there are too few values for a density estimate or the data are singular, observed pairs appear as blue points in those panels. The lower triangle shows every complete observed pair, colored with viridis by its local point density.

## Standalone use

```sh
python3 src/phyfum/workflow/aux/plot_posterior_predictive.py \
    --betas observed.csv --log posterior.log --trees posterior.trees \
    --output posterior.pdf --seed 123
```

The plotter uses the `.trees` file with the same basename as the log by default. Pass `--trees` for a different BEAST NEXUS trace, or use `--tree consensus.tree` to fix the topology and branch lengths across draws using a single rooted NEXUS or Newick tree.

The plotter creates any missing parent directories for `--output`.

Beta CSV columns identify samples. CSVs may have a leading locus-ID column or begin directly with sample columns. The plotter recognizes a blank locus-column header and accepts `--stripRownames` for a named locus column, as used by the Snakemake rules. Sample names must match the tree tips exactly. The plotter reports names missing from either input before simulation. The input beta values are on the 0–1 scale. Posterior trees and log rows are paired in file order. The plotter checks that the files contain the same number of draws and that each log `state` matches the BEAST `STATE_<number>` label at the same position. State IDs may repeat. Pass `--burnin N` to discard the first `N` paired draws after validation. The tree reader also accepts bare labels such as `A6-2` in NEXUS `TRANSLATE` tables.

Use `--origin-frequencies` followed by space-separated values or a single comma-separated vector. When simulating the founder phase, supply three values in unmethylated, hemimethylated, and fully methylated order. For regular PHYFUM and `--force-no-origin` with `S` stem cells, supply `(S+1)(S+2)/2` values in PHYFUM state order. The number of fully methylated cells increases in the outer loop and the number of hemimethylated cells increases within each group. For example, two cells give six states, so the default is `0.5 0 0 0 0 0.5`. A custom niche vector requires one stem-cell count across the retained draws. The default applies to each draw's own state space when stem-cell counts vary.

Values can be fixed probabilities or the exact column names of logged probabilities. They must sum to one for each draw. If the fitted neoplasm model used separate founder rates, supply numbers or log column names with `--founder-rates MU GAMMA NU ZETA`. The standard generator shares founder and niche rates.

## Verification

The regression tests compare the three- and five-rate generators with the Java test fixtures. They also check the founder transition, clonal expansion, separate clock scaling, shared locus states, and beta observation noise. Short fits generated with the local PHYFUM build produced six-page PDFs for five-rate PHYFUM and for the founder model with either tied or independent rates. The original fixed-cell and integrated fixtures reproduced the previous version's histograms and paired simulations with the same seed.

Custom origin vectors were verified through the CLI for both tree models. The regression tests cover vector lengths, probability validation, PHYFUM state order, and draws with different stem-cell counts.

Tree matching tests cover repeated state IDs, mismatched counts and order, state IDs written in scientific notation, and draw-specific branch lengths. Tree parsing tests cover bare and quoted labels. Both Snakemake plotting rules produced PDFs using all retained fixture states, including a two-chain fixed-cell run through LogCombiner. Single-tree mode reproduced the previous consensus predictions with the same seed.
