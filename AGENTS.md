# AGENTS.md

# Project description
- PHYFUMflow is a Snakemake pipeline implementation of PHYFUM that can be installed or used as a Docker image. It automates end-to-end experiments to use PHYFUM from raw-data to results.
- [PHYFUM](https://github.com/pbousquets/PHYFUM.git) is a fork of the phylogenetic software BEAST 1.8.3 with extended models to study somatic evolution using fluctuating methylation clocks.
- This Snakemake pipeline was originally called PHYFUM but was recently renamed to PHYFUMflow, some documentation may still reflect that.

# Model description
- PHYFUM models the somatic evolution of fluctuating CpG sites using a continuous time markov chain model that takes into account methylation, demethylation, and cell replacement of a stem-cell niche of a given size. It is a multi-sample phylogenetic implementation of the flipflop model.

# Coding instructions
- Write human-readable code and comment it.
- Minimize existing code edits that are not strictly necessary. Ask for my input on improvements that are not necessary but may be beneficial.
- Commit changes after each interaction with me that modifies the code. Write detailed and succinct commit messages. Do not push commits unless specified.
- Save markdown reports in dev/reports/ when we add main features to the code. When we add small modifications to previous features, modify previous dev/reports so that we don't accumulate too many of these files

# Other resources
- You can find the local PHYFUM repository at: ~/projects/flipFlop/PHYFUM
- PHYFUMflow manuscript (do not parse unless needed): ~/projects/flipFlop/manuscript/PhyfumV3GenomeBiology.docx
