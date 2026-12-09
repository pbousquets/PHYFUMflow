import click
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import Phylo
from Bio.Nexus.Nexus import NexusError
from Bio.Nexus.Trees import TreeError
from Bio.Phylo.NewickIO import NewickError
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
from scipy.linalg import expm


POSTERIOR_COLUMNS = {
    "alignment.stemCells": "stem_cells",
    "flipflop.lambda": "lam",
    "flipflop.mu": "mu",
    "flipflop.gamma": "gamma",
    "errorModel.deltaOffset": "delta",
    "errorModel.etaOffset": "eta",
    "errorModel.kappaScale": "kappa",
}
BETA_BINS = np.linspace(0.0, 1.0, 101)
DATA_COLOR = "tab:blue"
PREDICTIVE_COLOR = "tab:red"


def generate_state_var(stem_cells):
    """List (heterozygous, fully methylated) cell counts in PHYFUM state order."""
    return [(k, m) for m in range(stem_cells + 1) for k in range(stem_cells - m + 1)]


def generate_rate_matrix(stem_cells, lam, mu, gamma, state_var):
    """Return the original PHYFUM generator with parent states on rows."""
    replacement = lam / (stem_cells - 1)
    state_indices = {state: index for index, state in enumerate(state_var)}
    rates = np.zeros((len(state_var), len(state_var)))
    for parent, (k, m) in enumerate(state_var):
        unmethylated = stem_cells - k - m
        # A move outside the state space has zero rate because its source count is zero.
        transitions = (
            ((k + 1, m), unmethylated * (k * replacement + 2 * mu)),
            ((k, m + 1), unmethylated * m * replacement),
            ((k - 1, m + 1), k * (m * replacement + mu)),
            ((k - 1, m), k * (unmethylated * replacement + gamma)),
            ((k, m - 1), m * unmethylated * replacement),
            ((k + 1, m - 1), m * (k * replacement + 2 * gamma)),
        )
        for child, rate in transitions:
            if rate:
                rates[parent, state_indices[child]] = rate
    np.fill_diagonal(rates, -rates.sum(axis=1))
    return rates


def transition_matrix(rates, elapsed_time):
    probabilities = expm(rates * elapsed_time)
    # Correct floating-point roundoff before using the rows for sampling.
    probabilities = np.maximum(probabilities, 0.0)
    return probabilities / probabilities.sum(axis=1, keepdims=True)


def simulate_tree(tree, draw, n_loci, rng):
    """Simulate the same loci at every tip under one posterior draw."""
    stem_cells = int(draw.stem_cells)
    state_var = generate_state_var(stem_cells)
    rates = generate_rate_matrix(stem_cells, draw.lam, draw.mu, draw.gamma, state_var)
    fractions = np.array([k + 2 * m for k, m in state_var]) / (2 * stem_cells)
    means = draw.delta + (draw.eta - draw.delta) * fractions
    alpha, beta = means * draw.kappa, (1 - means) * draw.kappa
    matrices = {}

    def evolve(parent_states, length):
        if length == 0 or draw.clock_rate == 0:
            return parent_states
        if length not in matrices:
            matrices[length] = transition_matrix(rates, length * draw.clock_rate)
        probabilities = matrices[length]
        child_states = np.empty_like(parent_states)
        for state in np.unique(parent_states):
            loci = np.flatnonzero(parent_states == state)
            child_states[loci] = rng.choice(len(state_var), size=loci.size, p=probabilities[state])
        return child_states

    # PHYFUMflow starts each locus fully methylated or unmethylated with equal probability.
    ancestor_states = rng.integers(0, 2, size=n_loci) * (len(state_var) - 1)
    states_at = {tree.root: evolve(ancestor_states, draw.stem_length)}
    predicted = {}

    # Sibling branches inherit the same per-locus states, then evolve independently.
    for clade in tree.find_clades(order="level"):
        states = states_at.pop(clade)
        if clade.is_terminal():
            predicted[clade.name] = rng.beta(alpha[states], beta[states])
        for child in clade.clades:
            states_at[child] = evolve(states, child.branch_length)
    return predicted


def read_tree(tree_file):
    """Read a single rooted NEXUS or Newick tree with branch lengths in years."""
    with open(tree_file, encoding="utf-8-sig") as handle:
        header = next((line.strip() for line in handle if line.strip()), "")
        tree_format = "nexus" if header.upper().startswith("#NEXUS") else "newick"
        handle.seek(0)
        try:
            tree = Phylo.read(handle, tree_format)
        except (NexusError, TreeError, NewickError) as error:
            raise ValueError(f"Could not read tree {tree_file}. {error}") from error

    for clade in tree.find_clades():
        if clade.branch_length is None:
            clade.branch_length = 0.0
        if not np.isfinite(clade.branch_length) or clade.branch_length < 0:
            raise ValueError("Tree branch lengths must be finite and non-negative")

    tips = tree.get_terminals()
    for tip in tips:
        # Biopython's NEXUS reader can retain quotes from the Translate block.
        if tree_format == "nexus" and tip.name and tip.name[0] in ("'", '"'):
            quote = tip.name[0]
            if len(tip.name) > 1 and tip.name.endswith(quote):
                tip.name = tip.name[1:-1].replace(quote * 2, quote)
    tip_names = {tip.name for tip in tips}
    if not all(tip_names) or len(tip_names) != len(tips):
        raise ValueError("Tree tips must have unique, non-empty names")
    return tree


def read_posterior(log_file, burnin, tree_stem_length, luca_branch):
    posterior = pd.read_csv(log_file, sep="\t", comment="#", index_col=0).iloc[burnin:]
    if posterior.empty:
        raise ValueError("No posterior samples remain after burn-in")
    if {"flipflop.nu", "flipflop.zeta", "founder.duration"}.intersection(posterior.columns):
        raise ValueError("Expected a log from the original three-rate PHYFUM model")
    missing = POSTERIOR_COLUMNS.keys() - set(posterior.columns)
    if missing:
        raise ValueError(f"Missing posterior columns {', '.join(sorted(missing))}")

    draws = posterior[list(POSTERIOR_COLUMNS)].rename(columns=POSTERIOR_COLUMNS)
    draws["stem_length"] = posterior.get("luca_branch", tree_stem_length) if luca_branch is None else luca_branch
    draws["clock_rate"] = posterior.get("clock.rate", 1.0)
    draws = draws.astype(float)

    if not np.isfinite(draws.to_numpy()).all():
        raise ValueError("Posterior parameters must be finite numbers")
    if ((draws.stem_cells < 2) | (draws.stem_cells % 1 != 0)).any():
        raise ValueError("The number of stem cells must be an integer of at least two")
    if (draws[["lam", "mu", "gamma", "stem_length", "clock_rate"]] < 0).any().any():
        raise ValueError("Posterior rates and stem lengths must be non-negative")
    offsets = draws[["delta", "eta"]]
    if ((offsets <= 0) | (offsets >= 1)).any().any() or (draws.kappa <= 0).any():
        raise ValueError("Beta error model offsets must lie in (0, 1) and kappa must be positive")
    return draws


def simulate_posterior(tree, posterior, samples, n_loci, rng):
    # Keep all draws in the marginal histograms. For pair plots, retain a
    # shared subsample of draw/locus positions across tips to bound memory use.
    positions = np.sort(rng.choice(len(posterior) * n_loci, size=min(len(posterior), 10) * n_loci, replace=False))
    offsets = np.searchsorted(positions, np.arange(len(posterior) + 1) * n_loci)
    counts = {sample: np.zeros(len(BETA_BINS) - 1, dtype=np.int64) for sample in samples}
    paired = {sample: np.empty(len(positions)) for sample in samples}

    for index, draw in enumerate(posterior.itertuples(index=False)):
        predicted = simulate_tree(tree, draw, n_loci, rng)
        selected = slice(offsets[index], offsets[index + 1])
        loci = positions[selected] % n_loci
        for sample in samples:
            counts[sample] += np.histogram(predicted[sample], bins=BETA_BINS)[0]
            paired[sample][selected] = predicted[sample][loci]

    return counts, paired


def plot_marginal(ax, observed, predictive_counts):
    observed = observed.dropna()
    if not observed.empty:
        ax.hist(observed, bins=BETA_BINS, density=True, color=DATA_COLOR, alpha=0.45, label="Data")
    widths = np.diff(BETA_BINS)
    density = predictive_counts / (predictive_counts.sum() * widths)
    ax.bar(
        BETA_BINS[:-1], density, width=widths, align="edge", color=PREDICTIVE_COLOR,
        alpha=0.45, linewidth=0, label="Posterior predictive",
    )
    ax.set_xlim(0.0, 1.0)


def plot_pairs(observed, counts, paired):
    samples = observed.columns
    n_samples = len(samples)
    fig, axes = plt.subplots(n_samples, n_samples, figsize=(2.1 * n_samples, 2.1 * n_samples))

    for i, sample_y in enumerate(samples):
        for j, sample_x in enumerate(samples):
            ax = axes[i, j]
            if j > i:
                ax.remove()
                continue
            if i == j:
                plot_marginal(ax, observed[sample_x], counts[sample_x])
                ax.set_title(sample_x)
                ax.set_yticks([])
            else:
                xy = observed[[sample_x, sample_y]].dropna()
                ax.hexbin(
                    paired[sample_x], paired[sample_y], gridsize=18, extent=(0, 1, 0, 1),
                    cmap="Reds", mincnt=1, linewidths=0,
                )
                ax.scatter(xy[sample_x], xy[sample_y], s=7, alpha=0.35, color=DATA_COLOR, rasterized=True)
                if len(xy) > 2:
                    sns.kdeplot(
                        data=xy, x=sample_x, y=sample_y, ax=ax, levels=4, thresh=0.1,
                        color=DATA_COLOR, linewidths=1, warn_singular=False, clip=((0, 1), (0, 1)),
                    )
                ax.set(xlim=(0, 1), ylim=(0, 1), yticks=(0, 0.5, 1), ylabel=sample_y if j == 0 else "")
            ax.set(xticks=(0, 0.5, 1), xlabel=sample_x if i == n_samples - 1 else "")

    handles = [
        Patch(facecolor=DATA_COLOR, alpha=0.45, label="Data"),
        Patch(facecolor=PREDICTIVE_COLOR, alpha=0.45, label="Posterior predictive"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False)
    sns.despine(fig=fig)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return fig


@click.command()
@click.option("--betas", required=True, type=click.Path(exists=True, dir_okay=False), help="Observed beta CSV.")
@click.option("--log", required=True, type=click.Path(exists=True, dir_okay=False), help="PHYFUM posterior log.")
@click.option(
    "--tree", "tree_file", required=True, type=click.Path(exists=True, dir_okay=False),
    help="A single rooted NEXUS or Newick tree with branch lengths in years.",
)
@click.option("--output", required=True, type=click.Path(dir_okay=False), help="Output PDF.")
@click.option(
    "--burnin", default=0, show_default=True, type=click.IntRange(min=0),
    help="Number of rows to discard from the start of the log.",
)
@click.option("--seed", type=click.IntRange(min=0), help="Random seed for reproducible simulations.")
@click.option(
    "--luca-branch", "--luca_branch", type=click.FloatRange(min=0),
    help="Override the stem length in years. Defaults to the logged luca_branch or the tree's root length.",
)
def main(betas, log, tree_file, output, burnin, seed, luca_branch):
    """Plot posterior predictives on a tree under the original three-rate PHYFUM model."""
    try:
        tree = read_tree(tree_file)
        posterior = read_posterior(log, burnin, tree.root.branch_length, luca_branch)
        data = pd.read_csv(betas, index_col=0)
        tip_names = {tip.name for tip in tree.get_terminals()}
        samples = [sample for sample in data.columns if sample in tip_names]
        if not samples:
            raise ValueError("No beta CSV columns match tree tips")
        if data.empty:
            raise ValueError("The beta CSV contains no loci")
        observed = data[samples].astype(float)
        if ((observed < 0) | (observed > 1)).any().any():
            raise ValueError("Observed beta values must lie in [0, 1]")
    except ValueError as error:
        raise click.ClickException(str(error)) from error

    click.echo(f"Simulating {len(posterior)} draws for {len(observed)} loci across {len(samples)} matched samples.")
    rng = np.random.default_rng(seed)
    counts, paired = simulate_posterior(tree, posterior, samples, len(observed), rng)

    with PdfPages(output) as pdf:
        for sample in samples:
            fig, ax = plt.subplots()
            plot_marginal(ax, observed[sample], counts[sample])
            ax.set(xlabel="Fraction methylated (beta)", ylabel="Probability density", title=sample)
            ax.legend()
            sns.despine(fig=fig)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

        if len(samples) > 1:
            fig = plot_pairs(observed, counts, paired)
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
