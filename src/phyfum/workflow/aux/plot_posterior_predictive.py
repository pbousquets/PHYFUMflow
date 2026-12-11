import re
from decimal import Decimal, InvalidOperation
from io import StringIO
from pathlib import Path

import click
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import Phylo
from Bio.Nexus.Nexus import NexusError, safename
from Bio.Nexus.Trees import TreeError
from Bio.Phylo.BaseTree import Tree
from Bio.Phylo.NewickIO import NewickError
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.linalg import expm
from scipy.ndimage import gaussian_filter


POSTERIOR_COLUMNS = {
    "alignment.stemCells": "stem_cells",
    "flipflop.lambda": "lam",
    "flipflop.mu": "mu",
    "flipflop.gamma": "gamma",
    "errorModel.deltaOffset": "delta",
    "errorModel.etaOffset": "eta",
    "errorModel.kappaScale": "kappa",
}
FOUNDER_RATE_COLUMNS = {"founder_mu": "mu", "founder_gamma": "gamma", "founder_nu": "nu", "founder_zeta": "zeta"}
BETA_BINS = np.linspace(0.0, 1.0, 101)
DATA_COLOR = "tab:blue"
PREDICTIVE_COLOR = "tab:red"
PREDICTIVE_BAND_ALPHA = 0.2
NEXUS_QUOTED_OR_COMMENT = r"""'(?:''|[^'])*'|"(?:""|[^"])*"|\[[^\]]*\]"""
NEXUS_TRANSLATE = re.compile(
    rf"""(^[ \t]*translate\b|(?<=;)\s*translate\b)((?:{NEXUS_QUOTED_OR_COMMENT}|[^;'"\[])*);""",
    re.IGNORECASE | re.MULTILINE,
)
NEXUS_TRANSLATION_LABEL = re.compile(
    rf"""{NEXUS_QUOTED_OR_COMMENT}|((?:^|,)\s*[0-9]+\s+)([^\s,;'"\[\]]+)""",
)


def generate_state_var(stem_cells):
    """List (heterozygous, fully methylated) cell counts in PHYFUM state order."""
    return [(k, m) for m in range(stem_cells + 1) for k in range(stem_cells - m + 1)]


def generate_rate_matrix(stem_cells, lam, mu, gamma, state_var, *, nu=None, zeta=None):
    """Return the PHYFUM niche generator with parent states on rows."""
    nu = mu if nu is None else nu
    zeta = gamma if zeta is None else zeta
    replacement = lam / (stem_cells - 1)
    state_indices = {state: index for index, state in enumerate(state_var)}
    rates = np.zeros((len(state_var), len(state_var)))
    for parent, (k, m) in enumerate(state_var):
        unmethylated = stem_cells - k - m
        # A move outside the state space has zero rate because its source count is zero.
        transitions = (
            ((k + 1, m), unmethylated * (k * replacement + 2 * mu)),
            ((k, m + 1), unmethylated * m * replacement),
            ((k - 1, m + 1), k * (m * replacement + nu)),
            ((k - 1, m), k * (unmethylated * replacement + zeta)),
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


def founder_state_probabilities(draw):
    """Evolve the origin frequencies in unmethylated, hemi- and fully methylated order."""
    origin = draw.origin_frequencies
    if draw.founder_duration == 0:
        return origin
    mu, gamma, nu, zeta = draw.founder_mu, draw.founder_gamma, draw.founder_nu, draw.founder_zeta
    rates = np.array([
        [-2 * mu, 2 * mu, 0],
        [zeta, -(nu + zeta), nu],
        [0, 2 * gamma, -2 * gamma],
    ])
    # The founder evolves in absolute time, independent of the niche clock and replacement.
    return origin @ transition_matrix(rates, draw.founder_duration)


def simulate_tree(tree, draw, n_loci, rng):
    """Simulate the same loci at every tip under one posterior draw."""
    stem_cells = int(draw.stem_cells)
    state_var = generate_state_var(stem_cells)
    rates = generate_rate_matrix(
        stem_cells, draw.lam, draw.mu, draw.gamma, state_var,
        nu=getattr(draw, "nu", None), zeta=getattr(draw, "zeta", None),
    )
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

    if hasattr(draw, "founder_duration"):
        # Clonal expansion copies the founder's diploid state into all S niche cells.
        ancestral_states = rng.choice(
            [0, stem_cells, len(state_var) - 1], size=n_loci, p=founder_state_probabilities(draw),
        )
    elif hasattr(draw, "origin_frequencies"):
        ancestral_states = rng.choice(len(state_var), size=n_loci, p=draw.origin_frequencies)
    else:
        # The default gives equal probability to fully unmethylated and fully methylated niches.
        ancestral_states = rng.integers(0, 2, size=n_loci) * (len(state_var) - 1)
    stem_length = getattr(draw, "stem_length", tree.root.branch_length or 0.0)
    stem_length += getattr(draw, "origin_to_lca_length", 0.0)
    states_at = {tree.root: evolve(ancestral_states, stem_length)}
    predicted = {}

    # Sibling branches inherit the same per-locus states, then evolve independently.
    for clade in tree.find_clades(order="level"):
        states = states_at.pop(clade)
        if clade.is_terminal():
            predicted[clade.name] = rng.beta(alpha[states], beta[states])
        for child in clade.clades:
            states_at[child] = evolve(states, child.branch_length)
    return predicted


def nexus_input(handle):
    """Quote bare labels in TRANSLATE tables before passing them to Biopython."""
    def quote_label(match):
        prefix, label = match.groups()
        return match[0] if label is None else prefix + safename(label)

    def quote_translate(match):
        command, entries = match.groups()
        return command + NEXUS_TRANSLATION_LABEL.sub(quote_label, entries) + ";"

    # Some APE outputs leave hyphenated names bare. Repair the translation table in memory.
    return StringIO(NEXUS_TRANSLATE.sub(quote_translate, handle.read()))


def read_tree(tree_file):
    """Read a single rooted NEXUS or Newick tree with branch lengths in years."""
    with open(tree_file, encoding="utf-8-sig") as handle:
        header = next((line.strip() for line in handle if line.strip()), "")
        tree_format = "nexus" if header.upper().startswith("#NEXUS") else "newick"
        handle.seek(0)
        try:
            source = nexus_input(handle) if tree_format == "nexus" else handle
            tree = Phylo.read(source, tree_format)
        except (NexusError, TreeError, NewickError) as error:
            raise ValueError(f"Could not read tree {tree_file}. {error}") from error

    prepare_tree(tree, tree_format)
    return tree


def prepare_tree(tree, tree_format):
    """Validate branch lengths and return the normalized tip names."""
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
    return tip_names


def log_state(value):
    """Parse a BEAST state without rounding large integers or scientific notation."""
    try:
        state = Decimal(str(value))
    except InvalidOperation as error:
        raise ValueError(f"Invalid BEAST state in posterior log {value!r}") from error
    if not state.is_finite() or state < 0 or state != state.to_integral_value():
        raise ValueError(f"Invalid BEAST state in posterior log {value!r}")
    return state


def match_posterior_trees(posterior, trees_file, *, burnin=0):
    """Validate state IDs in file order, then discard the same initial draws from both inputs."""
    if posterior.index.name != "state":
        raise ValueError("The first column of the BEAST posterior log must be state")
    retained_draws = posterior.iloc[burnin:]
    if len(retained_draws) == 0:
        raise ValueError("No posterior samples remain after burn-in")
    with open(trees_file, encoding="utf-8-sig") as handle:
        try:
            trees = list(Phylo.parse(nexus_input(handle), "nexus"))
        except (NexusError, TreeError, NewickError) as error:
            raise ValueError(f"Could not read posterior trees from {trees_file}. {error}") from error

    if len(posterior) != len(trees):
        raise ValueError(f"Posterior log row count ({len(posterior)}) differs from tree count ({len(trees)})")
    for row, (state, tree) in enumerate(zip(posterior.index, trees), start=1):
        match = re.fullmatch(r"STATE_([0-9]+)", tree.name or "", flags=re.IGNORECASE)
        if match is None:
            raise ValueError(f"Expected a BEAST tree name of the form STATE_<number> at row {row}, got {tree.name!r}")
        if log_state(state) != int(match[1]):
            raise ValueError(f"BEAST state mismatch at row {row}. Log has {state!r}, tree has {tree.name!r}")

    retained_trees = trees[burnin:]
    tip_names = None
    for tree in retained_trees:
        current_tips = prepare_tree(tree, "nexus")
        if tip_names is None:
            tip_names = current_tips
        elif current_tips != tip_names:
            raise ValueError(f"Posterior tree {tree.name} has a different set of tip names")
    return retained_draws, retained_trees


def posterior_value(posterior, source):
    """Resolve a CLI value to a fixed number or a trace column."""
    if source in posterior.columns:
        return posterior[source]
    try:
        return float(source)
    except ValueError as error:
        raise ValueError(f"Expected a number or posterior column name, got {source!r}") from error


def read_origin_frequencies(posterior, sources, state_count):
    """Read one probability per origin state and normalize rounding errors."""
    if len(sources) != state_count:
        raise ValueError(f"Expected {state_count} origin frequencies, got {len(sources)}")
    probabilities = pd.DataFrame(
        {i: posterior_value(posterior, source) for i, source in enumerate(sources)},
        index=posterior.index,
        dtype=float,
    ).to_numpy()
    totals = probabilities.sum(axis=1, keepdims=True)
    if (probabilities < 0).any() or not np.allclose(totals, 1.0, rtol=0, atol=1e-8):
        raise ValueError("Origin frequencies must be finite, non-negative, and sum to one for every draw")
    return probabilities / totals


def read_posterior_log(log_file, burnin):
    posterior = pd.read_csv(log_file, sep="\t", comment="#", index_col=0, dtype={"state": str}).iloc[burnin:]
    if posterior.empty:
        raise ValueError("No posterior samples remain after burn-in")
    return posterior


def read_posterior(
    log_file, burnin, tree_stem_length, luca_branch, *,
    origin_frequencies=None, founder_rates=None, force_no_origin=False,
):
    return prepare_draws(
        read_posterior_log(log_file, burnin), tree_stem_length, luca_branch,
        origin_frequencies=origin_frequencies, founder_rates=founder_rates, force_no_origin=force_no_origin,
    )


def prepare_draws(
    posterior, tree_stem_length, luca_branch, *,
    origin_frequencies=None, founder_rates=None, force_no_origin=False,
):
    missing = POSTERIOR_COLUMNS.keys() - set(posterior.columns)
    if missing:
        raise ValueError(f"Missing posterior columns {', '.join(sorted(missing))}")

    draws = posterior[list(POSTERIOR_COLUMNS)].rename(columns=POSTERIOR_COLUMNS)
    draws["nu"] = posterior.get("flipflop.nu", draws["mu"])
    draws["zeta"] = posterior.get("flipflop.zeta", draws["gamma"])
    nonnegative_columns = ["lam", "mu", "gamma", "nu", "zeta", "clock_rate"]
    logged_stem = posterior.get("lca.branch", posterior.get("luca_branch", tree_stem_length))
    stem_length = logged_stem if luca_branch is None else luca_branch
    if stem_length is not None:
        draws["stem_length"] = stem_length
        nonnegative_columns.append("stem_length")
    draws["clock_rate"] = posterior.get("clock.rate", 1.0)

    has_founder_duration = "founder.duration" in posterior.columns
    use_founder = has_founder_duration and not force_no_origin
    if use_founder:
        draws["founder_duration"] = posterior["founder.duration"]
        nonnegative_columns.extend(["founder_duration", *FOUNDER_RATE_COLUMNS])
        if founder_rates is None:
            for column, shared_rate in FOUNDER_RATE_COLUMNS.items():
                draws[column] = draws[shared_rate]
        else:
            for column, source in zip(FOUNDER_RATE_COLUMNS, founder_rates):
                draws[column] = posterior_value(posterior, source)
    elif has_founder_duration:
        # This interval is part of the niche stem when using the regular model.
        draws["origin_to_lca_length"] = posterior["founder.duration"]
        nonnegative_columns.append("origin_to_lca_length")
    elif "lca.fraction" in posterior.columns or (founder_rates is not None and not force_no_origin):
        raise ValueError("A posterior log with founder.duration is required for neoplasm timing")
    draws = draws.astype(float)

    if not np.isfinite(draws.to_numpy()).all():
        raise ValueError("Posterior parameters must be finite numbers")
    if ((draws.stem_cells < 2) | (draws.stem_cells % 1 != 0)).any():
        raise ValueError("The number of stem cells must be an integer of at least two")
    if (draws[nonnegative_columns] < 0).any().any():
        raise ValueError("Posterior rates and branch durations must be non-negative")
    offsets = draws[["delta", "eta"]]
    if ((offsets <= 0) | (offsets >= 1)).any().any() or (draws.kappa <= 0).any():
        raise ValueError("Beta error model offsets must lie in (0, 1) and kappa must be positive")

    if use_founder:
        sources = (0.5, 0.0, 0.5) if origin_frequencies is None else origin_frequencies
        draws["origin_frequencies"] = list(read_origin_frequencies(posterior, sources, state_count=3))
    elif origin_frequencies is not None:
        stem_cell_counts = draws.stem_cells.unique()
        if len(stem_cell_counts) != 1:
            raise ValueError("A custom niche origin distribution requires the same stem-cell count in every draw")
        stem_cells = int(stem_cell_counts[0])
        state_count = (stem_cells + 1) * (stem_cells + 2) // 2
        draws["origin_frequencies"] = list(read_origin_frequencies(posterior, origin_frequencies, state_count))
    return draws


def simulate_posterior(tree, posterior, samples, n_loci, rng):
    trees = [tree] * len(posterior) if isinstance(tree, Tree) else tree
    if len(trees) != len(posterior):
        raise ValueError("Expected one tree per posterior draw")

    # Keep one histogram per draw for each tip. For pair plots, retain a
    # shared subsample of draw/locus positions across tips to bound memory use.
    positions = np.sort(rng.choice(len(posterior) * n_loci, size=min(len(posterior), 10) * n_loci, replace=False))
    offsets = np.searchsorted(positions, np.arange(len(posterior) + 1) * n_loci)
    counts_by_draw = {
        sample: np.empty((len(posterior), len(BETA_BINS) - 1), dtype=np.min_scalar_type(n_loci))
        for sample in samples
    }
    paired = {sample: np.empty(len(positions)) for sample in samples}

    for index, (draw, draw_tree) in enumerate(zip(posterior.itertuples(index=False), trees)):
        predicted = simulate_tree(draw_tree, draw, n_loci, rng)
        selected = slice(offsets[index], offsets[index + 1])
        loci = positions[selected] % n_loci
        for sample in samples:
            counts_by_draw[sample][index] = np.histogram(predicted[sample], bins=BETA_BINS)[0]
            paired[sample][selected] = predicted[sample][loci]

    return counts_by_draw, paired


def summarize_marginal(counts_by_draw):
    """Calculate the pooled density and the pointwise band across datasets."""
    widths = np.diff(BETA_BINS)
    totals = counts_by_draw.sum(axis=1, keepdims=True)
    densities = counts_by_draw / (totals * widths)
    lower, upper = np.percentile(densities, [2.5, 97.5], axis=0)
    pooled = counts_by_draw.sum(axis=0) / (totals.sum() * widths)
    return pooled, lower, upper


def plot_marginal(ax, observed, marginal):
    observed = observed.dropna()
    if not observed.empty:
        ax.hist(observed, bins=BETA_BINS, density=True, color=DATA_COLOR, alpha=0.45, label="Data")
    pooled, lower, upper = marginal
    ax.bar(
        BETA_BINS[:-1], pooled, width=np.diff(BETA_BINS), align="edge", color=PREDICTIVE_COLOR,
        alpha=0.45, linewidth=0, label="Posterior predictive",
    )
    # Extend the last pair of bounds to the final bin edge for a step-shaped band.
    ax.fill_between(
        BETA_BINS, np.append(lower, lower[-1]), np.append(upper, upper[-1]), step="post",
        color=PREDICTIVE_COLOR, alpha=PREDICTIVE_BAND_ALPHA, linewidth=0, zorder=0.5,
        label="95% predictive band",
    )
    ax.set_xlim(0.0, 1.0)


def plot_observed_scatter(ax, values):
    if len(values) == 0:
        return

    # Estimate local point density on the beta grid and draw denser points on top.
    n_bins = 40
    x_bins, y_bins = np.minimum((values * n_bins).astype(int), n_bins - 1).T
    counts = np.zeros((n_bins, n_bins))
    np.add.at(counts, (x_bins, y_bins), 1)
    density = gaussian_filter(counts, sigma=1)[x_bins, y_bins]
    order = np.argsort(density, kind="stable")
    x, y = values[order].T
    ax.scatter(x, y, c=density[order], cmap="viridis", s=6, alpha=0.85, linewidths=0, rasterized=True)


def plot_pairs(observed, marginals, paired):
    samples = observed.columns
    n_samples = len(samples)
    fig, axes = plt.subplots(n_samples, n_samples, figsize=(2.1 * n_samples, 2.1 * n_samples))

    for i, sample_y in enumerate(samples):
        for j, sample_x in enumerate(samples):
            ax = axes[i, j]
            if i == j:
                plot_marginal(ax, observed[sample_x], marginals[sample_x])
                ax.set_title(sample_x)
                ax.set_yticks([])
            else:
                xy = observed[[sample_x, sample_y]].dropna()
                values = xy.to_numpy()
                if j < i:
                    plot_observed_scatter(ax, values)
                else:
                    ax.hexbin(
                        paired[sample_x], paired[sample_y], gridsize=18, extent=(0, 1, 0, 1),
                        cmap="Reds", mincnt=1, linewidths=0, alpha=0.7,
                    )
                    collection_count = len(ax.collections)
                    # A bivariate density estimate requires points spanning two dimensions.
                    if len(values) > 2 and np.linalg.matrix_rank(values - values[0]) == 2:
                        sns.kdeplot(
                            data=xy, x=sample_x, y=sample_y, ax=ax, levels=(0.1, 0.5, 0.9),
                            color=DATA_COLOR, linewidths=1.5, warn_singular=False, clip=((0, 1), (0, 1)),
                        )
                    # Show individual values when the observed pair cannot support contours.
                    if not xy.empty and len(ax.collections) == collection_count:
                        points = xy.drop_duplicates()
                        ax.scatter(
                            points[sample_x], points[sample_y], s=8, alpha=0.6,
                            color=DATA_COLOR, linewidths=0, rasterized=True,
                        )
                ax.set(xlim=(0, 1), ylim=(0, 1), yticks=(0, 0.5, 1), ylabel=sample_y if j == 0 else "")
            ax.set(xticks=(0, 0.5, 1), xlabel=sample_x if i == n_samples - 1 else "")

    handles = [
        Line2D([], [], color=DATA_COLOR, linewidth=1.5, label="Data"),
        Patch(facecolor=PREDICTIVE_COLOR, alpha=0.45, label="Posterior predictive"),
        Patch(facecolor=PREDICTIVE_COLOR, alpha=PREDICTIVE_BAND_ALPHA, label="95% predictive band"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=3, fontsize=8, frameon=False)
    sns.despine(fig=fig)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return fig


class PredictiveCommand(click.Command):
    def parse_args(self, ctx, args):
        # Click options have a fixed arity. Pass each supplied frequency as an
        # occurrence of the same option so the vector can match either state space.
        options = []
        index = 0
        while index < len(args):
            arg = args[index]
            index += 1
            if arg == "--":
                options.extend(args[index - 1:])
                break
            name, separator, value = arg.partition("=")
            if name != "--origin-frequencies":
                options.append(arg)
                continue
            values = [value] if separator else []
            while index < len(args) and not args[index].startswith("--"):
                values.append(args[index])
                index += 1
            if not values:
                raise click.BadOptionUsage(name, "Supply an origin frequency vector.", ctx=ctx)
            options.extend(f"{name}={value}" for value in values)
        return super().parse_args(ctx, options)


@click.command(cls=PredictiveCommand)
@click.option("--betas", required=True, type=click.Path(exists=True, dir_okay=False), help="Observed beta CSV.")
@click.option("--stripRownames", "strip_rownames", is_flag=True, help="Read the first CSV column as locus IDs.")
@click.option("--log", required=True, type=click.Path(exists=True, dir_okay=False), help="PHYFUM posterior log.")
@click.option(
    "--trees", "trees_file", type=click.Path(exists=True, dir_okay=False),
    help="BEAST posterior NEXUS tree trace. Defaults to the .trees file alongside the log.",
)
@click.option(
    "--tree", "tree_file", type=click.Path(exists=True, dir_okay=False),
    help="Use a single rooted NEXUS or Newick tree for all draws.",
)
@click.option("--output", required=True, type=click.Path(dir_okay=False), help="Output PDF.")
@click.option(
    "--burnin", default=0, show_default=True, type=click.IntRange(min=0),
    help="Number of initial draws to discard. Applies to both files when using a tree trace.",
)
@click.option("--seed", type=click.IntRange(min=0), help="Random seed for reproducible simulations.")
@click.option(
    "--lca-branch", "--luca-branch", "--luca_branch", "luca_branch", type=click.FloatRange(min=0),
    help="Override the LCA-to-MRCA stem in years. Defaults to logged lca.branch, luca_branch, or the tree's root length.",
)
@click.option(
    "--origin-frequencies", multiple=True, metavar="FREQUENCY...",
    help=(
        "Origin probabilities as numbers or log columns. Supply three with a founder or one per niche state. "
        "Defaults to equal probability on the fully unmethylated and fully methylated states."
    ),
)
@click.option(
    "--founder-rates", nargs=4, metavar="MU GAMMA NU ZETA",
    help="Founder rates as numbers or log columns. Defaults to sharing the corresponding niche rates.",
)
@click.option(
    "--force-no-origin", is_flag=True,
    help="Use the PHYFUM niche model over the full origin-to-MRCA stem, including the logged founder duration.",
)
def main(
    betas, strip_rownames, log, trees_file, tree_file, output, burnin, seed, luca_branch,
    origin_frequencies, founder_rates, force_no_origin,
):
    """Plot posterior predictives under the three- or five-rate PHYFUM model.

    A log with founder.duration enables the separate origin-to-LCA phase by default.
    """
    if tree_file is not None and trees_file is not None:
        raise click.UsageError("Supply either --trees for posterior trees or --tree for a single tree.")
    if tree_file is None and trees_file is None:
        trees_file = Path(log).with_suffix(".trees")
        if not trees_file.is_file():
            raise click.UsageError(f"No tree trace at {trees_file}. Supply --trees or --tree.")
    if len(origin_frequencies) == 1 and "," in origin_frequencies[0]:
        origin_frequencies = tuple(value.strip() for value in origin_frequencies[0].split(","))
    options = {
        "origin_frequencies": origin_frequencies or None,
        "founder_rates": founder_rates,
        "force_no_origin": force_no_origin,
    }

    try:
        if tree_file is not None:
            first_tree = read_tree(tree_file)
            trees = first_tree
            posterior = read_posterior(log, burnin, first_tree.root.branch_length, luca_branch, **options)
        else:
            trace = read_posterior_log(log, 0)
            matched, trees = match_posterior_trees(trace, trees_file, burnin=burnin)
            first_tree = trees[0]
            posterior = prepare_draws(matched, None, luca_branch, **options)
            click.echo(f"Validated {len(trace)} log states against the trees in file order.")
        header = pd.read_csv(betas, header=None, nrows=1, dtype=str, keep_default_na=False).iloc[0].tolist()
        # A blank first header marks row names. Older exports begin directly with sample columns.
        has_rownames = strip_rownames or header[0] == ""
        data = pd.read_csv(betas, index_col=0 if has_rownames else None)
        samples = header[1:] if has_rownames else header
        tip_names = {tip.name for tip in first_tree.get_terminals()}
        sample_names = set(samples)
        if len(sample_names) != len(samples):
            raise ValueError("Beta CSV sample names must be unique")
        if tip_names != sample_names:
            raise ValueError(
                "Beta CSV sample names must match tree tips exactly.\n"
                f"Tree tips missing from the beta CSV = {sorted(tip_names - sample_names)}\n"
                f"Beta CSV samples missing from the tree = {sorted(sample_names - tip_names)}"
            )
        if data.empty:
            raise ValueError("The beta CSV contains no loci")
        data.columns = samples
        observed = data.astype(float)
        if ((observed < 0) | (observed > 1)).any().any():
            raise ValueError("Observed beta values must lie in [0, 1]")
    except ValueError as error:
        raise click.ClickException(str(error)) from error

    click.echo(f"Simulating {len(posterior)} draws for {len(observed)} loci across {len(samples)} matched samples.")
    rng = np.random.default_rng(seed)
    counts_by_draw, paired = simulate_posterior(trees, posterior, samples, len(observed), rng)
    marginals = {sample: summarize_marginal(counts) for sample, counts in counts_by_draw.items()}
    del counts_by_draw

    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(output) as pdf:
        for sample in samples:
            fig, ax = plt.subplots()
            plot_marginal(ax, observed[sample], marginals[sample])
            ax.set(xlabel="Fraction methylated (beta)", ylabel="Probability density", title=sample)
            ax.legend()
            sns.despine(fig=fig)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

        if len(samples) > 1:
            fig = plot_pairs(observed, marginals, paired)
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
