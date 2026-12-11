from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np
import pandas as pd
from Bio import Phylo
from click.testing import CliRunner

from src.phyfum.workflow.aux import plot_posterior_predictive as predictive


POSTERIOR_ROW = {
    "state": 0,
    "alignment.stemCells": 3,
    "flipflop.lambda": 0.7,
    "flipflop.mu": 0.3,
    "flipflop.gamma": 0.2,
    "errorModel.deltaOffset": 0.1,
    "errorModel.etaOffset": 0.9,
    "errorModel.kappaScale": 2000,
}


def read_draws(rows, **options):
    trace = pd.DataFrame(rows).to_csv(sep="\t", index=False)
    return predictive.read_posterior(StringIO(trace), 0, 99.0, None, **options)


class TestTreePredictive(TestCase):
    def test_predictive_band_uses_per_dataset_bin_densities(self):
        counts = np.zeros((3, len(predictive.BETA_BINS) - 1), dtype=int)
        counts[:, :2] = [[8, 2], [0, 10], [4, 16]]

        pooled, lower, upper = predictive.summarize_marginal(counts)

        np.testing.assert_allclose(pooled[:2], [30, 70])
        np.testing.assert_allclose(lower[:2], [1, 23])
        np.testing.assert_allclose(upper[:2], [77, 99])
        np.testing.assert_array_equal([pooled[2:], lower[2:], upper[2:]], 0)

    def test_sampled_trees_keep_repeated_states_in_file_order_after_burnin(self):
        base = {**POSTERIOR_ROW, "flipflop.lambda": 0.0, "flipflop.gamma": 0.0}
        table = pd.DataFrame([
            {**base, "state": "2e+02", "flipflop.mu": "discarded"},
            {**base, "state": "9007199254740993", "flipflop.mu": 0.3},
            {**base, "state": "9007199254740993", "flipflop.mu": 0.7},
        ])
        trace = predictive.read_posterior_log(StringIO(table.to_csv(sep="\t", index=False)), burnin=0)
        with TemporaryDirectory() as directory:
            trees_file = Path(directory) / "posterior.trees"
            trees_file.write_text(
                "#NEXUS\nBegin trees;\nTranslate 1 'sample A', 2 A6-2;\n"
                "TREE * STATE_200 = [&R] (1:0,2:0);\n"
                "tree STATE_9007199254740993 = [&R] (1:0,2:0):1;\n"
                "tree STATE_9007199254740993 = [&R] (1:1,2:1):2;\n"
                "End;\n"
            )
            matched, trees = predictive.match_posterior_trees(trace, trees_file, burnin=1)

        self.assertEqual(list(matched.index), ["9007199254740993"] * 2)
        self.assertEqual([tip.name for tip in trees[0].get_terminals()], ["sample A", "A6-2"])
        draws = predictive.prepare_draws(matched, None, None, origin_frequencies=(1,) + (0,) * 9)
        n_loci = 5_000
        counts, paired = predictive.simulate_posterior(trees, draws, ["sample A"], n_loci, np.random.default_rng(22))
        np.testing.assert_array_equal(counts["sample A"].sum(axis=1), [n_loci, n_loci])

        # With only methylation from state U, each allele methylates at rate mu.
        # The two trees contribute one and three years, including their root branches.
        expected = 0.1 + 0.8 * (1 - np.exp(-np.array([0.3 * 1, 0.7 * 3])))
        np.testing.assert_allclose(paired["sample A"].reshape(2, n_loci).mean(axis=1), expected, atol=0.01)

    def test_tree_matching_requires_equal_counts_and_state_order(self):
        with TemporaryDirectory() as directory:
            trees_file = Path(directory) / "posterior.trees"
            for states, tree_names, burnin, error in (
                ([2, 4], ["STATE_4", "STATE_2"], 1, "BEAST state mismatch at row 1"),
                ([2, 2], ["STATE_2", "STATE_4"], 0, "BEAST state mismatch at row 2"),
                ([2, 4], ["STATE_2"], 0, r"log row count \(2\) differs from tree count \(1\)"),
                ([2], ["STATE_2", "STATE_4"], 0, r"log row count \(1\) differs from tree count \(2\)"),
            ):
                with self.subTest(states=states, tree_names=tree_names):
                    trees_file.write_text(
                        "#NEXUS\nBegin trees;\n"
                        + "".join(f"tree {name} = [&R] (A:1,B:1);\n" for name in tree_names)
                        + "End;\n"
                    )
                    trace = pd.DataFrame(index=pd.Index(states, name="state"))
                    with self.assertRaisesRegex(ValueError, error):
                        predictive.match_posterior_trees(trace, trees_file, burnin=burnin)

    def test_single_nexus_tree_preserves_quoted_labels_and_reads_bare_labels(self):
        with TemporaryDirectory() as directory:
            tree_file = Path(directory) / "consensus.tree"
            tree_file.write_text(
                "#NEXUS\nBegin trees; Translate 1 'sample A; side, 2 A6-3', 2 A6-2;\n"
                "tree example = [&R] (1:0,2:0); End;\n"
            )
            tree = predictive.read_tree(tree_file)
        self.assertEqual([tip.name for tip in tree.get_terminals()], ["sample A; side, 2 A6-3", "A6-2"])

    def test_cli_rejects_missing_and_extra_samples(self):
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            log_file = folder / "posterior.log"
            pd.DataFrame([POSTERIOR_ROW]).to_csv(log_file, sep="\t", index=False)
            log_file.with_suffix(".trees").write_text("#NEXUS\nBegin trees; tree STATE_0 = [&R] (a:0,b:0); End;\n")
            consensus = folder / "consensus.tree"
            consensus.write_text("(a:0,b:0);\n")
            betas = folder / "betas.csv"
            output = folder / "predictive.pdf"
            runner = CliRunner()

            for tree_options in ([], ["--tree", str(consensus)]):
                for columns, missing_in_csv, missing_in_tree in (
                    (["a"], ["b"], []),
                    (["extra", "a", "b"], [], ["extra"]),
                    (["a", "extra"], ["b"], ["extra"]),
                ):
                    with self.subTest(tree_options=tree_options, columns=columns):
                        pd.DataFrame([[0.5] * len(columns)], columns=columns).to_csv(betas, index=False)
                        result = runner.invoke(predictive.main, [
                            "--betas", str(betas), "--log", str(log_file), "--output", str(output),
                            *tree_options,
                        ])
                        self.assertEqual(result.exit_code, 1, result.output)
                        self.assertIn(f"Tree tips missing from the beta CSV = {missing_in_csv}", result.output)
                        self.assertIn(f"Beta CSV samples missing from the tree = {missing_in_tree}", result.output)
                        self.assertFalse(output.exists())

    def test_cli_reads_all_samples_with_or_without_a_locus_column(self):
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            betas = folder / "betas.csv"
            log_file = folder / "posterior.log"
            pd.DataFrame([POSTERIOR_ROW]).to_csv(log_file, sep="\t", index=False)
            tree_file = folder / "consensus.tree"
            tree_file.write_text("(A14:0,A15:0);\n")
            runner = CliRunner()

            for name, csv, options in (
                ("sample-only", "A14,A15\n0.2,0.8\n", []),
                ("blank-header", ",A14,A15\nsite,0.2,0.8\n", []),
                ("named-header", "locus,A14,A15\nsite,0.2,0.8\n", ["--stripRownames"]),
            ):
                with self.subTest(name=name):
                    betas.write_text(csv)
                    output = folder / f"{name}.pdf"
                    result = runner.invoke(predictive.main, [
                        "--betas", str(betas), "--log", str(log_file), "--tree", str(tree_file),
                        "--output", str(output), "--seed", "2020", *options,
                    ])
                    self.assertEqual(result.exit_code, 0, result.output)
                    self.assertIn("across 2 matched samples", result.output)
                    self.assertTrue(output.is_file())

    def test_rate_matrix_matches_original_phyfum(self):
        # Unnormalized two-cell generator from PHYFUM's TestFlipFlopModel.
        expected = [
            [-0.20, 0.20, 0, 0, 0, 0],
            [1.00, -2.10, 1.05, 0.05, 0, 0],
            [0, 0.10, -0.20, 0, 0.10, 0],
            [0.95, 0.10, 0, -2.10, 0.10, 0.95],
            [0, 0, 1.05, 0.05, -2.10, 1.00],
            [0, 0, 0, 0, 0.20, -0.20],
        ]
        states = predictive.generate_state_var(2)
        rates = predictive.generate_rate_matrix(2, 0.95, 0.05, 0.05, states)
        np.testing.assert_allclose(rates, expected)

    def test_five_rate_matrix_matches_phyfum(self):
        # Independent-rate generator from PHYFUM's TestFlipFlopFourRates.
        expected = [
            [-1.2, 1.2, 0, 0, 0, 0],
            [1.2, -2.9, 1.3, 0.4, 0, 0],
            [0, 1.0, -1.8, 0, 0.8, 0],
            [0.7, 0.4, 0, -2.4, 0.6, 0.7],
            [0, 0, 1.1, 0.5, -2.7, 1.1],
            [0, 0, 0, 0, 0.8, -0.8],
        ]
        states = predictive.generate_state_var(2)
        rates = predictive.generate_rate_matrix(2, 0.7, 0.3, 0.2, states, nu=0.4, zeta=0.5)
        np.testing.assert_allclose(rates, expected)

    def test_reads_legacy_and_current_stem_names_and_optional_rates(self):
        for branch_column, rates, expected in (
            ("luca_branch", {}, (0.3, 0.2)),
            ("lca.branch", {"flipflop.nu": 0.4}, (0.4, 0.2)),
            ("lca.branch", {"flipflop.zeta": 0.5}, (0.3, 0.5)),
            ("lca.branch", {"flipflop.nu": 0.4, "flipflop.zeta": 0.5}, (0.4, 0.5)),
        ):
            with self.subTest(branch_column=branch_column, rates=rates):
                draws = read_draws([{**POSTERIOR_ROW, branch_column: 1.5, **rates}])
                draw = next(draws.itertuples(index=False))
                self.assertEqual((draw.nu, draw.zeta), expected)
                self.assertEqual(draw.stem_length, 1.5)
                self.assertNotIn("founder_duration", draws.columns)

    def test_regular_origin_frequencies_follow_phyfum_state_order(self):
        tree = Phylo.read(StringIO("(a:0,b:0);"), "newick")
        rows = [
            {**POSTERIOR_ROW, "luca_branch": 0.0, "f2": 1.0, "f7": 0.0},
            {**POSTERIOR_ROW, "luca_branch": 0.0, "f2": 0.0, "f7": 1.0},
        ]
        draws = read_draws(rows, origin_frequencies=(0, 0, "f2", 0, 0, 0, 0, "f7", 0, 0))
        rng = np.random.default_rng(123)

        # For S=3, states 2 and 7 correspond to two hemi and two fully methylated cells, respectively.
        for draw, fraction in zip(draws.itertuples(index=False), (1 / 3, 2 / 3)):
            predicted = predictive.simulate_tree(tree, draw, 1_000, rng)["a"]
            self.assertAlmostEqual(predicted.mean(), 0.1 + 0.8 * fraction, delta=0.005)

    def test_origin_frequency_lengths_depend_on_the_model(self):
        for row, values, error in (
            (POSTERIOR_ROW, (0.5, 0, 0.5), "Expected 10 origin frequencies"),
            ({**POSTERIOR_ROW, "founder.duration": 0}, (0.1,) * 10, "Expected 3 origin frequencies"),
            ({**POSTERIOR_ROW, "founder.duration": 0}, (0.5, -0.1, 0.6), "non-negative"),
            (POSTERIOR_ROW, (0.05,) * 10, "sum to one"),
        ):
            with self.subTest(row=row, values=values), self.assertRaisesRegex(ValueError, error):
                read_draws([row], origin_frequencies=values)
        mixed_counts = [POSTERIOR_ROW, {**POSTERIOR_ROW, "alignment.stemCells": 4}]
        with self.assertRaisesRegex(ValueError, "same stem-cell count"):
            read_draws(mixed_counts, origin_frequencies=(0.1,) * 10)
        self.assertEqual(len(read_draws(mixed_counts)), 2)

    def test_founder_evolves_before_clonal_expansion_and_niche_stem(self):
        tree = Phylo.read(StringIO("(a:0,b:0);"), "newick")
        shared = {
            **POSTERIOR_ROW, "lca.branch": 1.0, "flipflop.mu": 0, "flipflop.gamma": 0,
            "flipflop.nu": 0.45, "custom.nu": 0.5,
        }
        rows = [
            {**shared, "founder.duration": 0.0, "clock.rate": 2.0, "U": 0.0, "H": 1.0},
            {**shared, "founder.duration": 2.0, "clock.rate": 0.0, "U": 1.0, "H": 0.0, "alignment.stemCells": 4},
        ]
        defaults = next(read_draws(rows).itertuples(index=False))
        self.assertEqual((defaults.founder_mu, defaults.founder_nu), (0.0, 0.45))
        np.testing.assert_array_equal(defaults.origin_frequencies, [0.5, 0.0, 0.5])
        draws = read_draws(
            rows, origin_frequencies=("U", "H", "0"), founder_rates=("0.4", "0", "custom.nu", "0"),
        )
        at_origin, evolved = draws.itertuples(index=False)

        # At zero founder duration a hemimethylated founder gives S hemimethylated cells.
        # In the niche phase, each hemimethylated cell reaches M at rate nu.
        np.testing.assert_array_equal(predictive.founder_state_probabilities(at_origin), [0, 1, 0])
        rng = np.random.default_rng(123)
        predicted = predictive.simulate_tree(tree, at_origin, 8_000, rng)["a"]
        expected_fraction = 1 - 0.5 * np.exp(-0.45 * 2.0)
        self.assertAlmostEqual(predicted.mean(), 0.1 + 0.8 * expected_fraction, delta=0.01)

        # Irreversible founder evolution U -> H -> M at rates 0.8 and 0.5.
        # The stopped niche clock leaves only founder evolution and observation noise.
        unmethylated = np.exp(-0.8 * 2)
        hemi = 0.8 / 0.3 * (np.exp(-0.5 * 2) - unmethylated)
        expected = [unmethylated, hemi, 1 - unmethylated - hemi]
        np.testing.assert_allclose(predictive.founder_state_probabilities(evolved), expected)
        simulated = predictive.simulate_tree(tree, evolved, 8_000, rng)
        states = np.digitize(simulated["a"], [0.3, 0.7])
        np.testing.assert_array_equal(states, np.digitize(simulated["b"], [0.3, 0.7]))
        np.testing.assert_allclose(np.bincount(states, minlength=3) / states.size, expected, atol=0.02)

    def test_force_no_origin_evolves_the_niche_over_both_stem_intervals(self):
        tree = Phylo.read(StringIO("(a:0,b:0):3;"), "newick")
        row = {
            **POSTERIOR_ROW, "founder.duration": 2.0, "clock.rate": 2.0,
            "flipflop.lambda": 0.0, "flipflop.mu": 0.0, "flipflop.gamma": 0.0, "flipflop.nu": 0.25,
        }
        for logged_stem, override, stem_length in (
            ({"lca.branch": 1.0}, None, 1.0),
            ({}, None, 3.0),
            ({"lca.branch": 1.0}, 0.0, 0.0),
        ):
            with self.subTest(logged_stem=logged_stem, override=override):
                draws = predictive.prepare_draws(
                    pd.DataFrame([{**row, **logged_stem}]), None, override, force_no_origin=True,
                    origin_frequencies=(0, 0, 0, 1, 0, 0, 0, 0, 0, 0),
                    founder_rates=("unused",) * 4,
                )
                draw = next(draws.itertuples(index=False))
                simulated = predictive.simulate_tree(tree, draw, 8_000, np.random.default_rng(42))["a"]

                # Each initially hemimethylated cell reaches full methylation at rate nu.
                elapsed = 2.0 * (2.0 + stem_length)
                expected_fraction = 1 - 0.5 * np.exp(-0.25 * elapsed)
                self.assertAlmostEqual(simulated.mean(), 0.1 + 0.8 * expected_fraction, delta=0.008)

    def test_predictive_pairs_share_locus_states_on_the_tree(self):
        tree = Phylo.read(StringIO("((a:0,b:0):2,c:0);"), "newick")
        draws = pd.DataFrame(
            {
                "stem_cells": [2],
                "lam": [0.0],
                "mu": [0.2],
                "gamma": [0.1],
                "delta": [0.1],
                "eta": [0.9],
                "kappa": [1000],
                "stem_length": [0.75],
                "clock_rate": [2.0],
            }
        )
        n_loci = 8_000
        counts, paired = predictive.simulate_posterior(tree, draws, ["a", "b", "c"], n_loci, np.random.default_rng(42))

        # With no replacement, each allele has stationary methylation probability 2/3.
        # Its mean approaches that value at rate mu + gamma from the 50/50 ancestor.
        for sample, time in (("a", 5.5), ("b", 5.5), ("c", 1.5)):
            expected_fraction = 2 / 3 + (0.5 - 2 / 3) * np.exp(-0.3 * time)
            self.assertAlmostEqual(paired[sample].mean(), 0.1 + 0.8 * expected_fraction, delta=0.008)
            self.assertEqual(counts[sample].sum(), n_loci)

        # The zero-length siblings differ only by independent observation noise.
        sibling_difference = np.std(paired["a"] - paired["b"])
        self.assertGreater(sibling_difference, 0.005)
        self.assertLess(sibling_difference, 0.05)
        self.assertGreater(np.std(paired["a"] - paired["c"]), 0.10)
