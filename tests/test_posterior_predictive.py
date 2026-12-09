from io import StringIO
from unittest import TestCase

import numpy as np
import pandas as pd
from Bio import Phylo

from src.phyfum.workflow.aux import plot_posterior_predictive as predictive


class TestTreePredictive(TestCase):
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
