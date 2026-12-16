import os
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator

from audit import BANDS, METRICS, checks, inspect
from solve import CASES, LEVELS, SOURCE, variant


class Experiment(unittest.TestCase):
    def test_gate(self):
        rows = {n: {"audit": {band: {metric: {"volume_weighted_rms": n**-2}
                                         for metric in METRICS} for band in BANDS}}
                for n in LEVELS}
        tests = list(checks(rows))
        self.assertEqual(len(tests), 12)
        self.assertTrue(all(t["passed"] for t in tests))
        rows[64]["audit"][BANDS[0]][METRICS[0]]["volume_weighted_rms"] *= 1.5
        self.assertEqual(sum(t["passed"] for t in checks(rows)), 11)
        del rows[16]
        self.assertEqual(sum(t["order"] is None for t in checks(rows)), 8)

    @patch.dict(os.environ, DEE_SCALAR_ORDER="flux", DEE_PRECONDITIONER="fourier")
    def test_operators(self):
        grids = {}
        for case in CASES:
            env = dict(__name__="test", __file__=str(SOURCE))
            exec(variant(case), env)
            g = grids[case] = env["TensorGrid"](8)
            self.assertIsInstance(g.vector, LinearOperator)
            self.assertIsInstance(g.ilu, env["FourierPreconditioner"])
            self.assertTrue(sparse.issparse(g.L))
            self.assertEqual(g.L.dtype, np.float64)
            self.assertEqual((g.L - g.lap[g.idx] @ g.inject).nnz, 0)
        base = grids["control"].lap
        for case in ("inner", "outer"):
            self.assertEqual((base-grids[case].lap).nnz, 0)
        delta = (grids["radial"].lap-base).tocoo()
        self.assertEqual(set(delta.col-delta.row), {-64, 0, 64})
        for offset in (-64, 64):
            np.testing.assert_allclose(delta.diagonal(offset), .01*base.diagonal(offset))
        np.testing.assert_allclose(delta @ np.ones(base.shape[0]), 0, atol=2e-11)

    @unittest.skipUnless("RUN44_RESULTS" in os.environ, "requires saved fields")
    def test_injections(self):
        for case in CASES:
            for n in LEVELS:
                with self.subTest(case=case, n=n):
                    row = inspect(Path(os.environ["RUN44_RESULTS"]), case, n)
                    if case == "control":
                        self.assertTrue(row["byte_identical"])
                    else:
                        self.assertGreater(row["max_delta_from_frozen"]["psi"], 0)
                    for side, errors in row["endpoint_errors"].items():
                        self.assertEqual(errors["W"], 0)
                        self.assertEqual(errors["psi"], (1+1e-6)-1 if side == case else 0)
                    self.assertTrue(all(s["info"] == 0 for s in row["gmres"]))


if __name__ == "__main__":
    unittest.main()
