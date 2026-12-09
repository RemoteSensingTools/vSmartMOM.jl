import tempfile
import unittest
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

from build_acos_round1_lut_observations import (
    ALBEDO_NAMES, NativeLUT, correction_inputs, subtract_o2,
)


class CorrectionProtocolTests(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.fit = Path(self.scratch.name) / "acos19_001_member11.nc"
        self.identity = dict(scene_id="acos19_001", adapter_signature="adapter", obs_sha256="observation")

    def fake_fit(self, *, arm="uncorrected", member=11, converged=1, quality=1, failure=""):
        with Dataset(self.fit, "w") as ds:
            ds.setncatts(dict(self.identity, retrieval_attempt_complete=1, arm=arm, member=member,
                             converged=converged, fit_quality_ok=quality, failure=failure, outcome=1))
            ds.createDimension("parameter", 37)
            names = ["parameter_" + str(i) for i in range(34)] + list(reversed(ALBEDO_NAMES))
            ds.createVariable("parameter_name", str, ("parameter",))[:] = np.array(names, dtype=object)
            ds.createVariable("state", "f8", ("parameter",))[:] = np.arange(37) / 1000

    def test_subtract_once_only_in_oxygen_band(self):
        original = np.array([2.0, 3.0, 100.0, -30.0])
        mask = np.array([True, True, False, False])
        np.testing.assert_array_equal(subtract_o2(original, mask, np.array([0.5, -0.25])),
                                      [1.5, 3.25, 100.0, -30.0])
        np.testing.assert_array_equal(original, [2.0, 3.0, 100.0, -30.0])

    def test_12_does_not_require_an_uncorrected_fit(self):
        truth = np.array([0.25, 0.001, -0.002])
        selected = correction_inputs("round1p2", 11, truth, self.fit, self.identity)
        self.assertEqual(selected["coefficients"], truth.tolist())
        self.assertEqual(selected["albedo_source"], "truth")
        self.assertNotIn("fit_sha256", selected)

    def test_13_uses_the_named_coefficients_from_the_matching_member(self):
        self.fake_fit()
        selected = correction_inputs("round1p3", 11, np.zeros(3), self.fit, self.identity)
        self.assertEqual(selected["coefficients"], [0.036, 0.035, 0.034])
        self.assertEqual(selected["status"], "ready")
        self.assertEqual(len(selected["fit_sha256"]), 64)
        with self.assertRaisesRegex(ValueError, "wrong member"):
            correction_inputs("round1p3", 10, np.zeros(3), self.fit, self.identity)

    def test_13_rejects_correction_cascade(self):
        self.fake_fit(arm="round1p2")
        with self.assertRaisesRegex(ValueError, "wrong arm"):
            correction_inputs("round1p3", 11, np.zeros(3), self.fit, self.identity)

    def test_equal_albedos_produce_identical_corrections(self):
        class ExampleLUT:
            def evaluate(self, nu, albedo, *_):
                base = np.stack((albedo * (2 + np.sin(nu)), 0.03*albedo, -0.05*albedo))
                return dict(cabannes=2*base, rrs=0.2*base, rayleigh=base)

        def query(p):
            lut = object.__new__(NativeLUT)
            lut.grid = np.linspace(1e7/773, 1e7/757, 801)
            lut.rho_bounds, lut.lookup, lut.cache = (0., 1.), ExampleLUT(), {}
            return lut.evaluate(np.asarray(p), lut.grid, np.array([758., 766., 771.995]),
                                np.array([0.5, 0.1, 0.02, 0.0]), (1000., 30., 0., 0.))

        self.fake_fit()
        r12 = correction_inputs("round1p2", 11, np.array([0.036, 0.035, 0.034]), self.fit, self.identity)
        r13 = correction_inputs("round1p3", 11, np.zeros(3), self.fit, self.identity)
        np.testing.assert_array_equal(query(r12["coefficients"])[-1], query(r13["coefficients"])[-1])

    def test_13_keeps_unavailable_reasons_separate(self):
        expected = ("unpublished_uncorrected", "uncorrected_nonconverged",
                    "uncorrected_quality_rejected", "uncorrected_solver_error")
        for i, opts in enumerate((None, {"converged": 0}, {"quality": 0}, {"failure": "solver error"})):
            if opts is not None:
                self.fake_fit(**opts)
            r = correction_inputs("round1p3", 11, np.zeros(3), self.fit, self.identity)
            self.assertEqual(r["status"], expected[i])
            self.assertNotIn("coefficients", r)

    def test_above_one_between_spectral_nodes_is_rejected(self):
        lut = object.__new__(NativeLUT)
        lut.grid = np.array([10., 20.])
        lut.rho_bounds = (0., 1.)
        # rho = 0.9 - 0.3 P2 peaks at 1.05 between the endpoint LUT nodes.
        self.assertIsNone(lut.evaluate(np.array([0.9, 0.0, -0.3]), lut.grid,
                                       np.array([759.]), np.ones(4), (1000., 30., 0., 0.)))


if __name__ == "__main__":
    unittest.main()
