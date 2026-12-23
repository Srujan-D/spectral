"""Smoke tests for the historical bindings. Never call the optimizer."""

import ctypes
import unittest
from unittest.mock import patch

from src import cub_wrapper, trp_wrapper
from src.paths import ROOT, RUN, WEIGHTS


class WrapperTests(unittest.TestCase):
    def test_bindings(self):
        for module in (trp_wrapper, cub_wrapper):
            with self.subTest(module=module.__name__):
                fn = module.cdll.find_traj
                self.assertEqual(fn.argtypes, (ctypes.POINTER(module.Params),))
                self.assertIs(fn.restype, ctypes.c_double)

    def test_weights_and_iterations(self):
        weights = list(map(float, WEIGHTS.read_text().split()))
        self.assertEqual(len(weights), 10)
        for module, iteration in ((trp_wrapper, 3), (cub_wrapper, 1)):
            with self.subTest(module=module.__name__):
                with patch.object(module, "_run_btrapz", return_value=1.0) as call:
                    self.assertTrue(module.find_traj())
                params = call.call_args.args[0]
                values = [getattr(params, name) for name, _ in params._fields_]
                self.assertEqual(values, weights + [iteration])

    def test_workspace_is_separate(self):
        for name in ("c_road_s1_2.txt", "c_road_s1_3.txt"):
            path = RUN / name
            self.assertTrue(path.is_file())
            self.assertFalse(path.samefile(ROOT / "examples" / name))
        for name in ("s1_cub_3d_3.txt", "s1_slt_3d_2.txt", "s1_slt_3d_201.txt"):
            path = RUN / name
            self.assertTrue(path.is_file())
            self.assertFalse(path.samefile(ROOT / "results" / "archive" / name))
