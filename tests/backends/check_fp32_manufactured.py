"""Offline CLI tests. Replace only the launch with an in-process fixture writer."""
import io
import json
from contextlib import redirect_stdout
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

import curvilinear_refinement as driver


class Manufactured(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.marker = 'Wavefield scalar size: 4 bytes'
        self.ratio = 1.04
        self.amplitude = 1.
        self.output = io.StringIO()

    def simulate_output(self, command, *, cwd, stdout, **kwargs):
        _, kind, level = cwd.name.split('-')
        ref = Path(driver.__file__).resolve().parents[2] / 'pytest/reference/curvimeshrefine'
        values = driver.twilight_errors(ref / f'gausshill-{kind}-{level}/TwilightErr.txt')
        values[-1, 1] *= self.ratio
        values[0, 2] *= self.amplitude
        (cwd / 'output').mkdir()
        np.savetxt(cwd / 'output/TwilightErr.txt', values)
        print(self.marker, file=stdout)
        print('Curvilinear interface: grid=1 time=0.8 iterations=6 '
              'relative_residual=1e-7 scaled_residual=1e-7', file=stdout)
        print('program sw4 finished!', file=stdout)
        return SimpleNamespace(returncode=0)

    def invoke(self, *names, compare=None):
        args = ['curvilinear_refinement.py', '--sw4', sys.executable,
                '--work-dir', str(self.root)]
        for name in names:
            args += ['--case', name]
        if compare:
            args += ['--compare-to', str(compare)]
        with patch.object(sys, 'argv', args), redirect_stdout(self.output), \
                patch.object(driver, 'subprocess', SimpleNamespace(run=self.simulate_output, STDOUT=-2)):
            driver.main()
        return json.loads((self.root / 'comparison.json').read_text())

    def test_all_four(self):
        cases = [f'twilight-{kind}-{i}' for kind in ('el', 'att') for i in (1, 2)]
        results = self.invoke(*cases)
        self.assertEqual(list(results), cases)
        for name in cases:
            self.assertAlmostEqual(results[name]['fp32_error_ratios'][-1][1], 1.04)
            if name.endswith('-2'):
                self.assertTrue(np.all(np.array(results[name]['fp32_order_1_to_2']) >= 3.5))

    def test_strict_fp64(self):
        self.marker = 'Wavefield scalar size: 8 bytes'
        with self.assertRaises(AssertionError):
            self.invoke('twilight-el-1')

    def test_unmarked_stays_strict(self):
        self.marker = ''
        with self.assertRaises(AssertionError):
            self.invoke('twilight-att-1')

    def test_invalid_width(self):
        for other in ('16 bytes', '4 bytes extra', '4', '4.0 bytes', '04 bytes', '8 bytes\n' + self.marker,
                      '4 bytes\n' + self.marker):
            with self.assertRaises(ValueError):
                driver.fp32_wavefield('Wavefield scalar size: ' + other)

    def test_missing_level_three_control(self):
        with self.assertRaisesRegex(ValueError, 'fp64-reference'):
            self.invoke('twilight-el-3')

    def test_level_three_fp64_stays_strict(self):
        self.marker = 'Wavefield scalar size: 8 bytes'
        with self.assertRaises(AssertionError):
            self.invoke('twilight-att-3')

    def test_strict_solution_amplitude(self):
        self.amplitude = 1.001
        with self.assertRaises(AssertionError):
            self.invoke('twilight-el-1', 'twilight-el-2')

    def test_missing_pair_never_reports_pass(self):
        with self.assertRaisesRegex(ValueError, 'levels 1 and 2'):
            self.invoke('twilight-el-1')
        self.assertNotIn('PASS:', self.output.getvalue())
        self.assertFalse((self.root / 'comparison.json').exists())

    def test_level_two_alone(self):
        with self.assertRaisesRegex(ValueError, 'requires a matching'):
            self.invoke('twilight-att-2')

    def test_compare_to_stays_strict(self):
        ref = self.root / 'reference'
        path = ref / 'twilight-el-1' / 'output'
        path.mkdir(parents=True)
        np.savetxt(path / 'TwilightErr.txt', [[1., 1., 1.]])
        with self.assertRaises(AssertionError):
            self.invoke('twilight-el-1', 'twilight-el-2', compare=ref)

    def test_bounds_pins_and_shape(self):
        repo = Path(driver.__file__).resolve().parents[2]
        name = 'twilight-att-1'
        deck = driver.fixtures(repo)[name]
        path = repo / 'pytest/reference/curvimeshrefine/gausshill-att-1/TwilightErr.txt'
        ref = driver.twilight_errors(path)
        for factor in (.9, 1.1):
            x = ref.copy()
            x[:, :2] *= factor
            driver.check_fp32_errors(name, deck, path, x, ref)
        for i in (0, 1):
            for j in (0, 1):
                for factor in (.89999, 1.10001):
                    x = ref.copy()
                    x[i, j] *= factor
                    with self.assertRaises(ValueError):
                        driver.check_fp32_errors(name, deck, path, x, ref)
        with self.assertRaises(ValueError):
            driver.check_fp32_errors(name, deck, path, ref[:1], ref)
        with self.assertRaises(ValueError):
            driver.check_fp32_errors(name, deck+'changed', path, ref, ref)
        changed = self.root / 'changed.txt'
        changed.write_text(path.read_text()+'\n')
        with self.assertRaises(ValueError):
            driver.check_fp32_errors(name, deck, changed, ref, ref)

    def test_order_per_field_and_norm(self):
        fine = np.ones((2, 3))
        for i in (0, 1):
            for j in (0, 1):
                coarse = fine * 16
                coarse[i, j] = 2**3.5
                driver.fp32_orders('att', coarse, fine)
                coarse[i, j] = 2**3.499
                with self.assertRaises(ValueError):
                    driver.fp32_orders('att', coarse, fine)


if __name__ == '__main__':
    unittest.main()
