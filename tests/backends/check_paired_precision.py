"""Small synthetic inputs for paired FP32 regression decisions. No solver needed."""
from pathlib import Path
import sys
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import paired_precision as paired
import curvilinear_refinement as driver


class Energy(unittest.TestCase):
    def setUp(self):
        self.t = np.linspace(0, 1, 1001)
        self.ref = np.ones_like(self.t)

    def assess(self, delta):
        return paired.signed_energy(13*(1+delta), self.ref)

    def test_stable_and_bounded_loss(self):
        for v in (0*self.t, 2e-9*np.sin(20*np.pi*self.t)):
            self.assertFalse(self.assess(v)['sustained_loss'])
        record = self.assess(-2e-8*self.t)
        self.assertTrue(record['sustained_loss'])
        self.assertLess(record['excess'], 0)

    def test_growth_loss_and_excursion(self):
        for v in (2e-8*self.t, -7e-8*self.t,
                  3e-8*np.maximum(0, 1-abs(self.t-.12)/.005),
                  -2e-8*(self.t == .5)):
            with self.assertRaisesRegex(ValueError, 'outside'):
                self.assess(v)

    def test_raw_sustained_growth(self):
        # Each FP64 step is within 1e-10. Matching drift still needs a growth veto.
        v = 1+2e-8*self.t
        with self.assertRaisesRegex(ValueError, 'sustained_growth'):
            paired.signed_energy(v, v)

    def test_preserve_fp64_and_validate_histories(self):
        for bad in (self.ref[:-1], -self.ref, self.ref*np.nan, self.ref+self.t*1e-6):
            with self.assertRaises(ValueError):
                paired.signed_energy(self.ref, bad)


class EnergyCLI(unittest.TestCase):
    def invoke(self, marker):
        with tempfile.TemporaryDirectory() as tmp:
            def simulation(command, *, cwd, stdout, **kwargs):
                (cwd/'output').mkdir()
                v = np.ones(765)
                v[50] += 2e-9  # Below the FP32 step allowance but above the FP64 limit.
                np.savetxt(cwd/'output/energy.log', v)
                print(marker, file=stdout)
                print('Curvilinear interface: grid=1 time=100 iterations=5 '
                      'relative_residual=1e-7 scaled_residual=1e-7', file=stdout)
                print('program sw4 finished!', file=stdout)
                return SimpleNamespace(returncode=0)

            args = ['driver', '--sw4', sys.executable, '--work-dir', tmp, '--case', 'energy']
            with patch.object(sys, 'argv', args), patch.object(
                    driver, 'subprocess', SimpleNamespace(run=simulation, STDOUT=-2)):
                driver.main()

    def test_marker_handling(self):
        for marker in ('', 'Wavefield scalar size: 8 bytes'):
            with self.assertRaisesRegex(ValueError, 'energy change per step'):
                self.invoke(marker)
        with self.assertRaisesRegex(ValueError, 'fp64-reference'):
            self.invoke('Wavefield scalar size: 4 bytes')
        for marker in ('Wavefield scalar size: four bytes', 'wavefield scalar SIZE: 4 bytes',
                       'Wavefield scalar size: 4 bytes\nWavefield scalar size: 8 bytes'):
            with self.assertRaisesRegex(ValueError, 'scalar size'):
                self.invoke(marker)


class Endpoints(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.ref = np.array([[1.e-4, 1.e-4, 1.]])
        self.coarse = 6*self.ref
        # One owned point, unit weight, analytic displacement (1,0,0).
        for width in (4, 8):
            d = self.root/str(width)/'output'
            d.mkdir(parents=True)
            header = [0, 0, width, 170, .8, .8/170, 1., 0.] + [1.]*9 + list(self.ref[0])
            with (d/'end-0-0.bin').open('wb') as stream:
                np.array(header, float).tofile(stream)
                np.array([1., 1e-4, 0., 1., 0., 0.], dtype=f'f{width}').tofile(stream)
        self.file = self.root/'4/output/end-0-0.bin'

    def score(self):
        with patch.object(paired, 'GRIDS', ((1, 1, 1),)), \
                patch.dict(paired.SCALES, end=np.ones(2)):
            return paired.compare_fields(self.root/'4', self.root/'8', 170, 1,
                                         self.ref, self.ref, self.coarse, self.ref)

    def test_same_error_norm_opposite_sign(self):
        self.assertIn('end', self.score())
        with self.file.open('r+b') as f:
            f.seek(164)
            np.array([-1e-4], 'f4').tofile(f)
        with self.assertRaisesRegex(ValueError, 'exceeds'):
            self.score()

    def test_native_error_limit_independent_of_gap(self):
        # Force the native error above its cap with zero change to the paired fields.
        native = self.ref.copy()
        native[0, 0] *= 2
        with patch.object(paired, 'GRIDS', ((1, 1, 1),)), \
                patch.dict(paired.SCALES, end=np.ones(2)):
            with self.file.open('r+b') as f:
                f.seek(17*8)
                native.tofile(f)
            with self.assertRaisesRegex(ValueError, 'exceeds'):
                paired.compare_fields(self.root/'4', self.root/'8', 170, 1,
                                      native, self.ref, self.coarse, self.ref)

    def test_corrupt_field_and_header(self):
        raw = self.file.read_bytes()
        for data in (raw[:-4], bytes(160)+raw[160:], raw[:160]+np.float32(np.nan).tobytes()+raw[164:]):
            self.file.write_bytes(data)
            with self.assertRaises(ValueError):
                self.score()


if __name__ == '__main__':
    unittest.main()
