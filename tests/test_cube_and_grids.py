"""Cube parsing, units, non-orthogonal grids, interpolation and resampling."""

from __future__ import annotations

import math
import os
import tempfile
import unittest

import numpy as np

import fixtures
from qcr import cube as qcube
from qcr import grids as qgrids
from qcr.cube import CubeError, Grid
from qcr.units import BOHR_TO_ANG


class TestCubeReader(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="qcr_cube_")

    def tearDown(self):
        import shutil
        shutil.rmtree(self.tmp, ignore_errors=True)

    def path(self, name):
        return os.path.join(self.tmp, name)

    def test_bohr_to_angstrom_conversion(self):
        """A cube written in bohr must come back in angstrom."""
        g = fixtures.linear_field(n=9, extent=2.0)
        p = fixtures.write_test_cube(self.path("bohr.cube"), g,
                                     numbers=(8,), coords=((0.5, 0.0, 0.0),),
                                     in_bohr=True)
        cf = qcube.read_cube(p)
        self.assertTrue(cf.units_were_bohr)
        np.testing.assert_allclose(cf.grid.origin, g.origin, atol=1e-4)
        np.testing.assert_allclose(cf.grid.axes, g.axes, atol=1e-5)
        np.testing.assert_allclose(cf.coords[0], (0.5, 0.0, 0.0), atol=1e-4)

    def test_angstrom_cube_not_rescaled(self):
        """Negative voxel counts mean the file is already in angstrom."""
        g = fixtures.linear_field(n=7, extent=2.0)
        p = fixtures.write_test_cube(self.path("ang.cube"), g, in_bohr=False)
        cf = qcube.read_cube(p)
        self.assertFalse(cf.units_were_bohr)
        np.testing.assert_allclose(cf.grid.axes, g.axes, atol=1e-5)

    def test_bohr_and_angstrom_agree(self):
        """The same field written in both unit conventions must parse to the
        same geometry -- this is the regression that catches a missing or
        doubled conversion."""
        g = fixtures.linear_field(n=7, extent=2.0)
        a = qcube.read_cube(fixtures.write_test_cube(
            self.path("a.cube"), g, in_bohr=True))
        b = qcube.read_cube(fixtures.write_test_cube(
            self.path("b.cube"), g, in_bohr=False))
        np.testing.assert_allclose(a.grid.origin, b.grid.origin, atol=1e-4)
        np.testing.assert_allclose(a.grid.axes, b.grid.axes, atol=1e-5)

    def test_orbital_cube_extra_record(self):
        """A negative atom count adds an orbital-index record after the atoms."""
        g = fixtures.p_orbital_field(n=9, extent=2.0)
        p = fixtures.write_test_cube(self.path("mo.cube"), g,
                                     numbers=(6, 1), coords=((0, 0, 0), (1, 0, 0)),
                                     orbital_ids=[175])
        cf = qcube.read_cube(p)
        self.assertEqual(cf.orbital_ids, [175])
        self.assertEqual(cf.natoms, 2)
        self.assertEqual(cf.grid.shape, g.shape)
        np.testing.assert_allclose(cf.grid.data, g.data, atol=1e-4)

    def test_truncated_file_raises(self):
        g = fixtures.linear_field(n=9, extent=2.0)
        p = fixtures.write_test_cube(self.path("cut.cube"), g)
        with open(p, "r") as fh:
            lines = fh.readlines()
        with open(p, "w", newline="\n") as fh:
            fh.writelines(lines[:-20])
        with self.assertRaises(CubeError) as ctx:
            qcube.read_cube(p)
        self.assertIn("truncated", str(ctx.exception).lower())

    def test_truncated_file_padded_when_allowed(self):
        g = fixtures.linear_field(n=9, extent=2.0)
        p = fixtures.write_test_cube(self.path("cut2.cube"), g)
        with open(p, "r") as fh:
            lines = fh.readlines()
        with open(p, "w", newline="\n") as fh:
            fh.writelines(lines[:-5])
        cf = qcube.read_cube(p, allow_truncated=True)
        self.assertEqual(cf.grid.shape, g.shape)

    def test_malformed_header_raises(self):
        p = self.path("bad.cube")
        with open(p, "w", newline="\n") as fh:
            fh.write("comment\ncomment2\nnot a header\n")
        with self.assertRaises(CubeError):
            qcube.read_cube(p)

    def test_max_values_guard(self):
        g = fixtures.linear_field(n=9, extent=2.0)
        p = fixtures.write_test_cube(self.path("big.cube"), g)
        with self.assertRaises(CubeError) as ctx:
            qcube.read_cube(p, max_values=10)
        self.assertIn("limit", str(ctx.exception).lower())

    def test_header_only_probe(self):
        g = fixtures.linear_field(n=9, extent=2.0)
        p = fixtures.write_test_cube(self.path("h.cube"), g, numbers=(8,))
        h = qcube.read_cube_header(p)
        self.assertEqual(h["shape"], (9, 9, 9))
        self.assertEqual(h["natoms"], 1)
        self.assertTrue(h["orthogonal"])

    def test_roundtrip_write_read(self):
        g = fixtures.gaussian_field(n=11, extent=3.0)
        p = os.path.join(self.tmp, "rt.cube")
        qcube.write_cube(p, g, [1], np.array([[0.0, 0.0, 0.0]]))
        back = qcube.read_cube(p)
        np.testing.assert_allclose(back.grid.origin, g.origin, atol=1e-4)
        np.testing.assert_allclose(back.grid.axes, g.axes, atol=1e-5)
        np.testing.assert_allclose(back.grid.data, g.data, atol=1e-4)


class TestNonOrthogonalGrids(unittest.TestCase):
    def test_index_cart_roundtrip(self):
        g = fixtures.skewed_grid(n=11)
        idx = np.array([[0.0, 0.0, 0.0], [3.5, 1.25, 7.0], [10.0, 10.0, 10.0]])
        back = g.cart_to_index(g.index_to_cart(idx))
        np.testing.assert_allclose(back, idx, atol=1e-9)

    def test_detects_non_orthogonality(self):
        self.assertFalse(fixtures.skewed_grid().is_orthogonal())
        self.assertTrue(fixtures.orthogonal_grid()[1].is_orthogonal())

    def test_voxel_volume_matches_determinant(self):
        g = fixtures.skewed_grid(n=5, step=0.3)
        self.assertAlmostEqual(g.voxel_volume, abs(np.linalg.det(g.axes)), places=12)

    def test_singular_axes_rejected(self):
        with self.assertRaises(CubeError):
            Grid(np.zeros(3), np.zeros((3, 3)), np.zeros((3, 3, 3)))

    def test_gradient_on_skewed_lattice(self):
        """The cartesian gradient of a linear field is its coefficient vector,
        whatever the lattice."""
        g0 = fixtures.skewed_grid(n=21, step=0.3)
        i = np.arange(21, dtype=np.float64)
        I, J, K = np.meshgrid(i, i, i, indexing="ij")
        idx = np.stack([I.ravel(), J.ravel(), K.ravel()], axis=1)
        cart = g0.index_to_cart(idx)
        coeff = np.array([1.0, 2.0, -3.0])
        data = (cart @ coeff).reshape(21, 21, 21)
        g = Grid(g0.origin, g0.axes, data)
        gx, gy, gz = g.gradient()
        inner = (slice(2, -2),) * 3
        self.assertAlmostEqual(float(gx[inner].mean()), 1.0, places=6)
        self.assertAlmostEqual(float(gy[inner].mean()), 2.0, places=6)
        self.assertAlmostEqual(float(gz[inner].mean()), -3.0, places=6)


class TestInterpolation(unittest.TestCase):
    def test_exact_for_linear_field(self):
        """Trilinear interpolation reproduces a linear function exactly."""
        coeffs, offset = (1.0, 2.0, -3.0), 0.5
        g = fixtures.linear_field(n=21, extent=5.0, coeffs=coeffs, offset=offset)
        pts = np.array([[0.0, 0.0, 0.0], [1.234, -2.5, 0.75],
                        [-4.9, 4.9, 2.2], [0.13, 0.27, -0.41]])
        expect = pts @ np.array(coeffs) + offset
        got = g.interpolate(pts)
        np.testing.assert_allclose(got, expect, atol=1e-10)

    def test_exact_at_nodes(self):
        g = fixtures.gaussian_field(n=21, extent=4.0)
        idx = np.array([[3, 5, 7], [0, 0, 0], [20, 20, 20], [10, 10, 10]])
        cart = g.index_to_cart(idx.astype(float))
        got = g.interpolate(cart)
        expect = g.data[idx[:, 0], idx[:, 1], idx[:, 2]]
        np.testing.assert_allclose(got, expect, atol=1e-12)

    def test_exact_on_skewed_lattice(self):
        g0 = fixtures.skewed_grid(n=15, step=0.4)
        i = np.arange(15, dtype=np.float64)
        I, J, K = np.meshgrid(i, i, i, indexing="ij")
        idx = np.stack([I.ravel(), J.ravel(), K.ravel()], axis=1)
        cart = g0.index_to_cart(idx)
        coeff = np.array([0.7, -1.3, 2.1])
        g = Grid(g0.origin, g0.axes, (cart @ coeff).reshape(15, 15, 15))
        probe = g.index_to_cart(np.array([[2.3, 4.7, 8.1], [1.0, 1.0, 1.0]]))
        np.testing.assert_allclose(g.interpolate(probe), probe @ coeff, atol=1e-9)

    def test_outside_modes(self):
        g = fixtures.linear_field(n=11, extent=2.0)
        far = np.array([[100.0, 100.0, 100.0]])
        self.assertEqual(float(g.interpolate(far, fill_value=-7.0)[0]), -7.0)
        self.assertTrue(np.isnan(g.interpolate(far, mode="nan")[0]))
        self.assertTrue(np.isfinite(g.interpolate(far, mode="nearest")[0]))

    def test_degenerate_axis(self):
        """A grid one voxel thick must not produce NaN."""
        data = np.arange(2 * 3 * 1, dtype=float).reshape(2, 3, 1)
        g = Grid(np.zeros(3), np.eye(3) * 0.5, data)
        v = g.interpolate(np.array([[0.25, 0.5, 0.0]]))
        self.assertTrue(np.isfinite(v[0]))


class TestResampling(unittest.TestCase):
    def test_identity_resample_is_exact(self):
        g = fixtures.gaussian_field(n=15, extent=3.0)
        out, rec = qgrids.resample_onto(g, g)
        np.testing.assert_allclose(out.data, g.data, atol=1e-12)
        self.assertEqual(rec["voxels_outside_source"], 0)

    def test_resample_linear_field_is_exact(self):
        coeffs = (0.5, -1.5, 2.0)
        src = fixtures.linear_field(n=25, extent=5.0, coeffs=coeffs, offset=1.0)
        tgt_axes = np.eye(3) * 0.31
        tgt = Grid(np.array([-2.0, -2.0, -2.0]), tgt_axes, np.zeros((13, 13, 13)))
        out, rec = qgrids.resample_onto(src, tgt)
        i = np.arange(13, dtype=float)
        I, J, K = np.meshgrid(i, i, i, indexing="ij")
        idx = np.stack([I.ravel(), J.ravel(), K.ravel()], axis=1)
        expect = (tgt.index_to_cart(idx) @ np.array(coeffs) + 1.0).reshape(13, 13, 13)
        np.testing.assert_allclose(out.data, expect, atol=1e-9)
        self.assertEqual(rec["operation"], "trilinear_resample")

    def test_resample_records_outside_voxels(self):
        src = fixtures.gaussian_field(n=11, extent=1.0)
        tgt = Grid(np.array([-5.0, -5.0, -5.0]), np.eye(3) * 0.5,
                   np.zeros((21, 21, 21)))
        out, rec = qgrids.resample_onto(src, tgt)
        self.assertGreater(rec["voxels_outside_source"], 0)
        self.assertGreater(rec["fraction_outside"], 0.0)

    def test_check_grids_identical(self):
        g = fixtures.gaussian_field(n=9, extent=2.0)
        c = qgrids.check_grids(g, g)
        self.assertTrue(c.identical_lattice)
        self.assertFalse(c.resample_required)
        self.assertTrue(c.ok)

    def test_check_grids_shifted(self):
        a = fixtures.gaussian_field(n=9, extent=2.0)
        b = Grid(a.origin + 0.1, a.axes, a.data)
        c = qgrids.check_grids(a, b)
        self.assertTrue(c.resample_required)
        self.assertTrue(any("origin" in w for w in c.warnings))

    def test_check_grids_disjoint_blocks(self):
        a = fixtures.gaussian_field(n=9, extent=2.0)
        b = Grid(a.origin + 500.0, a.axes, a.data)
        c = qgrids.check_grids(a, b)
        self.assertFalse(c.ok)

    def test_combine_refuses_mismatched_lengths(self):
        g = fixtures.gaussian_field(n=7, extent=2.0)
        with self.assertRaises(qgrids.GridCompatibilityError):
            qgrids.combine([g, g], [1.0])

    def test_downsample_keeps_true_samples(self):
        g = fixtures.gaussian_field(n=21, extent=4.0)
        d = qgrids.downsample(g, 2)
        self.assertEqual(d.shape, (11, 11, 11))
        np.testing.assert_allclose(d.data, g.data[::2, ::2, ::2])
        np.testing.assert_allclose(d.axes, g.axes * 2)

    def test_crop_preserves_values(self):
        g = fixtures.gaussian_field(n=41, extent=6.0)
        pts = np.array([[0.0, 0.0, 0.0], [1.0, 0.5, -0.5]])
        c, info = qgrids.crop_to_points(g, pts, margin_ang=1.0)
        self.assertLess(c.npoints, g.npoints)
        probe = np.array([[0.3, 0.2, 0.1]])
        np.testing.assert_allclose(c.interpolate(probe), g.interpolate(probe),
                                   atol=1e-12)

    def test_integral_of_gaussian(self):
        """Midpoint integral of exp(-a r^2) approaches (pi/a)^(3/2)."""
        alpha = 1.0
        g = fixtures.gaussian_field(n=81, extent=6.0, alpha=alpha)
        exact = (math.pi / alpha) ** 1.5
        self.assertAlmostEqual(g.integral() / exact, 1.0, places=3)


if __name__ == "__main__":
    unittest.main()
