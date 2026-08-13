"""Isosurface extraction, phase signs, ESP mapping and NCI colouring."""

from __future__ import annotations

import math
import unittest

import numpy as np

import fixtures
from qcr import colormaps, nci as qnci
from qcr import isosurface as qiso
from qcr.cube import Grid


class TestMarchingCubes(unittest.TestCase):
    def test_sphere_volume_and_area(self):
        """Analytic check against 4/3 pi r^3 and 4 pi r^2."""
        g = fixtures.sphere_field(n=81, extent=4.0)
        r = 2.0
        m = qiso.extract_isosurface(g, -r)
        v_exact = 4.0 / 3.0 * math.pi * r ** 3
        a_exact = 4.0 * math.pi * r ** 2
        self.assertLess(abs(m.signed_volume() - v_exact) / v_exact, 0.01)
        self.assertLess(abs(m.area() - a_exact) / a_exact, 0.01)

    def test_outward_winding(self):
        """Positive signed volume means normals point out of the enclosed
        region -- the convention the whole add-on relies on."""
        g = fixtures.sphere_field(n=49, extent=4.0)
        m = qiso.extract_isosurface(g, -2.0)
        self.assertGreater(m.signed_volume(), 0.0)

    def test_watertight_closed_surface(self):
        g = fixtures.sphere_field(n=49, extent=4.0)
        m = qiso.extract_isosurface(g, -2.0)
        wt = m.check_watertight()
        self.assertEqual(wt["nonmanifold"], 0)
        self.assertEqual(wt["boundary"], 0)

    def test_vertices_are_shared_between_triangles(self):
        """Edge-key deduplication must produce a genuinely indexed mesh: far
        fewer vertices than 3x the triangle count, and no unreferenced ones.

        Exact geometric uniqueness is *not* the invariant: a crossing that
        lands on a grid node is reached from two different edges and yields two
        coincident-but-distinct vertices. That is harmless and rare, so it is
        bounded rather than forbidden.
        """
        g = fixtures.sphere_field(n=33, extent=4.0)
        m = qiso.extract_isosurface(g, -2.0)
        self.assertLess(m.nverts, m.nfaces * 3 * 0.4)
        self.assertEqual(len(np.unique(m.faces)), m.nverts)
        uniq = np.unique(np.round(m.vertices, 9), axis=0).shape[0]
        self.assertLess((m.nverts - uniq) / m.nverts, 0.05)

    def test_positive_and_negative_lobes(self):
        """A p-like orbital gives mirror-image lobes on opposite sides."""
        g = fixtures.p_orbital_field(n=61, extent=5.0)
        pos = qiso.extract_isosurface(g, 0.1)
        neg = qiso.extract_isosurface(g, 0.1, negative=True)
        self.assertFalse(pos.is_empty())
        self.assertFalse(neg.is_empty())
        self.assertAlmostEqual(pos.signed_volume(), neg.signed_volume(), places=4)
        self.assertGreater(pos.vertices[:, 0].mean(), 0.5)
        self.assertLess(neg.vertices[:, 0].mean(), -0.5)
        self.assertGreater(neg.signed_volume(), 0.0)

    def test_negative_lobe_encloses_negative_values(self):
        """Every vertex of the negative lobe must sit at field = -iso."""
        g = fixtures.p_orbital_field(n=61, extent=5.0)
        neg = qiso.extract_isosurface(g, 0.1, negative=True)
        vals = g.interpolate(neg.vertices, mode="nearest")
        np.testing.assert_allclose(vals, -0.1, atol=2e-3)

    def test_positive_lobe_on_isovalue(self):
        g = fixtures.p_orbital_field(n=61, extent=5.0)
        pos = qiso.extract_isosurface(g, 0.1)
        vals = g.interpolate(pos.vertices, mode="nearest")
        np.testing.assert_allclose(vals, 0.1, atol=2e-3)

    def test_empty_when_isovalue_out_of_range(self):
        g = fixtures.gaussian_field(n=21, extent=3.0)
        m = qiso.extract_isosurface(g, 5.0)
        self.assertTrue(m.is_empty())

    def test_skewed_lattice_sphere(self):
        """The same ball extracted on a sheared lattice keeps its volume."""
        g = fixtures.skewed_sphere(n=81, step=0.12)
        m = qiso.extract_isosurface(g, -2.0)
        v_exact = 4.0 / 3.0 * math.pi * 8.0
        self.assertLess(abs(m.signed_volume() - v_exact) / v_exact, 0.02)
        self.assertEqual(m.check_watertight()["nonmanifold"], 0)

    def test_gradient_normals_point_outward(self):
        g = fixtures.sphere_field(n=41, extent=4.0)
        m = qiso.extract_isosurface(g, -2.0, compute_gradient_normals=True)
        n = m.meta["vertex_normals"]
        radial = m.vertices / np.linalg.norm(m.vertices, axis=1, keepdims=True)
        self.assertGreater(float(np.einsum("ij,ij->i", n, radial).mean()), 0.95)

    def test_smoothing_preserves_topology(self):
        g = fixtures.sphere_field(n=33, extent=4.0)
        m = qiso.extract_isosurface(g, -2.0)
        f0 = m.nfaces
        qiso.smooth_taubin(m, iterations=3)
        self.assertEqual(m.nfaces, f0)
        self.assertEqual(m.check_watertight()["nonmanifold"], 0)
        self.assertIn("smoothing", m.meta)

    def test_prune_small_components(self):
        """A big sphere plus a speck: the speck must be removable."""
        n, extent = 49, 6.0
        ax = np.linspace(-extent, extent, n)
        X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
        big = -np.sqrt(X ** 2 + Y ** 2 + Z ** 2) + 2.0
        speck = -np.sqrt((X - 4.5) ** 2 + Y ** 2 + Z ** 2) + 0.4
        g = Grid(np.array([-extent] * 3), np.eye(3) * (2 * extent / (n - 1)),
                 np.maximum(big, speck))
        m = qiso.extract_isosurface(g, 0.0)
        before = m.nfaces
        qiso.largest_components(m, min_faces=200)
        self.assertLess(m.nfaces, before)
        self.assertGreater(m.nfaces, 0)


class TestFieldMapping(unittest.TestCase):
    def test_esp_sampled_on_density_surface(self):
        """The classic MEP construction: an isosurface of one field coloured by
        a second.  With a dipole, the surface near the +q centre must sample a
        positive potential and near the -q centre a negative one."""
        rho = fixtures.gaussian_field(n=61, extent=5.0, alpha=0.35)
        esp = fixtures.two_charge_esp(n=61, extent=5.0)
        surf = qiso.extract_isosurface(rho, 0.05)
        self.assertFalse(surf.is_empty())
        vals = qiso.sample_field_on_mesh(surf, esp, mode="nearest")
        v = surf.vertices
        left = vals[v[:, 0] < -1.0]
        right = vals[v[:, 0] > 1.0]
        self.assertGreater(left.mean(), 0.0)   # near +1 charge at x = -1.5
        self.assertLess(right.mean(), 0.0)     # near -1 charge at x = +1.5

    def test_mapping_is_not_an_isosurface_of_the_mapped_field(self):
        """Sampling must vary over the surface; a constant would mean the code
        had extracted an isosurface of the ESP by mistake."""
        rho = fixtures.gaussian_field(n=51, extent=5.0, alpha=0.35)
        esp = fixtures.two_charge_esp(n=51, extent=5.0)
        surf = qiso.extract_isosurface(rho, 0.05)
        vals = qiso.sample_field_on_mesh(surf, esp, mode="nearest")
        self.assertGreater(float(vals.max() - vals.min()), 0.1)

    def test_colormap_symmetry_and_endpoints(self):
        cm = colormaps.get("bwr_esp")
        lo, mid, hi = cm(0.0), cm(0.5), cm(1.0)
        self.assertGreater(lo[2], 0.9)          # negative end is blue
        self.assertGreater(hi[0], 0.9)          # positive end is red
        np.testing.assert_allclose(mid, (1.0, 1.0, 1.0), atol=1e-6)

    def test_map_values_clamps(self):
        vals = np.array([-10.0, 0.0, 10.0])
        rgb = colormaps.map_values(vals, -1.0, 1.0, "coolwarm_cb")
        np.testing.assert_allclose(rgb[0], colormaps.get("coolwarm_cb")(0.0))
        np.testing.assert_allclose(rgb[2], colormaps.get("coolwarm_cb")(1.0))

    def test_sign_conventions_complete(self):
        """Every convention must state both directions, in long and short form,
        because a legend without them is unreadable."""
        for key, conv in colormaps.SIGN_CONVENTIONS.items():
            self.assertIn("quantity", conv, key)
            self.assertIn("positive", conv, key)
            self.assertIn("negative", conv, key)
            self.assertIn("positive_short", conv, key)
            self.assertIn("negative_short", conv, key)

    def test_phase_presets_documented(self):
        """Every phase pair needs a description, and the colourblind-safe set
        must not claim pairs that are not."""
        for name in colormaps.PHASE_COLORS:
            self.assertIn(name, colormaps.PHASE_DESCRIPTIONS, name)
            pair = colormaps.PHASE_COLORS[name]
            self.assertIn("positive", pair)
            self.assertIn("negative", pair)
        self.assertNotIn("orange_green", colormaps.PHASE_COLORBLIND_SAFE)
        self.assertNotIn("classic", colormaps.PHASE_COLORBLIND_SAFE)
        self.assertIn("blue_orange", colormaps.PHASE_COLORBLIND_SAFE)

    def test_orange_green_pair(self):
        """The Chemcraft/GaussView pair, and its swapped twin."""
        og = colormaps.PHASE_COLORS["orange_green"]
        go = colormaps.PHASE_COLORS["green_orange"]
        self.assertEqual(og["positive"], go["negative"])
        self.assertEqual(og["negative"], go["positive"])
        # positive is orange: red > green > blue
        r, g, b = og["positive"]
        self.assertGreater(r, g)
        self.assertGreater(g, b)
        # negative is green: green dominates
        r, g, b = og["negative"]
        self.assertGreater(g, r)
        self.assertGreater(g, b)

    def test_element_palettes(self):
        """Chemcraft darkens carbon; unlisted elements keep their Jmol colour."""
        from qcr import elements
        jmol_c = elements.palette_color(6, "jmol")
        chem_c = elements.palette_color(6, "chemcraft")
        self.assertGreater(sum(jmol_c), sum(chem_c),
                           "chemcraft carbon should be darker than Jmol")
        self.assertLess(max(chem_c), 0.2)
        # sulfur is not overridden in every palette, so it falls back
        self.assertEqual(elements.palette_color(16, "does_not_exist"),
                         elements.color(16))
        # hydrogen stays white in chemcraft
        self.assertEqual(elements.palette_color(1, "chemcraft"), (1.0, 1.0, 1.0))
        for name in elements.PALETTES:
            self.assertIn(name, elements.PALETTE_DESCRIPTIONS, name)

    def test_charge_convention_not_inverted(self):
        c = colormaps.convention("charge")
        self.assertIn("poor", c["positive_short"])
        self.assertIn("rich", c["negative_short"])


class TestNCI(unittest.TestCase):
    def _pair(self, n=41):
        """An RDG field that dips low in the middle, plus a signed density that
        is negative on the left and positive on the right."""
        base = fixtures.gaussian_field(n=n, extent=4.0, alpha=0.5)
        rdg = Grid(base.origin, base.axes, 2.0 - base.data)
        ax = np.linspace(-4.0, 4.0, n)
        X, _Y, _Z = np.meshgrid(ax, ax, ax, indexing="ij")
        sgn = Grid(base.origin, base.axes, 0.02 * np.tanh(X))
        return rdg, sgn

    def test_prepare_matches_lattices(self):
        rdg, sgn = self._pair()
        data, prov = qnci.prepare(rdg, sgn)
        self.assertTrue(prov["grid_check"]["identical_lattice"])
        self.assertNotIn("resampling", prov)

    def test_prepare_resamples_when_needed(self):
        rdg, sgn = self._pair()
        shifted = Grid(sgn.origin + 0.05, sgn.axes, sgn.data)
        data, prov = qnci.prepare(rdg, shifted)
        self.assertIn("resampling", prov)

    def test_density_cutoff_suppresses_surface(self):
        """Above the cutoff the RDG value is pushed high, so no surface forms."""
        rdg, sgn = self._pair()
        data = qnci.NCIData(rdg, sgn)
        masked = qnci.masked_rdg(data, density_cutoff=0.001)
        self.assertGreater(masked.data.max(), 100.0)
        strict = qiso.extract_isosurface(masked, 0.5)
        loose = qiso.extract_isosurface(
            qnci.masked_rdg(data, density_cutoff=1.0), 0.5)
        self.assertLessEqual(strict.nfaces, loose.nfaces)

    def test_colour_follows_sign(self):
        """Negative sign(l2)rho must map to the attractive end of the scale."""
        rdg, sgn = self._pair()
        data = qnci.NCIData(rdg, sgn)
        pts = np.array([[-3.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
        vals, rgb = qnci.surface_colors(pts, data, -0.02, 0.02, "nci_cb")
        self.assertLess(vals[0], 0.0)
        self.assertGreater(vals[1], 0.0)
        self.assertGreater(rgb[0][2], rgb[0][0])   # attractive end is blue
        self.assertGreater(rgb[1][0], rgb[1][2])   # repulsive end is red

    def test_role_detection_from_statistics(self):
        rdg, sgn = self._pair()
        big = Grid(rdg.origin, rdg.axes, np.abs(rdg.data) * 100.0)
        self.assertEqual(qnci.role_from_statistics(big), "rdg")
        self.assertEqual(qnci.role_from_statistics(sgn), "signed_density")

    def test_scatter_is_deterministic(self):
        rdg, sgn = self._pair(n=31)
        data = qnci.NCIData(rdg, sgn)
        a = qnci.scatter_data(data, max_points=500)
        b = qnci.scatter_data(data, max_points=500)
        np.testing.assert_array_equal(a[0], b[0])
        np.testing.assert_array_equal(a[1], b[1])


if __name__ == "__main__":
    unittest.main()
