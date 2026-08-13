"""ORCA/Multiwfn parsing, Fukui conventions, discovery, manifests, paths."""

from __future__ import annotations

import json
import os
import tempfile
import unittest

import numpy as np

import fixtures
from qcr import discovery, elements, geometry, manifest as qmanifest
from qcr import fukui as qfukui
from qcr import multiwfn_out as mw
from qcr import orca_out, paths as qpaths, spectra as qspectra
from qcr import tools as qtools
from qcr.cube import Grid


class TestOrcaParser(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="qcr_orca_")
        cls.path = os.path.join(cls.tmp, "t.out")
        with open(cls.path, "w", newline="\n") as fh:
            fh.write(fixtures.MINIMAL_ORCA_OUT)
        cls.out = orca_out.parse(cls.path)

    @classmethod
    def tearDownClass(cls):
        import shutil
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_header(self):
        self.assertEqual(self.out.version, "6.1.1")
        self.assertTrue(self.out.normal_termination)
        self.assertEqual(self.out.charge, 0)
        self.assertEqual(self.out.multiplicity, 1)
        self.assertEqual(self.out.n_electrons, 10)
        self.assertFalse(self.out.unrestricted)

    def test_geometry(self):
        self.assertEqual(list(self.out.numbers), [8, 1, 1])
        np.testing.assert_allclose(self.out.coords[1], (0.0, 0.0, 0.96))

    def test_frontier_orbitals_from_occupations(self):
        """HOMO/LUMO come from the occupation column, not from N/2 -- the only
        way to be right with ECPs and fractional occupations."""
        self.assertEqual(self.out.homo_index(), 4)
        self.assertEqual(self.out.lumo_index(), 5)
        self.assertAlmostEqual(self.out.gap_ev(), -8.1634 * -1 + 2.7211, places=3)

    def test_charges_all_schemes(self):
        self.assertEqual(sorted(self.out.charges),
                         ["hirshfeld", "loewdin", "mulliken"])
        np.testing.assert_allclose(self.out.charges["mulliken"],
                                   [-0.7, 0.35, 0.35])
        np.testing.assert_allclose(self.out.charges["loewdin"],
                                   [-0.4, 0.2, 0.2])
        np.testing.assert_allclose(self.out.charges["hirshfeld"],
                                   [-0.3, 0.15, 0.15])

    def test_charges_sum_to_total_charge(self):
        for name, q in self.out.charges.items():
            self.assertAlmostEqual(float(q.sum()), 0.0, places=5, msg=name)

    def test_mayer_bond_orders(self):
        self.assertEqual(self.out.mayer_bond_orders[(0, 1)], 0.95)
        self.assertEqual(self.out.mayer_bond_orders[(0, 2)], 0.95)
        self.assertEqual(len(self.out.mayer_bond_orders), 2)

    def test_level_of_theory(self):
        lot = self.out.level_of_theory()
        self.assertIn("PBE0", lot)
        self.assertIn("def2-SVP", lot)
        self.assertIn("gas phase", lot)

    def test_final_energy(self):
        self.assertAlmostEqual(self.out.final_energy, -76.4, places=6)


class TestOrcaTdDft(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="qcr_td_")
        p = os.path.join(cls.tmp, "td.out")
        with open(p, "w", newline="\n") as fh:
            fh.write(fixtures.MINIMAL_ORCA_OUT + fixtures.MINIMAL_TDDFT_TAIL)
        cls.out = orca_out.parse(p)

    @classmethod
    def tearDownClass(cls):
        import shutil
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_states_parsed(self):
        self.assertEqual(len(self.out.excited_states), 2)
        s1 = self.out.excited_states[0]
        self.assertAlmostEqual(s1.energy_ev, 2.721, places=3)
        self.assertAlmostEqual(s1.wavelength_nm, 455.6, places=1)
        self.assertAlmostEqual(s1.fosc, 0.01, places=6)

    def test_orca6_absorption_table(self):
        """ORCA 6 writes 'Transition ... fosc(D2)'; ORCA 5 wrote 'State ...'."""
        s2 = self.out.excited_states[1]
        self.assertAlmostEqual(s2.fosc, 0.04, places=6)
        self.assertAlmostEqual(s2.wavelength_nm, 303.7, places=1)

    def test_orca5_absorption_table(self):
        legacy = fixtures.MINIMAL_ORCA_OUT + """
-----------------------------------------------------------------------------
                              ABSORPTION SPECTRUM
-----------------------------------------------------------------------------
State   Energy  Wavelength   fosc         T2         TX        TY        TZ
        (cm-1)    (nm)                  (au**2)     (au)      (au)      (au)
-----------------------------------------------------------------------------
   1   21947.5    455.6   0.010000000   0.10000   0.30000   0.00000   0.00000
   2   32921.2    303.7   0.040000000   0.30000   0.50000   0.00000   0.00000
"""
        tmp = tempfile.mkdtemp(prefix="qcr_td5_")
        p = os.path.join(tmp, "old.out")
        with open(p, "w", newline="\n") as fh:
            fh.write(legacy)
        o = orca_out.parse(p)
        self.assertEqual(len(o.excited_states), 2)
        self.assertAlmostEqual(o.excited_states[0].fosc, 0.01, places=6)
        import shutil
        shutil.rmtree(tmp, ignore_errors=True)

    def test_contributions(self):
        s1 = self.out.excited_states[0]
        self.assertTrue(s1.contributions)
        frm, fs, to, ts, w = s1.dominant(1)[0]
        self.assertEqual((frm, to), (4, 5))
        self.assertAlmostEqual(w, 0.9, places=6)


class TestSpectra(unittest.TestCase):
    def setUp(self):
        self.trans = [qspectra.Transition(1, 20000.0, 0.5),
                      qspectra.Transition(2, 30000.0, 0.25)]

    def test_gaussian_area_matches_oscillator_strength(self):
        """integral eps d(nu) must equal 2.3148e8 * sum(f)."""
        s = qspectra.build_spectrum(self.trans, axis=qspectra.AXIS_CM1,
                                    shape="gaussian", fwhm=2000.0,
                                    n_points=20000)
        area = np.trapezoid(s.y, s.x) if hasattr(np, "trapezoid") \
            else np.trapz(s.y, s.x)
        expect = qspectra.OSC_TO_AREA * 0.75
        self.assertLess(abs(area - expect) / expect, 0.01)

    def test_lorentzian_area_matches_gaussian(self):
        """Both line shapes carry the same integrated intensity.

        The window has to be wide: a Lorentzian falls off as 1/x^2, so the
        default +-3 FWHM window that comfortably contains a Gaussian still
        loses several percent of a Lorentzian.
        """
        trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
        lo, hi = 0.0, 200000.0
        g = qspectra.build_spectrum(self.trans, axis=qspectra.AXIS_CM1,
                                    shape="gaussian", fwhm=2000.0,
                                    n_points=200000, x_min=lo, x_max=hi)
        l = qspectra.build_spectrum(self.trans, axis=qspectra.AXIS_CM1,
                                    shape="lorentzian", fwhm=2000.0,
                                    n_points=200000, x_min=lo, x_max=hi)
        expect = qspectra.OSC_TO_AREA * 0.75
        self.assertLess(abs(trap(g.y, g.x) - expect) / expect, 0.01)
        self.assertLess(abs(trap(l.y, l.x) - expect) / expect, 0.02)

    def test_fwhm_is_actually_fwhm(self):
        single = [qspectra.Transition(1, 25000.0, 1.0)]
        fwhm = 3000.0
        s = qspectra.build_spectrum(single, axis=qspectra.AXIS_CM1,
                                    shape="gaussian", fwhm=fwhm, n_points=40000)
        half = s.y.max() / 2.0
        above = s.x[s.y >= half]
        self.assertLess(abs((above.max() - above.min()) - fwhm) / fwhm, 0.01)

    def test_peak_position_on_wavelength_axis(self):
        single = [qspectra.Transition(1, 25000.0, 1.0)]
        s = qspectra.build_spectrum(single, axis=qspectra.AXIS_NM,
                                    fwhm=500.0, n_points=8000)
        self.assertAlmostEqual(s.lambda_max(), 1e7 / 25000.0, delta=2.0)

    def test_energy_shift_recorded(self):
        s = qspectra.build_spectrum(self.trans, scale_shift_ev=0.3)
        self.assertAlmostEqual(s.settings["energy_shift_ev"], 0.3)

    def test_empty_transitions(self):
        s = qspectra.build_spectrum([])
        self.assertEqual(s.x.size, 0)


class TestFukuiConventions(unittest.TestCase):
    def test_condensed_signs(self):
        """f+ = q(N) - q(N+1) and f- = q(N-1) - q(N): positive always means the
        atom gains electron density."""
        q_n = np.array([0.0, 0.0])
        q_np1 = np.array([-0.8, -0.2])     # atom 0 takes most of the electron
        q_nm1 = np.array([0.3, 0.7])       # atom 1 loses most on oxidation
        c = qfukui.condensed_from_charges(q_n, q_np1, q_nm1)
        np.testing.assert_allclose(c[qfukui.F_PLUS], [0.8, 0.2])
        np.testing.assert_allclose(c[qfukui.F_MINUS], [0.3, 0.7])
        np.testing.assert_allclose(c[qfukui.DUAL], [0.5, -0.5])
        self.assertGreater(c[qfukui.F_PLUS][0], c[qfukui.F_PLUS][1])
        self.assertGreater(c[qfukui.F_MINUS][1], c[qfukui.F_MINUS][0])

    def test_condensed_sum_rule(self):
        q_n = np.array([0.1, -0.1, 0.0])
        q_np1 = q_n - np.array([0.5, 0.3, 0.2])
        q_nm1 = q_n + np.array([0.2, 0.5, 0.3])
        c = qfukui.condensed_from_charges(q_n, q_np1, q_nm1)
        self.assertAlmostEqual(c["sum_f_plus"], 1.0, places=6)
        self.assertAlmostEqual(c["sum_f_minus"], 1.0, places=6)

    def test_volumetric_expressions(self):
        base = fixtures.gaussian_field(n=21, extent=3.0)
        plus = Grid(base.origin, base.axes, base.data * 1.5)
        minus = Grid(base.origin, base.axes, base.data * 0.5)

        fp, m = qfukui.compute_field(qfukui.F_PLUS, base, plus, minus)
        np.testing.assert_allclose(fp.data, 0.5 * base.data, atol=1e-12)
        self.assertEqual(m["expression"], "rho(N+1) - rho(N)")

        fm, m = qfukui.compute_field(qfukui.F_MINUS, base, plus, minus)
        np.testing.assert_allclose(fm.data, 0.5 * base.data, atol=1e-12)

        dual, m = qfukui.compute_field(qfukui.DUAL, base, plus, minus)
        np.testing.assert_allclose(dual.data, 0.0, atol=1e-12)
        self.assertEqual(m["expression"], "rho(N+1) - 2 rho(N) + rho(N-1)")

    def test_dual_equals_fplus_minus_fminus(self):
        base = fixtures.gaussian_field(n=17, extent=3.0)
        plus = Grid(base.origin, base.axes, base.data * 1.7)
        minus = Grid(base.origin, base.axes, base.data * 0.4)
        fp, _ = qfukui.compute_field(qfukui.F_PLUS, base, plus, minus)
        fm, _ = qfukui.compute_field(qfukui.F_MINUS, base, plus, minus)
        dual, _ = qfukui.compute_field(qfukui.DUAL, base, plus, minus)
        np.testing.assert_allclose(dual.data, fp.data - fm.data, atol=1e-12)

    def test_missing_cube_raises_named_error(self):
        base = fixtures.gaussian_field(n=9, extent=2.0)
        with self.assertRaises(Exception) as ctx:
            qfukui.compute_field(qfukui.F_PLUS, base, None, None)
        self.assertIn("N+1", str(ctx.exception))

    def test_validation_rejects_wrong_electron_count(self):
        class FakeOut:
            def __init__(self, charge, nel, mult=1):
                self.charge, self.n_electrons, self.multiplicity = charge, nel, mult
                self.numbers = np.array([8, 1, 1])
                self.coords = np.zeros((3, 3))
                self.normal_termination = True

            def level_of_theory(self):
                return "PBE0/def2-SVP (gas phase)"

        n = FakeOut(0, 10)
        bad = FakeOut(-1, 12, 2)
        v = qfukui.validate(n_out=n, np1_out=bad)
        self.assertFalse(v.ok)
        self.assertTrue(any("electron" in b for b in v.blocking))

    def test_validation_warns_on_mixed_theory(self):
        class FakeOut:
            def __init__(self, charge, nel, lot, mult=1):
                self.charge, self.n_electrons, self.multiplicity = charge, nel, mult
                self.numbers = np.array([8, 1, 1])
                self.coords = np.zeros((3, 3))
                self.normal_termination = True
                self._lot = lot

            def level_of_theory(self):
                return self._lot

        v = qfukui.validate(n_out=FakeOut(0, 10, "PBE0/def2-SVP"),
                            np1_out=FakeOut(-1, 11, "B3LYP/6-31G*", 2))
        self.assertTrue(any("Level" in w or "theory" in w for w in v.warnings))


class TestMultiwfnParsers(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="qcr_mw_")
        self.cp = os.path.join(self.tmp, "CPprop.txt")
        with open(self.cp, "w", newline="\n") as fh:
            fh.write(fixtures.MINIMAL_CPPROP)
        self.cd = os.path.join(self.tmp, "CDFT.txt")
        with open(self.cd, "w", newline="\n") as fh:
            fh.write(fixtures.MINIMAL_CDFT)

    def tearDown(self):
        import shutil
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_cp_types_and_positions(self):
        coll = mw.parse_cpprop(self.cp)
        self.assertEqual(coll.counts()[mw.CP_NUCLEAR], 1)
        self.assertEqual(coll.counts()[mw.CP_BOND], 2)
        bcp = coll.by_type(mw.CP_BOND)[0]
        np.testing.assert_allclose(bcp.position, (0.0, 0.0, 0.48), atol=1e-6)
        self.assertAlmostEqual(bcp.rho, 0.37, places=6)
        self.assertAlmostEqual(bcp.laplacian, -2.5, places=6)

    def test_bcp_character_classification(self):
        coll = mw.parse_cpprop(self.cp)
        self.assertEqual(coll.by_type(mw.CP_BOND)[0].character(), "shared / covalent")

    def test_bcp_atom_assignment(self):
        coll = mw.parse_cpprop(self.cp)
        numbers = np.array([8, 1, 1])
        coords = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.96], [0.93, 0.0, -0.24]])
        n = coll.assign_bcp_atoms(numbers, coords)
        self.assertEqual(n, 2)
        pairs = {tuple(sorted(cp.atoms)) for cp in coll.by_type(mw.CP_BOND)}
        self.assertEqual(pairs, {(0, 1), (0, 2)})

    def test_poincare_hopf(self):
        coll = mw.parse_cpprop(self.cp)
        value, ok, msg = coll.poincare_hopf()
        self.assertEqual(value, 1 - 2 + 0 - 0)
        self.assertFalse(ok)
        self.assertIn("expected 1", msg)

    def test_bond_path_proxy_passes_through_bcp(self):
        coll = mw.parse_cpprop(self.cp)
        coords = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.96], [0.93, 0.0, -0.24]])
        coll.assign_bcp_atoms(np.array([8, 1, 1]), coords)
        cp = coll.by_type(mw.CP_BOND)[0]
        path = mw.bond_path_proxy(cp, coords, samples=25)
        mid = path[len(path) // 2]
        np.testing.assert_allclose(mid, cp.position, atol=1e-6)
        np.testing.assert_allclose(path[0], coords[cp.atoms[0]], atol=1e-9)
        np.testing.assert_allclose(path[-1], coords[cp.atoms[1]], atol=1e-9)

    def test_cdft_tables_kept_separate(self):
        res = mw.parse_cdft(self.cd)
        self.assertEqual(res.n_atoms, 3)
        np.testing.assert_allclose(res.get("f_plus"), [0.2, 0.1, 0.7])
        np.testing.assert_allclose(res.get("f_minus"), [0.2, 0.15, 0.65])
        np.testing.assert_allclose(res.get("s_plus"), [0.4, 0.2, 1.4])
        self.assertIn("hardness_fundamental_gap", res.globals)
        self.assertAlmostEqual(res.globals["hardness_fundamental_gap"]["ev"],
                               5.4423, places=4)

    def test_cdft_dual_matches_columns(self):
        res = mw.parse_cdft(self.cd)
        np.testing.assert_allclose(res.get("dual_descriptor"),
                                   [0.0, -0.05, 0.05], atol=1e-6)


class TestGeometryAndBonds(unittest.TestCase):
    def water(self):
        return geometry.Molecule([8, 1, 1],
                                 [[0.0, 0.0, 0.0], [0.0, 0.0, 0.96],
                                  [0.93, 0.0, -0.24]])

    def test_distance_bonds(self):
        m = self.water()
        b = geometry.perceive_bonds(m)
        self.assertEqual(len(b), 2)
        self.assertTrue(all(x.source == "distance" for x in b))

    def test_no_hydrogen_hydrogen_bond(self):
        m = geometry.Molecule([1, 1], [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]])
        self.assertEqual(len(geometry.perceive_bonds(m)), 0)

    def test_mayer_takes_priority(self):
        m = self.water()
        mayer = {(0, 1): 0.95, (0, 2): 0.95}
        b = geometry.perceive_bonds(m, mayer=mayer)
        self.assertEqual(len(b), 2)
        self.assertTrue(all(x.source == "mayer" for x in b))

    def test_metal_needs_donor(self):
        """A Pd-C contact at bonding distance is not drawn unless carbon is
        allowed as a donor."""
        m = geometry.Molecule([46, 6], [[0.0, 0.0, 0.0], [0.0, 0.0, 2.1]])
        s = geometry.BondSettings()
        s.metal_needs_donor = True
        self.assertEqual(len(geometry.perceive_bonds(m, s)), 1)  # C is a donor
        m2 = geometry.Molecule([46, 14], [[0.0, 0.0, 0.0], [0.0, 0.0, 2.2]])
        self.assertEqual(len(geometry.perceive_bonds(m2, s)), 0)  # Si is not

    def test_coordination_bond_classified(self):
        self.assertEqual(geometry.classify_bond_order(0.43, True),
                         geometry.BOND_COORDINATION)
        self.assertEqual(geometry.classify_bond_order(0.86, True),
                         geometry.BOND_SINGLE)
        self.assertEqual(geometry.classify_bond_order(1.5, False),
                         geometry.BOND_AROMATIC)
        self.assertEqual(geometry.classify_bond_order(2.0, False),
                         geometry.BOND_DOUBLE)
        self.assertEqual(geometry.classify_bond_order(2.9, False),
                         geometry.BOND_TRIPLE)

    def test_metal_coordination_cap(self):
        coords = [[0.0, 0.0, 0.0]]
        numbers = [46]
        for k in range(10):
            ang = 2 * np.pi * k / 10
            coords.append([2.0 * np.cos(ang), 2.0 * np.sin(ang), 0.0])
            numbers.append(8)
        m = geometry.Molecule(numbers, coords)
        s = geometry.BondSettings()
        s.max_metal_coordination = 4
        b = geometry.perceive_bonds(m, s)
        metal_bonds = [x for x in b if 0 in (x.i, x.j)]
        self.assertLessEqual(len(metal_bonds), 4)

    def test_manual_edits(self):
        m = self.water()
        b = geometry.perceive_bonds(m)
        edited = geometry.apply_bond_edits(m, b, "-1-2")
        self.assertEqual(len(edited), 1)
        edited = geometry.apply_bond_edits(m, b, "+2-3 double")
        kinds = {x.kind for x in edited if x.key() == (1, 2)}
        self.assertEqual(kinds, {geometry.BOND_DOUBLE})

    def test_ring_detection_marks_bridges(self):
        """Benzene: every C-C bond lies on a ring, so none is downgraded."""
        n = 6
        ang = np.linspace(0, 2 * np.pi, n, endpoint=False)
        coords = np.stack([1.39 * np.cos(ang), 1.39 * np.sin(ang),
                           np.zeros(n)], axis=1)
        m = geometry.Molecule([6] * n, coords)
        mayer = {(i, (i + 1) % n) if i < (i + 1) % n else ((i + 1) % n, i): 1.5
                 for i in range(n)}
        b = geometry.perceive_bonds(m, mayer=mayer)
        self.assertEqual(len(b), n)
        self.assertTrue(all(x.kind == geometry.BOND_AROMATIC for x in b))

    def test_plane_orientation_faces_camera(self):
        """A planar molecule must end up with its normal along -Y, which is the
        direction the default front camera looks along."""
        ang = np.linspace(0, 2 * np.pi, 6, endpoint=False)
        coords = np.stack([np.cos(ang), np.zeros(6), np.sin(ang)], axis=1)
        m = geometry.Molecule([6] * 6, coords)
        R = geometry.orientation_matrix(m, "plane")
        rotated = geometry.apply_orientation(m, R)
        self.assertLess(float(np.abs(rotated.coords[:, 1]).max()), 1e-6)
        self.assertAlmostEqual(float(np.linalg.det(R)), 1.0, places=9)

    def test_orientation_is_sign_stable(self):
        m = self.water()
        a = geometry.orientation_matrix(m, "principal")
        m2 = m.copy()
        m2.coords += 1e-12
        b = geometry.orientation_matrix(m2, "principal")
        np.testing.assert_allclose(a, b, atol=1e-6)

    def test_kabsch_recovers_rotation(self):
        rng = np.random.default_rng(0)
        p = rng.normal(size=(10, 3))
        p -= p.mean(axis=0)
        theta = 0.7
        R = np.array([[np.cos(theta), -np.sin(theta), 0],
                      [np.sin(theta), np.cos(theta), 0], [0, 0, 1]])
        q = p @ R.T
        got = geometry.kabsch(p, q)
        np.testing.assert_allclose(got, R, atol=1e-9)

    def test_formula(self):
        m = geometry.Molecule([6, 6, 1, 1, 1, 1, 8],
                              np.zeros((7, 3)))
        self.assertEqual(m.formula(), "C2H4O")


class TestDiscovery(unittest.TestCase):
    def setUp(self):
        self.proj = fixtures.TempProject("TESTMOL").standard()
        self.p = discovery.scan(self.proj.dir)

    def tearDown(self):
        self.proj.cleanup()

    def test_jobs_found(self):
        stems = {j.stem for j in self.p.job_list()}
        self.assertIn("TESTMOL_sp", stems)
        self.assertIn("TESTMOL_np1", stems)
        self.assertIn("TESTMOL_nm1", stems)

    def test_non_orca_log_ignored(self):
        """A wrapper .log must not become a phantom job."""
        stems = {j.stem for j in self.p.job_list()}
        self.assertNotIn("notes", stems)
        self.assertNotIn("summary", stems)

    def test_roles_from_electron_count(self):
        self.assertTrue(self.p.by_role(discovery.ROLE_REFERENCE))
        plus = self.p.by_role(discovery.ROLE_PLUS)
        minus = self.p.by_role(discovery.ROLE_MINUS)
        self.assertEqual([j.stem for j in plus], ["TESTMOL_np1"])
        self.assertEqual([j.stem for j in minus], ["TESTMOL_nm1"])

    def test_roles_ignore_filenames(self):
        """Rename the anion so its name says nothing; the electron count must
        still identify it."""
        import shutil
        os.rename(os.path.join(self.proj.dir, "TESTMOL_np1.out"),
                  os.path.join(self.proj.dir, "TESTMOL_zzz.out"))
        p = discovery.scan(self.proj.dir)
        plus = p.by_role(discovery.ROLE_PLUS)
        self.assertEqual([j.stem for j in plus], ["TESTMOL_zzz"])

    def test_capabilities_reported(self):
        caps = self.p.capabilities
        self.assertTrue(caps["structure"].available)
        self.assertTrue(caps["charges"].available)
        self.assertTrue(caps["fukui_condensed"].available)
        self.assertTrue(caps["qtaim"].available)
        self.assertTrue(caps["tddft_spectrum"].available)

    def test_missing_capability_explains_why(self):
        caps = self.p.capabilities
        esp = caps["esp"]
        self.assertFalse(esp.available)
        self.assertTrue(esp.missing)
        self.assertIn("cube", " ".join(esp.missing).lower())

    def test_molecule_from_project(self):
        m = self.p.molecule()
        self.assertIsNotNone(m)
        self.assertEqual(m.natoms, 3)
        self.assertEqual(m.formula(), "H2O")

    def test_multiwfn_artifacts_detected(self):
        self.assertIn("cpprop", self.p.multiwfn)
        self.assertIn("cdft", self.p.multiwfn)

    def test_split_stem_compound_suffixes(self):
        self.assertEqual(discovery.split_stem("job.molden.input"),
                         ("job", ".molden.input"))
        self.assertEqual(discovery.split_stem("job.out"), ("job", ".out"))
        self.assertEqual(discovery.split_stem("j.out.ABS.dat"),
                         ("j", ".out.ABS.dat"))

    def test_fragment_jobs_excluded(self):
        """ORCA's <job>_atomNN auxiliary outputs must not become the reference."""
        frag = fixtures.MINIMAL_ORCA_OUT.replace(
            "NEL             ....   10", "NEL             ....    8")
        self.proj.write("TESTMOL_sp_atom1.out", frag)
        p = discovery.scan(self.proj.dir)
        ref = p.reference_job()
        self.assertIsNotNone(ref)
        self.assertNotIn("_atom", ref.stem)
        frag_jobs = [j for j in p.job_list(include_fragments=True)
                     if j.role == discovery.ROLE_FRAGMENT]
        self.assertEqual(len(frag_jobs), 1)


class TestPathHandling(unittest.TestCase):
    def test_sanitize_removes_invalid(self):
        s = qpaths.sanitize_component('a<b>c:d"e|f?g*h')
        for ch in '<>:"|?*':
            self.assertNotIn(ch, s)

    def test_sanitize_handles_spaces(self):
        self.assertEqual(qpaths.sanitize_component("my compound name"),
                         "my_compound_name")

    def test_sanitize_reserved_names(self):
        if qpaths.IS_WINDOWS:
            self.assertTrue(qpaths.sanitize_component("CON").startswith("_"))
            self.assertTrue(qpaths.sanitize_component("com1.png").startswith("_"))

    def test_sanitize_length_limit(self):
        s = qpaths.sanitize_component("x" * 400, max_length=60)
        self.assertLessEqual(len(s), 60)

    def test_key_case_insensitive_on_windows(self):
        a, b = r"C:\Job\A.out", r"c:/job/a.OUT"
        if qpaths.IS_WINDOWS:
            self.assertEqual(qpaths.key(a), qpaths.key(b))

    def test_is_within(self):
        self.assertTrue(qpaths.is_within(r"C:\a\b\c.txt", r"C:\a"))
        self.assertFalse(qpaths.is_within(r"C:\ab\c.txt", r"C:\a"))

    def test_unique_path_avoids_collision(self):
        tmp = tempfile.mkdtemp(prefix="qcr_p_")
        try:
            p1 = qpaths.unique_path(tmp, "fig", ".png")
            open(p1, "w").close()
            p2 = qpaths.unique_path(tmp, "fig", ".png")
            self.assertNotEqual(p1, p2)
            self.assertTrue(p2.endswith("_001.png"))
            p3 = qpaths.unique_path(tmp, "fig", ".png", overwrite=True)
            self.assertEqual(p3, p1)
        finally:
            import shutil
            shutil.rmtree(tmp, ignore_errors=True)

    def test_extended_prefix_only_when_long(self):
        if qpaths.IS_WINDOWS:
            short = qpaths.extended(r"C:\a\b.txt")
            self.assertFalse(short.startswith("\\\\?\\"))
            long_path = "C:\\" + "\\".join(["dir"] * 90) + "\\f.txt"
            self.assertTrue(qpaths.extended(long_path).startswith("\\\\?\\"))

    def test_file_signature_changes_with_content(self):
        tmp = tempfile.mkdtemp(prefix="qcr_s_")
        try:
            p = os.path.join(tmp, "f.bin")
            with open(p, "wb") as fh:
                fh.write(b"hello")
            a = qpaths.file_signature(p)
            with open(p, "wb") as fh:
                fh.write(b"world")
            b = qpaths.file_signature(p)
            self.assertNotEqual(a, b)
        finally:
            import shutil
            shutil.rmtree(tmp, ignore_errors=True)

    def test_spaces_in_path_survive_normalisation(self):
        p = qpaths.normalize(r"C:\Users\Some One\My Project\a b.out")
        self.assertIn("Some One", p)
        self.assertIn("a b.out", p)


class TestManifestAndCache(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="qcr_m_")

    def tearDown(self):
        import shutil
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_manifest_roundtrip(self):
        m = qmanifest.Manifest("PROJ", self.tmp, "1.0.0", "5.0.1")
        src = os.path.join(self.tmp, "a.out")
        with open(src, "w") as fh:
            fh.write("hello")
        m.add_source(src, "reference")
        m.add_operation("field_combination",
                        {"expression": "rho(N+1) - rho(N)"})
        m.add_validation("poincare_hopf", False, "sum 2, expected 1")
        m.add_figure(os.path.join(self.tmp, "f.png"), "ORBITAL",
                     {"isovalue": 0.03})
        p = m.save(os.path.join(self.tmp, "qcr_manifest.json"))
        back = qmanifest.Manifest.load(p)
        self.assertEqual(back.data["project"]["name"], "PROJ")
        self.assertEqual(len(back.data["sources"]), 1)
        self.assertEqual(len(back.data["operations"]), 1)
        self.assertEqual(len(back.failed_validations()), 1)

    def test_manifest_is_valid_json(self):
        m = qmanifest.Manifest("P", self.tmp)
        m.add_artifact(os.path.join(self.tmp, "x.cube"), "cube",
                       settings={"array": np.array([1.0, 2.0])})
        p = m.save(os.path.join(self.tmp, "m.json"))
        with open(p, encoding="utf-8") as fh:
            data = json.load(fh)
        self.assertIn("schema_version", data)

    def test_source_signature_recorded(self):
        m = qmanifest.Manifest("P", self.tmp)
        src = os.path.join(self.tmp, "s.txt")
        with open(src, "w") as fh:
            fh.write("data")
        rec = m.add_source(src)
        self.assertTrue(rec["signature"])
        self.assertEqual(rec["size_bytes"], 4)

    def test_cache_detects_stale(self):
        from qcr import cache as qcache
        c = qcache.Cache(os.path.join(self.tmp, "cache"))
        src = os.path.join(self.tmp, "src.cube")
        with open(src, "w") as fh:
            fh.write("a")
        produced = os.path.join(self.tmp, "out.cube")
        with open(produced, "w") as fh:
            fh.write("b")
        entry = c.adopt("cube", produced, [src], {"iso": 0.03})
        key, hit = c.lookup("cube", [src], {"iso": 0.03})
        self.assertIsNotNone(hit)
        with open(src, "w") as fh:
            fh.write("changed")
        key, hit = c.lookup("cube", [src], {"iso": 0.03})
        self.assertIsNone(hit)
        stale, why = entry.is_stale()
        self.assertTrue(stale)
        self.assertIn("changed", why)

    def test_cache_key_depends_on_settings(self):
        from qcr import cache as qcache
        c = qcache.Cache(os.path.join(self.tmp, "cache2"))
        src = os.path.join(self.tmp, "s2.cube")
        with open(src, "w") as fh:
            fh.write("a")
        k1, _ = c.lookup("cube", [src], {"iso": 0.03})
        k2, _ = c.lookup("cube", [src], {"iso": 0.05})
        self.assertNotEqual(k1, k2)


class TestToolSafety(unittest.TestCase):
    def test_never_uses_shell(self):
        """Guard against shell=True creeping into the subprocess layer.

        Parsed from the AST rather than grepped, so the module docstring may
        keep explaining *why* shell=True is banned.
        """
        import ast
        import inspect
        tree = ast.parse(inspect.getsource(qtools))
        offenders = []
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            for kw in node.keywords:
                if kw.arg == "shell":
                    value = getattr(kw.value, "value", None)
                    if value is not False:
                        offenders.append(getattr(node, "lineno", -1))
        self.assertEqual(offenders, [], "shell= passed at lines %s" % offenders)

    def test_command_line_is_display_only(self):
        run = qtools.ToolRun(["C:\\Program Files\\orca\\orca_plot.exe", "a b.gbw",
                              "-i"], "C:\\work")
        line = run.command_line()
        self.assertIn('"C:\\Program Files\\orca\\orca_plot.exe"', line)
        self.assertIn('"a b.gbw"', line)

    def test_validate_executable(self):
        ok, msg = qtools.validate_executable("")
        self.assertFalse(ok)
        ok, msg = qtools.validate_executable(os.path.join(os.getcwd(), "nope.exe"))
        self.assertFalse(ok)

    def test_strip_script_comments(self):
        script = "20   # main menu\n1    # NCI\n\n# a comment\n2\n"
        self.assertEqual(qtools.strip_script_comments(script), ["20", "1", "2"])

    def test_orca_plot_menu_versions_differ(self):
        """ORCA 5 exits with 11, ORCA 6 with 12 -- the reason adapters are
        versioned at all."""
        self.assertEqual(qtools.ORCA_PLOT_MENU[6]["exit"], 12)
        self.assertEqual(qtools.ORCA_PLOT_MENU[5]["exit"], 11)
        self.assertEqual(qtools.ORCA_PLOT_MENU[6]["generate"], 11)
        self.assertEqual(qtools.ORCA_PLOT_MENU[5]["generate"], 10)

    def test_density_plot_types_confirm_the_default_file(self):
        """Choosing a stored-density plot type makes orca_plot ask
        'Is this the one you want (y/n)?'.  Without the 'y' it asks for a
        filename, eats the next key, and then loops on invalid input forever."""
        self.assertIn("density", qtools.ORCA_PLOT_DENSITY_TYPES)
        self.assertIn("spin_density", qtools.ORCA_PLOT_DENSITY_TYPES)
        self.assertNotIn("mo", qtools.ORCA_PLOT_DENSITY_TYPES)
        self.assertEqual(qtools.ORCA_PLOT_DENSITY_SUFFIX["spin_density"], "scfr")
        self.assertEqual(qtools.ORCA_PLOT_DENSITY_SUFFIX["density"], "scfp")

    def test_available_densities_reads_densitiesinfo(self):
        """A closed-shell job stores only scfp; an open-shell one also scfr."""
        tmp = tempfile.mkdtemp(prefix="qcr_di_")
        try:
            gbw = os.path.join(tmp, "job.gbw")
            with open(gbw, "wb") as fh:
                fh.write(bytes(16))
            info = os.path.join(tmp, "job.densitiesinfo")
            with open(info, "wb") as fh:
                fh.write(bytes([1, 2]) + b"job.scfp" + bytes(2)
                         + b"job.scfr" + bytes(1))
            self.assertEqual(sorted(qtools.available_densities(gbw)),
                             ["scfp", "scfr"])
            os.remove(info)
            self.assertIsNone(qtools.available_densities(gbw))
        finally:
            import shutil
            shutil.rmtree(tmp, ignore_errors=True)

    def test_runaway_output_is_aborted(self):
        """A program flooding one repeated line must be killed in seconds, not
        left to run out the timeout while filling memory."""
        import sys
        import time as _time
        script = "\n".join([
            "import sys",
            "while True:",
            "    sys.stdout.write('Invalid input. Please try again')",
            "    sys.stdout.write(chr(10))",
            "    sys.stdout.flush()",
        ])
        tmp = tempfile.mkdtemp(prefix="qcr_loop_")
        try:
            path = os.path.join(tmp, "loop.py")
            with open(path, "w") as fh:
                fh.write(script)
            t0 = _time.time()
            run = qtools.run_process([sys.executable, path], tmp,
                                     timeout=120.0, max_repeated_lines=50)
            elapsed = _time.time() - t0
            self.assertTrue(run.stalled)
            self.assertIn("repeated", run.stall_reason)
            self.assertLess(elapsed, 30.0)
            self.assertLess(len(run.stdout), qtools.DEFAULT_MAX_OUTPUT_BYTES + 4096)
        finally:
            import shutil
            shutil.rmtree(tmp, ignore_errors=True)

    def test_run_record_serialises(self):
        run = qtools.ToolRun(["a.exe", "b"], "C:\\w", "1\n2\n")
        run.returncode = 0
        d = run.as_dict()
        json.dumps(d)
        self.assertEqual(d["argv"], ["a.exe", "b"])
        self.assertEqual(d["stdin"], "1\n2\n")


if __name__ == "__main__":
    unittest.main()
