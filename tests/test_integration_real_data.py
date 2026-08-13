"""Integration tests against a real ORCA project folder.

Skipped unless ``QCR_TEST_PROJECT`` points at a calculation folder (or
``run_tests.py --integration <folder>`` is used).  The folder is **only read**;
nothing in it is created, renamed or modified, and the test asserts that at the
end.
"""

from __future__ import annotations

import hashlib
import os
import unittest

import numpy as np

from qcr import cube as qcube
from qcr import discovery, elements, geometry
from qcr import fukui as qfukui
from qcr import isosurface as qiso
from qcr import multiwfn_out as mw
from qcr import orca_out
from qcr import spectra as qspectra

PROJECT = os.environ.get("QCR_TEST_PROJECT", "")
HAVE = bool(PROJECT) and os.path.isdir(PROJECT)


def _tree_signature(root: str):
    """(path, size, mtime) for every file -- used to prove read-only access."""
    out = []
    for dirpath, dirnames, filenames in os.walk(root):
        for f in sorted(filenames):
            p = os.path.join(dirpath, f)
            try:
                st = os.stat(p)
            except OSError:
                continue
            out.append((os.path.relpath(p, root), st.st_size, int(st.st_mtime)))
    return sorted(out)


@unittest.skipUnless(HAVE, "set QCR_TEST_PROJECT to a real ORCA folder")
class TestRealProject(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.before = _tree_signature(PROJECT)
        cls.project = discovery.scan(PROJECT)

    @classmethod
    def tearDownClass(cls):
        after = _tree_signature(PROJECT)
        assert cls.before == after, (
            "the scan modified the source folder -- this must never happen")

    def test_scan_finds_jobs(self):
        self.assertGreater(len(self.project.jobs), 0)
        self.assertIsNotNone(self.project.reference_job())

    def test_source_folder_untouched(self):
        self.assertEqual(self.before, _tree_signature(PROJECT))

    def test_molecule_recovered(self):
        mol = self.project.molecule()
        self.assertIsNotNone(mol)
        self.assertGreater(mol.natoms, 2)
        self.assertTrue(mol.formula())

    def test_reference_is_the_largest_species(self):
        """The reference must be the real molecule, not one of ORCA's
        single-atom Hirshfeld helper jobs."""
        ref = self.project.reference_job()
        biggest = max(j.n_atoms for j in self.project.job_list())
        self.assertEqual(ref.n_atoms, biggest)

    def test_capabilities_have_explanations(self):
        for cap in self.project.capability_list():
            if not cap.available:
                self.assertTrue(cap.missing,
                                "%s is unavailable but says nothing about why"
                                % cap.id)

    def test_orca_output_parses(self):
        ref = self.project.reference_job()
        o = ref.parse()
        if o is None:
            self.skipTest("reference job has no ORCA output")
        self.assertTrue(o.version)
        self.assertIsNotNone(o.charge)
        self.assertIsNotNone(o.n_electrons)
        if o.orbitals:
            h, l = o.homo_index(), o.lumo_index()
            self.assertIsNotNone(h)
            self.assertEqual(l, h + 1)
            self.assertGreater(o.orbital(l).energy_ev, o.orbital(h).energy_ev)

    def test_homo_consistent_with_electron_count(self):
        """With an ECP, HOMO = NEL/2 - 1 for a closed shell.  This is the check
        that catches the classic 'wrong orbital plotted' error."""
        o = self.project.reference_job().parse()
        if o is None or o.unrestricted or not o.orbitals:
            self.skipTest("needs a closed-shell reference with orbital energies")
        self.assertEqual(o.homo_index(), o.n_electrons // 2 - 1)

    def test_charges_sum_to_total_charge(self):
        o = self.project.reference_job().parse()
        if o is None or not o.charges:
            self.skipTest("no charges in this project")
        for scheme, q in o.charges.items():
            self.assertAlmostEqual(float(q.sum()), float(o.charge), places=2,
                                   msg="%s charges do not sum to the total" % scheme)

    def test_cubes_readable_and_consistent(self):
        cubes = self.project.all_cubes()
        if not cubes:
            self.skipTest("no cube files")
        mol = self.project.molecule()
        for entry in cubes[:6]:
            header = qcube.read_cube_header(entry.path)
            self.assertGreater(header["npoints"], 0)
            if mol is not None and header["natoms"] == mol.natoms:
                cf = qcube.read_cube(entry.path)
                d = np.linalg.norm(cf.coords - mol.coords, axis=1)
                self.assertLess(float(d.max()), 0.05,
                                "cube geometry disagrees with the output geometry")

    def test_isosurface_from_real_cube(self):
        orb = [e for e in self.project.all_cubes()
               if "homo" in e.name.lower() or "lumo" in e.name.lower()]
        if not orb:
            self.skipTest("no orbital cube")
        cf = qcube.read_cube(orb[0].path)
        iso = 0.03
        pos = qiso.extract_isosurface(cf.grid, iso)
        neg = qiso.extract_isosurface(cf.grid, iso, negative=True)
        self.assertFalse(pos.is_empty())
        self.assertFalse(neg.is_empty())
        for m, sign in ((pos, +1.0), (neg, -1.0)):
            self.assertEqual(m.check_watertight()["nonmanifold"], 0)
            self.assertGreater(m.signed_volume(), 0.0)
            vals = cf.grid.interpolate(m.vertices, mode="nearest")
            np.testing.assert_allclose(vals, sign * iso, atol=1e-3)

    def test_density_cube_is_non_negative(self):
        dens = [e for e in self.project.all_cubes()
                if "density" in e.name.lower()]
        if not dens:
            self.skipTest("no density cube")
        cf = qcube.read_cube(dens[0].path)
        self.assertGreaterEqual(float(cf.grid.data.min()), -1e-6)

    def test_esp_and_density_share_a_lattice(self):
        from qcr import grids as qgrids
        dens = [e for e in self.project.all_cubes() if "density" in e.name.lower()]
        esp = [e for e in self.project.all_cubes() if "esp" in e.name.lower()]
        if not dens or not esp:
            self.skipTest("no density/ESP pair")
        a = qcube.read_cube(dens[0].path)
        b = qcube.read_cube(esp[0].path)
        comp = qgrids.check_grids(a.grid, b.grid)
        self.assertTrue(comp.ok)

    def test_qtaim_topology(self):
        path = self.project.multiwfn.get("cpprop")
        if not path:
            self.skipTest("no CPprop.txt")
        coll = mw.parse_cpprop(path)
        mol = self.project.molecule()
        self.assertGreater(len(coll.points), 0)
        n_ncp = coll.counts()[mw.CP_NUCLEAR]
        self.assertEqual(n_ncp, mol.natoms,
                         "one nuclear critical point per atom is expected")
        assigned = coll.assign_bcp_atoms(mol.numbers, mol.coords)
        self.assertEqual(assigned, coll.counts()[mw.CP_BOND])
        for cp in coll.by_type(mw.CP_BOND):
            self.assertIsNotNone(cp.rho)
            self.assertGreater(cp.rho, 0.0)

    def test_bcp_positions_lie_between_their_atoms(self):
        path = self.project.multiwfn.get("cpprop")
        if not path:
            self.skipTest("no CPprop.txt")
        coll = mw.parse_cpprop(path)
        mol = self.project.molecule()
        coll.assign_bcp_atoms(mol.numbers, mol.coords)
        bad = 0
        for cp in coll.by_type(mw.CP_BOND):
            a, b = mol.coords[cp.atoms[0]], mol.coords[cp.atoms[1]]
            ab = np.linalg.norm(a - b)
            if np.linalg.norm(cp.position - a) + np.linalg.norm(cp.position - b) \
                    > ab * 1.25:
                bad += 1
        self.assertLess(bad, max(1, len(coll.by_type(mw.CP_BOND)) // 10))

    def test_condensed_fukui_identity(self):
        path = self.project.multiwfn.get("cdft")
        if not path:
            self.skipTest("no CDFT.txt")
        res = mw.parse_cdft(path)
        self.assertTrue(res.has_fukui())
        fp, fm, dd = res.get("f_plus"), res.get("f_minus"), res.get("dual_descriptor")
        # Multiwfn prints four decimals, so the identity holds to rounding.
        np.testing.assert_allclose(fp - fm, dd, atol=2e-4)

    def test_fukui_from_charges_matches_multiwfn(self):
        """Recomputing condensed Fukui from the three ORCA charge tables must
        reproduce Multiwfn's CDFT.txt to within the partitioning difference."""
        path = self.project.multiwfn.get("cdft")
        n = self.project.by_role(discovery.ROLE_REFERENCE)
        p = self.project.by_role(discovery.ROLE_PLUS)
        m = self.project.by_role(discovery.ROLE_MINUS)
        if not (path and n and p and m):
            self.skipTest("needs CDFT.txt and all three species")
        outs = [j.parse() for j in (n[0], p[0], m[0])]
        if any(o is None or "hirshfeld" not in o.charges for o in outs):
            self.skipTest("Hirshfeld charges not present in all three outputs")
        cond = qfukui.condensed_from_charges(
            outs[0].charges["hirshfeld"], outs[1].charges["hirshfeld"],
            outs[2].charges["hirshfeld"])
        res = mw.parse_cdft(path)
        got, ref = cond[qfukui.F_PLUS], res.get("f_plus")
        self.assertEqual(got.shape, ref.shape)
        # ORCA's and Multiwfn's Hirshfeld implementations differ slightly.
        self.assertLess(float(np.abs(got - ref).mean()), 0.05)
        self.assertGreater(float(np.corrcoef(got, ref)[0, 1]), 0.95)

    def test_fukui_validation_accepts_the_real_triple(self):
        n = self.project.by_role(discovery.ROLE_REFERENCE)
        p = self.project.by_role(discovery.ROLE_PLUS)
        m = self.project.by_role(discovery.ROLE_MINUS)
        if not (n and p and m):
            self.skipTest("no N/N+1/N-1 triple")
        v = qfukui.validate(n_out=n[0].parse(), np1_out=p[0].parse(),
                            nm1_out=m[0].parse())
        self.assertTrue(v.ok, v.report())

    def test_tddft_spectrum(self):
        td = self.project.tddft_jobs()
        if not td:
            self.skipTest("no TD-DFT job")
        o = td[0].output
        trans = qspectra.transitions_from_orca(o.excited_states)
        self.assertEqual(len(trans), len(o.excited_states))
        self.assertTrue(all(t.energy_cm > 0 for t in trans))
        self.assertTrue(all(t.fosc >= 0 for t in trans))
        s = qspectra.build_spectrum(trans, axis=qspectra.AXIS_NM, fwhm=3000.0)
        self.assertGreater(s.y.max(), 0.0)
        lam = s.lambda_max()
        self.assertTrue(100.0 < lam < 2000.0)

    def test_bond_perception_on_a_real_complex(self):
        mol = self.project.molecule()
        o = self.project.reference_job().parse()
        if o is None or not o.mayer_bond_orders:
            self.skipTest("no Mayer bond orders")
        mol.properties["mayer_bond_orders"] = o.mayer_bond_orders
        bonds = geometry.perceive_bonds(mol, mayer=o.mayer_bond_orders)
        self.assertGreater(len(bonds), 0)
        # No hydrogen may carry more than one bond.
        for i, z in enumerate(mol.numbers):
            if int(z) != 1:
                continue
            n = sum(1 for b in bonds if i in (b.i, b.j))
            self.assertLessEqual(n, 1, "H%d has %d bonds" % (i + 1, n))
        # Metal centres must have a chemically plausible coordination number.
        for i in mol.metal_indices():
            n = sum(1 for b in bonds if i in (b.i, b.j))
            self.assertLessEqual(n, 8)
            self.assertGreaterEqual(n, 1)

    def test_nci_cubes_pair_up(self):
        from qcr import nci as qnci
        rdg = [e for e in self.project.all_cubes() if "rdg" in e.name.lower()]
        sgn = [e for e in self.project.all_cubes()
               if "sign" in e.name.lower() or "lambda" in e.name.lower()]
        if not rdg or not sgn:
            self.skipTest("no NCI cube pair")
        a = qcube.read_cube(rdg[0].path)
        b = qcube.read_cube(sgn[0].path)
        self.assertEqual(qnci.role_from_statistics(a.grid), "rdg")
        self.assertEqual(qnci.role_from_statistics(b.grid), "signed_density")
        data, prov = qnci.prepare(a.grid, b.grid)
        self.assertTrue(prov["grid_check"]["identical_lattice"])


if __name__ == "__main__":
    unittest.main()
