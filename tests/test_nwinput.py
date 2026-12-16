import unittest

from nwinput import (Basis, BasisError, Job, JobError, MachineConfig, Method, MethodError,
                     UnknownGeometry, available, get_geometry, water_chain)
from nwinput.geometry import Geometry, aliases


def job(cluster="w2", method="b3lyp", basis="cc-pvdz", task="energy", **cfg):
    return Job(get_geometry(cluster), Method.parse(method), Basis.parse(basis), task,
               MachineConfig(**cfg), label=cluster)


class GeometryTests(unittest.TestCase):
    def test_every_stored_geometry_loads(self):
        for name in available():
            g = get_geometry(name)
            self.assertGreater(len(g), 0, name)
            self.assertEqual(g.name, name)

    def test_water_clusters_are_stoichiometric(self):
        for name in available():
            if name.startswith("w"):
                g = get_geometry(name)
                n = len(g) // 3
                self.assertEqual(g.formula, f"H{2 * n}O{n if n > 1 else ''}", name)

    def test_aliases_resolve(self):
        self.assertEqual(get_geometry("w6").name, "w6cage")
        self.assertEqual(get_geometry("w20").name, "w20dode")
        self.assertEqual(set(aliases().values()) <= set(available()), True)

    def test_water_chain(self):
        g = water_chain(5)
        self.assertEqual((len(g), g.formula), (15, "H10O5"))
        ys = sorted({round(a.y, 6) for a in g})
        self.assertEqual(ys, [0.0, 2.0, 4.0, 6.0, 8.0])
        self.assertEqual(get_geometry("w22").formula, "H44O22")
        # one geometry block, not one per molecule
        self.assertEqual(job("w22").render().count("geometry units"), 1)
        self.assertIn("noautoz", job("w22").render())  # AUTOZ fails on the stacked planar waters
        self.assertNotIn("noautoz", job("w2").render())

    def test_unknown(self):
        with self.assertRaises(UnknownGeometry):
            get_geometry("benzene")
        with self.assertRaises(UnknownGeometry):
            get_geometry("w0")

    def test_xyz_roundtrip(self):
        g = get_geometry("w3")
        g2 = Geometry.from_xyz(g.to_xyz())
        for a, b in zip(g, g2):
            self.assertEqual(a.symbol, b.symbol)
            for p, q in zip(a.xyz, b.xyz):
                self.assertAlmostEqual(p, q, places=9)

    def test_bad_xyz(self):
        with self.assertRaises(ValueError):
            Geometry.from_xyz("2\ncomment\nO 0 0 0\n")

    def test_symmetry_rendering(self):
        self.assertIn("symmetry c1", get_geometry("w2").to_nwchem(nosymmetry=True))
        self.assertNotIn("symmetry", get_geometry("w2").to_nwchem())
        self.assertIn("symmetry d2h", get_geometry("c60d2h").to_nwchem())
        with self.assertRaises(ValueError):
            get_geometry("c60d2h").to_nwchem(nosymmetry=True)
        self.assertIn("autosym", get_geometry("c180").to_nwchem())
        self.assertIn("units angstrom", get_geometry("c240").to_nwchem())  # was misspelled


class FullereneTests(unittest.TestCase):
    SIZES = [20, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 46, 48, 50, 52, 54, 56, 58, 60,
             70, 72, 76, 78, 80, 84]

    def test_cage_topology(self):
        import math
        for n in self.SIZES:
            g = get_geometry(f"c{n}hs")
            self.assertEqual((len(g), g.formula, bool(g.point_group)), (n, f"C{n}", True), n)
            degree = [0] * n
            bonds = 0
            for i, a in enumerate(g.atoms):
                for j in range(i + 1, n):
                    if math.dist(a.xyz, g.atoms[j].xyz) < 1.75:
                        bonds += 1
                        degree[i] += 1
                        degree[j] += 1
            self.assertEqual(bonds, 3 * n // 2, n)  # trivalent cage
            self.assertEqual(set(degree), {3}, n)

    def test_autoz_disabled(self):
        # AUTOZ fails ("#indep variables incorrect") on these cages.
        for n in self.SIZES:
            self.assertIn("noautoz", get_geometry(f"c{n}hs").to_nwchem(), n)

    def test_aliases_do_not_shadow_existing_geometries(self):
        self.assertEqual(get_geometry("c34").name, "c34hs")
        self.assertEqual(get_geometry("c60").name, "c60")  # older C60 untouched
        self.assertEqual(get_geometry("c84").name, "c84hs")


class BasisTests(unittest.TestCase):
    def test_families(self):
        self.assertEqual(Basis.parse("6-311ppGss").library, "6-311++G**")
        self.assertEqual(Basis.parse("atz").library, "aug-cc-pvtz")
        self.assertEqual(Basis.parse("datz").library, "d-aug-cc-pvtz")
        self.assertIn("cartesian", Basis.parse("6-31G").render())
        self.assertIn("spherical", Basis.parse("cc-pvdz").render())

    def test_ri(self):
        self.assertIn("* library aug-cc-pvdz-ri_diffuse", Basis.parse("aug-cc-pvdz").render(ri=True))
        self.assertIn("* library cc-pvtz-ri", Basis.parse("cc-pvtz").render(ri=True))
        with self.assertRaises(BasisError):
            Basis.parse("6-31G").render(ri=True)

    def test_unrecognized(self):
        with self.assertRaises(BasisError):
            Basis.parse("def2-svp")

    def test_roos(self):
        t = Basis.parse("roos-adz").render()
        self.assertIn("Roos Augmented Double Zeta", t)
        self.assertEqual(t.lower().count('basis "ao basis"'), 1)  # no nested basis block


class MethodTests(unittest.TestCase):
    def test_families(self):
        fam = {m: Method.parse(m).family for m in
               ["b3lyp", "d-hfx", "d-scf", "sd-scf", "d-mp2", "ri-mp2", "rccsd(t)", "rccsd-t", "ccsd(t)", "ccsd-t", "cisd"]}
        self.assertEqual(fam, {"b3lyp": "dft", "d-hfx": "dft", "d-scf": "scf", "sd-scf": "scf",
                               "d-mp2": "mp2", "ri-mp2": "mp2", "rccsd(t)": "rccsd", "rccsd-t": "rccsd",
                               "ccsd(t)": "tce", "ccsd-t": "tce", "cisd": "tce"})

    def test_names(self):
        self.assertEqual(Method.parse("rccsd(t)").file_label, "rccsd-t")
        self.assertEqual(Method.parse("rccsd-t").nwchem_name, "ccsd(t)")

    def test_bad_mp2(self):
        with self.assertRaises(MethodError):
            Method.parse("mp2")


class JobTests(unittest.TestCase):
    def test_filename_uses_user_label(self):
        self.assertEqual(job("w6", "rccsd(t)", "6-31G").filename, "w6_rccsd-t_6-31G_energy.nw")

    def test_dft_flow(self):
        t = job().render()
        self.assertLess(t.index("task scf energy ignore"), t.index("task dft energy"))
        self.assertIn("vectors input w2_scf_cc-pvdz.movecs", t)

    def test_task_normalization(self):
        t = job(task="opt").render()
        self.assertIn("task dft optimize", t)
        self.assertIn("driver\n", t)
        t = job(task="frequency").render()
        self.assertIn("task dft optimize\ntask dft freq", t)

    def test_freq_rejected_for_correlated(self):
        for m in ("sd-mp2", "ccsd(t)", "rccsd(t)"):
            with self.assertRaises(JobError):
                job(method=m, task="freq")

    def test_ri_needs_dunning(self):
        with self.assertRaises(BasisError):
            job(method="ri-mp2", basis="6-31G")
        self.assertIn("task rimp2 energy", job(method="ri-mp2").render())

    def test_gpubench_vs_not(self):
        self.assertEqual(job(method="rccsd(t)").render().count("task ccsd(t) energy"), 2)
        t = job(method="rccsd(t)", gpubench=False).render()
        self.assertEqual(t.count("task ccsd(t) energy"), 1)
        self.assertIn("use_trpdrv_openacc T", t)

    def test_tce_tilesize(self):
        self.assertIn("tilesize 16", job(method="ccsd(t)").render())
        self.assertIn("tilesize 32", job(method="ccsd").render())

    def test_simint_and_config(self):
        self.assertIn("set int:cando_sp F", job(simint=True).render())
        self.assertIn("memory stack 1500 mb", job(stack_mem=1500).render())

    def test_nosymmetry_with_d2h_rejected(self):
        with self.assertRaises(JobError):
            job("c60d2h", nosymmetry=True)

    def test_direct_mp2_uses_direct_scf(self):
        self.assertIn("  direct\n", job(method="d-mp2").render().split("mp2\n")[0])
        self.assertIn("semidirect", job(method="sd-mp2").render())

    def test_d_hfx_is_hfx(self):
        j = job(method="d-hfx")
        self.assertIn("xc HFexch", j.render())
        self.assertFalse(j.warnings)

    def test_unrecognized_functional_warns(self):
        self.assertTrue(job(method="m06-2x").warnings)
        self.assertFalse(job(method="pbe0").warnings)


class ConfigTests(unittest.TestCase):
    def test_overrides(self):
        c = MachineConfig().with_overrides(["stack_mem=100", "gpubench=false", "scratch_dir=/scratch"])
        self.assertEqual((c.stack_mem, c.gpubench, c.scratch_dir), (100, False, "/scratch"))

    def test_unknown_key(self):
        with self.assertRaises(ValueError):
            MachineConfig().with_overrides(["stack=1"])


if __name__ == "__main__":
    unittest.main()
