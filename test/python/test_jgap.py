import os
import sys
import tempfile
import numpy as np
import unittest

# Ensure python path has the jgap module
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../../python")))

import jgap
from jgap.ase import JGAPCalculator


class TestJGAP(unittest.TestCase):

    def test_species(self):
        s_fe = jgap.Species("Fe")
        self.assertEqual(s_fe.symbol, "Fe")
        self.assertEqual(s_fe.atomic_number, 26)
        self.assertAlmostEqual(s_fe.mass, 55.845, places=2)
        self.assertEqual(repr(s_fe), "<Species 'Fe'>")
        self.assertEqual(str(s_fe), "Fe")

        s_fe_num = jgap.Species.from_atomic_number(26)
        self.assertEqual(s_fe_num, s_fe)

    def test_vector3(self):
        v1 = jgap.Vector3(1.0, 2.0, 3.0)
        v2 = jgap.Vector3(4.0, 5.0, 6.0)

        self.assertEqual(v1.x, 1.0)
        self.assertEqual(v1.y, 2.0)
        self.assertEqual(v1.z, 3.0)

        v_sum = v1 + v2
        self.assertEqual(v_sum.x, 5.0)
        self.assertEqual(v_sum.y, 7.0)
        self.assertEqual(v_sum.z, 9.0)

        v_scaled = v1 * 2.0
        self.assertEqual(v_scaled.x, 2.0)
        self.assertEqual(v_scaled.y, 4.0)
        self.assertEqual(v_scaled.z, 6.0)

        np_arr = v1.to_numpy()
        np.testing.assert_allclose(np_arr, [1.0, 2.0, 3.0])

        v_from_np = jgap.Vector3.from_numpy(np.array([7.0, 8.0, 9.0]))
        self.assertEqual(v_from_np.x, 7.0)
        self.assertEqual(v_from_np.y, 8.0)
        self.assertEqual(v_from_np.z, 9.0)

    def test_lattice(self):
        v1 = jgap.Vector3(5.0, 0.0, 0.0)
        v2 = jgap.Vector3(0.0, 5.0, 0.0)
        v3 = jgap.Vector3(0.0, 0.5, 5.0)

        lat = jgap.Lattice(v1, v2, v3)
        self.assertAlmostEqual(lat.volume(), 125.0, places=5)

        mat = lat.to_numpy()
        self.assertEqual(mat.shape, (3, 3))
        np.testing.assert_allclose(mat[0], [5.0, 0.0, 0.0])

        lat2 = jgap.Lattice(mat)
        self.assertAlmostEqual(lat2.volume(), 125.0, places=5)

    def test_virials(self):
        v = jgap.Virials(1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
        self.assertEqual(v.xx, 1.0)
        self.assertEqual(v.xy, 2.0)
        self.assertEqual(v.xz, 3.0)
        self.assertEqual(v.yy, 4.0)
        self.assertEqual(v.yz, 5.0)
        self.assertEqual(v.zz, 6.0)

        voigt = v.to_voigt()
        np.testing.assert_allclose(voigt, [1.0, 4.0, 6.0, 5.0, 3.0, 2.0])

        mat = v.to_matrix()
        self.assertEqual(mat.shape, (3, 3))
        self.assertEqual(mat[0, 1], 2.0)
        self.assertEqual(mat[1, 0], 2.0)
        self.assertEqual(mat[0, 2], 3.0)
        self.assertEqual(mat[2, 0], 3.0)
        self.assertEqual(mat[1, 2], 5.0)
        self.assertEqual(mat[2, 1], 5.0)

        v2 = jgap.Virials(voigt)
        np.testing.assert_allclose(v2.to_voigt(), voigt)

    def test_atoms_properties_and_ase_interop(self):
        pos = np.array([[0.0, 0.0, 0.0], [1.4, 1.4, 1.4]])
        symbols = ["Fe", "Ni"]
        lat = jgap.Lattice(np.eye(3) * 10.0)
        pbc = [True, True, True]

        atoms = jgap.Atoms(positions=pos, symbols=symbols, lattice=lat, pbc=pbc)
        self.assertEqual(len(atoms), 2)
        self.assertEqual(atoms.n_atoms(), 2)
        self.assertEqual(atoms.symbols, ["Fe", "Ni"])
        np.testing.assert_allclose(atoms.positions, pos)
        self.assertEqual(list(atoms.pbc), [True, True, True])

        # Modification via properties
        new_pos = np.array([[0.1, 0.1, 0.1], [1.5, 1.5, 1.5]])
        atoms.positions = new_pos
        np.testing.assert_allclose(atoms.positions, new_pos)

        # Optional properties
        atoms.energy = -15.5
        self.assertEqual(atoms.energy, -15.5)
        forces = np.array([[0.1, 0.2, 0.3], [-0.1, -0.2, -0.3]])
        atoms.forces = forces
        np.testing.assert_allclose(atoms.forces, forces)

        # ASE round-trip
        ase_atoms = atoms.to_ase()
        self.assertEqual(len(ase_atoms), 2)
        self.assertEqual(ase_atoms.get_chemical_symbols(), ["Fe", "Ni"])
        np.testing.assert_allclose(ase_atoms.get_positions(), new_pos)
        np.testing.assert_allclose(ase_atoms.cell.array, np.eye(3) * 10.0)
        self.assertEqual(list(ase_atoms.pbc), [True, True, True])

        # Convert back from ASE
        atoms_from_ase = jgap.Atoms.from_ase(ase_atoms)
        self.assertEqual(len(atoms_from_ase), 2)
        self.assertEqual(atoms_from_ase.symbols, ["Fe", "Ni"])
        np.testing.assert_allclose(atoms_from_ase.positions, new_pos)

    def test_regularization_rules(self):
        defaults = jgap.PerConfigTypeSigmas(0.001, 0.05, 0.1, 0.02)
        rules = jgap.PerConfigTypeRegularizationRules(
            default_sigmas=defaults,
            exact_config_type_sigmas={
                "liquid": jgap.PerConfigTypeSigmas(0.01, 0.2, 0.5, 0.1)
            },
            config_type_contains_sigmas={
                "melt": jgap.PerConfigTypeSigmas(0.02, 0.3, 0.6, 0.15),
                "melt_high_temp": jgap.PerConfigTypeSigmas(0.05, 0.4, 0.8, 0.2),
            }
        )

        pos = np.array([[0.0, 0.0, 0.0], [1.4, 1.4, 1.4]])
        atoms1 = jgap.Atoms(positions=pos, symbols=["Fe", "Fe"])
        atoms1.config_type = "bulk" # fallback to default

        atoms2 = jgap.Atoms(positions=pos, symbols=["Fe", "Fe"])
        atoms2.config_type = "liquid" # exact match

        atoms3 = jgap.Atoms(positions=pos, symbols=["Fe", "Fe"])
        atoms3.config_type = "fast_melt_traj" # contains "melt"

        atoms4 = jgap.Atoms(positions=pos, symbols=["Fe", "Fe"])
        atoms4.config_type = "fast_melt_high_temp_traj" # contains "melt" and "melt_high_temp" -> longest match

        sigmas1 = rules.determine(atoms1)
        sigmas2 = rules.determine(atoms2)
        sigmas3 = rules.determine(atoms3)
        sigmas4 = rules.determine(atoms4)

        sqrt2 = np.sqrt(2.0)
        self.assertAlmostEqual(sigmas1.energy, 0.001 * sqrt2)
        self.assertAlmostEqual(sigmas2.energy, 0.01 * sqrt2)
        self.assertAlmostEqual(sigmas3.energy, 0.02 * sqrt2)
        self.assertAlmostEqual(sigmas4.energy, 0.05 * sqrt2)

        all_sigmas = rules.determine_for_all([atoms1, atoms2, atoms3, atoms4])
        self.assertEqual(len(all_sigmas), 4)
        self.assertAlmostEqual(all_sigmas[0].energy, sigmas1.energy)
        self.assertAlmostEqual(all_sigmas[1].energy, sigmas2.energy)
        self.assertAlmostEqual(all_sigmas[2].energy, sigmas3.energy)
        self.assertAlmostEqual(all_sigmas[3].energy, sigmas4.energy)

    def test_read_xyz(self):
        xyz_path = os.path.abspath(
            os.path.join(os.path.dirname(__file__), "../resources/structure-databases/feni-test.xyz")
        )
        if os.path.exists(xyz_path):
            frames = jgap.read_atoms(xyz_path)
            self.assertGreater(len(frames), 0)
            first_frame = frames[0]
            self.assertGreater(len(first_frame), 0)
            self.assertEqual(first_frame.positions.ndim, 2)
            self.assertEqual(first_frame.positions.shape[1], 3)

    def test_standard_gap_fit_and_tabulate(self):
        xyz_path = os.path.abspath(
            os.path.join(os.path.dirname(__file__), "../resources/structure-databases/feni-test.xyz")
        )
        if not os.path.exists(xyz_path):
            return

        frames = jgap.read_atoms(xyz_path)
        training_frames = frames[:3]

        params = jgap.StandardGapParams(
            seed=42,
            cutoff2=3.5,
            n_sparse2=5,
            eam_pair_function=jgap.EamPairFunctionType.FSGen3,
            eam_n_sparse=5,
            eam_min_density=0.05,
            cutoff3=3.0,
            n_sparse3=20,
        )

        rules = jgap.SimpleRegularizationRules()
        sigmas = rules.determine_for_all(training_frames)

        with tempfile.TemporaryDirectory() as tmpdir:
            pot_file = os.path.join(tmpdir, "model.jgap.h5")

            # 1. Fit potential and save directly to file
            jgap.standard_gap_fit(pot_file, training_frames, sigmas, params)
            self.assertTrue(os.path.exists(pot_file))

            # 2. Load potential & evaluate
            loaded_pot = jgap.load_potential(pot_file)
            test_frame = training_frames[0]
            res = loaded_pot.calculate_energy(test_frame)
            self.assertIsInstance(res.energy, float)
            self.assertEqual(res.forces.shape, (len(test_frame), 3))

            # 3. Tabulate
            tab_prefix = os.path.join(tmpdir, "model_tab")
            tab_params = jgap.StandardTabulationParams(
                r_min_3b=1.0,
                max_eam_density=8.0,
                n_grid_2b=500,
                n_grid_3b=[20, 20, 20],
            )
            jgap.standard_tabulation(pot_file, tab_prefix, tab_params)
            self.assertTrue(os.path.exists(f"{tab_prefix}.tabgap.h5"))

            # 4. Load TabGap & Use with ASE Calculator
            loaded_tabgap = jgap.load_potential(f"{tab_prefix}.tabgap.h5")
            ase_atoms = test_frame.to_ase()
            ase_atoms.calc = JGAPCalculator(loaded_tabgap)
            e = ase_atoms.get_potential_energy()
            f = ase_atoms.get_forces()
            s = ase_atoms.get_stress()
            self.assertIsInstance(e, float)
            self.assertEqual(f.shape, (len(test_frame), 3))
            self.assertEqual(len(s), 6)

    def test_approx_ram_limit_gb(self):
        xyz_path = os.path.abspath(
            os.path.join(os.path.dirname(__file__), "../resources/structure-databases/feni-test.xyz")
        )
        if not os.path.exists(xyz_path):
            return

        frames = jgap.read_atoms(xyz_path)[:3]
        rules = jgap.SimpleRegularizationRules()
        sigmas = rules.determine_for_all(frames)

        with tempfile.TemporaryDirectory() as tmpdir:
            # Valid RAM limit -> runs ElementIncrementalQRGapFit with bounded chunk size
            params_valid = jgap.StandardGapParams(
                seed=42,
                n_sparse2=10,
                n_sparse3=50,
                approx_ram_limit_gb=1.0,
            )
            pot_file_valid = os.path.join(tmpdir, "valid_ram.jgap.h5")
            jgap.standard_gap_fit(pot_file_valid, frames, sigmas, params_valid)
            self.assertTrue(os.path.exists(pot_file_valid))

    def test_scaled_regularization_rules(self):
        base_rules = jgap.SimpleRegularizationRules(0.002, 0.05, 0.1, 0.02)
        scaled_rules = jgap.ScaledRegularizationRules(base_rules, force_scale=0.5, min_scale=1.0)
        self.assertAlmostEqual(scaled_rules.force_scale, 0.5)
        self.assertAlmostEqual(scaled_rules.min_scale, 1.0)
        self.assertIn("ScaledRegularizationRules", repr(scaled_rules))

    def test_species_sorted_types(self):
        s2 = jgap.Species2Sorted(jgap.Species("Fe"), jgap.Species("Ni"))
        self.assertEqual(s2.to_string(), "Fe,Ni")
        self.assertEqual(len(s2.nodes), 2)
        s2_parsed = jgap.Species2Sorted("Ni,Fe")
        self.assertEqual(s2, s2_parsed)

        s3 = jgap.Species3AtomicSorted(jgap.Species("Fe"), jgap.Species("Ni"), jgap.Species("Fe"))
        self.assertEqual(s3.root.symbol, "Fe")
        self.assertEqual(s3.to_string(), "Fe|Fe,Ni")
        s3_parsed = jgap.Species3AtomicSorted("Fe|Ni,Fe")
        self.assertEqual(s3, s3_parsed)

    def test_split_standard_gap_params(self):
        # Default construction
        params = jgap.StandardGapParams()
        self.assertIsNotNone(params.default_2b)
        self.assertIsNotNone(params.default_eam)
        self.assertIsNotNone(params.default_3b)
        self.assertEqual(params.default_3b.transformation_type, jgap.ThreeBodyTransformationType.Angle3b)
        self.assertEqual(len(params.species_2b), 0)
        self.assertEqual(len(params.species_eam), 0)
        self.assertEqual(len(params.species_3b), 0)

        # Erasing default 2b
        params.default_2b = None
        self.assertIsNone(params.default_2b)

        # Setting 3b transformation to Distances
        params.default_3b.transformation_type = jgap.ThreeBodyTransformationType.Distances
        self.assertEqual(params.default_3b.transformation_type, jgap.ThreeBodyTransformationType.Distances)

        # Species-specific params construction
        p2 = jgap.StandardGap2bParams(species=("Fe", "Ni"), cutoff=4.2, n_sparse=15)
        self.assertIsNotNone(p2.species)
        self.assertEqual(p2.cutoff, 4.2)
        self.assertEqual(p2.n_sparse, 15)

        peam = jgap.StandardGapEamParams(species="Fe", eam_mode=jgap.EamMode.FSsym, cutoff=4.0)
        self.assertEqual(peam.species.symbol, "Fe")
        self.assertEqual(peam.eam_mode, jgap.EamMode.FSsym)

        p3 = jgap.StandardGap3bParams(
            species=("Fe", "Fe", "Ni"),
            transformation_type=jgap.ThreeBodyTransformationType.Distances,
            cutoff=3.5,
            n_sparse=50,
        )
        self.assertEqual(p3.transformation_type, jgap.ThreeBodyTransformationType.Distances)
        self.assertEqual(p3.species.to_string(), "Fe|Fe,Ni")

        # Assign lists and methods
        params.species_2b = [p2]
        self.assertEqual(len(params.species_2b), 1)
        params.add_species_eam(peam)
        self.assertEqual(len(params.species_eam), 1)
        params.add_species_3b(p3)
        self.assertEqual(len(params.species_3b), 1)

    def test_standard_gap_fit_with_distances_3b_and_species_override(self):
        xyz_path = os.path.abspath(
            os.path.join(os.path.dirname(__file__), "../resources/structure-databases/feni-test.xyz")
        )
        if not os.path.exists(xyz_path):
            return

        frames = jgap.read_atoms(xyz_path)[:3]
        rules = jgap.SimpleRegularizationRules()
        sigmas = rules.determine_for_all(frames)

        params = jgap.StandardGapParams(seed=42)
        # Erase default 2b to test non-species erasure
        params.default_2b = None
        # Add species-specific 2b only for Fe-Fe
        params.add_species_2b(
            jgap.StandardGap2bParams(species=("Fe", "Fe"), cutoff=3.5, n_sparse=5)
        )
        # Configure default 3b to use Distances3bTransformation
        params.default_3b.transformation_type = jgap.ThreeBodyTransformationType.Distances
        params.default_3b.cutoff = 3.0
        params.default_3b.n_sparse = 20
        params.default_eam.n_sparse = 5

        with tempfile.TemporaryDirectory() as tmpdir:
            pot_file = os.path.join(tmpdir, "distances_3b.jgap.h5")
            jgap.standard_gap_fit(pot_file, frames, sigmas, params)
            self.assertTrue(os.path.exists(pot_file))

            pot = jgap.load_potential(pot_file)
            res = pot.calculate_energy(frames[0])
            self.assertIsInstance(res.energy, float)
            self.assertEqual(res.forces.shape, (len(frames[0]), 3))

    def test_soap_descriptor_and_manual_gap_potential(self):
        lat = jgap.Lattice(
            jgap.Vector3(4.5, 0.0, 0.0),
            jgap.Vector3(0.0, 4.5, 0.0),
            jgap.Vector3(0.0, 0.0, 4.5),
        )
        atoms = jgap.Atoms(
            positions=[jgap.Vector3(0.0, 0.0, 0.0), jgap.Vector3(2.2, 2.2, 2.2)],
            species=[jgap.Species("Fe"), jgap.Species("Ni")],
            lattice=lat,
            pbc=[True, True, True],
        )

        sp = jgap.SoapParams(
            cutoff=4.0,
            cutoff_transition_width=0.5,
            l_max=2,
            n_max=3,
            atom_sigma=0.5,
            radial_basis=jgap.SoapRadialBasis.GTO,
            central_species=["Fe"],
            neighbour_species=["Fe", "Ni"],
        )
        desc = jgap.SoapDescriptor(sp)
        self.assertEqual(desc.dim, 64)
        vals = desc.compute(atoms)
        self.assertEqual(vals.shape, (1, 64))
        self.assertAlmostEqual(float(np.sum(vals[0] ** 2)), 1.0, places=10)

        kernel = jgap.DotProductKernel(energy_scale=1.2, zeta=4.0)
        cur = jgap.CurSparsifier(seed=42, n_sparse_points=1)
        comp = jgap.DynamicGapComponent(desc, kernel, cur, [atoms], [0.5])
        self.assertEqual(comp.n_sparse_points, 1)

        pot = jgap.GapPotential()
        pot.add_component(comp)
        self.assertEqual(pot.n_components(), 1)
        res_before = pot.calculate_energy(atoms)

        with tempfile.TemporaryDirectory() as tmpdir:
            h5_path = os.path.join(tmpdir, "manual_soap.h5")
            pot.save(h5_path)
            loaded = jgap.load_potential(h5_path)
            res_after = loaded.calculate_energy(atoms)
            self.assertAlmostEqual(res_before.energy, res_after.energy, places=10)
            np.testing.assert_allclose(res_before.forces, res_after.forces, atol=1e-10)

    def test_standard_gap_fit_with_soap_and_ase_calculator(self):
        xyz_path = os.path.abspath(
            os.path.join(os.path.dirname(__file__), "../resources/structure-databases/feni-test.xyz")
        )
        if not os.path.exists(xyz_path):
            return

        frames = jgap.read_atoms(xyz_path)[:3]
        rules = jgap.SimpleRegularizationRules()
        sigmas = rules.determine_for_all(frames)

        # Default SOAP enabled alongside 2b/eam/3b
        params = jgap.StandardGapParams(seed=42)
        params.default_2b.n_sparse = 5
        params.default_eam.n_sparse = 5
        params.default_3b.n_sparse = 10
        params.default_soap = jgap.StandardGapSoapParams(
            cutoff=3.8,
            cutoff_width=0.5,
            n_max=3,
            l_max=2,
            atom_sigma=0.5,
            radial_basis=jgap.SoapRadialBasis.GTO,
            n_sparse=6,
            sparsifier_type=jgap.SoapSparsifierType.CUR,
            energy_scale=0.5,
            zeta=4.0,
        )
        self.assertIsNotNone(params.default_soap)

        # Species-specific override
        params.add_species_soap(
            jgap.StandardGapSoapParams(
                species="Ni",
                neighbour_species=["Fe", "Ni"],
                cutoff=3.8,
                n_max=3,
                l_max=2,
                n_sparse=4,
                sparsifier_type=jgap.SoapSparsifierType.FPS,
                energy_scale=0.4,
                zeta=2.0,
            )
        )
        self.assertEqual(len(params.species_soap), 1)

        with tempfile.TemporaryDirectory() as tmpdir:
            pot_file = os.path.join(tmpdir, "hybrid_soap.jgap.h5")
            jgap.standard_gap_fit(pot_file, frames, sigmas, params)
            self.assertTrue(os.path.exists(pot_file))

            # Evaluate with JGAPCalculator and verify finite-difference forces in ASE
            from ase.io import read as ase_read
            ase_atoms = ase_read(xyz_path, index=0)
            ase_atoms.calc = JGAPCalculator(pot_file)
            energy = ase_atoms.get_potential_energy()
            forces = ase_atoms.get_forces()
            stress = ase_atoms.get_stress()

            self.assertIsInstance(energy, float)
            self.assertEqual(forces.shape, (len(ase_atoms), 3))
            self.assertEqual(stress.shape, (6,))

            # Finite-difference check on atom 0
            eps = 1e-5
            num_f = np.zeros(3)
            orig_pos = ase_atoms.get_positions().copy()
            for axis in range(3):
                pos_p = orig_pos.copy()
                pos_p[0, axis] += eps
                ase_atoms.set_positions(pos_p)
                ep = ase_atoms.get_potential_energy()

                pos_m = orig_pos.copy()
                pos_m[0, axis] -= eps
                ase_atoms.set_positions(pos_m)
                em = ase_atoms.get_potential_energy()
                num_f[axis] = -(ep - em) / (2.0 * eps)

            np.testing.assert_allclose(forces[0], num_f, atol=1e-4)


if __name__ == "__main__":
    unittest.main()
