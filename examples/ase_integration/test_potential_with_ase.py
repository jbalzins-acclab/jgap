#!/usr/bin/env python3
"""
test_potential_with_ase.py

Evaluates a fitted potential using the Atomic Simulation Environment (ASE):
  1. Per-config-type validation errors (Energy RMSE/MAE in meV/atom, Force RMSE in meV/Å,
     and Virial RMSE in meV/atom) against reference values in [test_xyz] if provided.
     Evaluated in parallel across worker threads. Can be disabled via --no-config-errors.
  2. Bulk physical properties: optimal lattice constant (a0), elastic constants (C11, C12, C44),
     bulk modulus (B), relaxed vacancy formation energy (Evac_f), and surface energies for
     (100), (110), and (111) facets (in J/m^2, meV/Å^2, and meV/atom) for a given crystal.
     Elastic deformations, vacancy relaxation, and surface relaxations run concurrently in parallel.
     Lattice constant (-a / --lattice-constant) and crystal structure (-c / --crystal) are mandatory
     CLI options unless bulk evaluation is disabled via --no-bulk / --skip-bulk.

Usage:
    python test_potential_with_ase.py <potential_file> [test_xyz] -c <crystal> -a <lattice_constant> [-e <element>] [-j <workers>]
    python test_potential_with_ase.py <potential_file> [test_xyz] --no-bulk
"""

import os
import sys
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import ase.io
import ase.units as units
from ase.build import bulk, surface, fcc100, fcc110, fcc111, bcc100, bcc110, bcc111
from ase.optimize import BFGS
from ase.filters import FrechetCellFilter
from elastic import get_elastic_tensor, get_elementary_deformations
import jgap
from jgap import JGAPCalculator


def _eval_single_frame(frame, potential):
    """
    Evaluates energy, forces, and virials on a single frame using an independent calculator.
    """
    config_type = frame.info.get("config_type", "unspecified")

    # Extract reference values before assigning calc
    e_ref = frame.info.get("energy")
    if e_ref is None and frame.calc is not None:
        e_ref = frame.calc.results.get("energy")

    f_ref = frame.arrays.get("force")
    if f_ref is None:
        f_ref = frame.arrays.get("forces")
    if f_ref is None and frame.calc is not None:
        f_ref = frame.calc.results.get("forces")

    ref_v = frame.info.get("virial")
    if ref_v is None:
        ref_v = frame.info.get("virials")
    if ref_v is None:
        ref_v = frame.info.get("virial_fit")

    calc = JGAPCalculator(potential)
    frame.calc = calc
    e_pred = frame.get_potential_energy()
    f_pred = frame.get_forces()

    v_pred = None
    try:
        jgap_atoms = jgap.Atoms.from_ase(frame)
        res = calc.potential.calculate_energy(jgap_atoms)
        v_pred = res.virials
    except Exception:
        pass

    n_atoms = len(frame)
    e_diff = None
    if e_ref is not None:
        e_diff = (e_pred - e_ref) / n_atoms * 1e3  # meV / atom

    f_diff = None
    if f_ref is not None:
        f_diff = (f_pred - f_ref).flatten() * 1e3  # meV / Å

    v_diff = None
    if ref_v is not None and v_pred is not None:
        ref_v_arr = np.array(ref_v, dtype=float)
        if ref_v_arr.shape == (3, 3):
            ref_v_6 = np.array([
                ref_v_arr[0, 0], ref_v_arr[0, 1], ref_v_arr[0, 2],
                ref_v_arr[1, 1], ref_v_arr[1, 2], ref_v_arr[2, 2]
            ])
        elif ref_v_arr.size == 9:
            v_flat = ref_v_arr.flatten()
            ref_v_6 = np.array([
                v_flat[0], v_flat[1], v_flat[2],
                v_flat[4], v_flat[5], v_flat[8]
            ])
        elif ref_v_arr.size == 6:
            ref_v_6 = ref_v_arr.flatten()
        else:
            ref_v_6 = None

        if ref_v_6 is not None:
            pred_v_6 = np.array([v_pred.xx, v_pred.xy, v_pred.xz, v_pred.yy, v_pred.yz, v_pred.zz])
            v_diff = (pred_v_6 - ref_v_6) * 1e3 / n_atoms  # meV / atom

    return config_type, n_atoms, e_diff, f_diff, v_diff


def evaluate_per_config_type_errors(test_xyz: str, calc: JGAPCalculator, max_workers: int = None):
    """
    Computes and prints energy, force, and virial prediction errors grouped by config_type in parallel.
    """
    print(f"\nEvaluating per-config-type prediction errors on: {test_xyz}")
    frames = ase.io.read(test_xyz, ":")
    workers = max_workers or min(os.cpu_count() or 4, 8)
    print(f"Read {len(frames)} frames; evaluating concurrently using {workers} worker threads...")

    errors_by_type = defaultdict(
        lambda: {"e_diff_mev": [], "f_diff_mev": [], "v_diff_mev": [], "n_atoms": 0, "n_frames": 0}
    )

    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = pool.map(lambda f: _eval_single_frame(f, calc.potential), frames)
        for config_type, n_atoms, e_diff, f_diff, v_diff in results:
            errors_by_type[config_type]["n_frames"] += 1
            errors_by_type[config_type]["n_atoms"] += n_atoms

            if e_diff is not None:
                errors_by_type[config_type]["e_diff_mev"].append(e_diff)
            if f_diff is not None:
                errors_by_type[config_type]["f_diff_mev"].extend(f_diff)
            if v_diff is not None:
                errors_by_type[config_type]["v_diff_mev"].extend(v_diff)

    print("\n" + "=" * 115)
    print(
        f"{'Config Type':<24} {'Frames':>7} {'Atoms':>8} {'E RMSE (meV/at)':>16} {'E MAE (meV/at)':>16} {'F RMSE (meV/Å)':>16} {'V RMSE (meV/at)':>16}"
    )
    print("-" * 115)

    all_e_diff = []
    all_f_diff = []
    all_v_diff = []
    total_frames = 0
    total_atoms = 0

    for ctype, data in sorted(errors_by_type.items()):
        e_diffs = np.array(data["e_diff_mev"]) if data["e_diff_mev"] else np.array([])
        f_diffs = np.array(data["f_diff_mev"]) if data["f_diff_mev"] else np.array([])
        v_diffs = np.array(data["v_diff_mev"]) if data["v_diff_mev"] else np.array([])

        e_rmse_str = f"{np.sqrt(np.mean(e_diffs**2)):.3f}" if len(e_diffs) > 0 else "---"
        e_mae_str = f"{np.mean(np.abs(e_diffs)):.3f}" if len(e_diffs) > 0 else "---"
        f_rmse_str = f"{np.sqrt(np.mean(f_diffs**2)):.2f}" if len(f_diffs) > 0 else "---"
        v_rmse_str = f"{np.sqrt(np.mean(v_diffs**2)):.2f}" if len(v_diffs) > 0 else "---"

        if len(e_diffs) > 0:
            all_e_diff.extend(e_diffs)
        if len(f_diffs) > 0:
            all_f_diff.extend(f_diffs)
        if len(v_diffs) > 0:
            all_v_diff.extend(v_diffs)
        total_frames += data["n_frames"]
        total_atoms += data["n_atoms"]

        print(
            f"{ctype:<24} {data['n_frames']:>7d} {data['n_atoms']:>8d} {e_rmse_str:>16} {e_mae_str:>16} {f_rmse_str:>16} {v_rmse_str:>16}"
        )

    print("-" * 115)
    overall_e_rmse = f"{np.sqrt(np.mean(np.array(all_e_diff)**2)):.3f}" if all_e_diff else "---"
    overall_e_mae = f"{np.mean(np.abs(np.array(all_e_diff))):.3f}" if all_e_diff else "---"
    overall_f_rmse = f"{np.sqrt(np.mean(np.array(all_f_diff)**2)):.2f}" if all_f_diff else "---"
    overall_v_rmse = f"{np.sqrt(np.mean(np.array(all_v_diff)**2)):.2f}" if all_v_diff else "---"
    print(
        f"{'OVERALL':<24} {total_frames:>7d} {total_atoms:>8d} {overall_e_rmse:>16} {overall_e_mae:>16} {overall_f_rmse:>16} {overall_v_rmse:>16}"
    )
    print("=" * 115 + "\n")


def compute_surface_energy(
    calc: JGAPCalculator,
    element: str,
    crystal: str,
    a0: float,
    e_bulk: float,
    facet: str,
    layers: int = 8,
    vacuum: float = 10.0,
    max_steps: int = 100,
):
    """
    Computes unrelaxed and relaxed surface energy (in J/m^2, meV/Å^2, and meV/atom) for a given facet.
    """
    c_lower = crystal.lower()
    slab = None
    if c_lower == "fcc":
        builders = {"100": fcc100, "110": fcc110, "111": fcc111}
        if facet in builders:
            slab = builders[facet](element, size=(1, 1, layers), a=a0, vacuum=vacuum)
    elif c_lower == "bcc":
        builders = {"100": bcc100, "110": bcc110, "111": bcc111}
        if facet in builders:
            n_layers = layers * 2 if facet == "111" else layers
            slab = builders[facet](element, size=(1, 1, n_layers), a=a0, vacuum=vacuum)

    if slab is None:
        miller = tuple(int(digit) for digit in facet)
        bulk_cube = bulk(element, crystal, a=a0, cubic=True)
        slab = surface(bulk_cube, miller, layers=layers, vacuum=vacuum)

    slab.calc = calc
    N = len(slab)
    area = float(np.linalg.norm(np.cross(slab.cell[0], slab.cell[1])))

    # 1 eV / Å^2 = 16.02176634 J / m^2
    ev_per_ang2_to_j_per_m2 = 1.0 / (units.J / (units.m ** 2))

    # Unrelaxed surface energy
    E_unrelaxed = float(slab.get_potential_energy())
    gamma_unrelaxed = (E_unrelaxed - N * e_bulk) / (2.0 * area) * ev_per_ang2_to_j_per_m2

    # Relaxed surface energy (relax internal atomic positions with fixed slab cell)
    opt = BFGS(slab, logfile=None)
    opt.run(fmax=0.005, steps=max_steps)
    E_relaxed = float(slab.get_potential_energy())
    gamma_relaxed = (E_relaxed - N * e_bulk) / (2.0 * area) * ev_per_ang2_to_j_per_m2

    # Excess energies in meV/atom and meV/Å^2
    excess_mev_per_atom = (E_relaxed - N * e_bulk) / N * 1e3
    gamma_relaxed_mev_ang2 = (E_relaxed - N * e_bulk) / (2.0 * area) * 1e3

    return {
        "facet": facet,
        "area": area,
        "n_atoms": N,
        "steps": opt.nsteps,
        "gamma_unrelaxed": gamma_unrelaxed,
        "gamma_relaxed": gamma_relaxed,
        "gamma_relaxed_mev_ang2": gamma_relaxed_mev_ang2,
        "excess_mev_per_atom": excess_mev_per_atom,
    }


def compute_vacancy_formation(
    calc: JGAPCalculator,
    atoms: ase.Atoms,
    crystal: str,
    e_bulk: float,
    supercell_dim: tuple = None,
    max_steps: int = 100,
):
    """
    Computes unrelaxed and relaxed vacancy formation energy (in eV) on a supercell.
    """
    if supercell_dim is None:
        supercell_dim = (3, 3, 3) if crystal.lower() == "fcc" else (4, 4, 4)

    supercell = atoms.repeat(supercell_dim)
    supercell.calc = calc
    N = len(supercell)

    vacancy_supercell = supercell.copy()
    del vacancy_supercell[0]
    vacancy_supercell.calc = calc

    E_vac_unrelaxed = float(vacancy_supercell.get_potential_energy())
    E_vf_unrelaxed = E_vac_unrelaxed - (N - 1) * e_bulk

    opt_vac = BFGS(vacancy_supercell, logfile=None)
    opt_vac.run(fmax=0.005, steps=max_steps)

    E_vac_relaxed = float(vacancy_supercell.get_potential_energy())
    E_vf_relaxed = E_vac_relaxed - (N - 1) * e_bulk

    return {
        "supercell_dim": supercell_dim,
        "n_atoms_perfect": N,
        "n_atoms_vac": N - 1,
        "steps": opt_vac.nsteps,
        "e_bulk": e_bulk,
        "e_vf_unrelaxed": E_vf_unrelaxed,
        "e_vf_relaxed": E_vf_relaxed,
    }


def evaluate_bulk_properties(
    calc: JGAPCalculator,
    element: str = "Fe",
    crystal: str = "bcc",
    a_init: float = 2.87,
    supercell_dim: tuple = None,
    max_steps: int = 100,
    skip_surfaces: bool = False,
    surface_layers: int = 8,
    surface_vacuum: float = 10.0,
    max_workers: int = None,
):
    print("\n" + "=" * 60)
    print(f"Bulk Properties: {element} ({crystal.upper()})")
    print("=" * 60)

    workers = max_workers or min(os.cpu_count() or 4, 8)

    # 1. Minimize structure and find Lattice Constant
    print(f"Building Bulk {element} ({crystal.upper()}, initial a = {a_init:.4f} Å)...")
    atoms = bulk(element, crystal, a=a_init, cubic=True)
    atoms.calc = calc

    print(f"Minimizing bulk {element} to find optimal lattice constant (max {max_steps} steps)...")
    ucf = FrechetCellFilter(atoms)
    opt = BFGS(ucf, logfile=None)
    opt.run(fmax=0.005, steps=max_steps)

    a0 = float(atoms.cell[0, 0])
    v0 = float(atoms.get_volume())
    e_bulk = float(atoms.get_potential_energy()) / len(atoms)

    print(f"Relaxed lattice constant: a0 = {a0:.4f} Å (steps: {opt.nsteps})")
    print(f"Relaxed volume: V0 = {v0:.4f} Å^3")
    print(f"Bulk energy per atom: {e_bulk:.4f} eV")

    # Evaluate isolated atom energy to compute true cohesive energy (E_coh = E_iso - E_bulk/N)
    iso_atom = ase.Atoms(element, positions=[[10.0, 10.0, 10.0]], cell=[20.0, 20.0, 20.0], pbc=False)
    iso_atom.calc = JGAPCalculator(calc.potential)
    e_iso = float(iso_atom.get_potential_energy())
    e_coh = e_iso - e_bulk
    print(f"Isolated atom energy: {e_iso:.4f} eV")
    print(f"Cohesive energy (E_iso - E_bulk/N): {e_coh:.4f} eV/atom\n")

    # 2. Compute Elastic Constants in parallel
    print(f"Calculating Elastic Constants (parallel across {workers} threads)...")
    systems = get_elementary_deformations(atoms, n=5, d=0.33)

    def _eval_stress(s):
        s.calc = JGAPCalculator(calc.potential)
        return s.get_stress()

    with ThreadPoolExecutor(max_workers=min(len(systems), workers)) as pool:
        list(pool.map(_eval_stress, systems))

    Cij, _ = get_elastic_tensor(atoms, systems=systems)
    C_GPa = Cij / units.GPa

    print("\n--- Elastic Tensor (GPa) ---")
    print(C_GPa)
    if C_GPa.ndim == 1:
        c11 = float(C_GPa[0])
        c12 = float(C_GPa[1])
        c44 = float(C_GPa[2])
    else:
        c11 = float(C_GPa[0, 0])
        c12 = float(C_GPa[0, 1])
        c44 = float(C_GPa[3, 3])
    b_mod = (c11 + 2.0 * c12) / 3.0
    print(f"C11 = {c11:.1f} GPa, C12 = {c12:.1f} GPa, C44 = {c44:.1f} GPa, B = {b_mod:.1f} GPa\n")

    # 3 & 4. Compute Vacancy Formation Energy and Surface Energies in parallel
    if supercell_dim is None:
        supercell_dim = (3, 3, 3) if crystal.lower() == "fcc" else (4, 4, 4)

    tasks_descr = f"Vacancy Formation Energy (supercell {supercell_dim})"
    if not skip_surfaces:
        tasks_descr += " and Surface Energies for (100), (110), (111)"
    print(f"Calculating {tasks_descr} concurrently in parallel...")

    with ThreadPoolExecutor(max_workers=workers) as executor:
        vac_future = executor.submit(
            compute_vacancy_formation,
            calc=JGAPCalculator(calc.potential),
            atoms=atoms,
            crystal=crystal,
            e_bulk=e_bulk,
            supercell_dim=supercell_dim,
            max_steps=max_steps,
        )

        surf_futures = {}
        if not skip_surfaces:
            for facet in ["100", "110", "111"]:
                worker_calc = JGAPCalculator(calc.potential)
                surf_futures[facet] = executor.submit(
                    compute_surface_energy,
                    calc=worker_calc,
                    element=element,
                    crystal=crystal,
                    a0=a0,
                    e_bulk=e_bulk,
                    facet=facet,
                    layers=surface_layers,
                    vacuum=surface_vacuum,
                    max_steps=max_steps,
                )

        vac_res = vac_future.result()
        surface_results = {facet: fut.result() for facet, fut in surf_futures.items()}

    print(f"\n--- Vacancy Formation Energy ---")
    print(f"Supercell size: {vac_res['n_atoms_perfect']} atoms -> {vac_res['n_atoms_vac']} atoms with vacancy (steps: {vac_res['steps']})")
    print(f"Unrelaxed Vacancy Formation Energy: {vac_res['e_vf_unrelaxed']:.4f} eV")
    print(f"Relaxed Vacancy Formation Energy:   {vac_res['e_vf_relaxed']:.4f} eV\n")

    if not skip_surfaces:
        print("--- Surface Energies for (100), (110), and (111) ---")
        print(
            f"{'Facet':<8} | {'Atoms':>6} | {'Area (Å^2)':>12} | {'Unrelaxed (J/m^2)':>18} | {'Relaxed (J/m^2)':>16} | {'Relaxed (meV/Å^2)':>18} | {'Excess (meV/at)':>16} | {'Steps':>6}"
        )
        print("-" * 115)
        for facet in ["100", "110", "111"]:
            res = surface_results[facet]
            print(
                f"({facet}):   | {res['n_atoms']:>6d} | {res['area']:>12.4f} | {res['gamma_unrelaxed']:>18.4f} | {res['gamma_relaxed']:>16.4f} | {res['gamma_relaxed_mev_ang2']:>18.2f} | {res['excess_mev_per_atom']:>16.2f} | {res['steps']:>6d}"
            )
        print("-" * 115 + "\n")

    return {
        "element": element,
        "crystal": crystal,
        "a0": a0,
        "c11": c11,
        "c12": c12,
        "c44": c44,
        "b_mod": b_mod,
        "e_bulk": e_bulk,
        "e_iso": e_iso,
        "e_coh": e_coh,
        "e_vf": vac_res["e_vf_relaxed"],
        "surface_energies": surface_results,
        "gamma_100": surface_results.get("100", {}).get("gamma_relaxed"),
        "gamma_110": surface_results.get("110", {}).get("gamma_relaxed"),
        "gamma_111": surface_results.get("111", {}).get("gamma_relaxed"),
    }


def main():
    parser = argparse.ArgumentParser(
        description="Evaluate a fitted potential with ASE: compute per-config-type errors and bulk physical properties."
    )
    parser.add_argument("potential_file", help="Path to .jgap.h5 or .tabgap.h5 potential")
    parser.add_argument(
        "test_xyz",
        nargs="?",
        default=None,
        help="Optional path to test XYZ dataset containing reference energies, forces, and virials",
    )
    parser.add_argument(
        "-c",
        "--crystal",
        type=str,
        default=None,
        help="Crystal structure for bulk evaluation (e.g. 'bcc', 'fcc'). Mandatory unless bulk evaluation is disabled.",
    )
    parser.add_argument(
        "-a",
        "--lattice-constant",
        type=float,
        default=None,
        help="Initial lattice constant in Å. Mandatory unless bulk evaluation is disabled.",
    )
    parser.add_argument(
        "-e",
        "--element",
        type=str,
        default="Fe",
        help="Element symbol for bulk calculations (default: 'Fe')",
    )
    parser.add_argument(
        "-j",
        "--workers",
        type=int,
        default=None,
        help="Number of parallel worker threads (default: min(cpu_count, 8))",
    )
    parser.add_argument(
        "--supercell",
        type=int,
        nargs="+",
        default=None,
        help="Supercell dimensions for vacancy calculation (e.g. --supercell 4 4 4). Default: 3x3x3 for FCC, 4x4x4 for BCC.",
    )
    parser.add_argument(
        "--no-bulk",
        "--skip-bulk",
        dest="no_bulk",
        action="store_true",
        help="Skip bulk relaxation and physical property calculations",
    )
    parser.add_argument(
        "--no-config-errors",
        action="store_true",
        help="Disable per-config-type error summary table",
    )
    parser.add_argument(
        "--no-surfaces",
        "--skip-surfaces",
        dest="no_surfaces",
        action="store_true",
        help="Skip surface energy calculations for (100), (110), and (111)",
    )
    parser.add_argument(
        "--surface-layers",
        type=int,
        default=8,
        help="Number of atomic layers for surface slabs (default: 8)",
    )
    parser.add_argument(
        "--surface-vacuum",
        type=float,
        default=10.0,
        help="Vacuum thickness in Å for surface slabs (default: 10.0)",
    )
    parser.add_argument(
        "--max-steps",
        type=int,
        default=100,
        help="Maximum number of BFGS relaxation steps (default: 100, as in validation)",
    )

    args = parser.parse_args()

    if not os.path.exists(args.potential_file):
        print(f"Error: Potential file '{args.potential_file}' not found.")
        sys.exit(1)

    # Validate that crystal and lattice-constant are provided if bulk evaluation is enabled
    if not args.no_bulk:
        missing = []
        if args.crystal is None:
            missing.append("--crystal (-c)")
        if args.lattice_constant is None:
            missing.append("--lattice-constant (-a)")
        if missing:
            parser.error(
                f"The following option(s) are mandatory for bulk evaluation: {', '.join(missing)}. "
                f"Specify them or pass --no-bulk to disable bulk calculation."
            )

    print(f"Using potential: {args.potential_file}")
    calc = JGAPCalculator(args.potential_file)

    # 1. Per config-type error printing (evaluated whenever test_xyz is provided)
    if args.test_xyz:
        if not os.path.exists(args.test_xyz):
            print(f"Error: Test XYZ dataset '{args.test_xyz}' not found.")
            sys.exit(1)
        if not args.no_config_errors:
            evaluate_per_config_type_errors(args.test_xyz, calc, max_workers=args.workers)

    # 2. Bulk physical properties calculation
    if not args.no_bulk:
        sc_dim = tuple(args.supercell) if args.supercell else None
        if sc_dim and len(sc_dim) == 1:
            sc_dim = (sc_dim[0], sc_dim[0], sc_dim[0])
        evaluate_bulk_properties(
            calc,
            element=args.element,
            crystal=args.crystal,
            a_init=args.lattice_constant,
            supercell_dim=sc_dim,
            max_steps=args.max_steps,
            skip_surfaces=args.no_surfaces,
            surface_layers=args.surface_layers,
            surface_vacuum=args.surface_vacuum,
            max_workers=args.workers,
        )


if __name__ == "__main__":
    main()
