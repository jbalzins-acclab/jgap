"""
jgap: Gaussian Approximation Potential framework for machine-learned interatomic potentials.
"""

import os
from typing import List, Optional, Union
import numpy as np

# Import compiled extension
try:
    from ._jgap import (
        Vector3,
        Species,
        Species2Sorted,
        Species3AtomicSorted,
        Lattice,
        Virials,
        AtomicQuantity,
        Atoms,
        Cutoffs,
        Potential,
        PerConfigTypeSigmas,
        Regularization,
        RegularizationRules,
        PerConfigTypeRegularizationRules,
        SimpleRegularizationRules,
        ScaledRegularizationRules,
        EamPairFunctionType,
        EamMode,
        ThreeBodyTransformationType,
        SoapRadialBasis,
        SoapSparsifierType,
        SoapParams,
        DynamicDescriptorGenerator,
        SoapDescriptor,
        DynamicKernel,
        DotProductKernel,
        DynamicSparsifier,
        CurSparsifier,
        FpsSparsifier,
        RandomSparsifier,
        DynamicGapComponent,
        GapPotential,
        MainXYZPropertyNames,
        StandardGap2bParams,
        StandardGapEamParams,
        StandardGap3bParams,
        StandardGapSoapParams,
        StandardGapParams,
        standard_gap_fit,
        StandardTabulationParams,
        standard_tabulation,
        load_potential,
        read_atoms,
        write_atoms,
        is_lapacke_enabled,
        is_blas_enabled,
        is_accelerated,
        get_num_threads,
        set_num_threads,
    )
    from . import _jgap
    __version__ = getattr(_jgap, "__version__", "7.3.0")
except ImportError as err:
    try:
        from _jgap import (
            Vector3,
            Species,
            Species2Sorted,
            Species3AtomicSorted,
            Lattice,
            Virials,
            AtomicQuantity,
            Atoms,
            Cutoffs,
            Potential,
            PerConfigTypeSigmas,
            Regularization,
            RegularizationRules,
            PerConfigTypeRegularizationRules,
            SimpleRegularizationRules,
            ScaledRegularizationRules,
            EamPairFunctionType,
            EamMode,
            ThreeBodyTransformationType,
            SoapRadialBasis,
            SoapSparsifierType,
            SoapParams,
            DynamicDescriptorGenerator,
            SoapDescriptor,
            DynamicKernel,
            DotProductKernel,
            DynamicSparsifier,
            CurSparsifier,
            FpsSparsifier,
            RandomSparsifier,
            DynamicGapComponent,
            GapPotential,
            MainXYZPropertyNames,
            StandardGap2bParams,
            StandardGapEamParams,
            StandardGap3bParams,
            StandardGapSoapParams,
            StandardGapParams,
            standard_gap_fit,
            StandardTabulationParams,
            standard_tabulation,
            load_potential,
            read_atoms,
            write_atoms,
            is_lapacke_enabled,
            is_blas_enabled,
            is_accelerated,
            get_num_threads,
            set_num_threads,
        )
        import _jgap
        __version__ = getattr(_jgap, "__version__", "7.3.0")
    except ImportError:
        raise ImportError(
            "Failed to load the compiled _jgap C++ extension. "
            "Please ensure that jgap is built and installed with CMake for your active Python version."
        ) from err


def _atoms_to_ase(self):
    """Convert jgap.Atoms to an ase.Atoms object."""
    from ase import Atoms as ASEAtoms

    cell = self.lattice.to_numpy() if self.lattice is not None else None
    pbc = list(self.pbc)
    positions = self.positions
    symbols = self.symbols

    ase_atoms = ASEAtoms(
        symbols=symbols,
        positions=positions,
        cell=cell,
        pbc=pbc,
    )

    if self.energy is not None or self.forces is not None:
        from ase.calculators.singlepoint import SinglePointCalculator

        results = {}
        if self.energy is not None:
            results["energy"] = self.energy
        if self.forces is not None:
            results["forces"] = self.forces
        if self.virials is not None and cell is not None:
            vol = np.abs(np.linalg.det(cell))
            if vol > 0:
                results["stress"] = -self.virials.to_voigt() / vol

        ase_atoms.calc = SinglePointCalculator(ase_atoms, **results)

    return ase_atoms


@classmethod
def _atoms_from_ase(cls, ase_atoms):
    """Create a jgap.Atoms object from an ase.Atoms object."""
    positions = np.ascontiguousarray(ase_atoms.get_positions(), dtype=np.float64)
    symbols = list(ase_atoms.get_chemical_symbols())
    pbc = [bool(p) for p in ase_atoms.pbc]

    cell = ase_atoms.cell.array
    lat = Lattice(cell) if (cell is not None and not np.allclose(cell, 0)) else None

    atoms = cls(positions=positions, symbols=symbols, lattice=lat, pbc=pbc)

    # Check for energy/forces/stress in calculator if present
    if getattr(ase_atoms, "calc", None) is not None:
        res = getattr(ase_atoms.calc, "results", {})
        if "energy" in res:
            atoms.energy = float(res["energy"])
        if "forces" in res:
            atoms.forces = np.ascontiguousarray(res["forces"], dtype=np.float64)
        if "stress" in res and lat is not None:
            stress = np.asarray(res["stress"], dtype=np.float64)
            vol = np.abs(np.linalg.det(cell))
            virials = -stress * vol
            atoms.virials = Virials(virials)

    # Check for virials in ase_atoms.info
    for key in ("virial", "virials", "dft_virial"):
        if key in getattr(ase_atoms, "info", {}):
            val = ase_atoms.info[key]
            if isinstance(val, (np.ndarray, list)):
                atoms.virials = Virials(np.asarray(val, dtype=np.float64))
            break

    return atoms


Atoms.to_ase = _atoms_to_ase
Atoms.from_ase = _atoms_from_ase

try:
    from .ase import JGAPCalculator
except ImportError:
    pass

# Automatically configure thread pool if SLURM_CPUS_PER_TASK is defined
_slurm_cpus = os.environ.get("SLURM_CPUS_PER_TASK")
if _slurm_cpus and _slurm_cpus.isdigit():
    try:
        set_num_threads(int(_slurm_cpus))
    except Exception:
        pass

__all__ = [
    "Vector3",
    "Species",
    "Species2Sorted",
    "Species3AtomicSorted",
    "Lattice",
    "Virials",
    "AtomicQuantity",
    "Atoms",
    "Cutoffs",
    "Potential",
    "PerConfigTypeSigmas",
    "Regularization",
    "RegularizationRules",
    "PerConfigTypeRegularizationRules",
    "SimpleRegularizationRules",
    "ScaledRegularizationRules",
    "EamPairFunctionType",
    "EamMode",
    "ThreeBodyTransformationType",
    "SoapRadialBasis",
    "SoapSparsifierType",
    "SoapParams",
    "DynamicDescriptorGenerator",
    "SoapDescriptor",
    "DynamicKernel",
    "DotProductKernel",
    "DynamicSparsifier",
    "CurSparsifier",
    "FpsSparsifier",
    "RandomSparsifier",
    "DynamicGapComponent",
    "GapPotential",
    "MainXYZPropertyNames",
    "StandardGap2bParams",
    "StandardGapEamParams",
    "StandardGap3bParams",
    "StandardGapSoapParams",
    "StandardGapParams",
    "standard_gap_fit",
    "StandardTabulationParams",
    "standard_tabulation",
    "load_potential",
    "read_atoms",
    "write_atoms",
    "JGAPCalculator",
    "is_lapacke_enabled",
    "is_blas_enabled",
    "is_accelerated",
    "get_num_threads",
    "set_num_threads",
    "__version__",
]
