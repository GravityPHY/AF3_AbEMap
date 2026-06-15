"""
BenchmarkDataset: load and validate the 26-complex benchmark.

Ground truth epitope residues are antigen residues with any heavy atom
within 5 Å of any antibody heavy atom in the co-crystallized (bound) complex.
NOTE: The reference scripts use cutoff_5A directories, so 5 Å is the ground
truth even though AGENTS.md originally stated 4.5 Å.

Residue IDs are formatted as "chain:resnum" (e.g., "A:123").
"""

from __future__ import annotations

import csv
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

import numpy as np
from Bio.PDB import PDBParser, NeighborSearch
from Bio.PDB.Polypeptide import is_aa

EPITOPE_CUTOFF_ANGSTROM = 5.0


@dataclass
class Complex:
    pdb_id: str
    antigen_chains: list[str]
    antibody_chains: list[str]
    af2_antigen_chains: list[str] | None = None
    af2_antibody_chains: list[str] | None = None
    af3_antigen_chains: list[str] | None = None
    af3_antibody_chains: list[str] | None = None
    bound_pdb: Path | None = None
    unbound_antigen_pdb: Path | None = None
    notes: str = ""

    def residue_id(self, chain_id: str, resnum: int) -> str:
        return f"{chain_id}:{resnum}"


class BenchmarkDataset:
    """Collection of Ab-Ag complexes used for evaluation."""

    def __init__(
        self,
        complexes: list[Complex],
        structures_dir: Path,
    ) -> None:
        self.complexes: dict[str, Complex] = {c.pdb_id: c for c in complexes}
        self.structures_dir = Path(structures_dir)
        self._epitope_cache: dict[str, set[str]] = {}

    @classmethod
    def load(cls, complexes_csv: str | Path, structures_dir: str | Path) -> "BenchmarkDataset":
        """
        Load benchmark from CSV with columns:
          pdb_id, antigen_chains, antibody_chains[, unbound_antigen_pdb][, notes]
        antigen_chains and antibody_chains may be semicolon-separated lists.
        """
        complexes: list[Complex] = []
        with open(complexes_csv, newline="") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                ag_chains = [c.strip() for c in row["antigen_chains"].split(";")]
                ab_chains = [c.strip() for c in row["antibody_chains"].split(";")]
                def _parse_chain_col(key: str) -> list[str] | None:
                    val = row.get(key, "").strip()
                    return [c.strip() for c in val.split(";")] if val else None

                complexes.append(
                    Complex(
                        pdb_id=row["pdb_id"].strip(),
                        antigen_chains=ag_chains,
                        antibody_chains=ab_chains,
                        af2_antigen_chains=_parse_chain_col("af2_antigen_chains"),
                        af2_antibody_chains=_parse_chain_col("af2_antibody_chains"),
                        af3_antigen_chains=_parse_chain_col("af3_antigen_chains"),
                        af3_antibody_chains=_parse_chain_col("af3_antibody_chains"),
                        notes=row.get("notes", ""),
                    )
                )
        dataset = cls(complexes, structures_dir)
        return dataset

    def validate(self) -> list[str]:
        """Return list of missing bound-PDB paths."""
        missing: list[str] = []
        for pdb_id in self.complexes:
            p = self._bound_pdb_path(pdb_id)
            if not p.exists():
                missing.append(str(p))
        return missing

    def _bound_pdb_path(self, pdb_id: str) -> Path:
        return self.structures_dir / f"{pdb_id}.pdb"

    def get_epitope_residues(self, pdb_id: str) -> set[str]:
        """
        Antigen residue IDs (chain:resnum) within EPITOPE_CUTOFF_ANGSTROM of
        any antibody heavy atom in the bound complex.
        """
        if pdb_id in self._epitope_cache:
            return self._epitope_cache[pdb_id]

        complex_ = self.complexes[pdb_id]
        pdb_path = self._bound_pdb_path(pdb_id)
        if not pdb_path.exists():
            raise FileNotFoundError(
                f"Bound structure not found: {pdb_path}. "
                "Run scripts/download_structures.py first."
            )

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure(pdb_id, str(pdb_path))

        model = next(structure.get_models())

        # Collect antibody heavy atoms
        ab_atoms = []
        for chain_id in complex_.antibody_chains:
            if chain_id not in model:
                continue
            for residue in model[chain_id]:
                if not is_aa(residue):
                    continue
                for atom in residue:
                    if atom.element != "H":
                        ab_atoms.append(atom)

        if not ab_atoms:
            raise ValueError(f"No antibody atoms found in {pdb_id} for chains {complex_.antibody_chains}")

        ns = NeighborSearch(ab_atoms)

        epitope: set[str] = set()
        for chain_id in complex_.antigen_chains:
            if chain_id not in model:
                continue
            for residue in model[chain_id]:
                if not is_aa(residue):
                    continue
                for atom in residue:
                    if atom.element == "H":
                        continue
                    neighbors = ns.search(atom.coord, EPITOPE_CUTOFF_ANGSTROM, level="A")
                    if neighbors:
                        epitope.add(f"{chain_id}:{residue.id[1]}")
                        break  # one atom contact is enough

        self._epitope_cache[pdb_id] = epitope
        return epitope

    def get_antigen_residues(self, pdb_id: str, pdb_path: Path | None = None) -> list[str]:
        """
        All standard amino acid residue IDs in the antigen chain(s) of a structure.
        Uses the bound PDB by default; pass pdb_path to use a different structure.
        """
        complex_ = self.complexes[pdb_id]
        path = pdb_path or self._bound_pdb_path(pdb_id)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure(pdb_id, str(path))

        model = next(structure.get_models())
        residues: list[str] = []
        for chain_id in complex_.antigen_chains:
            if chain_id not in model:
                continue
            for res in model[chain_id]:
                if is_aa(res) and res.id[0] == " ":
                    residues.append(f"{chain_id}:{res.id[1]}")
        return residues

    def get_af2_chain_map(self) -> dict[str, dict[str, list[str]]]:
        """Per-complex AF2 model chain assignments for AlphaFoldPredictor."""
        result: dict[str, dict[str, list[str]]] = {}
        for pdb_id, c in self.complexes.items():
            if c.af2_antigen_chains is not None and c.af2_antibody_chains is not None:
                result[pdb_id] = {
                    "antigen": c.af2_antigen_chains,
                    "antibody": c.af2_antibody_chains,
                }
        return result

    def get_af3_chain_map(self) -> dict[str, dict[str, list[str]]]:
        """Per-complex AF3 model chain assignments for AlphaFoldPredictor."""
        result: dict[str, dict[str, list[str]]] = {}
        for pdb_id, c in self.complexes.items():
            if c.af3_antigen_chains is not None and c.af3_antibody_chains is not None:
                result[pdb_id] = {
                    "antigen": c.af3_antigen_chains,
                    "antibody": c.af3_antibody_chains,
                }
        return result

    def __len__(self) -> int:
        return len(self.complexes)

    def __iter__(self):
        return iter(self.complexes.values())
