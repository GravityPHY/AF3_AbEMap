"""
AlphaFold (AF2/AF3) + contact-frequency epitope wrapper.

Reads pre-computed AF2/AF3 complex PDB files (500 models per complex,
from multiseed runs) and computes per-antigen-residue contact-frequency
scores by counting how often each antigen atom is within 5 Å of any
antibody atom across all models.

Directory layout expected under `af_results_dir`:
    {pdb_id}/*.pdb     ← AF2/AF3 predicted complex structures

AF2 renames all chains sequentially (A, B, C, …) regardless of original
PDB chain names.  Most complexes use antigen=A, antibody=B,C but several
have different assignments (e.g. 7T73 has antigen=C, antibody=A,B).
Pass a ``chain_map`` dict keyed by pdb_id to override defaults per complex.

Score per residue = sum of per-atom contact counts across all models,
then min-max normalized to [0, 1].

Reference: AF2_mapping.py in the 24_epitope_project reference codebase.
"""

from __future__ import annotations

import warnings
from pathlib import Path

from Bio.PDB import PDBParser, NeighborSearch, Selection
from Bio.PDB.Polypeptide import is_aa

from ..input_options import InputOption
from .base import AbstractEpitopePredictor
from ._pdb_utils import normalize_scores

_CUTOFF = 5.0


class AlphaFoldPredictor(AbstractEpitopePredictor):
    """
    Reads pre-computed AF2/AF3 complex PDBs and returns contact-frequency
    scores per antigen residue.
    """

    antibody_agnostic = False

    def __init__(
        self,
        af_results_dir: str | Path,
        chain_map: dict[str, dict[str, list[str]]] | None = None,
        default_antigen_chains: tuple[str, ...] = ("A",),
        default_antibody_chains: tuple[str, ...] = ("B", "C"),
        cutoff: float = _CUTOFF,
        min_models: int = 1,
    ) -> None:
        """
        Args:
            af_results_dir: Root directory with {pdb_id}/ subdirs containing
                complex *.pdb files.
            chain_map: Per-complex chain overrides. Keys are pdb_id strings;
                values are dicts with "antigen" and "antibody" list-of-str.
                Use BenchmarkDataset.get_af2_chain_map() to build this from
                complexes.csv.  Falls back to default_* if pdb_id not found.
            default_antigen_chains: Fallback antigen chain IDs in AF models.
            default_antibody_chains: Fallback antibody chain IDs in AF models.
            cutoff: Distance cutoff (Å) for contact detection.
            min_models: Raise ValueError if fewer models found.
        """
        self.af_results_dir = Path(af_results_dir)
        self.chain_map: dict[str, dict[str, list[str]]] = chain_map or {}
        self.default_antigen_chains = list(default_antigen_chains)
        self.default_antibody_chains = list(default_antibody_chains)
        self.cutoff = cutoff
        self.min_models = min_models

    def predict(
        self,
        antigen_structure: Path,
        antibody_structure: Path | None,
        option: InputOption,
    ) -> dict[str, float]:
        if not option.uses_predicted_structures:
            raise ValueError(
                f"{self.name} only supports Options 5 and 6, got {option}"
            )

        pdb_id = antigen_structure.stem.split("_")[0]

        # Resolve per-complex chain assignments (fall back to defaults)
        per_complex = self.chain_map.get(pdb_id, {})
        antigen_chains = per_complex.get("antigen", self.default_antigen_chains)
        antibody_chains = per_complex.get("antibody", self.default_antibody_chains)

        complex_dir = self.af_results_dir / pdb_id
        if not complex_dir.exists():
            raise FileNotFoundError(
                f"AF results not found for {pdb_id} at {complex_dir}"
            )

        model_pdbs = sorted(complex_dir.glob("*.pdb"))
        if len(model_pdbs) < self.min_models:
            raise ValueError(
                f"Found {len(model_pdbs)} models for {pdb_id}, need >= {self.min_models}"
            )

        # Accumulate per-residue contact counts across all models
        contact_counts: dict[str, float] = {}
        for pdb in model_pdbs:
            self._accumulate_contacts(pdb, contact_counts, antigen_chains, antibody_chains)

        return normalize_scores(contact_counts)

    def _accumulate_contacts(
        self,
        complex_pdb: Path,
        counts: dict[str, float],
        antigen_chains: list[str],
        antibody_chains: list[str],
    ) -> None:
        """Add contact counts from one AF complex model into `counts`."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure("af", str(complex_pdb))

        model = next(structure.get_models())

        # Collect antibody atoms for neighbor search
        ab_atoms = []
        for chain in model:
            if chain.id in antibody_chains:
                ab_atoms.extend(Selection.unfold_entities(chain, "A"))
        if not ab_atoms:
            return

        ns = NeighborSearch(ab_atoms)

        # For each antigen residue, record 1 if ANY heavy atom contacts antibody.
        # Using a binary indicator (not per-atom sum) gives a true contact
        # frequency independent of residue size.
        for chain in model:
            if chain.id not in antigen_chains:
                continue
            for residue in chain:
                if not is_aa(residue) or residue.id[0] != " ":
                    continue
                res_id = f"{chain.id}:{residue.id[1]}"
                for atom in residue:
                    if atom.element == "H":
                        continue
                    if ns.search(atom.coord, self.cutoff):
                        counts[res_id] = counts.get(res_id, 0.0) + 1.0
                        break  # one atom contact is enough — avoid per-atom bias

    def supports_option(self, option: InputOption) -> bool:
        return option.uses_predicted_structures
