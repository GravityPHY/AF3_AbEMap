#!/usr/bin/env python3
"""
Prepare per-option input structures for one complex.

Reads the co-crystallized (bound) PDB, extracts antigen and antibody chains,
computes ground-truth epitope residues (5 Å heavy-atom cutoff matching the
reference database), and writes everything Nextflow downstream processes need.

Output files (all in --outdir):
  <pdb_id>_antigen_opt<N>.pdb   — antigen structure for option N
  <pdb_id>_antibody_opt<N>.pdb  — antibody structure for option N
  <pdb_id>_epitope.txt          — ground truth: one "chain:resnum" per line

Options 1/3 → bound antigen + bound antibody (extracted from co-crystal)
Options 2/4 → same chains, just without the partner (unbound approximation)
Options 5/6 → FASTA files (antigen + antibody sequences)

Usage:
    python scripts/prepare_inputs.py \
        --pdb_id 7Z4T --pdb 7Z4T.pdb \
        --ag_chains I --ab_chains H L \
        --option 2 --outdir .
"""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB import NeighborSearch
from Bio.Data.IUPACData import protein_letters_3to1 as AA3TO1

EPITOPE_CUTOFF = 5.0  # Angstroms — matches reference database (cutoff_5A/)


class ChainSelect(Select):
    def __init__(self, chain_ids: list[str]) -> None:
        self.chain_ids = set(chain_ids)

    def accept_chain(self, chain):
        return chain.id in self.chain_ids

    def accept_residue(self, residue):
        return residue.id[0] == " "  # exclude HETATM and water


def _parse_chains(chains_str: str) -> list[str]:
    """Accept semicolon- or space-separated chain IDs."""
    return [c.strip() for c in chains_str.replace(";", " ").split() if c.strip()]


def load_structure(pdb_id: str, pdb_path: Path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        parser = PDBParser(QUIET=True)
        return parser.get_structure(pdb_id, str(pdb_path))


def write_chains(structure, chain_ids: list[str], out_path: Path) -> None:
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(out_path), ChainSelect(chain_ids))


def compute_epitope(structure, ag_chains: list[str], ab_chains: list[str]) -> list[str]:
    """Return sorted list of 'chain:resnum' epitope residues (5 Å cutoff)."""
    model = next(structure.get_models())

    ab_atoms = []
    for ch_id in ab_chains:
        if ch_id not in model:
            continue
        for res in model[ch_id]:
            if not is_aa(res):
                continue
            for atom in res:
                if atom.element != "H":
                    ab_atoms.append(atom)

    if not ab_atoms:
        raise ValueError(f"No antibody atoms found for chains {ab_chains}")

    ns = NeighborSearch(ab_atoms)
    epitope: set[str] = set()
    for ch_id in ag_chains:
        if ch_id not in model:
            continue
        for res in model[ch_id]:
            if not is_aa(res):
                continue
            for atom in res:
                if atom.element == "H":
                    continue
                if ns.search(atom.coord, EPITOPE_CUTOFF, level="A"):
                    epitope.add(f"{ch_id}:{res.id[1]}")
                    break

    return sorted(epitope, key=lambda x: (x.split(":")[0], int(x.split(":")[1])))


def write_fasta(structure, chain_ids: list[str], label: str, out_path: Path) -> None:
    model = next(structure.get_models())
    lines = [f">{label}"]
    for ch_id in chain_ids:
        if ch_id not in model:
            continue
        seq = "".join(
            AA3TO1.get(res.resname, "X")
            for res in model[ch_id]
            if is_aa(res) and res.id[0] == " "
        )
        lines.append(seq)
    out_path.write_text("\n".join(lines) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare per-option input structures")
    parser.add_argument("--pdb_id",    required=True)
    parser.add_argument("--pdb",       required=True, help="Path to bound complex PDB")
    parser.add_argument("--ag_chains", required=True, help="Antigen chain IDs (semicolon or space separated)")
    parser.add_argument("--ab_chains", required=True, help="Antibody chain IDs (semicolon or space separated)")
    parser.add_argument("--option",    required=True, type=int, choices=[1, 2, 3, 4, 5, 6])
    parser.add_argument("--outdir",    required=True)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    pdb_id   = args.pdb_id
    pdb_path = Path(args.pdb)
    ag_chains = _parse_chains(args.ag_chains)
    ab_chains = _parse_chains(args.ab_chains)
    option   = args.option

    structure = load_structure(pdb_id, pdb_path)

    # Ground truth epitope — always computed from bound co-crystal (options 1-6)
    epitope_path = outdir / f"{pdb_id}_epitope.txt"
    if not epitope_path.exists():
        epitope = compute_epitope(structure, ag_chains, ab_chains)
        epitope_path.write_text("\n".join(epitope) + "\n")
        print(f"Wrote {len(epitope)} epitope residues → {epitope_path}")

    ag_out = outdir / f"{pdb_id}_antigen_opt{option}.pdb"
    ab_out = outdir / f"{pdb_id}_antibody_opt{option}.pdb"

    if option in (5, 6):
        # Write FASTA files for AlphaFold; PDB stubs point to same file as placeholder
        write_fasta(structure, ag_chains, f"{pdb_id}_antigen", ag_out.with_suffix(".fasta"))
        write_fasta(structure, ab_chains, f"{pdb_id}_antibody", ab_out.with_suffix(".fasta"))
        # Write minimal PDB stubs so Nextflow output path declarations are satisfied
        write_chains(structure, ag_chains, ag_out)
        write_chains(structure, ab_chains, ab_out)
    else:
        # Options 1-4: extract individual chains from the bound complex
        write_chains(structure, ag_chains, ag_out)
        write_chains(structure, ab_chains, ab_out)

    print(f"Option {option}: {ag_out.name}  {ab_out.name}")


if __name__ == "__main__":
    main()
