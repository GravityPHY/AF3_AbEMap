#!/usr/bin/env python3
"""
Download PDB files for a list of PDB IDs.

Usage:
    python scripts/download_structures.py \
        --complexes examples/benchmark_26/complexes.csv \
        --output data/benchmark/structures/
"""

import argparse
import csv
import sys
import time
from pathlib import Path

import requests

RCSB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
RETRY_WAIT = 5  # seconds between retries


def download_pdb(pdb_id: str, output_dir: Path, force: bool = False) -> bool:
    out_path = output_dir / f"{pdb_id}.pdb"
    if out_path.exists() and not force:
        print(f"  {pdb_id}: already downloaded")
        return True

    url = RCSB_URL.format(pdb_id=pdb_id)
    for attempt in range(3):
        try:
            r = requests.get(url, timeout=30)
            if r.status_code == 200:
                out_path.write_bytes(r.content)
                print(f"  {pdb_id}: downloaded ({len(r.content)//1024} KB)")
                return True
            elif r.status_code == 404:
                print(f"  {pdb_id}: not found at RCSB (404)", file=sys.stderr)
                return False
            else:
                print(f"  {pdb_id}: HTTP {r.status_code}, retrying...", file=sys.stderr)
        except requests.RequestException as exc:
            print(f"  {pdb_id}: error ({exc}), retrying...", file=sys.stderr)
        time.sleep(RETRY_WAIT)

    print(f"  {pdb_id}: failed after 3 attempts", file=sys.stderr)
    return False


def collect_pdb_ids(complexes_csv: Path) -> list[str]:
    """Extract all PDB IDs (bound and unbound) from complexes.csv."""
    ids: set[str] = set()
    with open(complexes_csv, newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            ids.add(row["pdb_id"].strip().upper())
            if row.get("unbound_antigen_pdb"):
                ids.add(row["unbound_antigen_pdb"].strip().upper())
            if row.get("unbound_antibody_pdb"):
                ids.add(row["unbound_antibody_pdb"].strip().upper())
    return sorted(ids)


def main() -> None:
    parser = argparse.ArgumentParser(description="Download PDB structures for benchmark complexes")
    # Single-PDB mode (used by Nextflow DOWNLOAD module)
    parser.add_argument("--pdb_id", default=None, help="Single PDB ID to download")
    parser.add_argument("--output", default=None,
                        help="Output file (single-PDB mode) or output directory (CSV mode)")
    # Batch mode
    parser.add_argument("--complexes", default=None, help="Path to complexes.csv")
    parser.add_argument("--force", action="store_true", help="Re-download existing files")
    args = parser.parse_args()

    if args.pdb_id:
        # Single-PDB mode: --pdb_id 7Z4T --output 7Z4T.pdb
        out_path = Path(args.output)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        pdb_id = args.pdb_id.strip().upper()
        if out_path.exists() and not args.force:
            print(f"  {pdb_id}: already exists at {out_path}")
            return
        url = RCSB_URL.format(pdb_id=pdb_id)
        for attempt in range(3):
            try:
                r = requests.get(url, timeout=30)
                if r.status_code == 200:
                    out_path.write_bytes(r.content)
                    print(f"  {pdb_id}: downloaded ({len(r.content)//1024} KB) → {out_path}")
                    return
                elif r.status_code == 404:
                    print(f"  {pdb_id}: not found at RCSB (404)", file=sys.stderr)
                    sys.exit(1)
            except requests.RequestException as exc:
                print(f"  {pdb_id}: error ({exc}), retrying...", file=sys.stderr)
            time.sleep(RETRY_WAIT)
        print(f"  {pdb_id}: failed after 3 attempts", file=sys.stderr)
        sys.exit(1)
    else:
        # Batch CSV mode
        if not args.complexes:
            parser.error("Either --pdb_id or --complexes is required")
        output_dir = Path(args.output)
        output_dir.mkdir(parents=True, exist_ok=True)
        pdb_ids = collect_pdb_ids(Path(args.complexes))
        print(f"Downloading {len(pdb_ids)} structures to {output_dir}")
        success = sum(download_pdb(pid, output_dir, args.force) for pid in pdb_ids)
        print(f"\nDone: {success}/{len(pdb_ids)} downloaded successfully.")
        if success < len(pdb_ids):
            sys.exit(1)


if __name__ == "__main__":
    main()
