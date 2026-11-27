print("Starting prepare_structures.py")
import argparse
import re
import ssl
from pathlib import Path

import certifi

ssl_context = ssl.create_default_context(cafile=certifi.where())
ssl._create_default_https_context = lambda: ssl_context

from pdbfixer import PDBFixer
from openmm.app import PDBFile


def extract_pdb_id(identifier):
    """Convert a SAbDab filename or PDB ID into a four-character PDB ID."""
    name = identifier.strip()

    for suffix in (".sabdab.cif.gz", ".cif.gz", ".cif", ".pdb", ".gz"):
        if name.lower().endswith(suffix):
            name = name[: -len(suffix)]
            break

    name = Path(name).stem

    if re.fullmatch(r"[A-Za-z0-9]{4}", name):
        return name.lower()

    sabdab_match = re.search(r"(?:^|_)\d+[A-Za-z0-9]*([A-Za-z0-9]{4})(?:_|$)", name, re.IGNORECASE)
    if sabdab_match:
        return sabdab_match.group(1).lower()

    raise ValueError(f"Could not determine a PDB ID from {identifier!r}")


def prepare_structure(pdb_id):
    pdb_id = extract_pdb_id(pdb_id)
    print(f"Preparing structure {pdb_id}...")

    fixer = PDBFixer(pdbid=pdb_id)
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(keepWater=True)
    fixer.addMissingHydrogens(pH=7.0)

    project_root = Path(__file__).resolve().parent.parent
    output_path = project_root / "data" / f"{pdb_id}_fixed.pdb"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w") as output:
        PDBFile.writeFile(fixer.topology, fixer.positions, output)

    print(f"Wrote {output_path}")


def main():
    parser = argparse.ArgumentParser(description="Prepare PDB structures for MD simulation")
    parser.add_argument("pdb_id", nargs="?", help="PDB ID or SAbDab filename")
    args = parser.parse_args()

    if args.pdb_id:
        prepare_structure(args.pdb_id)
        return

    project_root = Path(__file__).resolve().parent.parent
    ids_path = project_root / "data" / "nanobody_ids.txt"
    with ids_path.open("r") as f:
        pdb_ids = [line.strip() for line in f if line.strip()]

    print(f"Found {len(pdb_ids)} PDB IDs: {pdb_ids}")
    for pdb_id in pdb_ids:
        prepare_structure(pdb_id)


if __name__ == "__main__":
    main()


print("Finished prepare_structures.py")