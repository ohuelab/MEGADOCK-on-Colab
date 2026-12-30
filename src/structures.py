"""Use the same coordinate preparation for RCSB downloads and local uploads."""

import math
import re
import string
from pathlib import Path
from urllib.request import urlopen

import gemmi


def fetch_structure(pdb_id: str) -> bytes:
    """Download the asymmetric unit as PDBx/mmCIF, including extended IDs."""
    code = pdb_id.strip()
    if not re.fullmatch(r"[1-9][a-z0-9]{3}|pdb_[a-z0-9]{8}", code, re.I | re.A):
        raise ValueError("Enter a PDB ID such as 1CGI or pdb_00001CGI.")
    code = code.upper().replace("PDB_", "pdb_")
    try:
        with urlopen(f"https://files.rcsb.org/download/{code}.cif", timeout=45) as r:
            return r.read()
    except OSError as exc:
        raise ValueError(
            f"Could not download {code} from RCSB. Check the ID or upload a file."
        ) from exc


def _protein_chains(payload):
    try:
        structure = gemmi.read_structure_string(bytes(payload))
    except (RuntimeError, ValueError) as exc:
        raise ValueError("Cannot read the structure. Use a PDB or mmCIF file.") from exc
    if not len(structure):
        raise ValueError("No model found. Use a PDB or mmCIF file with coordinates.")

    # Gemmi can interpret malformed PDB fields as zero. Check the first model.
    if structure.input_format == gemmi.CoorFormat.Pdb:
        for n, line in enumerate(payload.splitlines(), 1):
            if line.startswith(b"ENDMDL"):
                break
            if line.startswith(b"ATOM  "):
                try:
                    xyz = [float(line[i:i+8]) for i in (30, 38, 46)]
                except ValueError:
                    xyz = []
                if len(line) < 54 or not xyz or not all(map(math.isfinite, xyz)):
                    raise ValueError(f"Invalid PDB coordinates at line {n}.")

    amino = set(
        "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET "
        "PHE PRO SER THR TRP TYR VAL".split()
    )
    proteins = {}
    for chain in structure[0]:
        residues = [
            res for res in chain.first_conformer()
            if res.het_flag != "H" and res.name in amino
        ]
        if residues:
            proteins[chain.name] = residues
    if not proteins:
        raise ValueError("No standard protein ATOM records found in the first model.")
    return proteins, len(structure)


def _heavy_atoms(residue):
    """Keep shared atoms and one consistent alternate location per residue."""
    atoms = [a for a in residue if not a.is_hydrogen()]
    labels = {a.altloc for a in atoms if a.has_altloc()}
    if labels:
        def mean_occupancy(label):
            values = [a.occ for a in atoms if a.altloc == label]
            return sum(values) / len(values)

        chosen = max(sorted(labels), key=mean_occupancy)
        atoms = [a for a in atoms if not a.has_altloc() or a.altloc == chosen]
    return list({a.name: a for a in atoms}.values())


def _pdb_atom(serial, atom, res, chain):
    if serial > 99999:
        raise ValueError("PDB output exceeds 99,999 atoms. Select fewer chains.")
    if not re.fullmatch(r"[A-Za-z0-9]{1,4}", atom.name):
        raise ValueError(f"Invalid protein atom name {atom.name!r}.")
    if not all(math.isfinite(v) and len(f"{v:8.3f}") == 8 for v in atom.pos):
        raise ValueError("Coordinates are missing or outside the PDB range.")
    if not all(math.isfinite(v) and len(f"{v:6.2f}") == 6
               for v in (atom.occ, atom.b_iso)):
        raise ValueError("Occupancy or B factor outside the PDB range.")
    return (
        f"ATOM  {serial:5d} {atom.padded_name():4} "
        f"{res.name:3} {chain}{res.seqid.num:4d}{res.seqid.icode}   "
        f"{atom.pos.x:8.3f}{atom.pos.y:8.3f}{atom.pos.z:8.3f}"
        f"{atom.occ:6.2f}{atom.b_iso:6.2f}          {atom.element.name.upper():>2}"
    )


def prepare_structure(payload: bytes, chains: str, destination: Path) -> dict:
    """Select author chain IDs, then write MEGADOCK-compatible PDB coordinates."""
    available, models = _protein_chains(payload)
    selected = (
        [c.strip() for c in chains.split(",")] if chains.strip() else list(available)
    )
    if len(selected) != len(set(selected)):
        raise ValueError("Use each chain ID only once per input.")
    for name in selected:
        if name not in available:
            choices = ", ".join(c or "(blank)" for c in available)
            raise ValueError(
                f"Chain {name!r} not found. Protein chains (case-sensitive): {choices}."
            )

    alphabet = string.ascii_uppercase + string.ascii_lowercase + string.digits
    if len(selected) > len(alphabet):
        raise ValueError("PDB output supports up to 62 chains. Select fewer chains.")
    free = iter(c for c in alphabet if c not in selected)
    mapping = {c: c if len(c) == 1 and c in alphabet else next(free) for c in selected}
    warnings = []
    if models > 1:
        warnings.append(f"Using the first of {models} models.")
    if any(k != v for k, v in mapping.items()):
        warnings.append("Some chain IDs were remapped for PDB output. See chain_map.")

    records = []
    residues = 0
    for name in selected:
        before = len(records)
        for res in available[name]:
            atoms = _heavy_atoms(res)
            if not atoms:
                continue
            residues += 1
            seq, ins = res.seqid.num, res.seqid.icode
            if seq is None or not -999 <= seq <= 9999 or ins not in alphabet + " ":
                raise ValueError(f"Residue {res.seqid} does not fit the PDB format.")
            for atom in atoms:
                records.append(_pdb_atom(len(records) + 1, atom, res, mapping[name]))
        if len(records) == before:
            raise ValueError(f"Chain {name!r} has no protein heavy atoms.")

    destination.write_text("\n".join(records) + "\nEND\n", encoding="ascii")
    return dict(chains=selected, atoms=len(records), residues=residues,
                chain_map=mapping, warnings=warnings)
