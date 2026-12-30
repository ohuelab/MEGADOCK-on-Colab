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
    return proteins, len(structure), structure.input_format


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


PDB_IDS = string.ascii_uppercase + string.ascii_lowercase + string.digits


def _cif_text(structure):
    """Write just the selected atom sites, with distinct labels for each chain."""
    for index, chain in enumerate(structure[0], 1):
        for seq, res in enumerate(chain, 1):
            res.subchain = chain.name
            res.entity_id = str(index)
            res.label_seq = seq
    fields = gemmi.MmcifOutputGroups(False, atoms=True, group_pdb=True, auth_all=True,
                                    block_name=True)
    return structure.make_mmcif_block(fields).as_string()


def _pdb_text(model, names, first=1):
    """Return None when fixed-width PDB fields would lose an identifier or overflow."""
    rows = []
    serial = first
    for chain in model:
        mapped = names[chain.name]
        for res in chain:
            seq, ins = res.seqid.num, res.seqid.icode
            if seq is None or not -999 <= seq <= 9999 or ins not in PDB_IDS + " ":
                return None
            for atom in res:
                xyz = "".join(f"{v:8.3f}" for v in atom.pos)
                factors = f"{atom.occ:6.2f}{atom.b_iso:6.2f}"
                if serial > 99999 or len(xyz) != 24 or len(factors) != 12:
                    return None
                rows.append(f"ATOM  {serial:5d} {atom.padded_name():4} "
                            f"{res.name:3} {mapped}{seq:4d}{ins}   {xyz}{factors}"
                            f"          {atom.element.name.upper():>2}\n")
                serial += 1
        rows.append("TER\n")
    return "".join(rows)


def prepare_structure(payload: bytes, chains: str, destination: Path) -> dict:
    """Filter by author chain ID and retain the input format when possible."""
    available, models, fmt = _protein_chains(payload)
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

    warnings = []
    if models > 1:
        warnings.append(f"Using the first of {models} models.")

    structure = gemmi.Structure()
    structure.name = "prepared"
    model = structure.add_model(gemmi.Model(1))
    # A blank author ID requires an explicit name when writing mmCIF.
    mapping = {c: c for c in selected}
    if "" in mapping:
        alias = next((c for c in PDB_IDS if c not in selected), "blank")
        while alias in mapping:
            alias += "_"
        mapping[""] = alias
    for name in selected:
        chain = model.add_chain(mapping[name])
        for res in available[name]:
            atoms = _heavy_atoms(res)
            if not atoms:
                continue
            clean = gemmi.Residue()
            clean.name, clean.seqid, clean.het_flag = res.name, res.seqid, "A"
            for atom in atoms:
                if not re.fullmatch(r"[A-Za-z0-9]{1,4}", atom.name):
                    raise ValueError(f"Invalid protein atom name {atom.name!r}.")
                if not all(math.isfinite(v) for v in (*atom.pos, atom.occ, atom.b_iso)):
                    raise ValueError("Missing or invalid coordinates, occupancy or B factor.")
                # Copy only the selected isotropic data. A rotated pose cannot reuse ANISOU.
                site = atom.clone()
                site.altloc = "\0"
                site.aniso = gemmi.SMat33f(0, 0, 0, 0, 0, 0)
                clean.add_atom(site)
            chain.add_residue(clean)
        if not len(chain):
            raise ValueError(f"Chain {name!r} has no protein heavy atoms.")

    pdb = None
    if fmt == gemmi.CoorFormat.Pdb and all(len(c) == 1 and c in PDB_IDS for c in mapping.values()):
        pdb = _pdb_text(model, {c.name: c.name for c in model})
    path = destination.with_suffix(".pdb" if pdb else ".cif")
    path.write_text(pdb + "END\n" if pdb else _cif_text(structure), encoding="utf-8")
    return dict(filename=path.name, chains=selected, atoms=model.count_atom_sites(),
                residues=sum(len(c) for c in model), chain_map=mapping, warnings=warnings)
