"""Colab input handling. Filenames from the browser never enter a command."""

from hashlib import sha256
from html import escape
from pathlib import Path
import tempfile


def upload_one(role):
    from google.colab import files

    print(f"Choose one {role} file (.pdb, .cif or .mmcif).", flush=True)
    with tempfile.TemporaryDirectory() as folder:
        destination = Path(folder) / "structure"
        files.upload_file(str(destination))
        if not destination.is_file():
            raise ValueError(f"No {role} file selected. Run step 1 again.")
        return destination.read_bytes()


def runtime_structure(entry):
    """Read a structure already placed in the notebook's working directory."""
    name = entry.strip()
    path = Path(name)
    if (path.name != name or path.is_symlink() or not path.is_file()
            or path.suffix.lower() not in (".pdb", ".cif", ".mmcif")):
        raise ValueError("In Colab's Files pane, upload a PDB or mmCIF to the working "
                         "directory (normally /content). Enter just its filename, e.g. model.pdb.")
    return path.read_bytes(), name


def get_inputs(root, receptor, ligand):
    """Keep the bytes in memory for this cell only. Store just the prepared PDBs."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="inputs-", dir=root))
    seen = {}
    info = {}
    for role, (mode, entry, upload_chains) in (("receptor", receptor), ("ligand", ligand)):
        if mode == "PDB ID":
            code, _, chains = entry.strip().partition(":")
            code = code.strip().upper()
            if code not in seen:
                seen[code] = fetch_structure(code)
            payload, label = seen[code], code
        elif mode == "Upload":
            payload, label, chains = upload_one(role), "Upload", upload_chains
        elif mode == "Runtime file":
            payload, label = runtime_structure(entry)
            chains = upload_chains
        elif role == "ligand" and mode == "Reuse receptor file":
            payload, label, chains = first_payload, first_label, upload_chains
        else:
            raise ValueError(f"Unknown input choice for {role}.")
        if not payload:
            raise ValueError(f"Empty {role} file.")
        if role == "receptor":
            first_payload, first_label = payload, label
        try:
            path = folder / f"{role}.pdb"
            meta = prepare_structure(payload, chains, path)
        except ValueError as exc:
            raise ValueError(f"{role.capitalize()}: {exc}") from exc
        meta.update(source=label, mode=mode, sha256=sha256(payload).hexdigest(),
                    prepared_sha256=sha256(path.read_bytes()).hexdigest())
        info[role] = meta

    rec, lig = info["receptor"], info["ligand"]
    if rec["atoms"] + lig["atoms"] > 99999 or len(rec["chains"] + lig["chains"]) > 62:
        raise ValueError("A complex PDB can hold 99,999 atoms and 62 chain IDs. Select fewer chains.")
    if rec["sha256"] == lig["sha256"] and set(rec["chains"]) & set(lig["chains"]):
        lig["warnings"].append("Both partners use the same chain(s). Check that self-docking is intended.")
    return folder, info


def show_inputs(info):
    from IPython.display import HTML, display

    cards = []
    for role, color in (("receptor", "#057970"), ("ligand", "#b4541b")):
        row = info[role]
        ids = ", ".join(f"{a or '(blank)'} → {b}" if a != b else a
                        for a, b in row["chain_map"].items())
        notices = "".join(f'<p style="color:#854205">{escape(w)}</p>' for w in row["warnings"])
        cards.append(f"""
          <section style="flex:1 1 240px;border-top:4px solid {color};background:#f4f8fa;
                          border-radius:6px;padding:14px 18px;overflow-wrap:anywhere">
            <div style="font-size:11px;letter-spacing:1.5px;color:{color}">{role.upper()}</div>
            <div style="font-size:19px;font-weight:650;margin:5px 0">{escape(row["source"])} · {escape(ids)}</div>
            {row['residues']:,} residues &nbsp; / &nbsp; {row['atoms']:,} atoms {notices}
          </section>""")
    display(HTML('<div style="display:flex;gap:12px;flex-wrap:wrap;font:14px system-ui;'
                 'color:#163547">' + "".join(cards) + "</div>"))
