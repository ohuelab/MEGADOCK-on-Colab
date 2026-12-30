"""Assemble a standalone Colab notebook. Requires only the Python standard library."""

import json
from pathlib import Path
from textwrap import dedent

from src.engine import MD_REVISION


ROOT = Path(__file__).resolve().parent
NAME = "MEGADOCK_on_Colab.ipynb"
REPO = "ohuelab/MEGADOCK-on-Colab"
COLAB = f"https://colab.research.google.com/github/{REPO}/blob/main/{NAME}"
RAW = f"https://raw.githubusercontent.com/{REPO}/main"


def source(name):
    return (ROOT / "src" / name).read_text(encoding="utf-8").rstrip()


def cell(label, text, code=False):
    record = dict(cell_type="code" if code else "markdown", metadata={"id": label},
                  source=dedent(text).strip().splitlines(keepends=True))
    if code:
        record.update(execution_count=None, outputs=[])
        record["metadata"]["cellView"] = "form"
    return record


def form(label, controls, modules, command):
    parts = [dedent(controls).strip(), *(source(p) for p in modules), dedent(command).strip()]
    return cell(label, "\n\n\n".join(parts), code=True)


def write(name, cells, gpu=True):
    metadata = dict(colab={"provenance": [], "toc_visible": False},
                    kernelspec={"name": "python3", "display_name": "Python 3"},
                    language_info={"name": "python"})
    if gpu:
        metadata["accelerator"] = "GPU"
    nb = dict(nbformat=4, nbformat_minor=0, metadata=metadata, cells=cells)
    (ROOT / name).write_text(json.dumps(nb, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


intro = cell("welcome", f"""
    ![MEGADOCK on Colab · 4.2.0]({RAW}/assets/header.svg)

    **Try the example** · Select *Runtime → Run all* to dock chains E and I of [1CGI](https://www.rcsb.org/structure/1CGI).
    Choose a GPU runtime for faster execution. The first build takes a few minutes.

    「ランタイム」から「すべてのセルを実行」を選ぶと、1CGIのE鎖とI鎖を使ってドッキングを試せます。初回のビルドには数分かかります。

    [Project](https://github.com/{REPO}) · [Command guide](https://github.com/akiyamalab/MEGADOCK/blob/{MD_REVISION}/doc/README.md) · [日本語ガイド](https://github.com/akiyamalab/MEGADOCK/blob/{MD_REVISION}/doc/README_ja.md)
""")

inputs = form("choose-inputs", '''
    #@title 1 · Choose structures ｜ 構造の選択
    #@markdown Enter a PDB ID or select `Upload` for a PDB or mmCIF file. Add `:A` or `:A,B` to select chains.
    #@markdown
    #@markdown PDB IDを入力してください。手元のPDB・mmCIFファイルを使う場合は `Upload` を選びます。鎖は `1CGI:E` や `Upload:A,B` のように指定できます。
    receptor = "1CGI:E" #@param ["1CGI:E", "Upload"] {allow-input: true}
    ligand = "1CGI:I" #@param ["1CGI:I", "Upload", "Reuse"] {allow-input: true}
    #@markdown One file, two chains ｜ 同じファイルのA鎖とB鎖を使う場合は、`Upload:A` と `Reuse:B` を指定します。
    #@markdown
    #@markdown Colab Files ｜ アップロード済みの構造は `model.cif:A` のようにファイル名で指定できます。
    #@markdown
    #@markdown Only upload structures you may process in Colab. Clear private outputs before sharing.

    import importlib.util
    import subprocess
    import sys
    from pathlib import Path

    prepared = job = archive = viewer = None
    root = Path.cwd() / "megadock-colab"
    if importlib.util.find_spec("gemmi") is None:
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", "gemmi==0.7.5"], check=True)
''', ["structures.py", "inputs.py"], '''
    prepared = get_inputs(root, receptor, ligand)
    show_inputs(prepared[1])
''')

run = form("run-docking", '''
    #@title 2 · Run docking ｜ ドッキングの実行
    #@markdown **10,800** · PPI prediction ／ 相互作用予測（標準）　 **3,600** · Fast GPU docking ／ 高速ドッキング
    predictions = "10800" #@param ["10800", "3600"]
    #@markdown Both use 3,600 rotations. GPU when available, otherwise CPU. ｜ どちらも3,600回転で計算します。GPUが使えない場合はCPUで計算します。

    job = archive = viewer = None
    if globals().get("prepared") is None:
        raise ValueError("Complete step 1 before running docking.")
''', ["engine.py", "results.py", "display.py"], '''
    job = docking_job(root, prepared, int(predictions))
    show_scores(job)
''')

inspect = form("inspect-poses", '''
    #@title 3 · Explore poses and save ｜ 候補の比較と保存
    #@markdown Click a score to switch poses. Use `Overlay` to compare them. ｜ スコアを選ぶと構造が切り替わります。`Overlay` で複数の候補を重ねて表示できます。
    top_poses = 5 #@param {type:"slider", min:1, max:20, step:1}
    rank = 1 #@param {type:"integer", min:1}
    #@markdown Check to save the ZIP. Rerun just this cell to change ranks or download again.
    #@markdown
    #@markdown ZIPを保存するには、下の欄にチェックを入れてください。順位を変えるときや再度ダウンロードするときは、このセルだけを再実行してください。
    download_zip = False #@param {type:"boolean"}
''', [], '''
    archive = viewer = None
    if globals().get("job") is None:
        raise ValueError("Complete step 2 before opening the viewer.")
    archive, viewer = export_poses(job, top_poses, rank)
    show_export(archive, viewer)
    if download_zip:
        from google.colab import files
        files.download(str(archive))
''')

notes = cell("notes", f"""
    ### Predicting protein interactions with the PPI score ｜ PPIスコア E の見方

    Docking scores rank poses within a protein pair. To compare different pairs, use the PPI score *E*. Under the same conditions, a higher *E* suggests a greater likelihood of interaction. A low *E* does not rule out an interaction.

    同じタンパク質ペアの候補構造を順位付けするときはドッキングスコアを、異なるペアを比較するときはPPIスコア *E* を使います。同じ条件で計算したペアでは、*E* が大きいほど相互作用する可能性が高いと予測されます。*E* が小さくても、相互作用がないとは断定できません。

    <img src="{RAW}/assets/ppi-score.png" width="640" alt="Distribution of PPI scores E across protein pairs" style="background:white;max-width:100%">

    *Distribution of E across protein pairs in the earlier study* ｜ 従来の評価で得られたタンパク質ペア間のPPIスコア E の分布

    | Predict an interaction if ｜ 相互作用ありと予測する条件 | Approximate precision (PPV) ｜ 適合率（陽性的中率）の目安 |
    | :--- | ---: |
    | *E* > 8 | ≈ 10% |
    | *E* > 10 | ≈ 50% |
    | *E* > 12 | ≈ 80% |

    In the earlier benchmark, about 80% of pairs with *E* > 12 were true interactions. Precision depends on the dataset. These figures do not give the probability for an individual pair.

    例えば、従来の評価では、*E* > 12 を満たしたペアのうち、約80%が実際に相互作用していました。適合率はデータセットによって変わります。*E* は個々のペアの結合確率や結合自由エネルギーを表す値ではありません。

    [大上雅史・林孝紀・秋山泰『実験医学』37(9), 1469–1474 (2019)](https://www.yodosha.co.jp/jikkenigaku/book/9784758125208/)

    #### Calculation ｜ E の計算方法

    *E* measures how many population standard deviations the best score lies above the mean of all saved scores. It is undefined when all scores are identical. The table assumes 3,600 rotations × 3 poses with all 10,800 scores.

    *E* は、ドッキングスコアの最高値と平均値の差を、保存した全候補のスコアの標準偏差で割った値です。全候補のスコアが同じ場合は算出できません。表の目安は初期設定（3,600回転 × 各3候補、全10,800件を保存）に対応しています。

    The viewer uses [3Dmol.js](https://3dmol.csb.pitt.edu/) with WebGL. Offline or without WebGL, it switches to a rotatable Cα trace. The ZIP includes mmCIF complexes, PDB copies where possible and chain mappings in `run.json`.

    ZIPには複合体のmmCIFファイルと鎖IDの対応表（`run.json`）が含まれます。PDB形式で表せる場合は、PDBファイルも含まれます。

    **Cite** · [Ohue, BMC Research Notes (2023)](https://doi.org/10.1186/s13104-023-06505-w) · [Ohue et al., Bioinformatics (2014)](https://doi.org/10.1093/bioinformatics/btu532)

    Masahito Ohue · Institute of Science Tokyo · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) · Commercial use requires prior authorization.
""")

legacy = cell("unified-notebook", f"""
    # MEGADOCK on Colab

    [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)]({COLAB})

    [Open the unified notebook]({COLAB}) and choose **Upload** in the receptor or ligand field in step 1.
    You can also use a PDB ID for the other partner.

    [統合版]({COLAB})を開き、手順1の `receptor` または `ligand` 欄で `Upload` を選んでください。受容体とリガンドの両方をアップロードすることもできます。
""")


if __name__ == "__main__":
    run["source"] = "".join(run["source"]).replace(
        "    template = VIEWER_TEMPLATE", "    template = r'''" + source("viewer.html") + "'''"
    ).splitlines(keepends=True)
    write(NAME, [intro, inputs, run, inspect, notes])
    write("MEGADOCK_on_Colab_myPDB.ipynb", [legacy], gpu=False)
