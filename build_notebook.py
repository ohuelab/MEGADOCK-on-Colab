"""Assemble a standalone Colab notebook. Requires only the Python standard library."""

import json
from pathlib import Path
from textwrap import dedent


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

    「ランタイム → すべてのセルを実行」で、1CGIのE鎖とI鎖を使った計算を試せます。初回のみビルドに数分かかります。

    [Project](https://github.com/{REPO}) · [Command guide](https://github.com/akiyamalab/MEGADOCK/blob/4.2.0/doc/README.md) · [日本語ガイド](https://github.com/akiyamalab/MEGADOCK/blob/4.2.0/doc/README_ja.md)
""")

inputs = form("choose-inputs", '''
    #@title 1 · Choose structures ｜ 構造を選ぶ
    #@markdown **PDB ID** · Enter `1CGI:E` for one chain, `1CGI:E,I` for two, or `1CGI` for all protein chains. Chain IDs are case-sensitive.
    #@markdown
    #@markdown **Upload** · Choose a PDB or mmCIF file when prompted. Enter chain IDs such as `A,B` in the file chains field or leave it blank for all.
    #@markdown
    #@markdown **Runtime file** · Already uploaded via Colab’s Files pane? Enter the filename, e.g. `model.pdb`, in the ID or file field.
    #@markdown
    #@markdown 手元のファイルを使う側だけ `Upload` を選びます。Colabの「ファイル」に追加済みなら `Runtime file` を選び、ファイル名を入力します。鎖名は空欄で全鎖を使います。
    #@markdown
    #@markdown **Receptor** · 受容体
    receptor_source = "PDB ID" #@param ["PDB ID", "Upload", "Runtime file"]
    receptor_id_or_file = "1CGI:E" #@param {type:"string"}
    receptor_file_chains = "" #@param {type:"string"}
    #@markdown **Ligand** · リガンド
    #@markdown
    #@markdown To split one structure, choose `Reuse receptor file` and specify the ligand chains below.
    #@markdown 受容体と同じファイルを使う場合は `Reuse receptor file` を選び、`ligand_file_chains` に鎖名を指定します。
    ligand_source = "PDB ID" #@param ["PDB ID", "Upload", "Runtime file", "Reuse receptor file"]
    ligand_id_or_file = "1CGI:I" #@param {type:"string"}
    ligand_file_chains = "" #@param {type:"string"}
    #@markdown Only the first model and standard protein heavy atoms are used. Upload only data you may process in Colab. Clear outputs before sharing private structures.

    import importlib.util
    import subprocess
    import sys
    from pathlib import Path

    prepared = job = archive = viewer = None
    root = Path.cwd() / "megadock-colab"
    if importlib.util.find_spec("gemmi") is None:
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", "gemmi==0.7.5"], check=True)
''', ["structures.py", "inputs.py"], '''
    prepared = get_inputs(root, (receptor_source, receptor_id_or_file, receptor_file_chains),
                          (ligand_source, ligand_id_or_file, ligand_file_chains))
    show_inputs(prepared[1])
''')

run = form("run-docking", '''
    #@title 2 · Run docking ｜ ドッキングを実行する
    #@markdown **Auto** uses a compatible NVIDIA GPU when available, otherwise CPU. Select GPU to require CUDA.
    #@markdown
    #@markdown **Original settings** · 3,600 rotations × 3 poses = 10,800 predictions. Use 1 pose per rotation for the fast GPU path. Use 24 rotations for a quick test.
    #@markdown
    #@markdown 従来の設定は3,600回転、各回転3候補です。動作確認には24回転、GPUで速度を重視する場合は各回転1候補を選びます。
    device = "Auto" #@param ["Auto", "GPU", "CPU"]
    rotations = "3600" #@param ["24", "360", "3600", "54000"]
    poses_per_rotation = 3 #@param {type:"integer", min:1, max:100}
    #@markdown `max_poses` limits the number of saved rows. Use `0` to keep all. 0で全候補を保存します。
    max_poses = 0 #@param {type:"integer", min:0}
    output_name = "dock.out" #@param {type:"string"}

    job = archive = viewer = None
    if globals().get("prepared") is None:
        raise ValueError("Complete step 1 before running docking.")
''', ["engine.py", "results.py", "display.py"], '''
    job = docking_job(root, prepared, device, int(rotations), poses_per_rotation,
                      max_poses, output_name.strip())
    show_scores(job)
''')

inspect = form("inspect-poses", '''
    #@title 3 · Explore poses and save ｜ 候補を比較して保存する
    #@markdown Select a score to switch poses. **Overlay** compares the exported poses. Set `rank` to include a specific result outside the top list.
    #@markdown
    #@markdown 表示する上位件数と、個別に見たい順位を選べます。このセルだけ再実行すれば、ドッキングをやり直さずに表示や保存対象を変えられます。
    top_poses = 5 #@param {type:"slider", min:1, max:20, step:1}
    rank = 1 #@param {type:"integer", min:1}
    #@markdown ZIP · Complex PDBs, prepared inputs, raw results, scores.csv, run.json, log and 3D viewer. To save the ZIP to your computer, check the box before running this cell.
    #@markdown
    #@markdown ダウンロードするには、下の欄にチェックを入れてこのセルを実行します。ランタイムの終了前に保存してください。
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

notes = cell("notes", """
    ### Predicting protein interactions with the PPI score ｜ PPIスコア E の見方

    Docking scores rank poses within a protein pair. To compare different pairs, use the PPI score *E*. Under the same conditions, a higher *E* suggests a greater likelihood of interaction. A low *E* does not rule out an interaction.

    同じタンパク質ペアの候補構造を順位付けするにはドッキングスコアを、異なるペアを比較するにはPPIスコア *E* を使う。同じ条件で計算したペアでは、*E* が大きいほど相互作用する可能性が高いと予測される。*E* が小さくても、相互作用がないとは断定できない。

    | Predict an interaction if ｜ 相互作用ありと予測する条件 | Approximate precision (PPV) ｜ 適合率（陽性的中率）の目安 |
    | :--- | ---: |
    | *E* > 8 | ≈ 10% |
    | *E* > 10 | ≈ 50% |
    | *E* > 12 | ≈ 80% |

    In the earlier benchmark, about 80% of pairs with *E* > 12 were true interactions. Precision depends on the dataset. These figures do not give the probability for an individual pair.

    例えば、従来の評価で *E* > 12 を満たしたペアのうち、約80%が実際に相互作用するペアであった。適合率はデータセットによって変わる。*E* は個々のペアの結合確率や結合自由エネルギーを示す値ではない。

    [Original notebook](https://github.com/ohuelab/MEGADOCK-on-Colab/blob/2ee20cf7548d6f98254bcdbcf277f66f51e7a650/MEGADOCK_on_Colab.ipynb) · [大上雅史・林孝紀・秋山泰『実験医学』37(9), 1469–1474 (2019)](https://www.yodosha.co.jp/jikkenigaku/book/9784758125208/)

    #### Calculation and comparison ｜ 計算と比較の条件

    *E* measures how many population standard deviations the best score lies above the mean of all saved scores. It is undefined when all scores are identical. The table assumes 3,600 rotations × 3 poses with all 10,800 scores. Keep the device type fixed because the CPU and GPU select multiple poses differently.

    *E* は、最高点が保存された候補の平均を標準偏差の何倍上回るかを表す。全スコアが同じ場合は算出できない。表の目安は初期設定（3,600回転 × 各3候補、全10,800件を保存）に対応する。1回転あたり2候補以上を残すときはCPU版とGPU版で候補の選び方が異なるため、比較時にはデバイスの種類もそろえる。

    The viewer uses [3Dmol.js](https://3dmol.csb.pitt.edu/) with WebGL. Offline or without WebGL, it switches to a rotatable Cα trace. The ZIP includes the complex PDBs and their chain IDs in `run.json`.

    **Cite** · [Ohue, BMC Research Notes (2023)](https://doi.org/10.1186/s13104-023-06505-w) · [Ohue et al., Bioinformatics (2014)](https://doi.org/10.1093/bioinformatics/btu532)

    Masahito Ohue · Institute of Science Tokyo · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) · Commercial use requires prior authorization.
""")

legacy = cell("unified-notebook", f"""
    # MEGADOCK on Colab

    [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)]({COLAB})

    [Open the unified notebook]({COLAB}) and select **Upload** for one or both structures in step 1.
    You can also use a PDB ID for the other partner.

    [統合版を開く]({COLAB}) → 手順1で、ファイルを使う側の入力方法に `Upload` を選んでください。受容体とリガンドの両方をアップロードすることもできます。
""")


if __name__ == "__main__":
    run["source"] = "".join(run["source"]).replace(
        "    template = VIEWER_TEMPLATE", "    template = r'''" + source("viewer.html") + "'''"
    ).splitlines(keepends=True)
    write(NAME, [intro, inputs, run, inspect, notes])
    write("MEGADOCK_on_Colab_myPDB.ipynb", [legacy], gpu=False)
