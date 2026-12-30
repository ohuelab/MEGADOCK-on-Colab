![MEGADOCK on Colab 4.2.0](assets/header.svg)

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ohuelab/MEGADOCK-on-Colab/blob/main/MEGADOCK_on_Colab.ipynb)
[Notebook source](MEGADOCK_on_Colab.ipynb) · [日本語](#日本語) · [MEGADOCK source](https://github.com/akiyamalab/MEGADOCK/tree/dd120635bb20efe39d36b67db4c3fa015da0c382) · [Docker Hub](https://hub.docker.com/r/tonets/megadock)

Run protein-protein docking in Google Colab. Choose a PDB ID or upload a PDB or mmCIF file **independently for each partner**. Explore the ranked complexes in 3D and download a ZIP with the structures, scores and run settings.

## Try it

1. [Open the notebook](https://colab.research.google.com/github/ohuelab/MEGADOCK-on-Colab/blob/main/MEGADOCK_on_Colab.ipynb) and select *Runtime → Run all* to try the example. The first run compiles MEGADOCK. Colab uses the GPU if available and falls back to the CPU.
2. For your own structures, type into the `receptor` and `ligand` fields or select `Upload` in either field. Run all cells again.
3. Click a score to view a pose or choose `Overlay` to compare poses. Check `download_zip` and rerun only step 3 to save your results.

![Colab input form with 1CGI chains E and I and the default 10,800 predictions](assets/colab-inputs.jpg)

## Input examples

| Receptor | Ligand | What to expect |
| --- | --- | --- |
| `1CGI:E` | `1CGI:I` | Example using chains E and I from RCSB |
| `1CGI:E` | `Upload` | One PDB ID and one file |
| `Upload` | `Upload` | Two separate PDB or mmCIF files |
| `Upload:A,B` | `Reuse:C` | One upload, with chains A and B against chain C |
| `model.cif:A` | `model.cif:B` | A file already in the Colab working directory (usually `/content`) |

The notebook downloads the deposited asymmetric unit from RCSB. Use an uploaded assembly if you need a specific biological assembly. Chain names are case-sensitive author IDs. An empty chain selection includes every protein chain. The first model supplies standard amino-acid `ATOM` records. Hydrogen, water, heteroatoms and nonstandard residues are excluded. One alternate conformer per residue is retained. Check the reported chain and atom counts before interpreting a run.

RCSB downloads and mmCIF uploads stay in mmCIF throughout docking. You can mix PDB and mmCIF inputs. The notebook omits anisotropic displacement data (including `ANISOU` and `SIGUIJ`) and keeps occupancy and isotropic B factors.

Uploads go to your Colab runtime. Only use structures you may process there. Coordinates appear in the notebook outputs and ZIP. Clear outputs before sharing a notebook with private structures.

## Settings and results

Choose the number of predictions in step 2. Both options sample 3,600 rotations.

| `predictions` | Poses per rotation | Use |
| ---: | ---: | --- |
| `10800` | 3 | Standard docking and PPI prediction (default) |
| `3600` | 1 | Fast GPU docking |

Step 3 shows the top five poses. Change `top_poses` or enter a specific `rank` and rerun just that cell.

Each docking run gets its own directory. The ZIP includes the prepared inputs, raw `.out`, `scores.csv`, `docking.log`, `run.json`, ranked complexes and `viewer.html`. Each pose is saved in mmCIF. The ZIP also includes PDB copies when all selected poses fit the format. Multi-character author chain IDs are retained in mmCIF. If both partners use the same ID, the ligand chain receives a suffix such as `_2`. The manifest records settings, the source revision, checksums and separate chain mappings for mmCIF (`mmcif_chains`) and PDB (`complex_chains`).

If you see `cudaErrorInsufficientDriver` (code 35) in an older copy, open the current notebook above. It checks the CUDA runtime before building. If the check fails, step 2 explains why and continues on CPU. To retry on GPU, use a fresh GPU runtime and run all three steps again.

The [3Dmol.js](https://3dmol.csb.pitt.edu/) viewer shows cartoons or sticks with WebGL and an internet connection. Offline, without WebGL or for structures outside PDB limits, the viewer switches to a Cα trace with the same rotation, zoom, pose selection and overlay controls.

### Predicting protein interactions with the PPI score

Use docking scores to rank poses for one protein pair. Use the PPI score *E* to compare different pairs under the same conditions. Higher *E* suggests a greater likelihood of interaction. A low score does not rule out an interaction.

*E* is the z-score of the highest docking score relative to all saved scores, using the population standard deviation. It is undefined when all scores are identical and does not measure binding free energy. For the historical thresholds below, keep the default 3,600 rotations, three poses per rotation and all 10,800 scores.

<img src="assets/ppi-score.png" width="640" alt="Distribution of PPI scores E across protein pairs in the original study">

*Distribution of E across protein pairs* ｜ タンパク質ペア間の PPIスコア E の分布

| Predict an interaction if | Approximate precision (positive predictive value) |
| :--- | ---: |
| *E* > 8 | 10% |
| *E* > 10 | 50% |
| *E* > 12 | 80% |

For example, about 80% of the pairs with *E* > 12 in the earlier benchmark were true interactions. Precision depends on the dataset. These figures do not give the probability for an individual pair. See [Ohue, Hayashi and Akiyama, Jikken Igaku (2019)](https://www.yodosha.co.jp/jikkenigaku/book/9784758125208/).

## 日本語

[統合版をColabで開く](https://colab.research.google.com/github/ohuelab/MEGADOCK-on-Colab/blob/main/MEGADOCK_on_Colab.ipynb) · [入力画面の例](assets/colab-inputs.jpg) · [MEGADOCKのコマンドガイド](https://github.com/akiyamalab/MEGADOCK/blob/dd120635bb20efe39d36b67db4c3fa015da0c382/doc/README_ja.md)

「ランタイム → すべてのセルを実行」を選ぶと、1CGIのE鎖とI鎖で試せる。初回のビルドには数分かかる。GPUが使える場合は自動で選択される。

1. `receptor` と `ligand` にPDB IDを入力するか、手元のファイルを使う側で `Upload` を選ぶ。鎖を指定する場合は `1CGI:E` や `Upload:A,B` のように入力する。1つのファイルのA鎖とB鎖を使う場合は `Upload:A` と `Reuse:B` を指定する。Colabの「ファイル」に追加済みなら `model.cif:A` のようにファイル名で指定できる。
2. `predictions` は、PPI予測には標準の `10800`、GPUでの高速ドッキングには `3600` を選ぶ。どちらも3,600回転で、それぞれ各回転の上位3件または1件を保存する。
3. スコアを選ぶと候補構造が切り替わる。重ね合わせには `Overlay` を使う。結果を保存するには `download_zip` にチェックを入れ、最後のコードセルだけを再実行する。

RCSBから取得した構造とアップロードしたmmCIFは、鎖を選んだ後もmmCIFのまま計算する。PDBとmmCIFの組み合わせも指定できる。計算対象は最初のモデルに含まれる標準アミノ酸の重原子である。異方性変位の情報（`ANISOU`、`SIGUIJ` など）は除外し、占有率と等方性B因子は保持する。

ZIPには複合体のmmCIFを収録し、PDBの書式に収まる場合はPDBも収録する。複数文字の鎖IDはmmCIFに保持し、受容体と重複するリガンドの鎖IDには `_2` などを付ける。各形式の鎖IDの対応は `run.json` で確認できる。

旧版で `cudaErrorInsufficientDriver`（コード35）が出た場合は、最新版を開き直す。最新版はビルド前にCUDAの動作を確認し、GPUを使用できないときは理由を表示してCPUで計算を続行する。

非公開の構造を扱う場合は、Colabでの処理が許可されていることを確認し、ノートブックを共有する前に出力を消去する。

### PPIスコア E による相互作用予測

同じタンパク質ペアの候補構造を順位付けするときはドッキングスコアを、異なるペアを比較するときはPPIスコア *E* を使う。同じ条件で計算したペアでは、*E* が大きいほど相互作用する可能性が高いと予測される。*E* が小さくても、相互作用がないとは断定できない。

*E* は、最高点が保存された候補の平均を標準偏差の何倍上回るかを表す。以下は、初期設定（3,600回転 × 各3候補、全10,800件を保存）で相互作用を予測する際の目安である。[PPIスコアの分布図](assets/ppi-score.png)も参照。

| 相互作用ありと予測する条件 | 適合率（陽性的中率）の目安 |
| :--- | ---: |
| *E* > 8 | 約10% |
| *E* > 10 | 約50% |
| *E* > 12 | 約80% |

例えば、従来の評価で *E* > 12 を満たしたペアのうち、約80%が実際に相互作用するペアであった。適合率はデータセットによって変わる。個々のペアの結合確率を表すものではない。

出典　[大上雅史・林孝紀・秋山泰『実験医学』37(9), 1469–1474 (2019)](https://www.yodosha.co.jp/jikkenigaku/book/9784758125208/)

## Development

The [notebook](MEGADOCK_on_Colab.ipynb) embeds its helpers and checks out [MEGADOCK `dd12063`](https://github.com/akiyamalab/MEGADOCK/commit/dd120635bb20efe39d36b67db4c3fa015da0c382), which adds native mmCIF support after the 4.2.0 release. It uses the native CPU or CUDA FFT implementation. No FFTW, cuFFT or CUDA Samples installation is needed. The former [myPDB notebook](MEGADOCK_on_Colab_myPDB.ipynb) keeps old bookmarks working by linking to the unified notebook.

Edit `src/` and `build_notebook.py`, then run `python3 build_notebook.py`. With Gemmi and IPython installed, run `python3 tests/smoke.py /path/to/MEGADOCK` against the pinned checkout built with `make cpu`. This test replaces the file picker and network calls with local data and runs MEGADOCK and decoygen. Run `python3 tests/cuda.py` with g++ to test device selection, including the driver mismatch, without a GPU.

## Credits and license

Developed by Masahito Ohue, Institute of Science Tokyo. The header illustration uses the backbone coordinates of [PDB 1CGI](https://www.rcsb.org/structure/1CGI).

- Ohue M. [MEGADOCK-on-Colab: an easy-to-use protein-protein docking tool on Google Colaboratory](https://doi.org/10.1186/s13104-023-06505-w). *BMC Research Notes* 16, 229 (2023).
- Ohue M et al. [MEGADOCK 4.0: an ultra-high-performance protein-protein docking software for heterogeneous supercomputers](https://doi.org/10.1093/bioinformatics/btu532). *Bioinformatics* 30, 3281-3283 (2014).

MEGADOCK and MEGADOCK-on-Colab are licensed under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Commercial use of either software or its derivatives requires prior authorization. Contact [Ahead Biocomputing, Co. Ltd.](https://ahead-biocomputing.co.jp/en/) for commercial licensing.
