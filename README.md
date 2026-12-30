![MEGADOCK on Colab 4.2.0](assets/header.svg)

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ohuelab/MEGADOCK-on-Colab/blob/main/MEGADOCK_on_Colab.ipynb)
[Notebook source](MEGADOCK_on_Colab.ipynb) · [日本語](#日本語) · [MEGADOCK 4.2.0](https://github.com/akiyamalab/MEGADOCK/releases/tag/4.2.0) · [Docker Hub](https://hub.docker.com/r/tonets/megadock)

Run protein-protein docking in Google Colab. Choose a PDB ID or upload a PDB or mmCIF file **independently for each partner**. Explore the ranked complexes in 3D and download a ZIP with the structures, scores and run settings.

## Try it

1. [Open the notebook](https://colab.research.google.com/github/ohuelab/MEGADOCK-on-Colab/blob/main/MEGADOCK_on_Colab.ipynb). For faster runs, choose a GPU under *Runtime → Change runtime type*. CPU runtimes also work.
2. Choose the inputs in step 1. For the bundled settings, leave `1CGI:E` and `1CGI:I` unchanged. Set `rotations` to `24` for a quick test or leave it at `3600` for the original sampling.
3. Select *Runtime → Run all*. If prompted, choose one file for the receptor, then one for the ligand. The first run compiles MEGADOCK. Later runs reuse the build in the same runtime.
4. Click a score to switch poses or select **Overlay** to compare them. Check `download_zip` and rerun step 3 to save your results before the runtime closes.

## Input examples

| Source | ID or file | File chains | Result |
| --- | --- | --- | --- |
| PDB ID | `1CGI:E` | Ignored | Chain E from RCSB |
| PDB ID | `1CGI:E,I` | Ignored | Both chains as one partner |
| Upload | Ignored | Blank | All protein chains from one PDB or mmCIF file |
| Upload | Ignored | `A,B` | Two chains from the uploaded structure |
| Runtime file | `model.cif` | `A` | Chain A of a file already in the Colab working directory |
| Reuse receptor file | Ignored | `I` | Chain I of the original receptor input, without a second upload |

For example, to dock a downloaded receptor against a local ligand, keep the receptor on **PDB ID** and switch only the ligand to **Upload**. To split a single file, upload it for the receptor, select its chain and use **Reuse receptor file** for the ligand with a different chain.

For repeated runs, upload a file once using Colab's Files pane. Choose **Runtime file** and enter just the filename in the ID or file field. The file must be in the current working directory (usually `/content`). This also works if your browser cannot display the upload prompt.

The notebook downloads the deposited asymmetric unit from RCSB. Use an uploaded assembly if you need a specific biological assembly. Chain names are case-sensitive author IDs. An empty chain selection includes every protein chain. The first model supplies standard amino-acid `ATOM` records. Hydrogen, water, heteroatoms and nonstandard residues are excluded. One alternate conformer per residue is retained. Check the reported chain and atom counts before interpreting a run.

Uploads go to your Colab runtime. Only use structures you may process there. Coordinates appear in the notebook outputs and ZIP. Clear outputs before sharing a notebook with private structures.

## Settings and results

| Setting | Default | Use |
| --- | --- | --- |
| `device` | Auto | Try a supported NVIDIA GPU and CUDA compiler, with CPU fallback. Select GPU to require it. |
| `rotations` | 3600 | Use 24 or 360 for tests, 3600 for standard sampling or 54000 for finer sampling. |
| `poses_per_rotation` | 3 | Retain up to three translations at each orientation. Use 1 for the fast single-GPU path. |
| `max_poses` | 0 | Save all predictions, or specify a smaller positive count. |
| `top_poses` / `rank` | 5 / 1 | Export the top poses plus a specific rank. Rerun only step 3 to change these. |

Each docking run gets its own directory. The ZIP includes the prepared inputs, raw `.out`, `scores.csv`, `docking.log`, `run.json`, ranked complex PDB files and `viewer.html`. The manifest records settings, the source revision, file checksums and chain mappings.

The [3Dmol.js](https://3dmol.csb.pitt.edu/) viewer shows cartoons or sticks with WebGL and an internet connection. Offline or without WebGL, the viewer switches to a Cα trace with the same rotation, zoom, pose selection and overlay controls.

### Predicting protein interactions with the PPI score

Use docking scores to rank poses for one protein pair. Use the PPI score *E* to compare different pairs under the same conditions. Higher *E* suggests a greater likelihood of interaction. A low score does not rule out an interaction.

*E* is the z-score of the highest docking score relative to all saved scores, using the population standard deviation. It is undefined when all scores are identical and does not measure binding free energy. For the historical thresholds below, keep the default 3,600 rotations, three poses per rotation and all 10,800 scores.

| Predict an interaction if | Approximate precision (positive predictive value) |
| :--- | ---: |
| *E* > 8 | 10% |
| *E* > 10 | 50% |
| *E* > 12 | 80% |

For example, about 80% of the pairs with *E* > 12 in the earlier benchmark were true interactions. Precision depends on the dataset. These figures from the [original notebook](https://github.com/ohuelab/MEGADOCK-on-Colab/blob/2ee20cf7548d6f98254bcdbcf277f66f51e7a650/MEGADOCK_on_Colab.ipynb) do not give the probability for an individual pair. See [Ohue, Hayashi and Akiyama, Jikken Igaku (2019)](https://www.yodosha.co.jp/jikkenigaku/book/9784758125208/).

For multiple poses per rotation, use the same device type for comparisons. MEGADOCK 4.2.0 [ranks all translations on CPU](https://github.com/akiyamalab/MEGADOCK/blob/4.2.0/src/fft_process.cu#L558-L575). The [GPU implementation](https://github.com/akiyamalab/MEGADOCK/blob/4.2.0/src/fft_process.cu#L1060-L1107) retains one maximum per block of 512 grid points before ranking. This can change lower ranks and *E* even when the best pose agrees.

## 日本語

[統合版をColabで開く](https://colab.research.google.com/github/ohuelab/MEGADOCK-on-Colab/blob/main/MEGADOCK_on_Colab.ipynb) · [MEGADOCKのコマンドガイド](https://github.com/akiyamalab/MEGADOCK/blob/4.2.0/doc/README_ja.md)

受容体とリガンドの入力方法を、それぞれの欄で選べます。初期設定のまま「ランタイム → すべてのセルを実行」を選ぶと、1CGIのE鎖とI鎖を使って計算できます。初回はビルドに数分かかります。

1. PDB IDで指定する場合は、`1CGI:E` のように入力します。複数の鎖をまとめて使う場合は、`1CGI:E,I` のように指定します。
2. 手元のファイルを使う場合は、その側の入力方法を `Upload` に変更します。ファイルの鎖名欄を空欄にすると、すべてのタンパク質鎖が選ばれます。1つのファイルから異なる鎖を取り出す場合は、リガンド側で `Reuse receptor file` を選びます。
3. Colab左側の「ファイル」から作業ディレクトリ（通常は `/content`）にアップロードした場合は、`Runtime file` を選び、`model.pdb` のようにファイル名のみを入力します。同じランタイム内では、再度アップロードせずに使えます。
4. 上位候補は、スコアをクリックすると切り替わります。重ねて比較するときは `Overlay` を選びます。WebGLが使えない場合やオフラインの場合も、Cα原子を結んだ構造を回転・比較できます。`download_zip` にチェックを入れ、最後のセルだけを再実行すると、結果をまとめて保存できます。

計算には、最初のモデルに含まれる標準アミノ酸の重原子を使います。非公開の構造を扱う場合は、Colabでの処理が許可されていることを確認し、ノートブックを共有する前に出力を消去してください。

### PPIスコア E による相互作用予測

同じタンパク質ペアの候補構造を順位付けするときはドッキングスコアを、異なるペアを比較するときはPPIスコア *E* を使います。同じ条件で計算したペアでは、*E* が大きいほど相互作用する可能性が高いと予測されます。*E* が小さくても、相互作用がないとは断定できません。

*E* は、最高点が保存された候補の平均を標準偏差の何倍上回るかを表します。以下は、初期設定（3,600回転 × 各3候補、全10,800件を保存）で相互作用を予測する際の目安です。

| 相互作用ありと予測する条件 | 適合率（陽性的中率）の目安 |
| :--- | ---: |
| *E* > 8 | 約10% |
| *E* > 10 | 約50% |
| *E* > 12 | 約80% |

例えば、従来の評価で *E* > 12 を満たしたペアのうち、約80%が実際に相互作用するペアでした。適合率はデータセットによって変わります。個々のペアの結合確率を表すものではありません。

1回転あたり2候補以上を残す場合、CPU版はすべての格子点を、GPU版は512格子点ごとの最高点を順位付けの対象にします。順位やPPIスコアを比較する際は、計算条件に加えてデバイスの種類もそろえてください。

出典　[旧版ノートブック](https://github.com/ohuelab/MEGADOCK-on-Colab/blob/2ee20cf7548d6f98254bcdbcf277f66f51e7a650/MEGADOCK_on_Colab.ipynb) · [大上雅史・林孝紀・秋山泰『実験医学』37(9), 1469–1474 (2019)](https://www.yodosha.co.jp/jikkenigaku/book/9784758125208/)

## Development

The [notebook](MEGADOCK_on_Colab.ipynb) embeds its helpers and checks out the pinned 4.2.0 source revision. It uses the native CPU or CUDA FFT implementation. No FFTW, cuFFT or CUDA Samples installation is needed. The former [myPDB notebook](MEGADOCK_on_Colab_myPDB.ipynb) keeps old bookmarks working by linking to the unified notebook.

Edit `src/` and `build_notebook.py`, then run `python3 build_notebook.py`. With Gemmi and IPython installed, run `python3 tests/smoke.py /path/to/MEGADOCK` against a 4.2.0 checkout built with `make cpu`. This test replaces the file picker and network calls with local data and runs MEGADOCK and decoygen.

## Credits and license

Developed by Masahito Ohue, Institute of Science Tokyo. The header illustration uses the backbone coordinates of [PDB 1CGI](https://www.rcsb.org/structure/1CGI).

- Ohue M. [MEGADOCK-on-Colab: an easy-to-use protein-protein docking tool on Google Colaboratory](https://doi.org/10.1186/s13104-023-06505-w). *BMC Research Notes* 16, 229 (2023).
- Ohue M et al. [MEGADOCK 4.0: an ultra-high-performance protein-protein docking software for heterogeneous supercomputers](https://doi.org/10.1093/bioinformatics/btu532). *Bioinformatics* 30, 3281-3283 (2014).

MEGADOCK and MEGADOCK-on-Colab are licensed under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Commercial use of either software or its derivatives requires prior authorization. Contact [Ahead Biocomputing, Co. Ltd.](https://ahead-biocomputing.co.jp/en/) for commercial licensing.
