"""Compact HTML outputs. These run in the Colab output frame, without a widget server."""

from html import escape
import json
from uuid import uuid4

from IPython.display import HTML, display


def pose_viewer(receptor, poses, start):
    template = VIEWER_TEMPLATE
    choices = "".join(
        f'<button class="ranking" type="button" aria-pressed="{str(p["rank"] == start).lower()}">'
        f'<span>#{p["rank"]}</span><b>{p["score"]:,.2f}</b></button>'
        for p in poses)
    data = json.dumps(dict(receptor=receptor, poses=poses, start=start),
                      allow_nan=False, separators=(",", ":")).replace("<", r"\u003c")
    return (template.replace("VIEW_ID", "md-" + uuid4().hex)
            .replace("RANKS_HTML", choices).replace("DATA_JSON", data))


def show_scores(job):
    scores, meta = job["scores"], job["meta"]
    lo, hi = min(scores), max(scores)
    counts = [0] * 36
    for score in scores:
        i = int((score - lo) / (hi - lo or 1) * len(counts))
        counts[min(i, len(counts)-1)] += 1
    bars = "".join(
        f'<div title="{n:,} poses" style="flex:1;height:{100*n/max(counts):.1f}%;'
        f'background:{"#ed923c" if i == len(counts)-1 else "#13918a"};border-radius:2px 2px 0 0"></div>'
        for i, n in enumerate(counts))
    e = meta["ppi_score"]
    metrics = [("Best score", f"{scores[0]:,.2f}"), ("PPI score · E", f"{e:.4f}" if e is not None else "Undefined"),
               ("Saved poses", f"{len(scores):,}"), ("Run time", f"{meta['run']['seconds']:.2f} s")]
    cards = "".join(
        f'<div style="flex:1 1 110px"><span style="font-size:12px;color:#b8d5df">{k}</span>'
        f'<div style="font-weight:650;font-size:21px">{v}</div></div>' for k, v in metrics)
    settings = meta["run"]["settings"]
    if e is None:
        note = ("E is undefined because all saved scores are identical."
                "<br>保存したスコアの標準偏差が0のため、E は算出できない。")
    elif settings["rotations"] < 3600:
        note = ("This short run is for testing only. Use the default settings for PPI screening."
                "<br>今回は動作確認用の計算。相互作用の予測には初期設定を推奨。")
    else:
        note = ("Among pairs tested under the same conditions, a higher <i>E</i> suggests a more likely interaction."
                "<br>同じ条件で比較した場合、PPIスコア <i>E</i> が大きいペアほど相互作用する可能性が高いと予測される。")
        if (settings["rotations"], settings["per_rotation"], len(scores)) != (3600, 3, 10800):
            note += ("<br>The reference thresholds below assume 3,600 rotations × 3 poses with all 10,800 scores."
                     "<br>末尾の表は、3,600回転で各3候補を残し、全10,800件を使う場合の目安。")
    display(HTML(f"""
    <div style="font:14px/1.5 system-ui;color:#153449;background:#f2f7f9;border-radius:12px;overflow:hidden">
      <div style="display:flex;flex-wrap:wrap;background:#0b2438;color:white;padding:15px 20px;gap:12px">{cards}</div>
      <div style="padding:14px 20px">
        <b>Docking score distribution</b> &nbsp; · &nbsp; {escape(meta['engine']['gpu'] or 'CPU')}
        &nbsp; · &nbsp; {settings['rotations']:,} rotations &nbsp; · &nbsp; {settings['per_rotation']} per rotation
        <div style="height:70px;display:flex;align-items:flex-end;gap:2px;border-bottom:1px solid #a5bac3">{bars}</div>
        <div style="display:flex;justify-content:space-between;font-size:12px"><span>{lo:,.2f}</span><span>{hi:,.2f}</span></div>
        <div style="margin-top:10px;border-left:3px solid #13918a;padding-left:10px">{note}</div>
      </div>
    </div>"""))


def show_export(archive, viewer):
    size = archive.stat().st_size / 1_048_576
    print(f"ZIP ready  ·  {size:.2f} MiB  ·  {archive}")
    if len(viewer) <= 5_000_000:
        display(HTML(viewer))
    else:
        print("Large complex. Open viewer.html from the ZIP or reduce the number of poses.")
