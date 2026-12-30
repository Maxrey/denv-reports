"""Static report site for the significant features of the DENV endometabolome.

Reads one CSV per ionisation mode plus the PNG figures and writes a site ready
for GitHub Pages:

    index.html, pos/index.html, pos/003.html, neg/index.html, neg/001.html, img/..., style.css, app.js

Optional: annotations.csv with columns
    mode,id,name,formula,adduct,level,comment
Nothing about annotation is shown while that file is missing or a feature has no row.
"""
import html
import json
import math
import shutil
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
TITLE = "Endometabolome of dengue-infected cells"
MODES = {"pos": "ESI+", "neg": "ESI\u2212"}
PLOTS = [
    ("boxplot", "Boxplot"),
    ("xic", "Extracted ion chromatogram"),
    ("intplot", "Peak area vs. injection order"),
    ("dilplot", "QC dilution plot"),
]
esc = lambda s: html.escape(str(s), quote=True)


# ---------------------------------------------------------------- data
def load(csvs, annotations=None):
    notes = {}
    if annotations and Path(annotations).exists():
        a = pd.read_csv(annotations, dtype=str).fillna("")
        notes = {(r["mode"].strip().lower(), int(r["id"])): r.to_dict() for _, r in a.iterrows()}
    feats = []
    for mode, path in csvs.items():
        for r in pd.read_csv(path).sort_values("id").to_dict("records"):
            r.update(mode=mode, code=f"{int(r['id'])}" + ("-NEG" if mode == "neg" else ""), slug=f"{int(r['id']):03d}",
                     note=notes.get((mode, int(r["id"]))))
            feats.append(r)
    return feats


# ---------------------------------------------------------------- formatting
def num(x):
    if x is None or pd.isna(x):
        return "\u2013"
    return f"{x:,.0f}" if abs(x) >= 10 or x == 0 else f"{x:.1f}"


def fc(x):
    if math.isinf(x):
        return "\u221e"
    return "0" if x == 0 else f"{x:.2f}"


def pval(x):
    m, e = f"{x:.2e}".split("e")
    return f"{x:.4f}" if x >= 0.001 else f"{m} \u00d7 10<sup>\u2212{abs(int(e))}</sup>"


up = lambda f: f["fc_median_inf_vs_cc"] > 1


# ---------------------------------------------------------------- fragments
def home_body(feats, urls):
    cards = ""
    for m, name in (("pos", "Positive mode"), ("neg", "Negative mode")):
        fs = [f for f in feats if f["mode"] == m]
        if fs:
            cards += (f'<a href="{urls[m]}"><b>{name}</b><span>{MODES[m]}</span><strong>{len(fs)} features</strong></a>')
    return f"""
<header class="top"><h1>{TITLE}</h1>
<p>Reports of the metabolic features that change significantly between infected and control cells.</p></header>
<nav class="modes" aria-label="Ionisation mode">{cards}</nav>"""


def index_body(feats, mode, url):
    fs = [f for f in feats if f["mode"] == mode]
    n_up = sum(map(up, fs))
    any_note = any(f["note"] for f in fs)
    odd = any(math.isinf(f["fc_median_inf_vs_cc"]) or f["fc_median_inf_vs_cc"] == 0 for f in fs)
    rows = [{"c": f["code"], "i": int(f["id"]), "mz": round(f["mz"], 4), "rt": round(f["rt"], 2),
             "fc": "inf" if math.isinf(f["fc_median_inf_vs_cc"]) else round(f["fc_median_inf_vs_cc"], 4),
             "p": f["p_value_adj"], "n": f["feature"], "u": url(f),
             **({"a": f["note"]["name"]} if f["note"] else {})} for f in fs]
    data = json.dumps(rows, separators=(",", ":")).replace("<", "\\u003c")
    name = {"pos": "Positive mode", "neg": "Negative mode"}[mode]
    return f"""
<div class="index" data-mode="{mode}"><header class="top"><h1>{name} ({MODES[mode]})</h1>
<p>{len(fs)} features change significantly: {len(fs) - n_up} are lower in infected cells and {n_up} are higher.
Select a feature to open its report.</p></header>
<section class="tools" aria-label="Filters">
<label class="find">Search by RT, <em>m/z</em> or ID<input id="q-{mode}" type="search" autocomplete="off"></label>
<fieldset><legend>In infected cells</legend>
<label><input type="radio" name="dir-{mode}" value="" id="d0-{mode}" checked><span>All</span></label>
<label><input type="radio" name="dir-{mode}" value="up" id="d1-{mode}"><span><i class="up">\u25b2</i> Higher <small>{n_up}</small></span></label>
<label><input type="radio" name="dir-{mode}" value="down" id="d2-{mode}"><span><i class="down">\u25bc</i> Lower <small>{len(fs) - n_up}</small></span></label></fieldset>
</section>
<p class="count" aria-live="polite"></p>
<div class="scroll"><table class="list"><thead><tr>
<th data-k="i"><button type="button">ID</button></th>{'<th data-k="a"><button type="button">Annotation</button></th>' if any_note else ''}
<th data-k="rt" class="n"><button type="button">RT (min)</button></th>
<th data-k="mz" class="n"><button type="button"><em>m/z</em></button></th>
<th data-k="fc" class="n"><button type="button">Fold change</button></th>
<th data-k="p" class="n"><button type="button">Adj. p-value</button></th></tr></thead><tbody></tbody></table></div>
<p class="fine">Fold change is the median peak area in infected cells divided by the median in control cells.
{"A value of 0 or \u221e means the median area was zero in one of the groups." if odd else ""}</p>
<script type="application/json" class="data">{data}</script></div>"""


def report_body(f, feats, url, home, img):
    same = [g for g in feats if g["mode"] == f["mode"]]
    i = same.index(f)
    prev, nxt = (same[i - 1] if i else None), (same[i + 1] if i + 1 < len(same) else None)
    link = lambda g, t: f'<a href="{url(g)}">{t.format(g["code"])}</a>' if g else "<span></span>"
    x = f["fc_median_inf_vs_cc"]
    if math.isinf(x):
        verdict = "Median area is zero in control cells"
    elif x == 0:
        verdict = "Median area is zero in infected cells"
    else:
        verdict = f"{fc(x)} times the control median"
    word, cls, arrow = ("Higher", "up", "\u25b2") if up(f) else ("Lower", "down", "\u25bc")

    note = ""
    if f["note"]:
        a = f["note"]
        parts = [(k, a.get(c, "")) for k, c in (("Formula", "formula"), ("Adduct", "adduct"),
                                               ("Identification level", "level"), ("Comment", "comment"))]
        note = (f'<section class="note"><h2>{esc(a["name"])}</h2><p>'
                + " \u00b7 ".join(f"{k}: {esc(v)}" for k, v in parts if v) + "</p></section>")

    groups = [
        ("Median peak area", [("Control", num(f["median_cc"])), ("Infected", num(f["median_inf"]))]),
        ("Infected vs. control", [("Fold change", fc(x)), ("Adj. p-value", pval(f["p_value_adj"]))]),
        ("Highest area for blanks (raw data matrix)", [("Process, control", num(f["max_pb_cc_raw"])),
                                        ("Process, infected", num(f["max_pb_inf_raw"])),
                                        ("Solvent", num(f["max_sv_raw"]))]),
    ]
    first = lambda i: ' class="g"' if i == 0 else ""
    stats = ("<table><thead><tr>" + "".join(f'<th colspan="{len(v)}" class="g" scope="colgroup">{t}</th>' for t, v in groups)
             + "</tr><tr>" + "".join(f'<th scope="col"{first(i)}>{k}</th>' for _, v in groups for i, (k, _) in enumerate(v))
             + "</tr></thead><tbody><tr>"
             + "".join(f'<td{first(i)}><b>{y}</b></td>'
                       for t, v in groups for i, (k, y) in enumerate(v)) + "</tr></tbody></table>")

    cards = ""
    for kind, title in PLOTS:
        src = img(f, kind)
        pic = (f'<button type="button" class="zoom" aria-label="Enlarge: {title}"><img src="{src}" loading="lazy" '
               f'alt="{title} for ID {f["code"]}"></button>' if src
               else '<div class="none">Plot not available</div>')
        cards += f"<figure><h3>{title}</h3>{pic}</figure>"

    return f"""
<nav class="pager" aria-label="Features"><a href="{home}">All {MODES[f["mode"]]} features</a>
<span>{link(prev, "\u2190 ID {}")}{link(nxt, "ID {} \u2192")}</span></nav>
<header class="feat"><div><h1>ID {f['code']}</h1>
<p>RT {f['rt']:.2f} min \u00b7 <em>m/z</em> {f['mz']:.4f} \u00b7 {MODES[f['mode']]}</p></div>
<p class="verdict"><b><i class="{cls}">{arrow}</i> {word} in infected cells</b><span>{verdict}</span></p></header>
{note}<section class="stats" aria-label="Statistics">{stats}</section>
<section class="plots">{cards}</section>"""


# ---------------------------------------------------------------- pages
FONT = ('<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:'
        'ital,wght@0,400;0,500;0,600;1,400&display=swap" media="print" onload="this.media=\'all\'">')


def bar(home, urls):
    return (f'<div class="bar"><a href="{home}">DENV endometabolome</a><nav>'
            + "".join(f'<a href="{urls[m]}">{MODES[m]}</a>' for m in urls) + "</nav></div>")


DIALOG = '<dialog id="big"><button type="button" id="shut">Close</button><img alt=""></dialog>'


def page(title, body, base, modes, top=True):
    return (f'<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><title>{title}</title>'
            f'<meta name="viewport" content="width=device-width,initial-scale=1">{FONT}'
            f'<link rel="stylesheet" href="{base}style.css"></head><body>'
            f'{"" if not top else bar(base + "index.html", {m: f"{base}{m}/index.html" for m in modes})}<main>{body}</main>{DIALOG}'
            f'<script src="{base}app.js"></script></body></html>')


def convert(src, dst, width=1400):
    from PIL import Image
    im = Image.open(src)
    if im.mode == "RGBA":
        flat = Image.new("RGB", im.size, "white")
        flat.paste(im, mask=im.getchannel("A"))
        im = flat
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    dst.parent.mkdir(parents=True, exist_ok=True)
    im.save(dst, "WEBP", quality=88, method=6)


def find_png(folders, f, kind):
    """Finds <id>_<feature without slash>_<kind>.png, as saved by the notebook."""
    p = Path(folders[f["mode"]]) / (kind + "s") / f"{f['id']}_{f['feature'].replace('/', '')}_{kind}.png"
    return p if p.exists() else None


def build(csvs, figure_folders, out, annotations=None):
    feats, out = load(csvs, annotations), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for old in ("pos", "neg", "img"):   # generated folders, rebuilt from scratch
        shutil.rmtree(out / old, ignore_errors=True)
    missing = []

    def img(f, kind):
        src = find_png(figure_folders, f, kind)
        if not src:
            missing.append(f"{f['code']} {kind}")
            return None
        rel = f"img/{f['mode']}/{f['slug']}_{kind}.webp"
        convert(src, out / rel)
        return "../" + rel

    for f in feats:
        (out / f["mode"]).mkdir(exist_ok=True)
        body = report_body(f, feats, lambda g: f"{g['slug']}.html", "index.html", img)
        (out / f["mode"] / f"{f['slug']}.html").write_text(page(f"ID {f['code']}", body, "../", csvs), encoding="utf-8")
    for m in csvs:
        (out / m / "index.html").write_text(
            page(f"{MODES[m]} features", index_body(feats, m, lambda g: f"{g['slug']}.html"), "../", csvs), encoding="utf-8")
    (out / "index.html").write_text(
        page(TITLE, home_body(feats, {m: f"{m}/index.html" for m in csvs}), "", csvs, top=False), encoding="utf-8")
    for a in ("style.css", "app.js"):
        shutil.copy(HERE / a, out / a)
    (out / ".nojekyll").touch()
    print(f"{len(feats)} reports written to {out}")
    if missing:
        print(f"{len(missing)} figures were not found, for example: {', '.join(missing[:4])}")
    return missing
