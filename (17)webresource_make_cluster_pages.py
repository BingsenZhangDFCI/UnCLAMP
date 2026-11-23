# -*- coding: utf-8 -*-
"""
UnCLAMP - generate one correlation-cluster page per protein cluster from the template.

Usage (from a Command Prompt):
    python make_cl_pages.py          -> build ALL cluster pages
    python make_cl_pages.py test     -> build only the first 20 pages (quick check)
"""
import sys, re, html, math, time
from pathlib import Path
import pandas as pd

# ============================ SETTINGS ============================
ROOT         = Path(r"D:\UnCLAMP")
TEMPLATE     = ROOT / "Template" / "UnCLAMP_P60334_BNcluster06.html"
CLUSTER_XLSX = ROOT / "Dataset" / "20261111cluster_page_data_wgene.xlsx"
OUT_DIR      = ROOT / "Cl"
MF_DIR       = ROOT / "MF"                                 # used only to check feature links
FILE_PATTERN = "UnCLAMP_{cluster}.html"                    # UnCLAMP_P60334_BNcluster06.html

# Links, relative to the Cl folder (work locally and on a web server)
PROTEIN_LINK = "../Pro/UnCLAMP_{acc}.html"
FEATURE_LINK = "../MF/UnCLAMP_{key}.html"

# Coefficients above STRONG_POS or below STRONG_NEG are flagged as strong
# correlations: deep-orange bars, a pill in the table, and a "Strong
# correlation" tooltip. These two numbers are also written into the page
# script, so this is the only place to change them. Keep them in step with
# make_mf_pages.py.
STRONG_POS = 0.257
STRONG_NEG = -0.255

TISSUES = {
    "BN": "brown adipose tissue (ESI-)",
    "BP": "brown adipose tissue (ESI+)",
    "LN": "liver (ESI-)",
    "LP": "liver (ESI+)",
}
UNANNOTATED_TEXT = "Not annotated"    # in the Annotation column of the table
NO_METABOLITE_TEXT = "none"           # in the Metabolite field when nothing in the cluster is annotated
MAX_METABOLITE_TAGS = 4               # extra distinct metabolites are summarised as "+N more"
# A bar's value goes INSIDE the bar when less than this % of the chart width is left
# beyond the bar end (and the bar itself is wide enough to hold the number).
INSIDE_LABEL_SPACE = 25
INSIDE_LABEL_MIN_BAR = 22
# Delete old UnCLAMP_*.html pages in Cl that are not rebuilt this run (full runs only).
REMOVE_OLD_PAGES = True
# ==================================================================

# Fallback CSS, only injected if the template predates the value-inside rules.
EXTRA_CSS = """
/* value label placed inside long bars */
.bar-row .bar-value.value-inside { color: var(--orange-800); }
.bar-row.is-strong .bar-value.value-inside { color: #ffffff; }
.positive-value.value-inside { left: auto; right: calc(100% - var(--zero-position) - var(--bar-width) + 7px); }
.negative-value.value-inside { right: auto; left: calc(var(--zero-position) - var(--bar-width) + 7px); }
"""


# ---------------------------------------------------------------- helpers
def esc(s):
    return html.escape(str(s), quote=True)

def num_attr(v):
    s = f"{v:.10f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s

def pct(x):
    return str(round(x, 4))

def minus(v):
    """Number with a typographic minus sign, to match the axis ticks."""
    return f"{v:g}".replace("-", "\u2212")

def is_strong(c):
    return c > STRONG_POS or c < STRONG_NEG

def nice_step(raw):
    k = math.floor(math.log10(raw))
    for m in (1, 2, 2.5, 5, 10):
        step = round(m * 10 ** k, 12)
        if step >= raw - 1e-12:
            return step
    return round(10 ** (k + 1), 12)

def step_decimals(step):
    for d in range(0, 10):
        if abs(round(step * 10 ** d) - step * 10 ** d) < 1e-9:
            return d
    return 4

def tick_label(v, decimals):
    if abs(v) < 1e-12:
        return "0"
    s = f"{abs(v):.{decimals}f}"
    return ("\u2212" + s) if v < 0 else s

def axis_range(values):
    """Return (low, high, step) for the chart axis."""
    lo, hi = min(values + [0.0]), max(values + [0.0])
    if lo == hi == 0:
        return 0.0, 1.0, 1.0
    if lo >= 0:                                   # all positive: 0 .. 3 steps
        step = nice_step(hi / 3); return 0.0, 3 * step, step
    if hi <= 0:                                   # all negative: -3 steps .. 0
        step = nice_step(-lo / 3); return -3 * step, 0.0, step
    step = nice_step((hi - lo) / 4)               # mixed
    return -math.ceil(-lo / step - 1e-9) * step, math.ceil(hi / step - 1e-9) * step, step

def split_annotation(a):
    """'Hypotaurine{[M-H]-,34S}' -> ('Hypotaurine', '[M-H]-,34S');  '{}' -> ('', '')."""
    a = "" if a is None else str(a).strip()
    m = re.match(r"^(.*?)\{(.*)\}\s*$", a, flags=re.S)
    return (m.group(1).strip(), m.group(2).strip()) if m else (a, "")


# ---------------------------------------------------------------- data
def load_clusters():
    print(f"Reading {CLUSTER_XLSX.name} ...")
    sheets = pd.read_excel(CLUSTER_XLSX, sheet_name=None, dtype=str)
    need = ["protein_cluster", "gene", "all_features", "annotations", "coefficients"]
    frames = []
    for name, df in sheets.items():
        df.columns = [str(c).strip().lower() for c in df.columns]
        if all(c in df.columns for c in need):
            frames.append(df[need])
    if not frames:
        sys.exit(f"ERROR: no sheet with columns {need} in {CLUSTER_XLSX}")
    df = pd.concat(frames, ignore_index=True).dropna(subset=["protein_cluster", "all_features"])

    clusters, problems = [], []
    for r in df.itertuples(index=False):
        pc = r.protein_cluster.strip()
        m = re.match(r"^(?P<acc>.+)_(?P<tis>[A-Za-z]+)cluster(?P<num>\w+)$", pc)
        if not m:
            problems.append(f"{pc}: cluster name not recognised"); continue
        feats = [f.strip() for f in re.split(r"[;,]", r.all_features) if f.strip()]
        coefs = [c.strip() for c in str(r.coefficients).split(";") if c.strip()]
        annots = [a.strip() for a in re.split(r"(?<=\})\s*;\s*", str(r.annotations if pd.notna(r.annotations) else ""))]
        if len(coefs) != len(feats):
            problems.append(f"{pc}: {len(feats)} features but {len(coefs)} coefficients -> skipped"); continue
        if len(annots) != len(feats):
            problems.append(f"{pc}: {len(feats)} features but {len(annots)} annotations -> annotations left blank")
            annots = [""] * len(feats)
        rows = []
        for f, c, a in zip(feats, coefs, annots):
            fm = re.match(r"^(?P<key>[^$]+)\$(?P<mz>[^@]+)@(?P<rt>[^!]+)!(?P<inten>.+)$", f)
            if not fm:
                problems.append(f"{pc}: feature ID not recognised: {f}"); rows = None; break
            try:
                inten = float(fm["inten"])
            except ValueError:
                inten = 0.0
            name, adduct = split_annotation(a)
            rows.append(dict(key=fm["key"], mz=fm["mz"], rt=fm["rt"], inten=inten,
                             coef=float(c), name=name, adduct=adduct, uid=f))
        if rows is None:
            continue
        rows.sort(key=lambda x: x["inten"], reverse=True)          # ranked by mean intensity
        gene = r.gene.strip() if isinstance(r.gene, str) and r.gene.strip() else m["acc"]
        clusters.append(dict(cluster=pc, acc=m["acc"], tissue_code=m["tis"], gene=gene, rows=rows))

    print(f"  {len(clusters):,} clusters")
    if problems:
        print(f"  {len(problems)} problem(s):")
        for p in problems[:15]:
            print("   -", p)
        if len(problems) > 15:
            print(f"   ... and {len(problems) - 15} more")
    return clusters


# ---------------------------------------------------------------- HTML pieces
def split_template(text):
    """Everything before the breadcrumb, and everything from </main> on."""
    start = text.index('<nav class="breadcrumb"')
    end = text.index("  </main>")
    head, tail = text[:start], text[end:]
    head = re.sub(r"<title>.*?</title>", "<title>{TITLE}</title>", head, count=1, flags=re.S)
    if "value-inside" not in head:
        head = head.replace("</style>", EXTRA_CSS + "\n</style>", 1)
    # Keep the page script's thresholds in step with the settings above.
    tail = re.sub(r"const POS_THRESHOLD = [-\d.]+;", f"const POS_THRESHOLD = {STRONG_POS};", tail)
    tail = re.sub(r"const NEG_THRESHOLD = [-\d.]+;", f"const NEG_THRESHOLD = {STRONG_NEG};", tail)
    return head, tail


def metabolite_tags(rows):
    """The Metabolite field: one pill per distinct annotated metabolite."""
    counts = {}
    for x in rows:
        if x["name"]:
            counts[x["name"]] = counts.get(x["name"], 0) + 1
    if not counts:
        return ('        <span class="tag metabolite is-empty"><span class="tag-key">Metabolite</span> '
                f'<span class="tag-value">{esc(NO_METABOLITE_TEXT)}</span></span>\n')
    names = sorted(counts, key=lambda n: (-counts[n], n))
    shown, extra = names[:MAX_METABOLITE_TAGS], names[MAX_METABOLITE_TAGS:]
    out = []
    for i, n in enumerate(shown):
        # The per-metabolite count only earns its place when several are present.
        count = (f' <span class="adduct">{counts[n]} feature{"s" if counts[n] != 1 else ""}</span>'
                 if len(names) > 1 else "")
        key = '<span class="tag-key">Metabolite</span> ' if i == 0 else ""
        out.append(f'        <span class="tag metabolite">{key}<span class="tag-value">{esc(n)}</span>{count}</span>\n')
    if extra:
        out.append(f'        <span class="tag metabolite"><span class="tag-value">+{len(extra)} more</span></span>\n')
    return "".join(out)


def chart_html(rows):
    """Bars, ticks, guides and legend for one cluster."""
    lo, hi, step = axis_range([x["coef"] for x in rows])
    span = hi - lo
    zero = (0 - lo) / span * 100

    bars, n_strong_bars = [], 0
    for x in rows:
        c = x["coef"]
        kind = "positive" if c >= 0 else "negative"
        width = abs(c) / span * 100
        room = (100 - zero - width) if c >= 0 else (zero - width)
        inside = " value-inside" if room < INSIDE_LABEL_SPACE and width >= INSIDE_LABEL_MIN_BAR else ""
        strong = is_strong(c)
        n_strong_bars += strong
        cls = " is-strong" if strong else ""
        tip = ' title="Strong correlation"' if strong else ""
        bars.append(
            f'              <div class="bar-row{cls}" data-coef="{num_attr(c)}"{tip}>\n'
            f'                <div class="bar-label" title="{esc(x["key"])}; mean intensity {x["inten"]:,.0f}">{esc(x["key"])}</div>\n'
            f'                <div class="bar-track" style="--bar-width: {pct(width)}%; --zero-position: {pct(zero)}%;">\n'
            f'                  <span class="row-zero-line" aria-hidden="true"></span>\n'
            f'                  <div class="bar {kind}"></div>\n'
            f'                  <span class="bar-value {kind}-value{inside}">{c:.5f}</span>\n'
            f'                </div>\n'
            f'              </div>\n')

    n_ticks = int(round(span / step)) + 1
    dec = step_decimals(step)
    ticks = "".join(
        f'                <span class="chart-tick" style="left: {pct(i / (n_ticks - 1) * 100)}%;">'
        f'{tick_label(lo + i * step, dec)}</span>\n' for i in range(n_ticks))

    # Guides are only drawn for thresholds that fall inside this page's axis.
    in_axis = [t for t in (STRONG_NEG, STRONG_POS) if lo <= t <= hi]
    guides = "".join(f'                <span class="guide" style="left: {pct((t - lo) / span * 100)}%;"></span>\n'
                     for t in in_axis)

    legend = []
    if n_strong_bars:
        legend.append('<span class="legend-item"><span class="swatch strong" aria-hidden="true"></span> Strong correlation</span>')
    if n_strong_bars < len(rows):
        legend.append('<span class="legend-item"><span class="swatch" aria-hidden="true"></span> Other non-zero coefficient</span>')
    if in_axis:
        legend.append('<span class="legend-item"><span class="swatch guide-swatch" aria-hidden="true"></span> '
                      f'Threshold ({", ".join(minus(t) for t in in_axis)})</span>')
    legend_html = "".join(f'            {item}\n' for item in legend)

    return "".join(bars), ticks, guides, legend_html, lo, hi


def table_rows_html(rows):
    out = []
    for x in rows:
        if x["name"]:
            ann = (f'{esc(x["name"])} <span class="adduct">{esc(x["adduct"])}</span>'
                   if x["adduct"] else esc(x["name"]))
        else:
            ann = f'<span class="muted">{esc(UNANNOTATED_TEXT)}</span>'
        strong = is_strong(x["coef"])
        cls = ' class="is-strong"' if strong else ""
        tip = ' title="Strong correlation"' if strong else ""
        out.append(
            f'                <tr{cls} data-coef="{num_attr(x["coef"])}">\n'
            f'                  <td data-sort-value="{esc(x["key"])}"><span class="feature-name">{esc(x["key"])}</span></td>\n'
            f'                  <td class="annotation-cell">{ann}</td>\n'
            f'                  <td data-value="{esc(x["mz"])}">{esc(x["mz"])}</td>\n'
            f'                  <td data-value="{esc(x["rt"])}">{esc(x["rt"])}</td>\n'
            f'                  <td data-value="{x["inten"]:.0f}">{x["inten"]:,.0f}</td>\n'
            f'                  <td class="coef-cell" data-value="{num_attr(x["coef"])}"><span class="coef"{tip}>{x["coef"]:.5f}</span></td>\n'
            f'                  <td class="explore-links"><a href="{esc(FEATURE_LINK.format(key=x["key"]))}">[feature]</a></td>\n'
            f'                </tr>\n')
    return "".join(out)


def page_body(cl, tissue):
    key, acc, gene, rows = esc(cl["cluster"]), esc(cl["acc"]), esc(cl["gene"]), cl["rows"]
    n = len(rows)
    n_annot = sum(1 for x in rows if x["name"])
    n_strong = sum(1 for x in rows if is_strong(x["coef"]))
    bars, ticks, guides, legend, lo, hi = chart_html(rows)
    tissue = tissue[:1].upper() + tissue[1:] if tissue else tissue

    return f"""<nav class="breadcrumb" aria-label="Breadcrumb">
      <a href="../index.html">Home</a>
      <span class="sep" aria-hidden="true">/</span>
      <a href="../clusters.html">Clusters</a>
      <span class="sep" aria-hidden="true">/</span>
      <strong>{key}</strong>
    </nav>

    <section class="feature-head">
      <p class="feature-kicker">Correlation cluster</p>
      <h1>{key}</h1>

      <div class="feature-tags">
        <span class="tag"><span class="tag-key">Protein</span> <span class="tag-value">{gene}</span> <a class="accession" href="https://www.uniprot.org/uniprotkb/{acc}/entry" target="_blank" rel="noopener noreferrer" title="Open {acc} in UniProt">{acc}</a> <a class="internal-link" href="{esc(PROTEIN_LINK.format(acc=cl["acc"], gene=cl["gene"]))}">[protein]</a></span>
{metabolite_tags(rows)}        <span class="tag"><span class="tag-key">Tissue</span> <span class="tag-value">{esc(tissue)}</span></span>
      </div>

      <dl class="stat-strip">
        <div class="stat">
          <dt class="stat-label">Mass features in cluster</dt>
          <dd class="stat-value">{n}</dd>
        </div>
        <div class="stat">
          <dt class="stat-label">Annotated features</dt>
          <dd class="stat-value">{n_annot}<span class="of">of {n}</span></dd>
        </div>
        <div class="stat">
          <dt class="stat-label">Strong correlations</dt>
          <dd class="stat-value">{n_strong}<span class="of">of {n}</span></dd>
        </div>
      </dl>
    </section>

    <section class="panel associations-panel">
      <div class="panel-title">
        <h2>Mass features supporting this protein&#8211;metabolite correlation</h2>
        <span class="panel-note">Coefficients above {minus(STRONG_POS)} or below {minus(STRONG_NEG)} are strong correlations in this dataset.</span>
      </div>

      <div class="association-grid">
        <section class="subpanel chart-card" aria-labelledby="chart-title">
          <div class="subpanel-head">
            <h3 id="chart-title">Feature coefficients</h3>
            <span class="count">ranked by mean intensity</span>
          </div>

          <div class="chart-wrap">
            <div class="chart-plot" data-axis-min="{num_attr(lo)}" data-axis-max="{num_attr(hi)}">
              <div class="threshold-guides" aria-hidden="true">
{guides}              </div>
              <div class="chart-rows">
{bars}              </div>
            </div>

            <div class="chart-axis-row" aria-hidden="true">
              <div></div>
              <div class="tick-track">
{ticks}              </div>
            </div>
            <div class="axis-label-row">
              <div></div>
              <p class="axis-label">coefficient</p>
            </div>
          </div>

          <div class="chart-legend">
{legend}          </div>
        </section>

        <section class="subpanel table-card" aria-labelledby="table-title">
          <div class="subpanel-head">
            <h3 id="table-title">All mass features <span class="count">(n = {n})</span></h3>
          </div>
          <div class="table-scroll" tabindex="0">
            <table id="feature-table">
              <colgroup>
                <col class="col-feature">
                <col class="col-annotation">
                <col class="col-mz">
                <col class="col-rt">
                <col class="col-intensity">
                <col class="col-coefficient">
                <col class="col-explore">
              </colgroup>
              <thead>
                <tr>
                  <th><button class="sort-button" data-sort="text">Mass feature <span class="arrow">&#8597;</span></button></th>
                  <th>Annotation</th>
                  <th><button class="sort-button" data-sort="number">m/z <span class="arrow">&#8597;</span></button></th>
                  <th><button class="sort-button" data-sort="number">RT (min) <span class="arrow">&#8597;</span></button></th>
                  <th aria-sort="descending"><button class="sort-button" data-sort="number" data-initial-sort="descending">Mean intensity <span class="arrow">&#8595;</span></button></th>
                  <th><button class="sort-button" data-sort="number">Coefficient <span class="arrow">&#8597;</span></button></th>
                  <th>Explore</th>
                </tr>
              </thead>
              <tbody>
{table_rows_html(rows)}              </tbody>
            </table>
          </div>
          <div class="table-note">Features are shown by mean intensity from high to low by default. Click a sortable column heading to reorder.</div>
        </section>
      </div>
    </section>

    <aside class="info-box">
      <div class="info-icon" aria-hidden="true">i</div>
      <div>
        <strong>Explore related information</strong>
        <p>Use <em>[feature]</em> to inspect an individual mass-feature page, <em>[protein]</em> to view other metabolite associations for this protein, or click the UniProt accession to open the external UniProt record.</p>
      </div>
    </aside>

    <!-- Developer-only identifier: intentionally visually hidden on the page. -->
    <div class="developer-id" aria-hidden="true" data-cluster-id="{key}">Cluster ID: {key}</div>
"""


# ---------------------------------------------------------------- main
def main():
    test_mode = len(sys.argv) > 1 and sys.argv[1].lower() == "test"
    t0 = time.time()
    head, tail = split_template(TEMPLATE.read_text(encoding="utf-8"))
    clusters = load_clusters()

    dup = pd.Series([c["cluster"] for c in clusters]).duplicated()
    if dup.any():
        print(f"  WARNING: {dup.sum()} duplicate cluster names (later rows overwrite earlier ones)")

    n_rows = sum(len(c["rows"]) for c in clusters)
    n_strong = sum(1 for c in clusters for x in c["rows"] if is_strong(x["coef"]))
    print(f"  {n_strong:,} of {n_rows:,} coefficients are strong (> {STRONG_POS} or < {STRONG_NEG})")

    if test_mode:
        clusters = clusters[:20]
        print("TEST MODE: building 20 pages only")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    unknown_tissue, written, missing_mf = set(), set(), set()
    mf_existing = {p.name for p in MF_DIR.glob("UnCLAMP_*.html")} if MF_DIR.exists() else None
    for i, cl in enumerate(clusters, 1):
        tissue = TISSUES.get(cl["tissue_code"])
        if tissue is None:
            unknown_tissue.add(cl["tissue_code"]); tissue = cl["tissue_code"]
        if mf_existing is not None:
            for x in cl["rows"]:
                if Path(FEATURE_LINK.format(key=x["key"])).name not in mf_existing:
                    missing_mf.add(x["key"])
        page = head.replace("{TITLE}", f"{esc(cl['cluster'])} | UnCLAMP") + page_body(cl, tissue) + tail
        fname = FILE_PATTERN.format(cluster=cl["cluster"])
        (OUT_DIR / fname).write_text(page, encoding="utf-8")
        written.add(fname)
        if i % 1000 == 0 or i == len(clusters):
            print(f"  wrote {i:,}/{len(clusters):,} pages", end="\r")
    print()
    if unknown_tissue:
        print(f"  NOTE: unknown tissue codes {sorted(unknown_tissue)} shown as-is. Add them to TISSUES.")
    if missing_mf:
        print(f"  NOTE: {len(missing_mf):,} linked mass features have no page in {MF_DIR} yet, "
              f"e.g. {sorted(missing_mf)[:3]}")
    if REMOVE_OLD_PAGES and not test_mode:
        old = [f for f in OUT_DIR.glob("UnCLAMP_*.html") if f.name not in written]
        for f in old:
            f.unlink()
        if old:
            print(f"  Removed {len(old):,} old pages that are no longer part of the site.")
    print(f"Done: {len(clusters):,} pages in {OUT_DIR}  ({time.time() - t0:.0f} s)")

if __name__ == "__main__":
    main()
