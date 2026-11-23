# -*- coding: utf-8 -*-
"""
UnCLAMP - generate one mass-feature page per feature from the template.

Usage (from a Command Prompt):
    python make_mf_pages.py          -> build ALL pages
    python make_mf_pages.py test     -> build only the first 20 pages (quick check)
"""
import sys, re, html, math, time
from pathlib import Path
import pandas as pd

# ============================ SETTINGS ============================
ROOT       = Path(r"D:\UnCLAMP")
TEMPLATE   = ROOT / "Template" / "UnCLAMP_MassFeature80_BN.html"
ANNOT_XLSX = ROOT / "Dataset" / "20261111_FeatureID-Annotation_FINAL.xlsx"
CORR_XLSX  = ROOT / "Dataset" / "20260929_FeatureID-Protein(UniprotGene).xlsx"
# Protein-cluster sheet (column A protein_cluster, column B all_features).
# Set this to the workbook that holds that sheet - it can also be one of the files above;
# the script finds the sheet whose A1 header is "protein_cluster".
CLUSTER_XLSX = ROOT / "Dataset" / "20260929_ProteinCluster-Features.xlsx"
OUT_DIR    = ROOT / "MF"
FILE_PATTERN = "UnCLAMP_{key}.html"                       # e.g. UnCLAMP_MassFeature80_BN.html

# Links, relative to the MF folder (so they work locally and on a web server)
PROTEIN_LINK = "../Pro/UnCLAMP_{acc}.html"                # D:\UnCLAMP\Pro\UnCLAMP_P60334.html
CLUSTER_LINK = "../Cl/UnCLAMP_{cluster}.html"             # D:\UnCLAMP\Cl\UnCLAMP_P60334_BNcluster06.html

# Delete old UnCLAMP_*.html pages in MF that are not rebuilt this run
# (e.g. pages from earlier runs for features with no proteins). Full runs only.
REMOVE_OLD_PAGES = True

# Coefficients above STRONG_POS or below STRONG_NEG are flagged as strong
# correlations: deep-blue bars, a pill in the table, and a "Strong correlation"
# tooltip. These two numbers are also written into the page script, so this is
# the only place to change them.
STRONG_POS = 0.257
STRONG_NEG = -0.255

# Tissue suffix -> full name. Add your other tissue codes here.
TISSUES = {
    "BN": "brown adipose tissue (ESI-)",
    "BP": "brown adipose tissue (ESI+)",
    "LN": "liver (ESI-)",
    "LP": "liver (ESI+)",
}
TOP_N_EACH_SIDE = 5          # bars in chart: top 5 positive + top 5 negative
UNANNOTATED_TEXT = "none"    # shown in the Annotation field when a feature has no annotation
# Bars longer than this (% of the chart width, max 50) show their value INSIDE the bar,
# so the number never runs into the gene names or off the chart.
INSIDE_LABEL_AT = 30
# ==================================================================

# Fallback CSS, only injected if the template predates the value-inside rules.
EXTRA_CSS = """
/* value label placed inside long bars */
.bar-row .bar-value.value-inside { color: var(--blue-800); }
.bar-row.is-strong .bar-value.value-inside { color: #ffffff; }
.positive-value.value-inside { left: auto; right: calc(50% - var(--bar-half) + 7px); }
.negative-value.value-inside { right: auto; left: calc(50% - var(--bar-half) + 7px); }
"""


# ---------------------------------------------------------------- helpers
def esc(s):
    return html.escape(str(s), quote=True)

def num_attr(v):
    """Compact number for data-value attributes (0.02720 -> 0.0272)."""
    s = f"{v:.10f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s

def pct(x):
    """Percent value formatted like the template (44.218, 16.6667, 0.0)."""
    return str(round(x, 4))

def minus(v):
    """Number with a typographic minus sign, to match the axis ticks."""
    return f"{v:g}".replace("-", "\u2212")

def is_strong(c):
    return c > STRONG_POS or c < STRONG_NEG

def nice_step(max_abs):
    """Smallest 'nice' step (1, 2, 2.5, 5 x 10^k) so that 3 steps cover max_abs."""
    raw = max_abs / 3.0
    k = math.floor(math.log10(raw))
    for m in (1, 2, 2.5, 5, 10):
        step = round(m * 10 ** k, 12)
        if step >= raw - 1e-12:
            return step
    return round(10 ** (k + 1), 12)

def tick_label(v, decimals):
    if abs(v) < 1e-12:
        return "0"
    s = f"{abs(v):.{decimals}f}"
    return ("\u2212" + s) if v < 0 else s

def step_decimals(step):
    for d in range(0, 10):
        if abs(round(step * 10 ** d) - step * 10 ** d) < 1e-9:
            return max(1, d)
    return 4


# ---------------------------------------------------------------- read data
_WB_CACHE = {}
def read_workbook(path):
    """All sheets of a workbook as text (read once, then cached)."""
    path = Path(path)
    if path not in _WB_CACHE:
        _WB_CACHE[path] = pd.read_excel(path, sheet_name=None, header=None, dtype=str)
    return _WB_CACHE[path]

def is_cluster_sheet(df):
    return df.shape[0] > 0 and str(df.iat[0, 0]).strip().lower() == "protein_cluster"

def read_first_column(path, has_header):
    """Read column A (and B) of every data sheet as text (cluster sheets are skipped)."""
    frames = []
    for name, df in read_workbook(path).items():
        if is_cluster_sheet(df):
            continue
        if has_header:
            df = df.iloc[1:]
        frames.append(df)
    return pd.concat(frames, ignore_index=True)

def load_annotations():
    print(f"Reading {ANNOT_XLSX.name} ...")
    df = read_first_column(ANNOT_XLSX, has_header=True)
    df = df.iloc[:, :2]
    df.columns = ["uid", "annot"]
    df = df.dropna(subset=["uid"])
    df["uid"] = df["uid"].str.strip()
    parts = df["uid"].str.extract(r"^(?P<key>[^$]+)\$(?P<mz>[^@]+)@(?P<rt>[^!]+)!(?P<inten>.+)$")
    bad = parts["key"].isna()
    if bad.any():
        print(f"  WARNING: {bad.sum()} UniqueID rows could not be parsed, e.g. {df.loc[bad, 'uid'].head(3).tolist()}")
    df = pd.concat([df, parts], axis=1)[~bad]
    dup = df["key"].duplicated()
    if dup.any():
        print(f"  WARNING: {dup.sum()} duplicate feature keys (first one kept), e.g. {df.loc[dup,'key'].head(3).tolist()}")
        df = df[~dup]
    print(f"  {len(df):,} mass features")
    return df

def load_correlations():
    print(f"Reading {CORR_XLSX.name} (large file, may take a few minutes) ...")
    df = read_first_column(CORR_XLSX, has_header=False)
    s = df.iloc[:, 0].dropna().str.strip()
    # The gene symbol in parentheses is optional: some rows are Key#Accession$Coef
    # with no gene at all, and those fall through to the accession below.
    parts = s.str.extract(r"^(?P<key>[^#]+)#(?P<acc>[^(]+?)(?:\((?P<gene>.*)\))?\$(?P<coef>[-+0-9.eE]+)$")
    bad = parts["key"].isna()
    if bad.any():
        print(f"  NOTE: skipped {bad.sum()} rows that don't look like Key#Accession(Gene)$Coef, e.g. {s[bad].head(3).tolist()}")
    parts["acc"] = parts["acc"].str.strip()
    parts["gene"] = parts["gene"].str.strip()
    parts = parts[~bad].copy()
    parts["coef"] = parts["coef"].astype(float)
    parts = parts[parts["coef"] != 0]
    print(f"  {len(parts):,} non-zero feature-protein coefficients, "
          f"{parts['key'].nunique():,} features, {parts['acc'].nunique():,} proteins")
    return parts


def load_clusters():
    """(feature key, accession) -> protein_cluster name, e.g. ('MassFeature80_BN','P60334') -> 'P60334_BNcluster06'."""
    if not CLUSTER_XLSX.exists():
        print(f"  WARNING: cluster file not found: {CLUSTER_XLSX}\n"
              f"           -> [cluster] links are left inactive. Set CLUSTER_XLSX at the top of the script.")
        return {}
    print(f"Reading clusters from {CLUSTER_XLSX.name} ...")
    sheets = [df for df in read_workbook(CLUSTER_XLSX).values() if is_cluster_sheet(df)]
    if not sheets:
        print('  WARNING: no sheet with "protein_cluster" in cell A1 -> [cluster] links are left inactive.')
        return {}
    mapping, n_clusters, conflicts = {}, 0, 0
    for df in sheets:
        for pc, feats in df.iloc[1:, :2].itertuples(index=False):
            if pd.isna(pc) or pd.isna(feats):
                continue
            pc = str(pc).strip()
            if "_" not in pc:
                continue
            acc = pc.rsplit("_", 1)[0]             # 'Q8BQY8-3_BNcluster01' -> 'Q8BQY8-3'
            n_clusters += 1
            for f in re.split(r"[;,]", str(feats)):
                f = f.strip()
                if not f:
                    continue
                k = (f.split("$", 1)[0].strip(), acc)
                if k in mapping and mapping[k] != pc:
                    conflicts += 1
                    continue                       # keep the first cluster listed
                mapping[k] = pc
    print(f"  {n_clusters:,} protein clusters, {len(mapping):,} feature-protein links")
    if conflicts:
        print(f"  NOTE: {conflicts} feature-protein pairs appear in more than one cluster (first one used)")
    return mapping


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


def annotation_tag(annot):
    """The Annotation field: quiet when a feature has no annotation."""
    annot = "" if pd.isna(annot) else str(annot).strip()
    m = re.match(r"^(.*?)\{(.*)\}\s*$", annot, flags=re.S)
    name, adduct = (m.group(1).strip(), m.group(2).strip()) if m else (annot, "")
    if not name:
        return ('<span class="tag annotation is-empty"><span class="tag-key">Annotation</span> '
                f'<span class="tag-value">{esc(UNANNOTATED_TEXT)}</span></span>')
    add = f' <span class="adduct">{esc(adduct)}</span>' if adduct else ""
    return ('<span class="tag annotation"><span class="tag-key">Annotation</span> '
            f'<span class="tag-value">{esc(name)}</span>{add}</span>')


def chart_html(prots):
    """Bar chart of the largest coefficients, with the strong-correlation guides."""
    if not prots:
        return '          <p class="panel-note">No proteins with non-zero coefficients.</p>\n'

    pos = [p for p in prots if p[2] > 0][:TOP_N_EACH_SIDE]
    neg = [p for p in prots if p[2] < 0][-TOP_N_EACH_SIDE:]
    bars = pos + neg
    step = nice_step(max(abs(p[2]) for p in bars))
    axis_max = step * 3
    dec = step_decimals(step)

    # Guides are only drawn when the threshold falls inside this page's axis.
    guides = []
    for t in (STRONG_NEG, STRONG_POS):
        if abs(t) <= axis_max:
            guides.append(f'                <span class="guide" style="left: {pct(50 + t / axis_max * 50)}%;"></span>\n')

    out = [f'          <div class="chart-plot" data-axis-max="{num_attr(axis_max)}">\n']
    if guides:
        out.append('              <div class="threshold-guides" aria-hidden="true">\n')
        out.extend(guides)
        out.append('              </div>\n')
    out.append('              <div class="chart-rows">\n')

    n_strong_bars = 0
    for g, acc, c, _cl in bars:
        kind = "positive" if c > 0 else "negative"
        half = abs(c) / axis_max * 50
        inside = " value-inside" if half > INSIDE_LABEL_AT else ""
        strong = is_strong(c)
        n_strong_bars += strong
        cls = " is-strong" if strong else ""
        tip = ' title="Strong correlation"' if strong else ""
        out.append(
            f'                <div class="bar-row{cls}" data-coef="{num_attr(c)}"{tip}>\n'
            f'                  <div class="bar-label" title="{esc(g)} ({esc(acc)})">{esc(g)}</div>\n'
            f'                  <div class="bar-track" style="--bar-half: {pct(half)}%;">\n'
            f'                    <span class="row-zero-line" aria-hidden="true"></span>\n'
            f'                    <div class="bar {kind}"></div>\n'
            f'                    <span class="bar-value {kind}-value{inside}">{c:.5f}</span>\n'
            f'                  </div>\n'
            f'                </div>\n')

    out.append('              </div>\n'
               '          </div>\n\n'
               '            <div class="chart-axis-row" aria-hidden="true">\n'
               '              <div></div>\n'
               '              <div class="tick-track">\n')
    for i in range(7):
        v = (i - 3) * step
        out.append(f'                <span class="chart-tick" style="left: {pct(i / 6 * 100)}%;">{tick_label(v, dec)}</span>\n')
    out.append('              </div>\n'
               '            </div>\n'
               '            <div class="axis-label-row">\n'
               '              <div></div>\n'
               '              <p class="axis-label">coefficient</p>\n'
               '            </div>\n')

    # Legend names only the states that actually appear on this chart.
    legend = []
    if n_strong_bars:
        legend.append('<span class="legend-item"><span class="swatch strong" aria-hidden="true"></span> Strong correlation</span>')
    if n_strong_bars < len(bars):
        legend.append('<span class="legend-item"><span class="swatch" aria-hidden="true"></span> Other non-zero coefficient</span>')
    if guides:
        legend.append('<span class="legend-item"><span class="swatch guide-swatch" aria-hidden="true"></span> '
                      f'Threshold ({minus(STRONG_NEG)}, {minus(STRONG_POS)})</span>')
    legend_html = "".join(f'            {item}\n' for item in legend)
    return "".join(out), legend_html, len(bars)


def rows_html(prots):
    out = []
    for g, acc, c, cl in prots:
        if isinstance(cl, str) and cl:
            cluster_a = (f'<a href="{esc(CLUSTER_LINK.format(cluster=cl, acc=acc, gene=g))}" '
                         f'title="Open cluster {esc(cl)}">[cluster]</a>')
        else:
            cluster_a = '<span class="muted" title="No cluster available for this association">[cluster]</span>'
        protein_a = (f'<a href="{esc(PROTEIN_LINK.format(acc=acc, gene=g))}" '
                     f'title="Open the UnCLAMP protein page for {esc(g)} ({esc(acc)})">[protein]</a>')
        strong = is_strong(c)
        cls = ' class="is-strong"' if strong else ""
        tip = ' title="Strong correlation"' if strong else ""
        out.append(
            f'                <tr{cls} data-coef="{num_attr(c)}">\n'
            f'                  <td data-sort-value="{esc(g)}">\n'
            f'                    <span class="gene-name">{esc(g)}</span>\n'
            f'                    <span class="uniprot-wrap">(<a class="uniprot-link" href="https://www.uniprot.org/uniprotkb/{esc(acc)}/entry" target="_blank" rel="noopener noreferrer" title="Open {esc(acc)} in UniProt">{esc(acc)}</a>)</span>\n'
            f'                  </td>\n'
            f'                  <td class="coef-cell" data-value="{num_attr(c)}"><span class="coef"{tip}>{c:.5f}</span></td>\n'
            f'                  <td class="explore-links">\n'
            f'                    {cluster_a}\n'
            f'                    {protein_a}\n'
            f'                  </td>\n'
            f'                </tr>\n')
    return "".join(out)


def page_body(rec, prots, tissue):
    key = esc(rec["key"])
    n = len(prots)
    n_strong = sum(1 for p in prots if is_strong(p[2]))
    try:
        inten = f"{int(round(float(rec['inten']))):,}"
    except (ValueError, TypeError):
        inten = esc(rec["inten"])
    tissue = tissue[:1].upper() + tissue[1:] if tissue else tissue

    chart, legend_html, n_bars = chart_html(prots)

    toggle = ""
    if n_strong:
        toggle = ('            <label class="filter-toggle">\n'
                  '              <input type="checkbox" id="strong-only"> Strong correlations only\n'
                  '            </label>\n')

    return f"""<nav class="breadcrumb" aria-label="Breadcrumb">
      <a href="../index.html">Home</a>
      <span class="sep" aria-hidden="true">/</span>
      <a href="../mass-features.html">Mass features</a>
      <span class="sep" aria-hidden="true">/</span>
      <strong>{key}</strong>
    </nav>

    <section class="feature-head">
      <p class="feature-kicker">Mass feature</p>
      <h1>{key}</h1>

      <div class="feature-tags">
        {annotation_tag(rec["annot"])}
        <span class="tag"><span class="tag-key">Tissue</span> <span class="tag-value">{esc(tissue)}</span></span>
      </div>

      <dl class="stat-strip">
        <div class="stat">
          <dt class="stat-label">m/z</dt>
          <dd class="stat-value">{esc(rec["mz"])}</dd>
        </div>
        <div class="stat">
          <dt class="stat-label">Retention time</dt>
          <dd class="stat-value">{esc(rec["rt"])}<span class="unit">min</span></dd>
        </div>
        <div class="stat">
          <dt class="stat-label">Mean intensity</dt>
          <dd class="stat-value">{inten}</dd>
        </div>
        <div class="stat">
          <dt class="stat-label">Proteins with non-zero coefficients</dt>
          <dd class="stat-value">{n}</dd>
        </div>
      </dl>
    </section>

    <section class="panel associations-panel">
      <div class="panel-title">
        <h2>Covaried proteins</h2>
        <span class="panel-note">Coefficients above {minus(STRONG_POS)} or below {minus(STRONG_NEG)} are strong correlations in this dataset.</span>
      </div>

      <div class="association-grid">
        <section class="subpanel chart-card" aria-labelledby="chart-title">
          <div class="subpanel-head">
            <h3 id="chart-title">Top protein predictors</h3>
            <span class="count">{n_bars} largest coefficients</span>
          </div>

          <div class="chart-wrap">
{chart}          </div>

          <div class="chart-legend">
{legend_html}          </div>
        </section>

        <section class="subpanel table-card" aria-labelledby="table-title">
          <div class="subpanel-head">
            <h3 id="table-title">All proteins with non-zero coefficients <span class="count">(n = {n})</span></h3>
{toggle}          </div>
          <div class="table-scroll" tabindex="0">
            <table id="protein-table">
              <thead>
                <tr>
                  <th><button class="sort-button" data-sort="text">Gene (UniProt) <span class="arrow">&#8597;</span></button></th>
                  <th aria-sort="descending"><button class="sort-button" data-sort="number" data-initial-sort="descending">Coefficient <span class="arrow">&#8595;</span></button></th>
                  <th>Explore</th>
                </tr>
              </thead>
              <tbody>
{rows_html(prots)}              </tbody>
            </table>
          </div>
          <div class="table-note">
            <span class="all">Scroll to view all {n} proteins. Click Gene or Coefficient to sort.</span>
            <span class="empty">Showing {n_strong} strong correlations of {n} proteins.</span>
          </div>
        </section>
      </div>
    </section>

    <aside class="info-box">
      <div class="info-icon" aria-hidden="true">i</div>
      <div>
        <strong>Explore related information</strong>
        <p>Click a UniProt accession to open its UniProt entry. Use <em>[protein]</em> to visit the UnCLAMP protein page, or <em>[cluster]</em> to inspect supporting mass features for this metabolite&#8211;protein association.</p>
      </div>
    </aside>

    <!-- Developer-only identifier: intentionally visually hidden on the page. -->
    <div class="developer-id" aria-hidden="true" data-feature-id="{esc(rec["uid"])}">Mass feature ID: {esc(rec["uid"])}</div>
"""


# ---------------------------------------------------------------- main
def main():
    test_mode = len(sys.argv) > 1 and sys.argv[1].lower() == "test"
    t0 = time.time()
    head, tail = split_template(TEMPLATE.read_text(encoding="utf-8"))
    features = load_annotations()
    corr = load_correlations()

    orphan = set(corr["key"]) - set(features["key"])
    if orphan:
        print(f"  WARNING: {len(orphan)} features in the protein file are not in the annotation file "
              f"(no page made), e.g. {sorted(orphan)[:3]}")

    no_gene = corr["gene"].isna() | (corr["gene"] == "")
    if no_gene.any():
        print(f"  NOTE: {no_gene.sum()} rows have an empty gene name -> accession shown instead")
        corr.loc[no_gene, "gene"] = corr.loc[no_gene, "acc"]
    clusters = load_clusters()
    corr["cluster"] = [clusters.get(kc) for kc in zip(corr["key"], corr["acc"])]
    n_linked = corr["cluster"].notna().sum()
    print(f"  {n_linked:,} of {len(corr):,} feature-protein rows have a cluster link")
    n_strong_all = int(corr["coef"].apply(is_strong).sum())
    print(f"  {n_strong_all:,} of {len(corr):,} coefficients are strong "
          f"(> {STRONG_POS} or < {STRONG_NEG})")
    corr = corr.sort_values(["key", "coef"], ascending=[True, False])
    by_key = {k: list(zip(g["gene"], g["acc"], g["coef"], g["cluster"]))
              for k, g in corr.groupby("key", sort=False)}

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    recs = features.to_dict("records")
    no_protein = sum(1 for r in recs if r["key"] not in by_key)
    recs = [r for r in recs if r["key"] in by_key]          # skip features with no coefficients
    if test_mode:
        recs = recs[:20]
        print("TEST MODE: building 20 pages only")
    unknown_tissue, written = set(), set()
    for i, rec in enumerate(recs, 1):
        suffix = rec["key"].rsplit("_", 1)[-1]
        tissue = TISSUES.get(suffix)
        if tissue is None:
            unknown_tissue.add(suffix); tissue = suffix
        prots = by_key[rec["key"]]
        page = head.replace("{TITLE}", f"{esc(rec['key'])} | UnCLAMP") + page_body(rec, prots, tissue) + tail
        fname = FILE_PATTERN.format(key=rec["key"])
        (OUT_DIR / fname).write_text(page, encoding="utf-8")
        written.add(fname)
        if i % 1000 == 0 or i == len(recs):
            print(f"  wrote {i:,}/{len(recs):,} pages", end="\r")
    print()
    if unknown_tissue:
        print(f"  NOTE: unknown tissue codes {sorted(unknown_tissue)} were shown as-is. "
              f"Add them to TISSUES at the top of the script.")
    if no_protein:
        print(f"  Skipped {no_protein:,} features with no non-zero protein coefficients (no page made).")
    if REMOVE_OLD_PAGES and not test_mode:
        old = [f for f in OUT_DIR.glob("UnCLAMP_*.html") if f.name not in written]
        for f in old:
            f.unlink()
        if old:
            print(f"  Removed {len(old):,} old pages that are no longer part of the site.")
    print(f"Done: {len(recs):,} pages in {OUT_DIR}  ({time.time() - t0:.0f} s)")

if __name__ == "__main__":
    main()
