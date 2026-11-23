# -*- coding: utf-8 -*-
"""
UnCLAMP - generate one annotated-metabolite page per metabolite from the template.

Usage (from a Command Prompt):
    python make_met_pages.py          -> build ALL metabolite pages
    python make_met_pages.py test     -> build only the first 20 pages (quick check)
"""
import sys, re, html, math, time, hashlib, unicodedata, csv
from pathlib import Path
import pandas as pd

# ============================ SETTINGS ============================
ROOT       = Path(r"D:\UnCLAMP")
TEMPLATE   = ROOT / "Template" / "UnCLAMP_Hypotaurine.html"
# The (2) workbook is the one that carries n_features.
DATA_XLSX  = ROOT / "Dataset" / "20261111data_metabolite_page(2).xlsx"
OUT_DIR    = ROOT / "S"                                    # metabolite pages go here
INDEX_CSV  = ROOT / "Dataset" / "metabolite_page_index.csv" # name -> file name lookup (written each run)
CL_DIR     = ROOT / "Cl"                                   # used only to check cluster links

CLUSTER_LINK = "../Cl/UnCLAMP_{cluster}.html"
PROTEIN_LINK = "../Pro/UnCLAMP_{acc}.html"
FILE_PATTERN = "UnCLAMP_{slug}.html"

MAX_NAME_LEN = 80            # longest file-name part (before .html) taken from the metabolite name
TOP_N_EACH_SIDE = 5          # chart: top 5 positive + 5 most negative
# A bar's value goes INSIDE the bar when less than this % of the chart width is left
# beyond the bar end (and the bar itself is wide enough to hold the number).
INSIDE_LABEL_SPACE = 25
INSIDE_LABEL_MIN_BAR = 22
REMOVE_OLD_PAGES = True      # delete old UnCLAMP_*.html pages in OUT_DIR not rebuilt this run (full runs only)

# Coefficients above STRONG_POS or below STRONG_NEG are flagged as strong
# correlations: deep-violet bars, a pill in the table, and a "Strong
# correlation" tooltip. These two numbers are also written into the page
# script, so this is the only place to change them. Keep them in step with the
# other generators.
STRONG_POS = 0.257
STRONG_NEG = -0.255

TISSUE_OF = {"B": "Brown adipose tissue", "L": "Liver"}
TISSUE_SHORT = {"B": "BAT", "L": "Liver"}
MODE_OF   = {"P": "ESI+", "N": "ESI\u2212"}                  # ESI- with a true minus sign, as in the template
MODE_SHORT = {"P": "ESI+", "N": "ESI-"}                      # chart labels use a plain hyphen, as in the template
# ==================================================================

# Fallback CSS, only injected if the template predates the value-inside rules.
EXTRA_CSS = """
/* value label placed inside long bars */
.bar-row .bar-value.value-inside { color: var(--purple-800); }
.bar-row.is-strong .bar-value.value-inside { color: #ffffff; }
.positive-value.value-inside { left: auto; right: calc(100% - var(--zero-position) - var(--bar-width) + 7px); }
.negative-value.value-inside { right: auto; left: calc(var(--zero-position) - var(--bar-width) + 7px); }
"""

# One uniform sentence, whatever the metabolite and whatever the count.
FLAG_TIP = ("This cluster contains more than one annotated metabolite, so the coefficient "
            "might not be specific to this metabolite. Open the cluster page to see which "
            "features carry which annotation.")

FEATURES_HELP = ("Mass features in the cluster, with the number of annotated metabolites in that "
                 "cluster in parentheses. Where that is more than one, the coefficient might not "
                 "be specific to this metabolite.")


# ---------------------------------------------------------------- safe file names
GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon", "ζ": "zeta", "η": "eta",
         "θ": "theta", "κ": "kappa", "λ": "lambda", "μ": "mu", "ω": "omega", "Δ": "Delta", "Ω": "Omega",
         "ψ": "psi", "χ": "chi", "ξ": "xi", "π": "pi", "σ": "sigma", "τ": "tau", "φ": "phi"}

def _hash6(name):
    return hashlib.md5(name.encode("utf-8")).hexdigest()[:6]

def base_slug(name):
    """'(±)-pantetheine' -> 'pantetheine';  'N,N-Dimethylglycine' -> 'N-N-Dimethylglycine'."""
    s = "".join(GREEK.get(ch, ch) for ch in name)
    s = unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode("ascii")   # e-acute -> e, drops +/-, prime ...
    s = re.sub(r"[^A-Za-z0-9]+", "-", s).strip("-")                                 # anything else -> '-'
    return s or "metabolite"

def assign_file_names(names):
    """Unique, Windows-safe, stable file names for every metabolite name."""
    slugs = {n: base_slug(n) for n in names}
    groups = {}
    for n, s in slugs.items():
        groups.setdefault(s[:MAX_NAME_LEN].lower(), []).append(n)     # Windows ignores upper/lower case
    out = {}
    for key, members in groups.items():
        for n in members:
            s = slugs[n]
            if len(members) > 1 or len(s) > MAX_NAME_LEN:             # clash or shortened -> add stable code
                s = s[:MAX_NAME_LEN - 7].rstrip("-") + "-" + _hash6(n)
            out[n] = FILE_PATTERN.format(slug=s)
    return out


# ---------------------------------------------------------------- helpers
def esc(s):
    return html.escape(str(s), quote=True).replace("&#x27;", "&#39;")

def is_strong(c):
    return c > STRONG_POS or c < STRONG_NEG

def minus(v):
    """Number with a typographic minus sign, to match the axis ticks."""
    return f"{v:g}".replace("-", "\u2212")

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

def tick_label(v, d):
    if abs(v) < 1e-12:
        return "0"
    s = f"{abs(v):.{d}f}"
    return ("\u2212" + s) if v < 0 else s


# ---------------------------------------------------------------- data
def load_metabolites():
    print(f"Reading {DATA_XLSX.name} ...")
    sheets = pd.read_excel(DATA_XLSX, sheet_name=None, dtype=str)
    need = ["protein_cluster", "gene", "peak_coefficient", "metabolite", "n_metabolites", "n_features"]
    frames = []
    for df in sheets.values():
        df.columns = [str(c).strip().lower() for c in df.columns]
        if all(c in df.columns for c in need):
            frames.append(df[need])
    if not frames:
        sys.exit(f"ERROR: no sheet with columns {need} in {DATA_XLSX}\n"
                 f"       (n_features is added by add_n_features.R, which writes the (2) workbook)")
    df = pd.concat(frames, ignore_index=True).dropna(subset=["protein_cluster", "metabolite"])

    mets, problems, no_features = {}, [], 0
    for r in df.itertuples(index=False):
        pc, name = r.protein_cluster.strip(), r.metabolite.strip()
        m = re.match(r"^(?P<acc>.+)_(?P<code>[A-Za-z]{2})cluster(?P<num>\w+)$", pc)
        if not m:
            problems.append(f"{name}: cluster name not recognised: {pc}"); continue
        code = m["code"].upper()
        try:
            coef = float(r.peak_coefficient)
            if math.isnan(coef):
                raise ValueError
        except (TypeError, ValueError):
            problems.append(f"{name} / {pc}: peak_coefficient is not a number ({r.peak_coefficient!r}) -> skipped"); continue
        try:
            n_met = int(float(r.n_metabolites))
        except (TypeError, ValueError):
            n_met = 1
        try:
            n_feat = int(float(r.n_features))
        except (TypeError, ValueError):
            n_feat = None                       # blank in the workbook -> shown as a dash
            no_features += 1
        acc = m["acc"]
        gene = r.gene.strip() if isinstance(r.gene, str) and r.gene.strip() else acc
        mets.setdefault(name, []).append(dict(
            cluster=pc, acc=acc, gene=gene, code=code, coef=coef, coef_str=str(r.peak_coefficient).strip(),
            n_met=n_met, n_feat=n_feat,
            tissue=TISSUE_OF.get(code[0], code[0]), mode=MODE_OF.get(code[1], code[1])))

    n_rows = sum(len(v) for v in mets.values())
    n_strong = sum(1 for v in mets.values() for c in v if is_strong(c["coef"]))
    print(f"  {n_rows:,} rows for {len(mets):,} metabolites")
    print(f"  {n_strong:,} of {n_rows:,} peak coefficients are strong "
          f"(> {STRONG_POS} or < {STRONG_NEG})")
    if no_features:
        print(f"  NOTE: {no_features:,} rows have no n_features value -> shown as a dash in the Features column")
    if problems:
        print(f"  {len(problems)} problem(s):")
        for x in problems[:15]:
            print("   -", x)
        if len(problems) > 15:
            print(f"   ... and {len(problems) - 15} more")
    return mets


# ---------------------------------------------------------------- HTML
def split_template(text):
    """Everything before the breadcrumb, and everything from </main> on."""
    start = text.index('<nav class="breadcrumb"')
    end = text.index("  </main>")
    head, tail = text[:start], text[end:]
    head = re.sub(r"<title>.*?</title>", "<title>{TITLE}</title>", head, count=1, flags=re.S)
    if "value-inside" not in head:
        head = head.replace("</style>", EXTRA_CSS + "</style>", 1)
    # Keep the page script's thresholds in step with the settings above.
    tail = re.sub(r"const POS_THRESHOLD = [-\d.]+;", f"const POS_THRESHOLD = {STRONG_POS};", tail)
    tail = re.sub(r"const NEG_THRESHOLD = [-\d.]+;", f"const NEG_THRESHOLD = {STRONG_NEG};", tail)
    return head, tail


def chart_html(rows):
    """Bars, ticks, guides and legend. The axis is symmetric, so zero sits at 50%."""
    ranked = sorted(rows, key=lambda c: -c["coef"])
    pos = [c for c in ranked if c["coef"] > 0][:TOP_N_EACH_SIDE]
    neg = [c for c in ranked if c["coef"] < 0][-TOP_N_EACH_SIDE:]
    bars = pos + neg
    if not bars:
        return '              <p class="panel-note">No non-zero coefficients.</p>\n', "", "", "", 0

    step = nice_step(max(abs(c["coef"]) for c in bars) / 3)
    axis = 3 * step
    zero = 50.0

    out, n_strong_bars = [], 0
    for c in bars:
        kind = "positive" if c["coef"] > 0 else "negative"
        width = abs(c["coef"]) / axis * 50
        room = (100 - zero - width) if c["coef"] >= 0 else (zero - width)
        inside = " value-inside" if room < INSIDE_LABEL_SPACE and width >= INSIDE_LABEL_MIN_BAR else ""
        strong = is_strong(c["coef"])
        n_strong_bars += strong
        cls = " is-strong" if strong else ""
        title = f'{c["gene"]} ({c["acc"]}) \u2014 {c["tissue"]}, {c["mode"]} \u2014 {c["cluster"]}'
        if strong:
            title += " \u2014 strong correlation"
        context = f'{TISSUE_SHORT.get(c["code"][0], c["code"][0])} {MODE_SHORT.get(c["code"][1], c["code"][1])}'
        out.append(
            f'              <div class="bar-row{cls}" data-coef="{c["coef"]}" title="{esc(title)}">\n'
            f'                <div class="bar-label">\n'
            f'                  <span class="bar-gene">{esc(c["gene"])}</span>\n'
            f'                  <span class="bar-context">{esc(context)}</span>\n'
            f'                </div>\n'
            f'                <div class="bar-track" style="--bar-width: {width:.4f}%; --zero-position: {zero:.4f}%;">\n'
            f'                  <span class="row-zero-line" aria-hidden="true"></span>\n'
            f'                  <div class="bar {kind}"></div>\n'
            f'                  <span class="bar-value {kind}-value{inside}">{c["coef"]:.5f}</span>\n'
            f'                </div>\n'
            f'              </div>\n')

    d = step_decimals(step)
    ticks = "".join(f'                <span class="chart-tick" style="left: {i / 6 * 100:.4f}%;">'
                    f'{tick_label((i - 3) * step, d)}</span>\n' for i in range(7))

    # Guides are only drawn for thresholds that fall inside this page's axis.
    in_axis = [t for t in (STRONG_NEG, STRONG_POS) if -axis <= t <= axis]
    guides = "".join(f'                <span class="guide" style="left: {(t + axis) / (2 * axis) * 100:.4f}%;"></span>\n'
                     for t in in_axis)

    legend = []
    if n_strong_bars:
        legend.append('<span class="legend-item"><span class="swatch strong" aria-hidden="true"></span> Strong correlation</span>')
    if n_strong_bars < len(bars):
        legend.append('<span class="legend-item"><span class="swatch" aria-hidden="true"></span> Other non-zero coefficient</span>')
    if in_axis:
        legend.append('<span class="legend-item"><span class="swatch guide-swatch" aria-hidden="true"></span> '
                      f'Threshold ({", ".join(minus(t) for t in in_axis)})</span>')
    legend_html = "".join(f'            {item}\n' for item in legend)

    return "".join(out), ticks, guides, legend_html, len(bars)


def row_html(c):
    cl_href = esc(CLUSTER_LINK.format(cluster=c["cluster"]))
    strong = is_strong(c["coef"])
    cls = ' class="is-strong"' if strong else ""
    tip = ' title="Strong correlation"' if strong else ""
    if c["n_met"] > 1:
        mcount = f'<span class="metabolite-count is-flagged" title="{esc(FLAG_TIP)}">({c["n_met"]})</span>'
    else:
        mcount = f'<span class="metabolite-count">({c["n_met"]})</span>'
    if c["n_feat"] is None:
        feat, feat_sort = '<span class="muted">&#8212;</span>', -1
    else:
        feat, feat_sort = str(c["n_feat"]), c["n_feat"]
    search = f'{c["cluster"]} {c["gene"]} {c["acc"]}'.lower()
    return (
        f'                <tr{cls}\n'
        f'                  data-coefficient="{c["coef"]}"\n'
        f'                  data-tissue="{esc(c["tissue"])}"\n'
        f'                  data-mode="{esc(c["mode"])}"\n'
        f'                  data-metabolites="{c["n_met"]}"\n'
        f'                  data-search="{esc(search)}">\n'
        f'                  <td><a class="cluster-link" href="{cl_href}">{esc(c["cluster"])}</a></td>\n'
        f'                  <td data-sort-value="{esc(c["gene"])}">\n'
        f'                    <span class="gene-name">{esc(c["gene"])}</span>\n'
        f'                    <span class="uniprot-wrap">(<a class="uniprot-link" href="https://www.uniprot.org/uniprotkb/{esc(c["acc"])}/entry" target="_blank" rel="noopener noreferrer" title="Open {esc(c["acc"])} in UniProt">{esc(c["acc"])}</a>)</span>\n'
        f'                  </td>\n'
        f'                  <td data-sort-value="{esc(c["tissue"])}">{esc(c["tissue"])}</td>\n'
        f'                  <td class="nowrap" data-sort-value="{esc(c["mode"])}">{esc(c["mode"])}</td>\n'
        f'                  <td class="coef-cell" data-value="{esc(c["coef_str"])}"><span class="coef"{tip}>{c["coef"]:.5f}</span></td>\n'
        f'                  <td class="feature-count" data-value="{feat_sort}">{feat}{mcount}</td>\n'
        f'                  <td class="explore-links">\n'
        f'                    <a href="{cl_href}">[cluster]</a>\n'
        f'                    <a href="{esc(PROTEIN_LINK.format(acc=c["acc"]))}">[protein]</a>\n'
        f'                  </td>\n'
        f'                </tr>\n')


def ordered(values, order):
    present = set(values)
    return [v for v in order if v in present] + sorted(present - set(order))


def page_body(name, rows):
    n = len(rows)
    tissues = ordered([c["tissue"] for c in rows], list(TISSUE_OF.values()))
    modes = ordered([c["mode"] for c in rows], list(MODE_OF.values()))
    n_prot = len({c["acc"] for c in rows})
    n_strong = sum(1 for c in rows if is_strong(c["coef"]))
    bars, ticks, guides, legend, n_bars = chart_html(rows)
    table_rows = "".join(row_html(c) for c in sorted(rows, key=lambda c: -c["coef"]))
    tissue_opts = "".join(f"<option>{esc(t)}</option>" for t in tissues)
    mode_opts = "".join(f"<option>{esc(m)}</option>" for m in modes)

    return f"""<nav class="breadcrumb" aria-label="Breadcrumb">
      <a href="../index.html">Home</a>
      <span class="sep" aria-hidden="true">/</span>
      <a href="../metabolites.html">Annotated metabolites</a>
      <span class="sep" aria-hidden="true">/</span>
      <strong>{esc(name)}</strong>
    </nav>

    <section class="feature-head">
      <p class="feature-kicker">Annotated metabolite</p>
      <h1>{esc(name)}</h1>

      <div class="feature-tags">
        <span class="tag"><span class="tag-key">Tissues</span> <span class="tag-value">{esc("; ".join(tissues))}</span></span>
        <span class="tag"><span class="tag-key">Ion modes</span> <span class="tag-value">{esc("; ".join(modes))}</span></span>
      </div>

      <dl class="stat-strip">
        <div class="stat">
          <dt class="stat-label">Correlation clusters</dt>
          <dd class="stat-value">{n}</dd>
        </div>
        <div class="stat">
          <dt class="stat-label">Unique proteins</dt>
          <dd class="stat-value">{n_prot}</dd>
        </div>
        <div class="stat">
          <dt class="stat-label">Strong correlations</dt>
          <dd class="stat-value">{n_strong}<span class="of">of {n}</span></dd>
        </div>
      </dl>
    </section>

    <section class="panel associations-panel">
      <div class="panel-title">
        <h2>Correlation clusters containing this metabolite</h2>
        <span class="panel-note">Peak coefficients above {minus(STRONG_POS)} or below {minus(STRONG_NEG)} are strong correlations in this dataset.</span>
      </div>

      <div class="association-grid">
        <section class="subpanel chart-card" aria-labelledby="chart-title">
          <div class="subpanel-head">
            <h3 id="chart-title">Top protein&#8211;metabolite correlation clusters</h3>
            <span class="count">{n_bars} largest coefficients</span>
          </div>

          <div class="chart-wrap">
            <div class="chart-plot">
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
              <p class="axis-label">peak coefficient</p>
            </div>
          </div>

          <div class="chart-legend">
{legend}          </div>
        </section>

        <section class="subpanel table-card" aria-labelledby="table-title">
          <div class="subpanel-head">
            <h3 id="table-title">All correlation clusters <span class="count">(n = {n})</span></h3>
            <span class="shown-count" id="shown-count"></span>
          </div>

          <div class="filters">
            <label>Search
              <input id="table-search" type="search" placeholder="Cluster, gene or UniProt">
            </label>
            <label>Tissue
              <select id="tissue-filter">
                <option value="">All tissues</option>{tissue_opts}
              </select>
            </label>
            <label>Ion mode
              <select id="mode-filter">
                <option value="">All ion modes</option>{mode_opts}
              </select>
            </label>
            <label>Correlation
              <select id="strength-filter">
                <option value="all">All</option>
                <option value="strong">Strong only</option>
              </select>
            </label>
          </div>

          <div class="table-scroll" tabindex="0">
            <table id="cluster-table">
              <thead>
                <tr>
                  <th><button class="sort-button" data-sort="text">Cluster <span class="arrow">&#8597;</span></button></th>
                  <th><button class="sort-button" data-sort="text">Gene (UniProt) <span class="arrow">&#8597;</span></button></th>
                  <th><button class="sort-button" data-sort="text">Tissue <span class="arrow">&#8597;</span></button></th>
                  <th><button class="sort-button" data-sort="text">Ion mode <span class="arrow">&#8597;</span></button></th>
                  <th aria-sort="descending"><button class="sort-button" data-sort="number" data-initial-sort="descending">Peak coefficient <span class="arrow">&#8595;</span></button></th>
                  <th><button class="sort-button" data-sort="number" title="{esc(FEATURES_HELP)}"><span class="th-help">Features</span> <span class="arrow">&#8597;</span></button></th>
                  <th>Explore</th>
                </tr>
              </thead>
              <tbody>
{table_rows}              </tbody>
            </table>
          </div>
          <div class="table-note">Default order: peak coefficient, high to low. Scroll to view all clusters.</div>
        </section>
      </div>
    </section>

    <aside class="info-box">
      <div class="info-icon" aria-hidden="true">i</div>
      <div>
        <strong>Explore related information</strong>
        <p>Open <em>[cluster]</em> to review the individual mass features, annotations, intensities and coefficients behind a correlation, or <em>[protein]</em> to review the other metabolite clusters associated with that protein. In the Features column, the first number is the mass features in the cluster and the number in parentheses is the annotated metabolites it contains; where that is more than one, the coefficient might not be specific to this metabolite.</p>
      </div>
    </aside>

    <!-- Developer-only identifier: intentionally visually hidden on the page. -->
    <div class="developer-id" aria-hidden="true" data-metabolite="{esc(name)}">Metabolite: {esc(name)}</div>
"""


# ---------------------------------------------------------------- main
def main():
    test_mode = len(sys.argv) > 1 and sys.argv[1].lower() == "test"
    t0 = time.time()
    head, tail = split_template(TEMPLATE.read_text(encoding="utf-8"))
    mets = load_metabolites()
    files = assign_file_names(sorted(mets))

    # lookup table: metabolite name -> page file (full list, also in test mode)
    INDEX_CSV.parent.mkdir(parents=True, exist_ok=True)
    with open(INDEX_CSV, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["metabolite", "file_name", "clusters"])
        for name in sorted(mets, key=str.lower):
            w.writerow([name, files[name], len(mets[name])])
    renamed = sum(1 for n in mets if files[n] != FILE_PATTERN.format(slug=n))
    print(f"  File names: {renamed:,} of {len(mets):,} names needed changes to be file-safe. "
          f"Full list: {INDEX_CSV}")

    names = sorted(mets, key=str.lower)
    if test_mode:
        names = names[:20]
        print("TEST MODE: building 20 pages only")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cl_existing = {p.name for p in CL_DIR.glob("UnCLAMP_*.html")} if CL_DIR.exists() else None
    missing_cl, written = set(), set()
    for i, name in enumerate(names, 1):
        rows = mets[name]
        if cl_existing is not None:
            missing_cl |= {c["cluster"] for c in rows
                           if Path(CLUSTER_LINK.format(cluster=c["cluster"])).name not in cl_existing}
        page = head.replace("{TITLE}", f"{esc(name)} | UnCLAMP") + page_body(name, rows) + tail
        (OUT_DIR / files[name]).write_text(page, encoding="utf-8")
        written.add(files[name].lower())
        if i % 200 == 0 or i == len(names):
            print(f"  wrote {i:,}/{len(names):,} pages", end="\r")
    print()
    if missing_cl:
        print(f"  NOTE: {len(missing_cl):,} [cluster] links point to pages not found in {CL_DIR}, "
              f"e.g. {sorted(missing_cl)[:3]}")
    if REMOVE_OLD_PAGES and not test_mode:
        old = [p for p in OUT_DIR.glob("UnCLAMP_*.html") if p.name.lower() not in written]
        for p in old:
            p.unlink()
        if old:
            print(f"  Removed {len(old):,} old pages that are no longer part of the site.")
    print(f"Done: {len(names):,} pages in {OUT_DIR}  ({time.time() - t0:.0f} s)")

if __name__ == "__main__":
    main()
