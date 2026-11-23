# -*- coding: utf-8 -*-
"""
UnCLAMP - generate one protein page per protein from the template.

Usage (from a Command Prompt):
    python make_pro_pages.py          -> build ALL protein pages
    python make_pro_pages.py test     -> build only the first 20 pages (quick check)
"""
import sys, re, html, json, math, time
from pathlib import Path
import pandas as pd

# ============================ SETTINGS ============================
ROOT       = Path(r"D:\UnCLAMP")
TEMPLATE   = ROOT / "Template" / "UnCLAMP_P60334.html"
DATA_XLSX  = ROOT / "Dataset" / "20261111_protein_page_data.xlsx"
NEFF_XLSX  = ROOT / "Dataset" / "20261111_Neff.xlsx"        # Protein UniProt ID | Tissue | N_eff
OUT_DIR    = ROOT / "Pro"
CL_DIR     = ROOT / "Cl"                                   # used only to check cluster links
FILE_PATTERN = "UnCLAMP_{acc}.html"                        # UnCLAMP_P60334.html

CLUSTER_LINK = "../Cl/UnCLAMP_{cluster}.html"              # relative to the Pro folder

# First letter of the tissue code -> tissue, second letter -> ion mode (as in the template)
TISSUE_OF = {"B": "Brown adipose tissue", "L": "Liver"}
MODE_OF   = {"N": "ESI\u2212", "P": "ESI+"}                  # ESI- uses a true minus sign, as in the template

# Predictor specificity. Tissue labels are taken from the N_eff file as written
# (BAT, Liver); this list only fixes the order they appear in, and any label not
# listed is appended alphabetically.
NEFF_TISSUE_ORDER = ["BAT", "Liver"]
NEFF_DECIMALS = 2

# Coefficients above STRONG_POS or below STRONG_NEG are flagged as strong
# correlations: deep-green bars, a pill in the table, and a "Strong correlation"
# tooltip. These two numbers are also written into the page script, so this is
# the only place to change them. Keep them in step with the other generators.
STRONG_POS = 0.257
STRONG_NEG = -0.255

# Delete old UnCLAMP_*.html pages in Pro that are not rebuilt this run (full runs only).
REMOVE_OLD_PAGES = True
# ==================================================================

# Fallback CSS, only injected if the template predates the value-inside rules.
EXTRA_CSS = """
/* value label placed inside long bars */
.bar-row .bar-value.value-inside { color: var(--green-800); }
.bar-row.is-strong .bar-value.value-inside { color: #ffffff; }
.positive-value.value-inside { left: auto; right: calc(100% - var(--zero-position) - var(--bar-width) + 7px); }
.negative-value.value-inside { right: auto; left: calc(var(--zero-position) - var(--bar-width) + 7px); }
"""


# ---------------------------------------------------------------- helpers
def esc(s):
    return html.escape(str(s), quote=True).replace("&#x27;", "&#39;")

def is_strong(c):
    return c > STRONG_POS or c < STRONG_NEG

def minus(v):
    """Number with a typographic minus sign, to match the axis ticks."""
    return f"{v:g}".replace("-", "\u2212")

def names_from_annotations(cell):
    """'Hypotaurine{[M-H]-};{};L-Threonine{[M+H]+}' -> (['Hypotaurine','L-Threonine'], 2 annotated features).

    Note the split happens on the raw text, before any HTML escaping: a name such
    as "Cytidine 5'-diphosphocholine" escapes to ...5&#39;-... and a later split
    on ';' would cut it in half."""
    if cell is None or (isinstance(cell, float) and math.isnan(cell)):
        return [], 0
    names, n_annot = [], 0
    for a in re.split(r"(?<=\})\s*;\s*", str(cell).strip()):
        m = re.match(r"^(.*?)\{.*\}\s*$", a.strip(), flags=re.S)
        name = (m.group(1) if m else a).strip()
        if name:
            n_annot += 1
            if name not in names:
                names.append(name)
    return names, n_annot


# ---------------------------------------------------------------- data
def load_proteins():
    print(f"Reading {DATA_XLSX.name} ...")
    sheets = pd.read_excel(DATA_XLSX, sheet_name=None, dtype=str)
    need = ["protein_cluster", "gene", "peak_coefficient", "annotations"]
    frames = []
    for name, df in sheets.items():
        df.columns = [str(c).strip().lower() for c in df.columns]
        if all(c in df.columns for c in need):
            frames.append(df[need])
    if not frames:
        sys.exit(f"ERROR: no sheet with columns {need} in {DATA_XLSX}")
    df = pd.concat(frames, ignore_index=True).dropna(subset=["protein_cluster"])

    proteins, problems = {}, []
    for r in df.itertuples(index=False):
        pc = r.protein_cluster.strip()
        m = re.match(r"^(?P<acc>.+)_(?P<code>[A-Za-z]{2})cluster(?P<num>\w+)$", pc)
        if not m:
            problems.append(f"{pc}: cluster name not recognised"); continue
        code = m["code"].upper()
        try:
            coef = float(r.peak_coefficient)
            if math.isnan(coef):
                raise ValueError
        except (TypeError, ValueError):
            problems.append(f"{pc}: peak_coefficient is not a number ({r.peak_coefficient!r}) -> skipped"); continue
        names, n_annot = names_from_annotations(r.annotations)
        acc = m["acc"]
        p = proteins.setdefault(acc, {"acc": acc, "gene": "", "clusters": []})
        if isinstance(r.gene, str) and r.gene.strip() and not p["gene"]:
            p["gene"] = r.gene.strip()
        p["clusters"].append(dict(
            cluster=pc, short=pc[len(acc) + 1:], code=code,
            tissue=TISSUE_OF.get(code[0], code), mode=MODE_OF.get(code[1], code),
            coef=coef, coef_str=json.dumps(coef), names=names, n_annot=n_annot))

    print(f"  {sum(len(p['clusters']) for p in proteins.values()):,} clusters for {len(proteins):,} proteins")
    unknown = {c["code"] for p in proteins.values() for c in p["clusters"]
               if c["code"][0] not in TISSUE_OF or c["code"][1] not in MODE_OF}
    if unknown:
        print(f"  NOTE: unknown tissue/mode codes {sorted(unknown)} shown as-is. Add them to TISSUE_OF / MODE_OF.")
    if problems:
        print(f"  {len(problems)} problem(s):")
        for x in problems[:15]:
            print("   -", x)
        if len(problems) > 15:
            print(f"   ... and {len(problems) - 15} more")
    return list(proteins.values())


def load_neff():
    """accession -> [(tissue, N_eff), ...]. A protein with no correlation in a
    tissue has no row in the file, and so no entry here."""
    if not NEFF_XLSX.exists():
        print(f"  WARNING: N_eff file not found: {NEFF_XLSX}\n"
              f"           -> every page shows 'not available' for specificity.")
        return {}
    print(f"Reading {NEFF_XLSX.name} ...")
    neff, skipped = {}, 0
    for name, df in pd.read_excel(NEFF_XLSX, sheet_name=None, dtype=str).items():
        cols = {str(c).strip().lower(): c for c in df.columns}
        def find(*words):
            for low, orig in cols.items():
                if any(w in low for w in words):
                    return orig
            return None
        c_acc = find("uniprot", "protein")
        c_tis = find("tissue")
        c_val = find("n_eff", "neff")
        if not (c_acc and c_tis and c_val):
            continue
        for acc, tis, val in df[[c_acc, c_tis, c_val]].itertuples(index=False):
            if pd.isna(acc) or pd.isna(tis) or pd.isna(val):
                skipped += 1
                continue
            try:
                v = float(val)
            except (TypeError, ValueError):
                skipped += 1
                continue
            neff.setdefault(str(acc).strip(), {})[str(tis).strip()] = v
    if not neff:
        print("  WARNING: no sheet with UniProt / Tissue / N_eff columns -> specificity left blank.")
        return {}

    order = {t: i for i, t in enumerate(NEFF_TISSUE_ORDER)}
    out = {acc: sorted(d.items(), key=lambda kv: (order.get(kv[0], len(order)), kv[0]))
           for acc, d in neff.items()}
    tissues = sorted({t for d in out.values() for t, _ in d})
    print(f"  N_eff for {len(out):,} proteins across {tissues}")
    extra = [t for t in tissues if t not in order]
    if extra:
        print(f"  NOTE: tissue labels {extra} are not in NEFF_TISSUE_ORDER; they are listed last.")
    if skipped:
        print(f"  NOTE: {skipped:,} N_eff rows skipped (missing or non-numeric values)")
    return out


# ---------------------------------------------------------------- HTML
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


def ordered_present(values, order):
    present = set(values)
    return [v for v in order if v in present] + sorted(present - set(order))


def heading_html(acc, gene):
    """Gene symbol with the accession beside it; just the accession when the
    protein has no gene symbol, so the heading is never an empty badge."""
    link = (f'<a href="https://www.uniprot.org/uniprotkb/{esc(acc)}/entry" target="_blank" '
            f'rel="noopener noreferrer" title="Open {esc(acc)} in UniProt">{esc(acc)}</a>')
    if gene and gene != acc:
        return f'{esc(gene)}<span class="accession-badge">{link}</span>'
    return link


def neff_html(entries):
    if not entries:
        return '<span class="neff-none">not available</span>'
    items = "".join(f'<span class="neff"><span class="neff-tissue">{esc(t)}</span>{v:.{NEFF_DECIMALS}f}</span>'
                    for t, v in entries)
    return f'<span class="neff-list">{items}</span>'


def row_html(c, acc):
    search = (c["cluster"] + " " + "; ".join(c["names"])).lower()
    strong = is_strong(c["coef"])
    cls = " is-strong" if strong else ""
    tip = ' title="Strong correlation"' if strong else ""
    if c["names"]:
        n = c["n_annot"]
        ann = (f'<div>{esc("; ".join(c["names"]))}</div>\n'
               f'                    <div class="annotation-note">{n} annotated feature{"s" if n != 1 else ""}</div>')
    else:
        ann = '<span class="not-annotated">Not annotated</span>'
    return (
        f'                <tr class="cluster-row{cls}"\n'
        f'                  data-cluster="{esc(c["cluster"])}"\n'
        f'                  data-tissue="{esc(c["tissue"])}"\n'
        f'                  data-mode="{esc(c["mode"])}"\n'
        f'                  data-coefficient="{c["coef_str"]}"\n'
        f'                  data-annotated="{"yes" if c["names"] else "no"}"\n'
        f'                  data-search="{esc(search)}">\n'
        f'                  <td class="cluster-name">{esc(c["short"])}</td>\n'
        f'                  <td>{esc(c["tissue"])}</td>\n'
        f'                  <td class="nowrap">{esc(c["mode"])}</td>\n'
        f'                  <td class="annotation-cell">{ann}</td>\n'
        f'                  <td class="coef-cell"><span class="coef"{tip}>{c["coef"]:.5f}</span></td>\n'
        f'                  <td class="explore-links"><a href="{esc(CLUSTER_LINK.format(cluster=c["cluster"], acc=acc))}">[cluster]</a></td>\n'
        f'                </tr>\n')


def page_body(p, neff):
    acc, cl = esc(p["acc"]), p["clusters"]
    n = len(cl)
    tissues = ordered_present([c["tissue"] for c in cl], list(TISSUE_OF.values()))
    modes = ordered_present([c["mode"] for c in cl], list(MODE_OF.values()))
    n_annotated = sum(1 for c in cl if c["names"])
    n_strong = sum(1 for c in cl if is_strong(c["coef"]))
    tissue_opts = "".join(f'\n                  <option value="{esc(t)}">{esc(t)}</option>' for t in tissues)
    mode_opts = "".join(f'\n                  <option value="{esc(m)}">{esc(m)}</option>' for m in modes)
    rows = "".join(row_html(c, p["acc"]) for c in sorted(cl, key=lambda c: -c["coef"]))
    chart_data = [{"cluster": c["cluster"], "short_cluster": c["short"], "coefficient": c["coef"]}
                  for c in sorted(cl, key=lambda c: c["cluster"])]
    chart_json = json.dumps(chart_data, ensure_ascii=False).replace("</", "<\\/")

    return f"""<nav class="breadcrumb" aria-label="Breadcrumb">
      <a href="../index.html">Home</a>
      <span class="sep" aria-hidden="true">/</span>
      <a href="../proteins.html">Proteins</a>
      <span class="sep" aria-hidden="true">/</span>
      <strong>{acc}</strong>
    </nav>

    <section class="feature-head">
      <p class="feature-kicker">Protein</p>
      <h1>{heading_html(p["acc"], p["gene"])}</h1>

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
          <dt class="stat-label">Annotated clusters</dt>
          <dd class="stat-value">{n_annotated}<span class="of">of {n}</span></dd>
        </div>
        <div class="stat">
          <dt class="stat-label"><a class="stat-help" href="../about.html#specificity" title="{esc(NEFF_HELP)}">Specificity (N_eff)</a></dt>
          <dd class="stat-value">{neff_html(neff.get(p["acc"], []))}</dd>
        </div>
        <div class="stat">
          <dt class="stat-label">Strong correlations</dt>
          <dd class="stat-value">{n_strong}<span class="of">of {n}</span></dd>
        </div>
      </dl>
    </section>

    <section class="panel associations-panel">
      <div class="panel-title">
        <h2>Metabolite correlation clusters associated with this protein</h2>
        <span class="panel-note">Peak coefficients above {minus(STRONG_POS)} or below {minus(STRONG_NEG)} are strong correlations in this dataset.</span>
      </div>

      <div class="association-grid">
        <section class="subpanel chart-card" aria-labelledby="chart-title">
          <div class="subpanel-head">
            <h3 id="chart-title">Strongest cluster coefficients</h3>
            <span class="count" id="chart-count"></span>
          </div>
          <div class="chart-wrap" id="cluster-chart" aria-label="Cluster coefficient bar chart"></div>
          <div class="chart-legend" id="chart-legend"></div>
        </section>

        <section class="subpanel table-card" aria-labelledby="table-title">
          <div class="subpanel-head">
            <h3 id="table-title">All correlation clusters <span class="count">(n = {n})</span></h3>
            <span class="shown-count" id="shown-count"></span>
          </div>

          <div class="filters">
            <label>Search
              <input id="cluster-search" type="search" placeholder="Cluster or metabolite">
            </label>
            <label>Tissue
              <select id="tissue-filter">
                <option value="all">All</option>{tissue_opts}
              </select>
            </label>
            <label>Ion mode
              <select id="mode-filter">
                <option value="all">All</option>{mode_opts}
              </select>
            </label>
            <label>Annotation
              <select id="annotation-filter">
                <option value="all">All</option>
                <option value="annotated">Annotated</option>
                <option value="unannotated">Not annotated</option>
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
              <colgroup>
                <col class="c-cluster">
                <col class="c-tissue">
                <col class="c-mode">
                <col class="c-annotation">
                <col class="c-coeff">
                <col class="c-explore">
              </colgroup>
              <thead>
                <tr>
                  <th data-sort="cluster"><span class="th-label">Cluster <span class="sort-arrow">&#8597;</span></span></th>
                  <th data-sort="tissue"><span class="th-label">Tissue <span class="sort-arrow">&#8597;</span></span></th>
                  <th data-sort="mode"><span class="th-label">Ion mode <span class="sort-arrow">&#8597;</span></span></th>
                  <th data-sort="annotation"><span class="th-label">Annotated metabolite(s) <span class="sort-arrow">&#8597;</span></span></th>
                  <th data-sort="coefficient" aria-sort="descending"><span class="th-label">Peak coefficient <span class="sort-arrow">&#8595;</span></span></th>
                  <th><span class="th-label">Explore</span></th>
                </tr>
              </thead>
              <tbody>
{rows}              </tbody>
            </table>
          </div>
          <div class="table-note">Clusters are ranked from highest to lowest peak coefficient by default. Use the filters or sortable headings to explore the full set.</div>
        </section>
      </div>
    </section>

    <aside class="info-box">
      <div class="info-icon" aria-hidden="true">i</div>
      <div>
        <strong>Explore related metabolites</strong>
        <p>Open a cluster page to see the individual mass features, annotations, intensities and coefficients supporting that protein&#8211;metabolite correlation.</p>
      </div>
    </aside>

    <script id="protein-cluster-data" type="application/json">{chart_json}</script>

    <!-- Developer-only identifier: intentionally visually hidden on the page. -->
    <div class="developer-id" aria-hidden="true" data-protein-id="{acc}">Protein ID: {acc}</div>
"""


# The hover explanation on the specificity label. The full definition lives on
# the About page, at the #specificity anchor the label links to.
NEFF_HELP = ("N_eff, the effective number of correlated clusters for this protein. Higher means "
             "its signal is spread across more clusters; near 1 means it is concentrated in a "
             "single cluster. Click for the full definition on the About page.")


# ---------------------------------------------------------------- main
def main():
    test_mode = len(sys.argv) > 1 and sys.argv[1].lower() == "test"
    t0 = time.time()
    head, tail = split_template(TEMPLATE.read_text(encoding="utf-8"))
    proteins = load_proteins()
    neff = load_neff()

    n_rows = sum(len(p["clusters"]) for p in proteins)
    n_strong = sum(1 for p in proteins for c in p["clusters"] if is_strong(c["coef"]))
    print(f"  {n_strong:,} of {n_rows:,} peak coefficients are strong "
          f"(> {STRONG_POS} or < {STRONG_NEG})")
    if neff:
        no_neff = [p["acc"] for p in proteins if p["acc"] not in neff]
        if no_neff:
            print(f"  NOTE: {len(no_neff):,} proteins have no N_eff row, shown as 'not available', "
                  f"e.g. {no_neff[:3]}")

    if test_mode:
        proteins = proteins[:20]
        print("TEST MODE: building 20 pages only")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cl_existing = {f.name for f in CL_DIR.glob("UnCLAMP_*.html")} if CL_DIR.exists() else None
    written, missing_cl = set(), []
    for i, p in enumerate(proteins, 1):
        if cl_existing is not None:
            missing_cl += [c["cluster"] for c in p["clusters"]
                           if Path(CLUSTER_LINK.format(cluster=c["cluster"], acc=p["acc"])).name not in cl_existing]
        title = f"{esc(p['gene'] or p['acc'])} ({esc(p['acc'])}) | UnCLAMP" if p["gene"] and p["gene"] != p["acc"] \
            else f"{esc(p['acc'])} | UnCLAMP"
        page = head.replace("{TITLE}", title) + page_body(p, neff) + tail
        fname = FILE_PATTERN.format(acc=p["acc"])
        (OUT_DIR / fname).write_text(page, encoding="utf-8")
        written.add(fname)
        if i % 1000 == 0 or i == len(proteins):
            print(f"  wrote {i:,}/{len(proteins):,} pages", end="\r")
    print()
    if missing_cl:
        print(f"  NOTE: {len(missing_cl):,} [cluster] links point to pages not found in {CL_DIR}, "
              f"e.g. {missing_cl[:3]}")
    if REMOVE_OLD_PAGES and not test_mode:
        old = [f for f in OUT_DIR.glob("UnCLAMP_*.html") if f.name not in written]
        for f in old:
            f.unlink()
        if old:
            print(f"  Removed {len(old):,} old pages that are no longer part of the site.")
    print(f"Done: {len(proteins):,} pages in {OUT_DIR}  ({time.time() - t0:.0f} s)")

if __name__ == "__main__":
    main()
