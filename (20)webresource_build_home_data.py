# -*- coding: utf-8 -*-
"""
UnCLAMP - build the search data used by the home page (index.html).

Usage:  python build_home_data.py
Writes: D:\\UnCLAMP\\static\\home_data.js
Run it again whenever your features, proteins or pages change.
"""
import re, csv, json, time, datetime
from pathlib import Path
import pandas as pd

# ============================ SETTINGS ============================
ROOT         = Path(r"D:\UnCLAMP")
ANNOT_XLSX   = ROOT / "Dataset" / "20261111_FeatureID-Annotation_FINAL.xlsx"
PROTEIN_XLSX = ROOT / "Dataset" / "protein_all.xlsx"
MF_DIR, PRO_DIR, CL_DIR = ROOT / "MF", ROOT / "Pro", ROOT / "Cl"
MET_DIR      = ROOT / "S"                                      # metabolite pages
MET_INDEX    = ROOT / "Dataset" / "metabolite_page_index.csv"  # written by make_met_pages.py
OUT_JS       = ROOT / "static" / "home_data.js"
# ==================================================================


def load_features(mf_pages):
    print(f"Reading {ANNOT_XLSX.name} ...")
    df = pd.read_excel(ANNOT_XLSX, dtype=str).iloc[:, :2]
    df.columns = ["uid", "annot"]
    df = df.dropna(subset=["uid"])
    p = df["uid"].str.strip().str.extract(r"^(?P<key>[^$]+)\$(?P<mz>[^@]+)@(?P<rt>[^!]+)!(?P<inten>.+)$")
    df = pd.concat([df, p], axis=1).dropna(subset=["key"])
    feats, no_page, bad = [], 0, 0
    for r in df.itertuples(index=False):
        has_page = f"UnCLAMP_{r.key}.html" in mf_pages
        no_page += not has_page
        try:
            mz, rt, inten = float(r.mz), float(r.rt), round(float(r.inten))
        except ValueError:
            bad += 1
            continue
        annot = "" if pd.isna(r.annot) else str(r.annot).strip()
        feats.append([r.key, round(mz, 6), round(rt, 2), inten, "" if annot == "{}" else annot, int(has_page)])
    print(f"  {len(feats):,} features: {len(feats) - no_page:,} with a page (protein predictors), "
          f"{no_page:,} without{f'; {bad} unreadable rows skipped' if bad else ''}")
    return feats


def load_proteins(pro_pages):
    print(f"Reading {PROTEIN_XLSX.name} ...")
    df = pd.read_excel(PROTEIN_XLSX, dtype=str).iloc[:, :2]
    df.columns = ["acc", "genes"]
    prots, seen, no_page = [], set(), []
    for r in df.dropna(subset=["acc"]).itertuples(index=False):
        acc = r.acc.strip()
        if acc in seen:
            continue
        seen.add(acc)
        if f"UnCLAMP_{acc}.html" not in pro_pages:
            no_page.append(acc)
            continue
        names = str(r.genes).split() if isinstance(r.genes, str) else []
        prots.append([acc, names[0] if names else "", " ".join(names[1:])])
    # protein pages that are not in the list still get an entry (searchable by accession)
    extra = sorted(p[len("UnCLAMP_"):-len(".html")] for p in pro_pages)
    extra = [a for a in extra if a not in seen]
    prots += [[a, "", ""] for a in extra]
    print(f"  {len(prots):,} proteins with a page")
    if no_page:
        print(f"  NOTE: {len(no_page):,} proteins in the list have no page in {PRO_DIR} and were left out, "
              f"e.g. {no_page[:3]}")
    if extra:
        print(f"  NOTE: {len(extra):,} protein pages are not in {PROTEIN_XLSX.name}; "
              f"they are searchable by accession only, e.g. {extra[:3]}")
    return prots


def load_metabolites():
    """[[metabolite name, page file], ...] for metabolites that have a page."""
    if not MET_INDEX.exists():
        print(f"  NOTE: {MET_INDEX.name} not found - run make_met_pages.py first. "
              f"Metabolite suggestions will show without page links.")
        return []
    pages = {f.name for f in MET_DIR.glob("UnCLAMP_*.html")} if MET_DIR.exists() else set()
    mets, missing = [], 0
    with open(MET_INDEX, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            if row["file_name"] in pages:
                mets.append([row["metabolite"], row["file_name"]])
            else:
                missing += 1
    print(f"  {len(mets):,} metabolites with a page")
    if missing:
        print(f"  NOTE: {missing:,} metabolites in {MET_INDEX.name} have no page in {MET_DIR} "
              f"(run make_met_pages.py without 'test' to build them all)")
    return mets


def main():
    t0 = time.time()
    for d in (MF_DIR, PRO_DIR):
        if not d.exists():
            raise SystemExit(f"ERROR: folder not found: {d}")
    mf_pages = {f.name for f in MF_DIR.glob("UnCLAMP_*.html")}
    pro_pages = {f.name for f in PRO_DIR.glob("UnCLAMP_*.html")}
    n_clusters = sum(1 for _ in CL_DIR.glob("UnCLAMP_*.html")) if CL_DIR.exists() else 0

    data = {
        "built": datetime.date.today().isoformat(),
        "counts": {"clusters": n_clusters},
        "features": load_features(mf_pages),
        "proteins": load_proteins(pro_pages),
        "metabolites": load_metabolites(),
    }
    data["counts"]["features"] = len(data["features"])
    data["counts"]["linked_features"] = sum(f[5] for f in data["features"])
    data["counts"]["proteins"] = len(data["proteins"])
    data["counts"]["metabolites"] = len(data["metabolites"])

    OUT_JS.parent.mkdir(parents=True, exist_ok=True)
    js = ("// UnCLAMP home page search data - generated by build_home_data.py, do not edit by hand\n"
          "window.UNCLAMP_DATA = " + json.dumps(data, ensure_ascii=False, separators=(",", ":")) + ";\n")
    OUT_JS.write_text(js, encoding="utf-8")
    print(f"Done: wrote {OUT_JS} ({OUT_JS.stat().st_size / 1e6:.1f} MB) in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
