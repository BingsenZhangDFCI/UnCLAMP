import argparse, math, re, sys
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt

MAD_POS = 0.257
MAD_NEG = -0.255

ROOT = Path('.')
INPUT = ROOT / 'input'
DB = ROOT / 'databases'
# Separate output folder prevents stale old panels, tables, and text files.
OUT = ROOT / 'Rhea and TCDB analysis output'
OUT.mkdir(parents=True, exist_ok=True)

# ---------- helpers ----------

def norm_chebi(x):
    if pd.isna(x):
        return None
    s = str(x).strip()
    if not s:
        return None
    m = re.fullmatch(r'(?:CHEBI:)?(\d+)', s, flags=re.I)
    return f'CHEBI:{m.group(1)}' if m else None


def parse_chebi_list(val):
    if pd.isna(val):
        return []
    s = str(val)
    toks = re.findall(r'(?:CHEBI:)?\d+', s, flags=re.I)
    out = []
    for t in toks:
        c = norm_chebi(t)
        if c and c not in out:
            out.append(c)
    return out


def normalized_chem_key(row):
    ids = parse_chebi_list(row.get('physiological_ChEBI_ID', ''))
    if ids:
        return '|'.join(sorted(ids))
    return str(row.get('metabolite', '')).strip()


def find_first(paths):
    for p in paths:
        if p.exists():
            return p
    return None


def read_table(path: Path):
    suf = path.suffix.lower()
    if suf in ['.xlsx', '.xls']:
        return pd.read_excel(path)
    if suf in ['.txt', '.tsv', '.rpt']:
        return pd.read_csv(path, sep='\t', dtype=str)
    if suf == '.csv':
        return pd.read_csv(path, dtype=str)
    raise ValueError(f'Unsupported file type: {path}')


def col_by_patterns(df, patterns, required=True):
    cols = list(df.columns)
    low = {c: str(c).strip().lower() for c in cols}
    for pats in patterns:
        for c, cl in low.items():
            ok = True
            for p in pats:
                if p not in cl:
                    ok = False
                    break
            if ok:
                return c
    if required:
        raise ValueError(f'Could not find column matching any of: {patterns}. Columns: {cols}')
    return None

# ---------- input parsing ----------

def load_associations():
    f = find_first([INPUT / 'associations.xlsx', INPUT / 'associations.xls', INPUT / 'associations.csv'])
    if f is None:
        raise FileNotFoundError('Place associations.xlsx in input/')
    df = read_table(f)
    need = ['protein_cluster', 'gene', 'peak_coefficient', 'metabolite', 'n_metabolites', 'n_features', 'physiological_ChEBI_ID']
    missing = [c for c in need if c not in df.columns]
    if missing:
        raise ValueError(f'associations file missing columns: {missing}')
    df = df.copy()
    df['gene'] = df['gene'].astype(str).str.strip().str.upper()
    df['peak_coefficient'] = pd.to_numeric(df['peak_coefficient'], errors='coerce')
    df['n_features'] = pd.to_numeric(df['n_features'], errors='coerce')
    df['metabolite'] = df['metabolite'].astype(str).str.strip()
    df['chebi_candidates'] = df['physiological_ChEBI_ID'].apply(parse_chebi_list)
    df['chem_key'] = df.apply(normalized_chem_key, axis=1)
    # rescue uniprot accession from protein_cluster
    df['uniprot_from_cluster'] = df['protein_cluster'].astype(str).str.extract(r'^([A-Z0-9]+)')[0].str.strip()
    # collapse duplicates by gene x chem_key choosing row with max abs coef, ties broken by max n_features
    df['abs_coef'] = df['peak_coefficient'].abs()
    df = df.sort_values(['gene', 'chem_key', 'abs_coef', 'n_features'], ascending=[True, True, False, False])
    grp = []
    dup_rows = 0
    for (gene, ck), sub in df.groupby(['gene', 'chem_key'], dropna=False, sort=False):
        row = sub.iloc[0].copy()
        # preserve union of chebi candidates across duplicate rows
        cands = []
        for lst in sub['chebi_candidates']:
            for x in lst:
                if x not in cands:
                    cands.append(x)
        row['chebi_candidates'] = cands
        row['duplicate_count'] = len(sub)
        dup_rows += max(0, len(sub) - 1)
        grp.append(row)
    out = pd.DataFrame(grp).reset_index(drop=True)
    out['pass_mad'] = (out['peak_coefficient'] > MAD_POS) | (out['peak_coefficient'] < MAD_NEG)
    out['pass_mad_nf2'] = out['pass_mad'] & (out['n_features'] >= 2)
    print(f"Input: {len(out):,} distinct LASSO edges; {dup_rows:,} duplicates collapsed; {int(out['pass_mad'].sum()):,} pass MAD thresholds; {out['chem_key'].nunique():,} chemical keys")
    return out, f

# ---------- identifier mapping ----------

def load_uniprot_gene_map(path):
    df = read_table(path)
    acc_col = col_by_patterns(df, [('accession',), ('entry',)])
    gene_col = col_by_patterns(df, [('gene',), ('primary',)], required=False)
    if gene_col is None:
        # fallback to any gene column
        gene_col = col_by_patterns(df, [('gene',)], required=True)
    m = {}
    for _, r in df.iterrows():
        acc = str(r[acc_col]).strip()
        gene = str(r[gene_col]).split()[0].strip().upper() if pd.notna(r[gene_col]) else ''
        if acc and gene:
            m[acc] = gene
    return m


def load_mgi_orthologs(path):
    """Return human-symbol -> mouse-symbol pairs from the official MGI download.

    Current HOM_ProteinCoding.rpt is tab-separated WITHOUT a header:
      MGI ID, mouse symbol, mouse Entrez, HGNC ID, human symbol, human Entrez.
    Also accepts the older homology-cluster table used in synthetic tests.
    """
    with open(path, 'r', encoding='utf-8-sig') as handle:
        first = next((line.strip() for line in handle if line.strip()), '')
    fields = first.split('\t')

    if len(fields) == 6 and fields[0].startswith('MGI:'):
        columns = ['mouse_mgi_id', 'mouse_gene_symbol', 'mouse_ncbi_gene_id',
                   'human_hgnc_id', 'human_gene_symbol', 'human_ncbi_gene_id']
        df = pd.read_csv(path, sep='\t', header=None, names=columns,
                         dtype=str, encoding='utf-8-sig')
        valid_mgi = df['mouse_mgi_id'].str.startswith('MGI:', na=False)
        if len(df) < 100 or valid_mgi.mean() < 0.98:
            raise ValueError('The MGI six-column file failed format validation.')
        mouse = df['mouse_gene_symbol'].fillna('').str.strip().str.upper()
        human = df['human_gene_symbol'].fillna('').str.strip().str.upper()
        pairs_df = pd.DataFrame({'human_gene': human, 'mouse_gene': mouse})
        pairs_df = pairs_df[(pairs_df['human_gene'] != '') &
                            (pairs_df['mouse_gene'] != '')].drop_duplicates()
        # This is a one-to-one MGI source, but audit unexpected symbol collisions.
        ambiguous_human = pairs_df.groupby('human_gene')['mouse_gene'].nunique()
        ambiguous_human = set(ambiguous_human[ambiguous_human > 1].index)
        ambiguous_mouse = pairs_df.groupby('mouse_gene')['human_gene'].nunique()
        ambiguous_mouse = set(ambiguous_mouse[ambiguous_mouse > 1].index)
        problematic = pairs_df[
            pairs_df['human_gene'].isin(ambiguous_human) |
            pairs_df['mouse_gene'].isin(ambiguous_mouse)
        ].copy()
        pairs_df = pairs_df[
            ~pairs_df['human_gene'].isin(ambiguous_human) &
            ~pairs_df['mouse_gene'].isin(ambiguous_mouse)
        ]
        pairs = dict(zip(pairs_df['human_gene'], pairs_df['mouse_gene']))
        print(f'MGI official six-column file (headerless): {len(df):,} input rows; '
              f'{len(pairs):,} unambiguous human-to-mouse gene pairs; '
              f'{len(problematic):,} ambiguous rows excluded')
        return pairs

    # Backward compatibility with homology-cluster tables that have headers.
    df = read_table(path)
    cluster_col = col_by_patterns(df, [('homology',), ('cluster',)], required=False)
    if cluster_col is None:
        cluster_col = col_by_patterns(df, [('db', 'class', 'key')], required=False)
    if cluster_col is None:
        raise ValueError('Unrecognized MGI format. Expected official 6-column '
                         'HOM_ProteinCoding.rpt or a homology-cluster table.')
    tax_col = col_by_patterns(df, [('ncbi', 'taxon'), ('taxon',)], required=False)
    org_col = col_by_patterns(df, [('common', 'organism')], required=False)
    symbol_col = col_by_patterns(df, [('symbol',)], required=True)
    if tax_col is None and org_col is None:
        raise ValueError('Homology-cluster MGI table lacks species information.')
    def species_of(r):
        if tax_col is not None and pd.notna(r[tax_col]):
            taxon = str(r[tax_col]).strip()
            if taxon == '10090': return 'mouse'
            if taxon == '9606': return 'human'
        if org_col is not None and pd.notna(r[org_col]):
            sp = str(r[org_col]).lower()
            if 'mouse' in sp: return 'mouse'
            if 'human' in sp: return 'human'
        return None
    df['species_tmp'] = df.apply(species_of, axis=1)
    pairs = {}
    for _, sub in df.groupby(cluster_col):
        human = {str(x).strip().upper() for x in sub.loc[sub.species_tmp == 'human', symbol_col].dropna() if str(x).strip()}
        mouse = {str(x).strip().upper() for x in sub.loc[sub.species_tmp == 'mouse', symbol_col].dropna() if str(x).strip()}
        if len(human) == len(mouse) == 1:
            pairs[next(iter(human))] = next(iter(mouse))
    print(f'MGI homology-cluster table: {len(pairs):,} human-to-mouse 1:1 pairs')
    return pairs


def load_background_genes(assoc_df, mouse_map, human_map, h2m):
    f = find_first([
        INPUT / 'quantified_proteins.txt',
        INPUT / 'measured_proteins.txt',
        INPUT / 'quantified_proteins.csv',
        INPUT / 'measured_proteins.csv',
        INPUT / 'quantified_proteins.xlsx',
        INPUT / 'measured_proteins.xlsx',
    ])
    if f is None:
        raise FileNotFoundError('Place quantified_proteins.txt (or measured_proteins.txt) in input/')

    accs = []
    if f.suffix.lower() == '.txt':
        with open(f, 'r', encoding='utf-8') as handle:
            accs = [x.strip() for x in handle if x.strip()]
    else:
        tmp = read_table(f)
        # use first column if no header named accession
        acc_col = col_by_patterns(tmp, [('accession',)], required=False)
        if acc_col is None:
            acc_col = tmp.columns[0]
        accs = [str(x).strip() for x in tmp[acc_col].dropna().astype(str)]
    accs = sorted(set(accs))

    # exact accession rescue from associations file
    rescue = assoc_df[['uniprot_from_cluster', 'gene']].dropna().copy()
    rescue['uniprot_from_cluster'] = rescue['uniprot_from_cluster'].astype(str).str.strip()
    rescue['gene'] = rescue['gene'].astype(str).str.strip().str.upper()
    rescue_map = {}
    rescue_conflicts = []
    for acc, sub in rescue.groupby('uniprot_from_cluster'):
        genes = sorted(set(g for g in sub['gene'] if g))
        if len(genes) == 1:
            rescue_map[acc] = genes[0]
        elif len(genes) > 1:
            rescue_conflicts.append({'uniprot': acc, 'genes': ';'.join(genes)})

    genes = set()
    unmapped = []
    for acc in accs:
        g = None
        if acc in mouse_map:
            g = mouse_map[acc]
        elif acc in human_map:
            hg = human_map[acc]
            g = h2m.get(hg)
        elif acc in rescue_map:
            g = rescue_map[acc]
        if g:
            genes.add(g)
        else:
            unmapped.append(acc)


    if unmapped:
        print(f"WARNING: {len(unmapped)} of {len(accs)} quantified UniProt IDs were not resolved. These are excluded from the null background")
    print(f"Quantified proteins: {len(accs):,} unique UniProt IDs -> {len(genes):,} unique mapped mouse genes")
    return genes, f

# ---------- Rhea / TCDB ----------

def norm_rhea_id(value):
    """Canonicalize Rhea reaction identifiers from numerical IDs or RHEA:IDs."""
    if pd.isna(value):
        return None
    s = str(value).strip()
    match = re.fullmatch(r'(?:RHEA:)?(\d+)(?:\.0)?', s, flags=re.I)
    return f'RHEA:{match.group(1)}' if match else None


def rhea_master_map(path):
    """Map master and every directional Rhea ID to its master reaction."""
    d = read_table(path)
    headers = {str(c).strip().upper(): c for c in d.columns}
    master_col = headers.get('RHEA_ID_MASTER') or headers.get('MASTER_ID')
    if master_col is None:
        raise ValueError(f'rhea-directions.tsv missing RHEA_ID_MASTER. Columns: {list(d.columns)}')
    direction_cols = [c for key, c in headers.items() if key.startswith('RHEA_ID_')]
    if master_col not in direction_cols:
        direction_cols.append(master_col)
    out = {}
    for _, r in d.iterrows():
        master = norm_rhea_id(r[master_col])
        if not master:
            continue
        for col in direction_cols:
            rid = norm_rhea_id(r[col])
            if rid:
                out[rid] = master
    return out


def load_chebi_ph_map(path):
    """Map ChEBI IDs to Rhea major microspecies at physiological pH."""
    df = read_table(path)
    cols = list(df.columns)
    chebi_cols = [c for c in cols if 'chebi' in str(c).lower()]
    if len(chebi_cols) < 2:
        raise ValueError(f'ChEBI pH mapping requires two ChEBI columns. Found: {cols}')
    src_col, dst_col = chebi_cols[0], chebi_cols[1]
    mapping = {}
    for _, r in df.iterrows():
        src, dst = norm_chebi(r[src_col]), norm_chebi(r[dst_col])
        if src and dst:
            mapping[src] = dst
    return mapping


def build_rhea(mouse_map, human_map, h2m):
    rhea2u = find_first([DB / 'rhea2uniprot_sprot.tsv'])
    directions = find_first([DB / 'rhea-directions.tsv'])
    rhea_chebi = find_first([DB / 'rhea_reaction_chebi.tsv', DB / 'rhea-reaction-chebi.tsv'])
    chebi_ph = find_first([DB / 'chebi_pH7_3_mapping.tsv'])
    if any(p is None for p in [rhea2u, directions, rhea_chebi, chebi_ph]):
        raise FileNotFoundError('Need rhea2uniprot_sprot.tsv, rhea-directions.tsv, rhea_reaction_chebi.tsv, chebi_pH7_3_mapping.tsv in databases/')

    master = rhea_master_map(directions)
    print(f'Rhea direction/master IDs normalized: {len(master):,}')
    phmap = load_chebi_ph_map(chebi_ph)

    # Rhea cross-reference TSV uses MASTER_ID + ID (UniProt accession).
    u = read_table(rhea2u)
    headers = {str(c).strip().upper(): c for c in u.columns}
    rhea_col = headers.get('MASTER_ID') or headers.get('RHEA_ID_MASTER')
    uni_col = headers.get('ID') or headers.get('UNIPROT') or headers.get('UNIPROT_ID')
    if rhea_col is None or uni_col is None:
        raise ValueError(f'Rhea UniProt TSV requires MASTER_ID and ID columns. Found: {list(u.columns)}')
    rxn_to_gene = defaultdict(set)
    for _, r in u.iterrows():
        rid = norm_rhea_id(r[rhea_col])
        if not rid:
            continue
        rid = master.get(rid, rid)
        acc = str(r[uni_col]).strip()
        gene = mouse_map.get(acc)
        if not gene and acc in human_map:
            gene = h2m.get(human_map[acc])
        if gene:
            rxn_to_gene[rid].add(gene)

    # Rhea REST TSV can have multiple ChEBI identifiers in one cell.
    rc = read_table(rhea_chebi)
    rhea_col2 = col_by_patterns(rc, [('rhea', 'id'), ('reaction', 'identifier')], required=True)
    chebi_col = col_by_patterns(rc, [('chebi',)], required=True)
    rxn_to_chebi = defaultdict(set)
    for _, r in rc.iterrows():
        rid = norm_rhea_id(r[rhea_col2])
        if not rid:
            continue
        rid = master.get(rid, rid)
        for ch in parse_chebi_list(r[chebi_col]):
            rxn_to_chebi[rid].add(ch)
            rxn_to_chebi[rid].add(phmap.get(ch, ch))

    ref = set()
    shared_reactions = set(rxn_to_gene).intersection(rxn_to_chebi)
    for rid in shared_reactions:
        for gene in rxn_to_gene[rid]:
            for ch in rxn_to_chebi[rid]:
                ref.add((gene, ch, 'RHEA', rid))
    print(f'Rhea: {len(shared_reactions):,} reactions with mapped proteins and ChEBI participants; {len(ref):,} direct reference edges')
    if not shared_reactions:
        raise ValueError('Rhea master IDs did not join between UniProt and ChEBI tables. Check source-file headers before interpreting results.')
    return ref, {
        'rhea2uniprot_sprot.tsv': str(rhea2u),
        'rhea-directions.tsv': str(directions),
        'rhea_reaction_chebi.tsv': str(rhea_chebi),
        'chebi_pH7_3_mapping.tsv': str(chebi_ph)
    }


def build_tcdb_optional(human_to_mouse):
    """Map MPCA1 human-gene TCDB annotations to mouse using MGI 1:1 orthology.

    Input: tcdb_edges.csv with gene,chebi columns, where gene is a *human*
    gene symbol. No automatic symbol-equality fallback is allowed: gene names
    shared between species are still mapped through MGI.
    """
    tcdb = find_first([INPUT / 'tcdb_edges.csv', DB / 'tcdb_edges.csv'])
    if tcdb is None:
        print('No tcdb_edges.csv found; benchmarking Rhea only.')
        return set(), None

    df = read_table(tcdb)
    gcol = col_by_patterns(df, [('gene',)], required=True)
    ccol = col_by_patterns(df, [('chebi',)], required=True)
    ref = set()
    audit_rows = []

    for line_number, (_, r) in enumerate(df.iterrows(), start=2):
        original_gene = str(r[gcol]).strip() if pd.notna(r[gcol]) else ''
        original_chebi = str(r[ccol]).strip() if pd.notna(r[ccol]) else ''
        human_gene = original_gene.upper()
        candidates = parse_chebi_list(original_chebi)
        mouse_gene = human_to_mouse.get(human_gene)

        if not human_gene or human_gene in {'NAN', 'NONE'}:
            status = 'missing_human_gene'
        elif not mouse_gene:
            status = 'no_one_to_one_MGI_ortholog'
        elif not candidates:
            status = 'missing_or_invalid_ChEBI_ID'
        else:
            status = 'mapped'
            for chebi in candidates:
                # Retain the human symbol as a traceable evidence ID.
                ref.add((mouse_gene, chebi, 'TCDB', f'TCDB:human_gene={human_gene}'))

        audit_rows.append({
            'input_row': line_number,
            'human_gene_original': original_gene,
            'human_gene_normalized': human_gene,
            'mouse_gene_MGI': mouse_gene or '',
            'input_chebi': original_chebi,
            'parsed_chebi_ids': '|'.join(candidates),
            'mapping_status': status,
        })

    audit = pd.DataFrame(audit_rows, columns=[
        'input_row', 'human_gene_original', 'human_gene_normalized',
        'mouse_gene_MGI', 'input_chebi', 'parsed_chebi_ids', 'mapping_status'
    ])

    counts = audit['mapping_status'].value_counts().to_dict()
    print(f'TCDB human-gene input: {len(audit):,} rows; status counts: {counts}')
    print(f'TCDB mapped unique mouse gene–ChEBI reference pairs: {len({(g, c) for g,c,_,_ in ref}):,}')
    if not ref:
        print('WARNING: No valid mouse TCDB edges mapped; results will be Rhea-only.')
    return ref, str(tcdb)

# ---------- benchmarking ----------

def annotate_direct_hits(df, direct_pairs):
    pair_set = {(g, c) for g, c, *_ in direct_pairs}
    gene_to_chebis = defaultdict(set)
    for g, c, *_ in direct_pairs:
        gene_to_chebis[g].add(c)

    direct = []
    match_chebi = []
    match_source = []
    match_ref = []
    # index for manual review
    idx = defaultdict(list)
    for g, c, src, rid in direct_pairs:
        idx[(g, c)].append((src, rid))
    for _, r in df.iterrows():
        g = r['gene']
        hit = False
        mch = ''
        msrc = ''
        mrid = ''
        for ch in r['chebi_candidates']:
            if (g, ch) in pair_set:
                hit = True
                mch = ch
                refs = idx[(g, ch)]
                msrc = ';'.join(sorted(set(x[0] for x in refs)))
                mrid = ';'.join(sorted(set(x[1] for x in refs))[:5])
                break
        direct.append(hit)
        match_chebi.append(mch)
        match_source.append(msrc)
        match_ref.append(mrid)
    out = df.copy()
    out['direct_hit'] = direct
    out['matched_chebi'] = match_chebi
    out['matched_source'] = match_source
    out['matched_reference_ids'] = match_ref
    return out


def observed_summary(df):
    n = len(df)
    hits = int(df['direct_hit'].sum())
    pct = 100.0 * hits / n if n else np.nan
    return n, hits, pct


def build_hit_genes_per_metabolite(assoc_df, direct_pairs, background_genes):
    g2chebi = defaultdict(set)
    for g, c, *_ in direct_pairs:
        if g in background_genes:
            g2chebi[g].add(c)
    out = {}
    for ck, sub in assoc_df.groupby('chem_key'):
        cands = set()
        for lst in sub['chebi_candidates']:
            cands.update(lst)
        hits = {g for g in background_genes if len(g2chebi.get(g, set()).intersection(cands)) > 0}
        out[ck] = hits
    return out


def _hypergeometric_pmf(population, successes, draws):
    """Exact null probabilities for sampling `draws` proteins without replacement.

    Returned element j = Pr(j known direct hits), including zero-probability
    values before the lower support boundary. Uses only the standard library
    and NumPy (no additional dependencies).
    """
    N, M, k = int(population), int(successes), int(draws)
    lo = max(0, k - (N - M))
    hi = min(k, M)
    if hi < lo:
        raise ValueError(f'Invalid hypergeometric parameters: N={N}, M={M}, k={k}')

    def log_choose(n, r):
        return math.lgamma(n + 1) - math.lgamma(r + 1) - math.lgamma(n - r + 1)

    common = log_choose(N, k)
    log_probs = np.array([
        log_choose(M, x) + log_choose(N - M, k - x) - common
        for x in range(lo, hi + 1)
    ], dtype=float)
    # Normalize in log space to preserve even very small tail probabilities.
    weights = np.exp(log_probs - np.max(log_probs))
    weights /= weights.sum()
    if lo:
        weights = np.pad(weights, (lo, 0))
    return weights


def benchmark_group_vs_background(group_df, background_genes, hit_genes_by_ck):
    # Identical eligibility, background and expected-count logic as before.
    elig = group_df[group_df['gene'].isin(background_genes) & group_df['chebi_candidates'].map(len).gt(0)].copy()
    obs_n, obs_hits, obs_pct = observed_summary(elig)
    bgN = len(background_genes)
    expected = 0.0

    # Exact distribution of the SUM of metabolite-stratified hypergeometrics.
    # The previous script approximated this same null with 10,000 draws,
    # artificially limiting the reported P value to 0.00009999.
    total_pmf = np.array([1.0])
    counts_by_ck = elig.groupby('chem_key').size().to_dict()
    for ck, k in counts_by_ck.items():
        M = len(hit_genes_by_ck.get(ck, set()))
        expected += k * (M / bgN if bgN else 0.0)
        if M and k:
            component_pmf = _hypergeometric_pmf(bgN, M, k)
            total_pmf = np.convolve(total_pmf, component_pmf)

    # Sum the RIGHT tail directly, not 1-CDF, to avoid cancellation for tiny P.
    p_exact = float(math.fsum(float(v) for v in total_pmf[obs_hits:]))
    exp_pct = 100.0 * expected / obs_n if obs_n else np.nan
    fold = (obs_hits / expected) if expected > 0 else np.nan
    return {
        'n_benchmark_eligible': int(obs_n),
        'n_direct_hits': int(obs_hits),
        'observed_direct_pct': obs_pct,
        'expected_direct_hits_random_quantified': float(expected),
        'expected_direct_pct_random_quantified': exp_pct,
        'fold_enrichment_vs_random_quantified': float(fold),
        'p_exact_vs_random_quantified': p_exact
    }, elig


# ---------- figure ----------

def make_figure(main_df):
    # Only the original FIRST panel: fold enrichment for the three filter tiers.
    order = ['all_cluster_correlations', 'mad_filter', 'mad_filter_plus_nfeature']
    labels = {
        'all_cluster_correlations': 'all cluster\ncorrelations',
        'mad_filter': '|coef| threshold\n(MAD filter)',
        'mad_filter_plus_nfeature': '|coef| threshold\n+ n_features ≥ 2',
    }
    fig, ax = plt.subplots(figsize=(6.4, 5.3))
    x = np.arange(len(order))
    vals = [main_df.loc[k, 'fold_enrichment_vs_random_quantified'] for k in order]
    bars = ax.bar(x, vals, color='#35469A')
    ax.axhline(1, linestyle='--', linewidth=1, color='black')
    ax.set_title('Direct-reference enrichment by filter tier')
    ax.set_ylabel('Fold enrichment over chance')
    ax.set_xticks(x)
    ax.set_xticklabels([labels[k] for k in order], rotation=25, ha='right')
    ax.set_ylim(0, max(vals) * 1.23)
    for i, bar in enumerate(bars):
        v = float(bar.get_height())
        p = main_df.loc[order[i], 'p_exact_vs_random_quantified']
        ax.text(bar.get_x() + bar.get_width()/2, v + max(vals)*0.025,
                f'{v:.2f}×\nP = {p:.3g}', ha='center', va='bottom', fontsize=9)
    fig.tight_layout()
    return fig


# ---------- main ----------

def main():
    ap = argparse.ArgumentParser(description='Clean publication-ready direct-reference benchmark for MPCA2.')
    ap.add_argument('--permutations', type=int, default=None,
                    help='Accepted for compatibility with old commands; exact P values do not use permutations.')
    args = ap.parse_args()
    if args.permutations is not None:
        print('Using exact P values (the --permutations argument is ignored).')

    assoc, input_file = load_associations()

    # maps
    mgi_file = find_first([DB / 'MGI_HOM_ProteinCoding.rpt'])
    up_mouse_file = find_first([DB / 'uniprot_reviewed_10090.tsv'])
    up_human_file = find_first([DB / 'uniprot_reviewed_9606.tsv'])
    if None in [mgi_file, up_mouse_file, up_human_file]:
        raise FileNotFoundError('Need MGI_HOM_ProteinCoding.rpt, uniprot_reviewed_10090.tsv, uniprot_reviewed_9606.tsv in databases/')
    h2m = load_mgi_orthologs(mgi_file)
    mouse_map = load_uniprot_gene_map(up_mouse_file)
    human_map = load_uniprot_gene_map(up_human_file)
    print(f"Reviewed UniProt entries 10090: {len(mouse_map):,}")
    print(f"Reviewed UniProt entries 9606: {len(human_map):,}")

    bg_genes, bg_file = load_background_genes(assoc, mouse_map, human_map, h2m)

    rhea_ref, rhea_files = build_rhea(mouse_map, human_map, h2m)
    tcdb_ref, tcdb_file = build_tcdb_optional(h2m)
    direct_pairs = rhea_ref | tcdb_ref

    assoc = annotate_direct_hits(assoc, direct_pairs)
    hit_genes_by_ck = build_hit_genes_per_metabolite(assoc, direct_pairs, bg_genes)

    groups = {
        'all_cluster_correlations': assoc.copy(),
        'mad_filter': assoc[assoc['pass_mad']].copy(),
        'mad_filter_plus_nfeature': assoc[assoc['pass_mad_nf2']].copy(),
    }

    main_rows = []
    for name, g in groups.items():
        stats, _ = benchmark_group_vs_background(g, bg_genes, hit_genes_by_ck)
        stats['group'] = name
        stats['reference_sources_used'] = 'RHEA' + (';TCDB' if tcdb_ref else '')
        main_rows.append(stats)
    main_df = pd.DataFrame(main_rows).set_index('group')

    # The only outputs are one PDF figure and one Excel source-data workbook.
    direct_hits = assoc[assoc['direct_hit']].copy()
    figure_data = main_df.reset_index()

    # Per-metabolite values show exactly how each expected count is computed.
    per_metabolite = []
    bg_n = len(bg_genes)
    for tier_name, sub in groups.items():
        eligible = sub[
            sub['gene'].isin(bg_genes) & sub['chebi_candidates'].map(len).gt(0)
        ]
        for chem_key, group in eligible.groupby('chem_key'):
            selected = len(group)
            m = len(hit_genes_by_ck.get(chem_key, set()))
            per_metabolite.append({
                'tier': tier_name,
                'chemical_key': chem_key,
                'selected_proteins': selected,
                'quantified_mouse_genes': bg_n,
                'background_direct_reference_genes': m,
                'observed_direct_hits': int(group['direct_hit'].sum()),
                'expected_direct_hits': selected * (m / bg_n),
            })

    software = pd.DataFrame([
        {'component': 'Python', 'version': sys.version.split()[0]},
        {'component': 'NumPy', 'version': np.__version__},
        {'component': 'pandas', 'version': pd.__version__},
        {'component': 'Matplotlib', 'version': matplotlib.__version__},
        {'component': 'openpyxl', 'version': __import__('openpyxl').__version__},
        {'component': 'input_associations', 'version': str(input_file)},
        {'component': 'input_quantified_proteins', 'version': str(bg_file)},
        {'component': 'reference_databases', 'version': 'Rhea' + (' + MPCA1-derived TCDB' if tcdb_ref else '')},
        {'component': 'p_value_method', 'version': 'exact one-sided metabolite-stratified hypergeometric convolution'},
    ])

    with pd.ExcelWriter(OUT / 'MPCA2_direct_reference_source_data.xlsx', engine='openpyxl') as xw:
        figure_data.to_excel(xw, sheet_name='Figure_source_data', index=False)
        pd.DataFrame(per_metabolite).to_excel(xw, sheet_name='Per_metabolite_expectation', index=False)
        direct_hits[['gene', 'metabolite', 'peak_coefficient', 'n_features',
                     'physiological_ChEBI_ID', 'matched_chebi', 'matched_source',
                     'matched_reference_ids']].to_excel(xw, sheet_name='Direct_matches', index=False)
        assoc[['gene', 'metabolite', 'peak_coefficient', 'n_features',
               'physiological_ChEBI_ID', 'pass_mad', 'pass_mad_nf2',
               'direct_hit', 'matched_chebi', 'matched_source',
               'matched_reference_ids', 'duplicate_count']].to_excel(
                   xw, sheet_name='All_associations', index=False)
        software.to_excel(xw, sheet_name='Software_and_inputs', index=False)

    fig = make_figure(main_df)
    fig.savefig(OUT / 'MPCA2_direct_reference_enrichment.pdf', bbox_inches='tight')
    plt.close(fig)

    # console summary
    a = main_df.loc['all_cluster_correlations']
    m = main_df.loc['mad_filter']
    f2 = main_df.loc['mad_filter_plus_nfeature']
    print('\nSummary:')
    print(f"  All correlations: {a['fold_enrichment_vs_random_quantified']:.2f}x ({int(a['n_direct_hits'])}/{int(a['n_benchmark_eligible'])})")
    print(f"  MAD filter: {m['fold_enrichment_vs_random_quantified']:.2f}x ({int(m['n_direct_hits'])}/{int(m['n_benchmark_eligible'])})")
    print(f"  MAD + n_features>=2: {f2['fold_enrichment_vs_random_quantified']:.2f}x ({int(f2['n_direct_hits'])}/{int(f2['n_benchmark_eligible'])})")
    print('  Exact one-sided P values:')
    for tier, row in main_df.iterrows():
        print(f"    {tier}: {row['p_exact_vs_random_quantified']:.6g}")
    print(f"\nOutputs written to: {OUT.resolve()}")

if __name__ == '__main__':
    main()
