import itertools
import os
import sys
import numpy as np
import pandas as pd

from cell_metrics import cb_fl_coo
from filter_io import RESULT_COLUMN, classification_path, drop_artifacts
JXN_TYPES = ['known_canonical', 'known_non_canonical', 'novel_canonical', 'novel_non_canonical']
# qc_params keys a sharded run writes: rows per shard in the merged tables.
SHARD_CLASSIFICATION_ROWS = 'ShardClassificationRows'
SHARD_JUNCTION_ROWS = 'ShardJunctionRows'


def _read_kept(class_file, columns):
    """The classification's kept rows: a filter step labels removed models Artifact."""
    cls = pd.read_csv(class_file, sep='\t', dtype=str, low_memory=False,
                      usecols=lambda c: c in columns or c == RESULT_COLUMN)
    return drop_artifacts(cls)


def _shard_rows(outputPathPrefix):
    """Rows per shard in a sharded run's merged classification and junctions, else (None, None)."""
    rows = {}
    params = f"{outputPathPrefix}.qc_params.txt"
    if os.path.isfile(params):
        with open(params) as fh:
            for line in fh:
                key, _, value = line.rstrip('\n').partition('\t')
                if key in (SHARD_CLASSIFICATION_ROWS, SHARD_JUNCTION_ROWS) and value:
                    rows[key] = [int(v) for v in value.split(',')]
    return rows.get(SHARD_CLASSIFICATION_ROWS), rows.get(SHARD_JUNCTION_ROWS)


def _pieces(path, columns, sizes):
    """The table's wanted columns, `sizes` rows at a time, or whole when sizes is None."""
    kw = dict(sep='\t', dtype=str, low_memory=False, usecols=lambda c: c in columns)
    if sizes is None:
        yield pd.read_csv(path, **kw)
        return
    empty = pd.read_csv(path, nrows=0, **kw)
    with pd.read_csv(path, iterator=True, **kw) as reader:
        for n in sizes:
            piece = reader.get_chunk(n) if n else empty
            if len(piece) != n:
                raise ValueError(f"{path} does not have the shard rows its qc_params records")
            yield piece
        try:
            reader.get_chunk(1)
        except StopIteration:
            return
        raise ValueError(f"{path} has more rows than its qc_params records for the shards")


def _cell_groups(outputPathPrefix, class_file, class_cols, junc_file=None, junc_cols=()):
    """(kept classification rows, junction rows or None) for groups of whole cells. A sharded
    run's merged tables keep each shard's cells together, so a group is one shard and memory
    follows the shard size; any other sample is one group."""
    class_rows, junc_rows = _shard_rows(outputPathPrefix)
    with_junctions = junc_file is not None and os.path.isfile(junc_file)
    if class_rows is None or (with_junctions and (junc_rows is None or
                                                  len(junc_rows) != len(class_rows))):
        class_rows = junc_rows = None
    cls_iter = _pieces(class_file, (*class_cols, RESULT_COLUMN), class_rows)
    junc_iter = (_pieces(junc_file, junc_cols, junc_rows) if with_junctions
                 else itertools.repeat(None))
    seen = set()
    for cls, junc in zip(cls_iter, junc_iter):
        cls = drop_artifacts(cls)
        if class_rows is not None and 'CB' in cls.columns:
            cells = set(cls['CB'].dropna().unique())
            if not cells.isdisjoint(seen):
                raise ValueError(f"{class_file}: a cell spans two shards")
            seen |= cells
        yield cls, junc
    if with_junctions and class_rows is not None:
        next(junc_iter, None)


def _write_tables(out_file, tables, empty_cols):
    """Write each group's table to out_file in turn, or an empty table when no group has rows.
    Returns whether any rows were written."""
    written = False
    try:
        for table in tables:
            if table is None or table.empty:
                continue
            table.to_csv(out_file, mode='a' if written else 'w', header=not written, index=False)
            written = True
    except Exception:
        if os.path.exists(out_file):
            os.remove(out_file)
        raise
    if not written:
        pd.DataFrame(columns=empty_cols).to_csv(out_file, index=False)
    return written


def write_outputs(args, df):
    """The optional per-sample outputs, after clustering so the h5ad carries the UMAP."""
    if args.sqanti_reads_tables:
        write_gene_counts_by_cell(args, df)
        write_ujc_counts_by_cell(args, df)
        write_cv_by_cell(args, df)
    if args.count_matrix:
        from count_matrix import write_count_matrices
        write_count_matrices(args, df)
    if args.export_h5ad:
        from sc_export import export_h5ad
        export_h5ad(args, df)

ISOFORMS_GENE_TOTALS = ['total_counts', 'unique_isoforms', 'flag_annotated_gene']
STRUCTURAL_CATEGORIES = [
    'antisense','full-splice_match','fusion','genic','genic_intron',
    'incomplete-splice_match','intergenic','novel_in_catalog','novel_not_in_catalog'
]
READS_GENE_COLS = (['associated_gene', 'CB'] + STRUCTURAL_CATEGORIES +
                   ['total_read_count', 'unique_jxnHash_counts', 'flag_annotated_gene'])


def _flag_annotated(genes):
    return genes.apply(lambda g: 0 if isinstance(g, str) and g.startswith('novel') else 1)


def _gene_counts_isoforms(cls, structural_categories):
    """Per gene and cell: the counts in each structural category, their total and the
    distinct isoforms, read from the CB/FL lists as the cell summary reads them."""
    row, col, data, cells = cb_fl_coo(cls)
    gene_codes, genes = pd.factorize(cls['associated_gene'])
    cat_codes, cats = pd.factorize(cls['structural_category'])
    long = pd.DataFrame({'g': gene_codes[row], 'c': col, 'k': cat_codes[row], 't': row, 'w': data})
    long = long[long['g'] >= 0]
    if long.empty:
        return None

    by_cat = long.groupby(['g', 'c', 'k'])['w'].sum().unstack(fill_value=0)
    by_cat.columns = [cats[k] if k >= 0 else '' for k in by_cat.columns]
    out = by_cat.reindex(columns=structural_categories, fill_value=0)
    out['total_counts'] = long.groupby(['g', 'c'])['w'].sum()
    # Distinct (isoform, cell) pairs, as Isoforms_in_cell: a barcode can repeat in a row.
    out['unique_isoforms'] = long.drop_duplicates(['g', 'c', 't']).groupby(['g', 'c']).size()
    out = out.reset_index()
    out.insert(0, 'associated_gene', genes.to_numpy()[out['g'].to_numpy()])
    out.insert(1, 'CB', cells[out['c'].to_numpy()])
    out['flag_annotated_gene'] = _flag_annotated(out['associated_gene'])
    out = out.sort_values(['associated_gene', 'CB'], kind='stable')
    return out[['associated_gene', 'CB'] + structural_categories + ISOFORMS_GENE_TOTALS]


def _gene_counts_reads(class_df):
    """Per gene and cell: reads in each structural category, their total and the distinct UJCs."""
    for col in ['associated_gene', 'structural_category', 'CB']:
        if col in class_df.columns:
            try:
                class_df[col] = class_df[col].astype('category')
            except Exception:
                pass
        else:
            class_df[col] = ''
    if 'jxnHash' not in class_df.columns:
        class_df['jxnHash'] = class_df.get('isoform', pd.Series(index=class_df.index, dtype=str))

    filtered = class_df[(class_df['CB'].notna()) & (class_df['CB'] != '')].copy()
    if filtered.empty:
        return None

    grouped_size = (
        filtered
        .groupby(['associated_gene', 'CB', 'structural_category'], observed=True)
        .size()
        .unstack(fill_value=0)
    )
    for cat in STRUCTURAL_CATEGORIES:
        if cat not in grouped_size.columns:
            grouped_size[cat] = 0
    grouped_size = grouped_size[STRUCTURAL_CATEGORIES]

    total_counts = (
        filtered
        .groupby(['associated_gene', 'CB'], observed=True)
        .size()
        .rename('total_read_count')
    )
    unique_jxn_counts = (
        filtered
        .groupby(['associated_gene', 'CB'], observed=True)['jxnHash']
        .nunique()
        .rename('unique_jxnHash_counts')
    )

    agg_df = grouped_size.merge(total_counts, left_index=True, right_index=True)
    agg_df = agg_df.merge(unique_jxn_counts, left_index=True, right_index=True)
    agg_df = agg_df.reset_index()
    agg_df['flag_annotated_gene'] = _flag_annotated(agg_df['associated_gene'])
    return agg_df[READS_GENE_COLS]


def write_gene_counts_by_cell(args, df):
    for _, row in df.iterrows():
        file_acc = row['file_acc']
        sampleID = row['sampleID']
        outputPathPrefix = os.path.join(args.out_dir, file_acc, sampleID)
        class_file = classification_path(outputPathPrefix)

        if not os.path.isfile(class_file):
            print(f"[INFO] Classification file not found for {file_acc}. Skipping gene counts.",
                  file=sys.stdout)
            continue

        out_file = f"{outputPathPrefix}_gene_counts.csv"
        if args.mode == 'isoforms':
            try:
                cls = _read_kept(class_file, ('isoform', 'associated_gene',
                                              'structural_category', 'CB', 'FL'))
            except Exception as e:
                print(f"[ERROR] Failed reading {class_file}: {e}", file=sys.stderr)
                continue
            for col in ['associated_gene', 'structural_category', 'CB']:
                if col not in cls.columns:
                    cls[col] = np.nan
            agg_df = _gene_counts_isoforms(cls, STRUCTURAL_CATEGORIES)
            if agg_df is None:
                pd.DataFrame(columns=['associated_gene', 'CB'] + STRUCTURAL_CATEGORIES +
                             ISOFORMS_GENE_TOTALS).to_csv(out_file, index=False)
                print(f"[INFO] No valid CB rows for {file_acc}. Wrote empty gene counts.", file=sys.stdout)
                continue
            try:
                agg_df.to_csv(out_file, index=False)
                print(f"**** Gene counts by cell written: {out_file}", file=sys.stdout)
            except Exception as e:
                print(f"[ERROR] Failed writing {out_file}: {e}", file=sys.stderr)
            continue

        groups = _cell_groups(outputPathPrefix, class_file,
                              ('associated_gene', 'structural_category', 'jxnHash', 'CB', 'isoform'))
        try:
            written = _write_tables(out_file, (_gene_counts_reads(cls) for cls, _ in groups),
                                    READS_GENE_COLS)
        except Exception as e:
            print(f"[ERROR] Failed writing gene counts for {file_acc}: {e}", file=sys.stderr)
            continue
        if written:
            print(f"**** Gene counts by cell written: {out_file}", file=sys.stdout)
        else:
            print(f"[INFO] No valid CB rows for {file_acc}. Wrote empty gene counts.", file=sys.stdout)


UJC_COLS = ['jxnHash', 'CB', 'read_count', 'associated_gene'] + JXN_TYPES + [
    'structural_category', 'flag_MEI', 'flag_annotated_gene']
UJC_CLASS_COLS = ('isoform', 'associated_gene', 'structural_category', 'exons', 'jxnHash', 'CB')


def _ujc_reads(cls_df):
    """The reads a UJC table counts: with a cell barcode and a junction-chain hash."""
    for col in ['associated_gene', 'structural_category', 'CB']:
        if col in cls_df.columns:
            try:
                cls_df[col] = cls_df[col].astype('category')
            except Exception:
                pass
    for col in ['associated_gene', 'structural_category', 'CB', 'jxnHash', 'exons']:
        if col not in cls_df.columns:
            cls_df[col] = ''
    return cls_df[(cls_df['CB'].notna()) & (cls_df['CB'] != '') &
                  (cls_df['jxnHash'].notna()) & (cls_df['jxnHash'] != '')].copy()


def _hash_keys(values):
    # 64-bit keys hold the sample-wide totals in far less memory than the 64-character hashes.
    return pd.util.hash_array(np.asarray(values, dtype=object))


def _junction_type_totals(outputPathPrefix, class_file, junc_file):
    """Junctions of each type summed over every read of each UJC in the sample, keyed by
    _hash_keys(jxnHash). A UJC spans cells, so these totals are taken over all groups first."""
    parts = []
    for cls, jdf in _cell_groups(outputPathPrefix, class_file, ('isoform', 'jxnHash', 'CB'),
                                 junc_file, ('isoform', 'junction_category', 'canonical')):
        cls = _ujc_reads(cls)
        iso_to_hash = cls[['isoform', 'jxnHash']].drop_duplicates()
        jdf = pd.merge(jdf, iso_to_hash, on='isoform', how='left')
        jdf = jdf[jdf['jxnHash'].notna() & (jdf['jxnHash'] != '')]
        jtype = jdf['junction_category'].str.cat(jdf['canonical'], sep='_')
        jdf = jdf.assign(jxn_type=jtype)[jtype.isin(JXN_TYPES)]
        if jdf.empty:
            continue
        counts = jdf.groupby(['jxnHash', 'jxn_type']).size().unstack(fill_value=0)
        counts = counts.reindex(columns=JXN_TYPES, fill_value=0)
        counts.index = _hash_keys(counts.index)
        parts.append(counts)
    if not parts:
        return pd.DataFrame(columns=JXN_TYPES, dtype=np.int64)
    return pd.concat(parts).groupby(level=0).sum()


def _majority(values, group, n_groups):
    """Per group, its most frequent value, ties to the first in sorted order; '' if it has none."""
    cat = values.astype('category')
    codes = cat.cat.codes.to_numpy()
    ok = codes >= 0
    counts = pd.DataFrame({'g': group[ok], 'c': codes[ok]}).value_counts(sort=False).reset_index()
    order = np.lexsort((counts['c'].to_numpy(), -counts['count'].to_numpy(), counts['g'].to_numpy()))
    best = counts.iloc[order].drop_duplicates('g')
    out = np.full(n_groups, '', dtype=object)
    out[best['g'].to_numpy()] = np.asarray(cat.cat.categories, dtype=object)[best['c'].to_numpy()]
    return out


def _ujc_counts(cls_df, jxn_totals):
    """Per UJC and cell: reads, majority gene and category, and the UJC's junction types."""
    cls_df = _ujc_reads(cls_df)
    if cls_df.empty:
        return None
    cls_df['exons_num'] = pd.to_numeric(cls_df['exons'], errors='coerce')

    multi_df = cls_df[cls_df['exons_num'] > 1]
    mono_df = cls_df[cls_df['exons_num'] <= 1]

    grouped = multi_df.groupby(['jxnHash', 'CB'], observed=True)
    base_agg_multi = grouped.size().reset_index(name='read_count')
    group = grouped.ngroup().to_numpy()
    for col in ('associated_gene', 'structural_category'):
        base_agg_multi[col] = _majority(multi_df[col], group, len(base_agg_multi))

    if not mono_df.empty:
        base_agg_mono = mono_df.groupby(['jxnHash', 'CB', 'associated_gene', 'structural_category'], observed=True).agg(
            read_count=('isoform', 'size')
        ).reset_index()
    else:
        base_agg_mono = pd.DataFrame(columns=['jxnHash','CB','associated_gene','structural_category','read_count'])

    out_multi = base_agg_multi.copy()
    if jxn_totals is not None and not base_agg_multi.empty:
        totals = jxn_totals.reindex(_hash_keys(base_agg_multi['jxnHash']))
        for col in JXN_TYPES:
            out_multi[col] = totals[col].fillna(0).astype(int).to_numpy()
    else:
        for col in JXN_TYPES:
            out_multi[col] = 0

    out_mono = base_agg_mono.copy()
    if not base_agg_mono.empty:
        for col in JXN_TYPES:
            out_mono[col] = 0

    required_cols = ['jxnHash','CB','read_count','associated_gene','structural_category'] + JXN_TYPES
    for df_norm in (out_multi, out_mono):
        for col in required_cols:
            if col not in df_norm.columns:
                df_norm[col] = 0 if col in ['read_count'] + JXN_TYPES else ''
    out_df = pd.concat([out_multi[required_cols], out_mono[required_cols]], ignore_index=True)

    top = out_df.groupby(['associated_gene', 'CB'], observed=True)['read_count'].transform('max')
    out_df['flag_MEI'] = (out_df['read_count'] == top).astype(int)
    out_df['flag_annotated_gene'] = _flag_annotated(out_df['associated_gene'])
    return out_df[UJC_COLS]


def write_ujc_counts_by_cell(args, df):
    if args.mode == 'isoforms':
        print("[INFO] UJC counts are reads-mode only: isoforms mode has no junction-chain "
              "hashes. Skipping.", file=sys.stdout)
        return
    for _, row in df.iterrows():
        file_acc = row['file_acc']
        sampleID = row['sampleID']
        outputPathPrefix = os.path.join(args.out_dir, file_acc, sampleID)
        class_file = classification_path(outputPathPrefix)
        junc_file = f"{outputPathPrefix}_junctions.txt"
        out_file = f"{outputPathPrefix}_ujc_counts.csv"

        if not os.path.isfile(class_file):
            print(f"[INFO] Classification file not found for {file_acc}. Skipping UJC counts.",
                  file=sys.stdout)
            continue

        jxn_totals = None
        if os.path.isfile(junc_file):
            try:
                jxn_totals = _junction_type_totals(outputPathPrefix, class_file, junc_file)
            except Exception as e:
                print(f"[WARNING] Failed to compute junction counts for {file_acc}: {e}", file=sys.stderr)

        groups = _cell_groups(outputPathPrefix, class_file, UJC_CLASS_COLS)
        try:
            written = _write_tables(out_file, (_ujc_counts(cls, jxn_totals) for cls, _ in groups),
                                    UJC_COLS)
        except Exception as e:
            print(f"[ERROR] Failed writing UJC counts for {file_acc}: {e}", file=sys.stderr)
            continue
        if written:
            print(f"**** UJC counts by cell written: {out_file}", file=sys.stdout)
        else:
            print(f"[INFO] No valid CB/jxnHash rows for {file_acc}. Wrote empty UJC counts.", file=sys.stdout)


CV_COLS = ['chrom', 'strand', 'coord', 'mean_abs_diff', 'std_abs_diff', 'cv', 'count',
           'associated_gene', 'gene_count', 'flag_multi_gene', 'flag_annotated_gene',
           'flag_donor', 'flag_acceptor', 'flag_mean_0', 'flag_std_0', 'flag_ref_match',
           'flag_cv_0', 'flag_cv_gt_0', 'CB']
CV_JUNCTION_COLS = ('isoform', 'chrom', 'strand', 'genomic_start_coord', 'genomic_end_coord',
                    'diff_to_Ref_start_site', 'diff_to_Ref_end_site')


def _group_sums(values, starts, lens):
    """Each group's sum added in np.sum's order (one by one up to seven values), so the cv
    equals the per-group std it replaces to the last digit."""
    out = np.empty(len(starts))
    small = lens <= 7
    st, ln = starts[small], lens[small]
    acc = values[st].copy()
    for k in range(1, 7):
        has = ln > k
        acc[has] += values[st[has] + k]
    out[small] = acc
    for i in np.flatnonzero(~small):
        out[i] = values[starts[i]:starts[i] + lens[i]].sum()
    return out


def _aggregate_cv(jdf, coord_col, abs_diff_col):
    grouped = jdf.groupby(['chrom', 'strand', coord_col, 'CB'], dropna=False, observed=True)
    agg = grouped.agg(
        mean_abs_diff=(abs_diff_col, 'mean'),
        std_abs_diff=(abs_diff_col, 'std'),
        count=(abs_diff_col, 'size'),
    ).reset_index()
    group = grouped.ngroup().to_numpy()
    n = len(agg)

    genes = jdf['associated_gene'].to_numpy(dtype=object)
    named = pd.notna(genes)
    pairs = pd.DataFrame({'g': group[named], 'gene': genes[named]}).drop_duplicates()
    pairs = pairs.sort_values(['g', 'gene'], kind='stable')
    gene_count = np.bincount(pairs['g'].to_numpy(), minlength=n)
    joined = np.full(n, '', dtype=object)
    single = gene_count[pairs['g'].to_numpy()] == 1
    joined[pairs['g'].to_numpy()[single]] = pairs['gene'].to_numpy()[single]
    several = pairs[~single].groupby('g')['gene'].agg('|'.join)
    joined[several.index.to_numpy()] = several.to_numpy()
    agg['associated_gene'] = joined
    agg['gene_count'] = gene_count

    order = np.argsort(group, kind='stable')
    values = jdf[abs_diff_col].to_numpy(dtype=np.float64)[order]
    lens = np.bincount(group, minlength=n)
    starts = np.concatenate(([0], np.cumsum(lens)[:-1]))
    mean = _group_sums(values, starts, lens) / lens
    sqr = (np.repeat(mean, lens) - values) ** 2
    std = np.sqrt(_group_sums(sqr, starts, lens) / lens)
    with np.errstate(divide='ignore', invalid='ignore'):
        agg['cv'] = np.where(np.isnan(mean) | (mean == 0), np.nan, std / mean)

    mean_abs, std_abs, cv = agg['mean_abs_diff'], agg['std_abs_diff'], agg['cv']
    agg['flag_mean_0'] = (mean_abs == 0).astype(int)
    agg['flag_std_0'] = (std_abs == 0).astype(int)
    agg['flag_ref_match'] = agg['flag_mean_0']
    agg['flag_cv_0'] = ((cv == 0) & (agg['flag_mean_0'] != 1)).astype(int)
    agg['flag_cv_gt_0'] = (cv > 0).astype(int)
    agg['flag_multi_gene'] = (agg['gene_count'] > 1).astype(int)
    gene = agg['associated_gene']
    novel = gene.str.startswith('novel') | gene.str.contains('|novel', regex=False)
    agg['flag_annotated_gene'] = ((gene != '') & ~novel).astype(int)
    return agg.rename(columns={coord_col: 'coord'})


def _cv_table(cls_df, jdf):
    """Per reference splice site and cell: how far the reads' junction ends scatter from it."""
    jdf = pd.merge(jdf, cls_df, on='isoform', how='left')
    jdf = jdf[(jdf['CB'].notna()) & (jdf['CB'] != '')].copy()
    if jdf.empty:
        return None

    for col in ['genomic_start_coord', 'genomic_end_coord', 'diff_to_Ref_start_site',
                'diff_to_Ref_end_site']:
        jdf[col] = pd.to_numeric(jdf[col], errors='coerce')
    jdf = jdf.dropna(subset=['diff_to_Ref_start_site', 'diff_to_Ref_end_site'])
    if jdf.empty:
        return None

    jdf['ref_junction_start'] = jdf['genomic_start_coord'] + jdf['diff_to_Ref_start_site']
    jdf['ref_junction_end'] = jdf['genomic_end_coord'] + jdf['diff_to_Ref_end_site']
    jdf['abs_diff_start'] = jdf['diff_to_Ref_start_site'].abs()
    jdf['abs_diff_end'] = jdf['diff_to_Ref_end_site'].abs()

    cv_start = _aggregate_cv(jdf, 'ref_junction_start', 'abs_diff_start')
    cv_end = _aggregate_cv(jdf, 'ref_junction_end', 'abs_diff_end')

    cv_start['flag_donor'] = (cv_start['strand'] == '+').astype(int)
    cv_start['flag_acceptor'] = (cv_start['strand'] == '-').astype(int)
    cv_end['flag_donor'] = (cv_end['strand'] == '-').astype(int)
    cv_end['flag_acceptor'] = (cv_end['strand'] == '+').astype(int)

    out_df = pd.concat([cv_start, cv_end], ignore_index=True)
    for col in CV_COLS:
        if col not in out_df.columns:
            out_df[col] = np.nan if col in ['mean_abs_diff', 'std_abs_diff', 'cv'] else 0
    out_df = out_df[CV_COLS]
    out_df['coord'] = pd.to_numeric(out_df['coord'], errors='coerce').astype('Int64')
    return out_df


def write_cv_by_cell(args, df):
    if args.mode == 'isoforms':
        print("[INFO] The junction CV table is reads-mode only: it measures how individual "
              "reads scatter around a splice site, which collapsed models no longer show. "
              "Skipping.", file=sys.stdout)
        return

    for _, row in df.iterrows():
        file_acc = row['file_acc']
        sampleID = row['sampleID']
        outputPathPrefix = os.path.join(args.out_dir, file_acc, sampleID)
        class_file = classification_path(outputPathPrefix)
        junc_file = f"{outputPathPrefix}_junctions.txt"
        out_file = f"{outputPathPrefix}_cv.csv"

        if not os.path.isfile(class_file):
            print(f"[INFO] Classification file not found for {file_acc}. Skipping CV.", file=sys.stdout)
            continue
        if not os.path.isfile(junc_file):
            print(f"[INFO] Junctions file not found for {file_acc}. Skipping CV.", file=sys.stdout)
            continue

        groups = _cell_groups(outputPathPrefix, class_file, ('isoform', 'associated_gene', 'CB'),
                              junc_file, CV_JUNCTION_COLS)
        try:
            written = _write_tables(out_file, (_cv_table(cls, jdf) for cls, jdf in groups), CV_COLS)
        except Exception as e:
            print(f"[ERROR] Failed writing the CV table for {file_acc}: {e}", file=sys.stderr)
            continue
        if written:
            print(f"**** CV by cell written: {out_file}", file=sys.stdout)
        else:
            print(f"[INFO] No valid CB or diff-to-ref rows for {file_acc}. Wrote empty CV table.",
                  file=sys.stdout)
