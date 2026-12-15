import os
import sys
import re
import subprocess
import pandas as pd
import pysam
import hashlib

import cell_context


def annotate_with_ujc_hash(args, df):
    def format_chr(chr_val):
        return f"chr{chr_val}" if not str(chr_val).startswith("chr") else str(chr_val)

    def create_jxn_string(row):
        base = f"{format_chr(row['chr'])}_{row['strand']}_"
        if pd.isna(row["jxn_string"]):
            return f"{base}monoexon_{row['associated_transcript']}"
        junctions = row["jxn_string"].split("_")
        return f"{base}" + "_".join(junctions[2:])

    for index, row in df.iterrows():
        file_acc = row['file_acc']
        sampleID = row['sampleID']
        outputPathPrefix = os.path.join(args.out_dir, file_acc, sampleID)
        print(f"**** Calculating UJCs for {file_acc}...", file=sys.stdout)

        gffread_tmp = f"{outputPathPrefix}_corrected.gtf.gffread_tmp"
        gffread_cmd = f"gffread {outputPathPrefix}_corrected.gtf -T -o {gffread_tmp} && mv {gffread_tmp} {outputPathPrefix}_corrected.gtf"

        try:
            subprocess.check_call(gffread_cmd, shell=True)
        except subprocess.CalledProcessError:
            print(f"ERROR running command: {gffread_cmd}\n Missing or failed gffread", file=sys.stderr)
            sys.exit(-1)

        introns_cmd = f"""gtftools -i {outputPathPrefix}tmp_introns.bed -c "$(cut -f 1 {outputPathPrefix}_corrected.gtf | sort | uniq | paste -sd ',' - | sed 's/chr//g')" {outputPathPrefix}_corrected.gtf"""
        ujc_cmd = f"""awk -F'\t' -v OFS="\t" '{{print $5,"chr"$1,$4,$2+1"_"$3}}' {outputPathPrefix}tmp_introns.bed | bedtools groupby -g 1 -c 2,3,4 -o distinct,distinct,collapse | sed 's/,/_/g' | awk -F'\t' -v OFS="\t" '{{print $1,$2"_"$3"_"$4}}' > {outputPathPrefix}tmp_UJC.txt"""

        if subprocess.check_call(introns_cmd, shell=True) != 0:
            print(f"ERROR running command: {introns_cmd}\nMissing GTFTOOLS",
                  file=sys.stderr)
            sys.exit(-1)

        if os.path.exists(f"{outputPathPrefix}_corrected.gtf.ensembl"):
            os.remove(f"{outputPathPrefix}_corrected.gtf.ensembl")

        if subprocess.check_call(ujc_cmd, shell=True) != 0:
            print(f"ERROR running command: {ujc_cmd}\nMissing BEDTOOLS",
                  file=sys.stderr)
            sys.exit(-1)
        os.remove(f"{outputPathPrefix}tmp_introns.bed")

        with open(f"{outputPathPrefix}tmp_UJC.txt", 'r') as f_in, \
             open(f"{outputPathPrefix}tmp_UJC_chr.txt", 'w') as f_out:
            for line in f_in:
                parts = line.strip().split('\t')
                chr_part = parts[1].split('_')[0]
                parts[1] = '_'.join([format_chr(chr_part)] + parts[1].split('_')[1:])
                f_out.write('\t'.join(parts) + '\n')
        os.rename(f"{outputPathPrefix}tmp_UJC_chr.txt", f"{outputPathPrefix}tmp_UJC.txt")

        classfile = f"{outputPathPrefix}_classification.txt"
        # By name: SQANTI3 inserted start/end after chrom, so positional columns picked up the wrong fields
        clas_df = pd.read_csv(
            classfile, sep="\t", usecols=["isoform", "chrom", "strand", "associated_transcript"], dtype="str"
        ).rename(columns={"chrom": "chr"})
        ujc_df = pd.read_csv(
            f"{outputPathPrefix}tmp_UJC.txt", sep='\t',
            names=["isoform", "jxn_string"], dtype="str"
        )
        merged_df = pd.merge(clas_df, ujc_df, on="isoform", how="left")
        merged_df["jxn_string"] = merged_df.apply(create_jxn_string, axis=1)
        merged_df['jxnHash'] = merged_df['jxn_string'].apply(
            lambda x: hashlib.sha256(x.encode('utf-8')).hexdigest()
        )

        original_class_df = pd.read_csv(classfile, sep='\t', dtype=str, low_memory=False)
        new_cols_df = merged_df[['isoform', 'jxn_string', 'jxnHash']]

        final_df = pd.merge(original_class_df, new_cols_df, on='isoform', how='left')
        final_df.to_csv(f"{outputPathPrefix}_classification_tmp.txt", index=False, sep='\t')
        os.rename(f"{outputPathPrefix}_classification_tmp.txt", classfile)

        print(f"**** UJCs successfully calculated and added to {file_acc} classification", file=sys.stdout)

        os.remove(f"{outputPathPrefix}tmp_UJC.txt")


def annotate_with_cell_metadata(args, df):
    """
    Extract isoform, UMI, and cell barcode information from BAM file,
    cell association file, or abundance folder, and add them to classification.
    """
    def _parse_abundance_folder(folder_path):
        cell_dict = {} # isoform -> { "CB": "bc1,bc2", "FL": "cnt1,cnt2" }
        
        matrix_file = os.path.join(folder_path, "matrix.mtx")
        features_file = os.path.join(folder_path, "features.tsv")
        barcodes_file = os.path.join(folder_path, "barcodes.tsv")
        
        if not all(os.path.exists(f) for f in [matrix_file, features_file, barcodes_file]):
             print(f"[ERROR] Abundance folder {folder_path} missing required files (matrix.mtx, features.tsv, barcodes.tsv).", file=sys.stderr)
             return cell_dict

        # Load features (1-based index)
        features = []
        try:
            with open(features_file, 'r') as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if parts:
                        features.append(parts[0]) # Isoform ID is 1st col
        except Exception as e:
             print(f"[ERROR] Failed to read features.tsv: {e}", file=sys.stderr)
             return cell_dict

        # Load barcodes (1-based index)
        barcodes = []
        try:
            with open(barcodes_file, 'r') as f:
                for line in f:
                    barcodes.append(line.strip())
        except Exception as e:
             print(f"[ERROR] Failed to read barcodes.tsv: {e}", file=sys.stderr)
             return cell_dict

        # Parse Matrix
        try:
            with open(matrix_file, 'r') as f:
                header_passed = False
                for line in f:
                    if line.startswith('%'):
                        continue
                    if not header_passed:
                        # Dimensions line: rows cols entries
                        header_passed = True
                        continue
                    
                    parts = line.strip().split()
                    if len(parts) >= 3:
                        row_idx = int(parts[0]) - 1 # 0-based
                        col_idx = int(parts[1]) - 1 # 0-based
                        count = parts[2] # Keep as string
                        
                        if row_idx < len(features) and col_idx < len(barcodes):
                            isoform = features[row_idx]
                            barcode = barcodes[col_idx]
                            
                            if isoform not in cell_dict:
                                cell_dict[isoform] = {"CB": [], "FL": []}
                            
                            cell_dict[isoform]["CB"].append(barcode)
                            cell_dict[isoform]["FL"].append(count)
                            
        except Exception as e:
             print(f"[ERROR] Failed to read matrix.mtx: {e}", file=sys.stderr)
             return cell_dict

        # Join lists
        for iso in cell_dict:
            cell_dict[iso]["CB"] = ",".join(cell_dict[iso]["CB"])
            cell_dict[iso]["FL"] = ",".join(cell_dict[iso]["FL"])
            
        return cell_dict

    def _parse_isoform_tsv_for_cell_association(tsv_file):
        cell_dict = {}
        try:
            # First try reading with header
            df_assoc = pd.read_csv(tsv_file, sep='\t', dtype=str, comment='#')
            
            # Identify ID column
            id_col = None
            possible_id_cols = ['pbid', 'isoform_id', 'isoform', 'id']
            for col in df_assoc.columns:
                if col.lower() in possible_id_cols:
                    id_col = col
                    break
            
            # Identify Barcode column
            cb_col = None
            possible_cb_cols = ['cell_barcodes', 'cbs', 'cb']
            for col in df_assoc.columns:
                if col.lower() in possible_cb_cols:
                    cb_col = col
                    break
            
            # Fallback to indices if columns not found by name
            if id_col is None or cb_col is None:
                # Re-read without header to check if it's a headerless 2-col file
                # Or just assume the dataframe we have is using first row as header incorrectly
                # But safer to check dimensions or just use iloc if we assume 1st and 2nd cols
                
                # If we couldn't find headers, let's try to assume it might be headerless
                # or the headers are just weird. 
                # Strategy: Check if we have at least 2 columns.
                if df_assoc.shape[1] >= 2:
                    # If we suspect headerless, the first row we read might be data.
                    # But pandas read_csv defaults to header=0. 
                    # Let's re-read with header=None to be safe if we failed to find headers
                    df_assoc = pd.read_csv(tsv_file, sep='\t', header=None, dtype=str, comment='#')
                    id_col = 0
                    cb_col = 1
                else:
                     print(f"[ERROR] {tsv_file} has fewer than 2 columns and no recognized headers.", file=sys.stderr)
                     return cell_dict

            # Iterate and populate
            # If we re-read with header=None, columns are integers 0, 1
            # If we used original df, columns are strings
            
            for _, row in df_assoc.iterrows():
                pbid = row[id_col]
                cbs = row[cb_col]
                if pd.notna(pbid) and pd.notna(cbs):
                    cell_dict[pbid] = {"CB": cbs}
                    
        except Exception as e:
            print(f"[ERROR] Failed to parse {tsv_file}: {e}", file=sys.stderr)
        return cell_dict

    def _parse_bam_for_cell_association(bam_file):
        cell_dict = {}
        print(f"Extracting CBs and UMIs from {bam_file} ...", file=sys.stderr)
        if not os.path.isfile(bam_file):
            print(f"[ERROR] BAM file {bam_file} not accessible. Skipping...",
                  file=sys.stderr)
            return cell_dict
        try:
            with pysam.AlignmentFile(bam_file, "rb", check_sq=False) as bam:
                for read in bam:
                    cb = next((read.get_tag(t) for t in ["CB", "CR", "XC"] if read.has_tag(t)), None)
                    umi = next((read.get_tag(t) for t in ["XM", "UB", "UR", "RX"] if read.has_tag(t)), None)
                    
                    if cb:
                        isoform = read.query_name
                        cell_dict[isoform] = {"CB": cb}
                        if umi:
                            cell_dict[isoform]["UMI"] = umi
        except Exception as e:
            print(f"[ERROR] Failed to parse BAM file {bam_file}: {e}",
                  file=sys.stderr)
        return cell_dict

    def _parse_tsv_for_cell_association(tsv_file):
        cell_dict = {}
        try:
            df_assoc = pd.read_csv(tsv_file, sep='\t', dtype=str, comment='#')
            required = ['id', 'cell_barcode']
            if not all(col in df_assoc.columns for col in required):
                print(f"[ERROR] {tsv_file} missing required columns.",
                      file=sys.stderr)
                return cell_dict
            for _, row in df_assoc.iterrows():
                iso, cb = row['id'], row['cell_barcode']
                umi = row.get('umi')
                cell_dict[iso] = {"CB": cb}
                if umi:
                    cell_dict[iso]["UMI"] = umi
        except Exception as e:
            print(f"[ERROR] Failed to parse {tsv_file}: {e}", file=sys.stderr)
        return cell_dict

    for index, row in df.iterrows():
        file_acc = row['file_acc']
        sampleID = row['sampleID']
        outputPathPrefix = os.path.join(args.out_dir, file_acc, sampleID)
        
        # Get paths (renamed cell_association)
        assoc_path = row.get('cell_association')
        abundance_path = row.get('abundance')

        cell_data = {}
        
        if args.mode == "isoforms":
            # Priority: Abundance > Cell Association (or use abundance if present)
            if pd.notna(abundance_path) and abundance_path:
                print(f"INFO: Using abundance folder: {abundance_path}", file=sys.stdout)
                cell_data = _parse_abundance_folder(abundance_path)
            elif pd.notna(assoc_path) and assoc_path:
                print(f"INFO: Using cell association file: {assoc_path}", file=sys.stdout)
                cell_data = _parse_isoform_tsv_for_cell_association(assoc_path)
                
        elif args.mode == "reads":
            if pd.notna(assoc_path) and assoc_path:
                print(f"INFO: Using cell association file: {assoc_path}", file=sys.stdout)
                if assoc_path.endswith(".bam"):
                    cell_data = _parse_bam_for_cell_association(assoc_path)
                else:
                    cell_data = _parse_tsv_for_cell_association(assoc_path)

        # Determine classification file path
        class_file = f"{outputPathPrefix}_classification.txt"

        if not cell_data:
            print(f"[INFO] No cell data for {file_acc}. Skipping.",
                  file=sys.stdout)
            continue

        if os.path.isfile(class_file):
            try:
                class_df = pd.read_csv(class_file, sep='\t',
                                       low_memory=False, dtype=str)

                if args.mode == "reads":
                    class_df['UMI'] = class_df['isoform'].map(
                        lambda x: cell_data.get(x, {}).get("UMI")
                    )
                    class_df['CB'] = class_df['isoform'].map(
                        lambda x: cell_data.get(x, {}).get("CB")
                    )

                    for i, r in class_df.iterrows():
                        match = re.match(r"(.+)_dup\d+$", r['isoform'])
                        if match:
                            primary = match.group(1)
                            if primary in cell_data:
                                class_df.at[i, 'UMI'] = cell_data[primary].get('UMI')
                                class_df.at[i, 'CB'] = cell_data[primary].get('CB')
                                
                elif args.mode == "isoforms":
                    class_df['CB'] = class_df['isoform'].map(
                        lambda x: cell_data.get(x, {}).get("CB")
                    )
                    # Add FL column if available (from abundance)
                    class_df['FL'] = class_df['isoform'].map(
                        lambda x: cell_data.get(x, {}).get("FL")
                    )

                for col in class_df.select_dtypes(include=['bool']).columns:
                    class_df[col] = class_df[col].map({True: 'TRUE', False: 'FALSE'})

                class_df = class_df.fillna('NA')
                # Isoforms mode only: the isoform filter is meant for collapsed models,
                # and a reads-mode row is one read from one cell.
                if args.mode == 'isoforms':
                    class_df = cell_context.annotate_frame(class_df)
                class_df.to_csv(class_file, index=False, sep="\t")
            except Exception as e:
                print(f"[ERROR] Could not merge cell data: {e}",
                      file=sys.stderr)
        else:
            print(f"[INFO] Classification file for {file_acc} not found at {class_file}.",
                  file=sys.stdout)

        junctions_path = f"{outputPathPrefix}_junctions.txt"
        if os.path.isfile(junctions_path):
            try:
                junc_df = pd.read_csv(junctions_path, sep='\t', dtype=str)
                if 'isoform' in junc_df.columns:
                    junc_df['CB'] = junc_df['isoform'].map(
                        lambda x: cell_data.get(x, {}).get("CB")
                    )
                    junc_df.to_csv(junctions_path, sep='\t', index=False)
                    print(f"**** CB column added to {file_acc} junctions.",
                          file=sys.stdout)
                else:
                    print(f"[ERROR] 'isoform' col not in {junctions_path}",
                          file=sys.stderr)
            except Exception as e:
                print(f"[ERROR] Could not add CB to junctions: {e}",
                      file=sys.stderr)
        else:
            print(f"[INFO] Junctions file for {file_acc} not found.",
                  file=sys.stdout)

        print(f"**** Cell data added to {file_acc}", file=sys.stdout)


def annotate_with_sample_support(args, df):
    """
    Fold recount3 per-junction sample support into the classification.

    ``make_recount3_sj.R`` writes a ``<coverage>.sample_support.tsv`` sidecar next
    to the SJ.out.tab coverage file (columns: chrom, start, end, strand,
    n_samples, pct_samples). SJ.out.tab column 7 now carries TOTAL READ coverage
    (so SQANTI3's ``min_cov`` has its standard meaning), and the sidecar restores
    the orthogonal "in how many samples does this junction appear" signal.

    Here we join the sidecar onto ``*_junctions.txt`` by genomic coordinate and
    reduce per isoform to its weakest junction:

        min_sample_cov = min(n_samples)   over the isoform's junctions
        min_sample_pct = min(pct_samples) over the isoform's junctions

    Both go into ``*_classification.txt`` (``min_sample_cov`` overwrites the
    value SQANTI3 produced, which is degenerate when coverage is a single
    recount3 file; ``min_sample_pct`` is new). Junctions absent from the sidecar
    count as 0-sample support -- mirroring how SQANTI3 treats junctions with no
    read coverage as ``total_coverage_unique`` 0 -- so an isoform is only as
    supported as its least-reproducible junction.

    No-op when a sample-support sidecar is not found, so non-recount3 runs are
    unaffected. The sidecar start/end are the 1-based intron coordinates written
    to SJ.out.tab columns 2-3, which SQANTI3 stores verbatim as
    genomic_start_coord / genomic_end_coord, so the join needs no offset.
    """
    def _norm_chr(s):
        # Normalise to no-prefix (Ensembl style, the default for make_recount3_sj.R).
        # This also handles the rare case where the sidecar and junctions.txt use
        # different conventions -- both sides are normalised before the join.
        return str(s).removeprefix("chr")

    def _fmt_cov(v):
        return 'NA' if pd.isna(v) else str(int(v))

    def _fmt_pct(v):
        return 'NA' if pd.isna(v) else f"{float(v):.4f}"

    if 'coverage' not in df.columns:
        return

    for _, row in df.iterrows():
        coverage = row.get('coverage')
        if pd.isna(coverage) or not coverage:
            continue
        sidecar_path = f"{str(coverage)}.sample_support.tsv"
        if not os.path.isfile(sidecar_path):
            continue

        file_acc = row['file_acc']
        sampleID = row['sampleID']
        prefix = os.path.join(args.out_dir, file_acc, sampleID)
        junctions_path = f"{prefix}_junctions.txt"
        class_file = f"{prefix}_classification.txt"
        if not (os.path.isfile(junctions_path) and os.path.isfile(class_file)):
            print(f"[INFO] sample-support: junctions/classification missing for {file_acc}; skipping.",
                  file=sys.stdout)
            continue

        try:
            sc = pd.read_csv(sidecar_path, sep='\t', dtype=str)
            sc['n_samples'] = pd.to_numeric(sc['n_samples'], errors='coerce')
            sc['pct_samples'] = pd.to_numeric(sc['pct_samples'], errors='coerce')
            sc['_key'] = (sc['chrom'].map(_norm_chr) + '|' + sc['start'].astype(str)
                          + '|' + sc['end'].astype(str) + '|' + sc['strand'].astype(str))
            support = sc.groupby('_key')[['n_samples', 'pct_samples']].max()

            jdf = pd.read_csv(junctions_path, sep='\t', dtype=str)
            need = {'isoform', 'chrom', 'strand', 'genomic_start_coord', 'genomic_end_coord'}
            if not need.issubset(jdf.columns):
                print(f"[WARNING] sample-support: junctions file missing required columns for {file_acc}; skipping.",
                      file=sys.stderr)
                continue
            jkey = (jdf['chrom'].map(_norm_chr) + '|' + jdf['genomic_start_coord'].astype(str)
                    + '|' + jdf['genomic_end_coord'].astype(str) + '|' + jdf['strand'].astype(str))
            jdf['_ns'] = jkey.map(support['n_samples'])
            jdf['_pct'] = jkey.map(support['pct_samples'])

            total = len(jdf)
            matched = int(jdf['_ns'].notna().sum())
            if total:
                print(f"[INFO] sample-support {file_acc}: matched {matched}/{total} junctions "
                      f"({100 * matched / total:.1f}%) to recount3 sidecar.", file=sys.stdout)

            # Junctions not in the sidecar = seen in 0 reference samples.
            jdf['_ns'] = jdf['_ns'].fillna(0)
            jdf['_pct'] = jdf['_pct'].fillna(0.0)

            # Overwrite sample_with_cov with the real recount3 sample count.
            # SQANTI3's intent for that column is exactly "how many samples had
            # this junction" -- one coverage file = one sample in normal use.
            # Passing a single collapsed recount3 file set it to 1 for every
            # junction, which was wrong. The sidecar restores the correct value.
            # sample_pct is genuinely new (no existing equivalent).
            jdf['sample_with_cov'] = jdf['_ns'].map(_fmt_cov)
            jdf['sample_pct'] = jdf['_pct'].map(_fmt_pct)
            jdf = jdf.drop(columns=['_ns', '_pct'])
            jdf.to_csv(junctions_path, sep='\t', index=False)

            per_iso = jdf.groupby('isoform').agg(
                min_sample_cov=('sample_with_cov', lambda s: s.apply(lambda v: float(v) if v != 'NA' else float('nan')).min()),
                min_sample_pct=('sample_pct',      lambda s: s.apply(lambda v: float(v) if v != 'NA' else float('nan')).min()),
            )

            cdf = pd.read_csv(class_file, sep='\t', dtype=str, low_memory=False)
            cdf['min_sample_cov'] = cdf['isoform'].map(per_iso['min_sample_cov']).map(_fmt_cov)
            cdf['min_sample_pct'] = cdf['isoform'].map(per_iso['min_sample_pct']).map(_fmt_pct)
            cdf.to_csv(class_file, sep='\t', index=False)
            print(f"**** sample-support: updated sample_with_cov/added sample_pct to {file_acc} junctions "
                  f"and min_sample_cov/min_sample_pct to classification.",
                  file=sys.stdout)
        except Exception as e:
            print(f"[ERROR] sample-support enrichment failed for {file_acc}: {e}", file=sys.stderr)



