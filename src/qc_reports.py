import os
import sys
import subprocess
import pandas as pd
from paths import reportAssetsPath
from filter_io import (RESCUE_CANDIDATES, RESCUE_TABLE, cell_summary_path,
                       classification_path, sample_prefix)


def generate_report(args, df):
    """Render each sample's report; returns False if any render failed."""
    ok = True
    for index, row in df.iterrows():
        file_acc = row['file_acc']
        sampleID = row['sampleID']
        outputPathPrefix = os.path.join(args.out_dir, file_acc, sampleID)

        class_file = classification_path(outputPathPrefix)
        junc_file = f"{outputPathPrefix}_junctions.txt"
        print(f"**** Generating SQANTI3 report for {file_acc}...",
              file=sys.stdout)

        if os.path.isfile(class_file):
            try:
                flags = []
                if getattr(args, 'ignore_cell_summary', False):
                    flags.append("--ignore_cell_summary")
                # Same gate as sqanti3_qc_runner.py and cell_metrics.py: the flag does
                # nothing in reads mode, so the report must not draw coding sections
                # from columns that were never predicted.
                if args.mode == 'isoforms' and getattr(args, 'include_ORF', False):
                    flags.append("--include_ORF")
                if getattr(args, 'CAGE_peak', None):
                    flags.append("--CAGE_peak")
                if getattr(args, 'polyA_motif_list', None):
                    flags.append("--polyA_motif_list")
                
                cell_summary_file = cell_summary_path(outputPathPrefix)
                if os.path.isfile(cell_summary_file):
                    flags.extend(["--cell_summary", cell_summary_file])

                # Present only for a filtered run. The reasons live in their own file,
                # as in SQANTI3, so the report is handed the path rather than rebuilding
                # it -- the same contract as --cell_summary above.
                reasons_file = f"{outputPathPrefix}_cell_filtering_reasons.txt"
                if os.path.isfile(reasons_file):
                    flags.extend(["--cell_filter_reasons", reasons_file])

                # Only the isoform filter's own render gets these, so a later cell
                # filter on its output describes the cell step alone.
                if getattr(args, 'subcommand', None) == 'isoforms':
                    input_summary = cell_summary_path(
                        sample_prefix(args.qc_dir, file_acc, sampleID))
                    flags.extend(["--input_cell_summary", f'"{input_summary}"'])
                    tx_reasons = f"{outputPathPrefix}_filtering_reasons.txt"
                    if args.method == 'ml':
                        # SQANTI3 writes the classifier's test results and variable
                        # importance unprefixed, next to the sample's outputs.
                        flags.extend(["--ml_dir", f'"{os.path.dirname(outputPathPrefix)}"'])
                    elif os.path.isfile(tx_reasons):
                        flags.extend(["--isoform_filter_reasons", f'"{tx_reasons}"'])
                # Likewise only rescue's own render. Its input is the isoform filter's
                # output, whose labelled classification still holds the removed models.
                elif getattr(args, 'rescue_mode', None):
                    input_prefix = sample_prefix(args.qc_dir, file_acc, sampleID)
                    flags.extend([
                        "--input_cell_summary", f'"{cell_summary_path(input_prefix)}"',
                        "--rescue_input", f'"{classification_path(input_prefix)}"',
                        "--rescue_table", f'"{outputPathPrefix}{RESCUE_TABLE}"',
                        "--rescue_mode", args.rescue_mode])
                    if args.rescue_mode == 'full':
                        flags.extend(["--rescue_candidates",
                                      f'"{outputPathPrefix}{RESCUE_CANDIDATES}"'])

                # Check for clustering results
                # Clustering is usually one level up from sampleID if run per file_acc
                clustering_file = os.path.join(os.path.dirname(outputPathPrefix), "clustering", "umap_results.csv")
                if os.path.isfile(clustering_file):
                    flags.extend(["--clustering", clustering_file])
                
                if hasattr(args, 'refGTF') and args.refGTF:
                    flags.extend(["--refGTF", f'"{args.refGTF}"'])

                cmd = (
                    f"Rscript {reportAssetsPath}/SQANTI-sc_report.R "
                    f"\"{class_file}\" \"{junc_file}\" {args.report} \"{outputPathPrefix}\" "
                    f"{args.mode} {' '.join(flags)}"
                )
                subprocess.run(cmd, shell=True, check=True)
                print(f"**** SQANTI3 report generated for {file_acc}",
                      file=sys.stdout)
            except subprocess.CalledProcessError as e:
                print(f"Error generating report for {class_file}: {e}",
                      file=sys.stderr)
                ok = False
        else:
            print(f"Classification file for {file_acc} not found.",
                  file=sys.stdout)
    return ok


def generate_multisample_report(args, df):
    """Returns False if the render failed, True otherwise (including when skipped)."""
    try:
        total_samples = df.shape[0]
    except Exception:
        total_samples = 0

    if total_samples < 2:
        print("[INFO] Design has fewer than 2 samples. Skipping multisample report.",
              file=sys.stdout)
        return True

    cell_summaries = []
    class_files = []
    color_groups = []
    shape_groups = []
    shade_groups = []

    has_color_col = 'color_group' in df.columns
    has_shape_col = 'shape_group' in df.columns
    has_shade_col = 'shade_group' in df.columns

    for _, row in df.iterrows():
        file_acc = row['file_acc']
        sampleID = row['sampleID']
        outputPathPrefix = os.path.join(args.out_dir, file_acc, sampleID)
        cell_summary = cell_summary_path(outputPathPrefix)
        if os.path.isfile(cell_summary):
            cell_summaries.append(os.path.abspath(cell_summary))
            if has_color_col:
                color_groups.append(str(row.get('color_group', '')))
            if has_shape_col:
                shape_groups.append(str(row.get('shape_group', '')))
            if has_shade_col:
                shade_groups.append(str(row.get('shade_group', '')))
        else:
            print(f"[INFO] Cell summary not found for {file_acc} ({sampleID}). Skipping this sample.",
                  file=sys.stdout)

        class_file = classification_path(outputPathPrefix)
        if os.path.isfile(class_file):
            class_files.append(os.path.abspath(class_file))

    if len(cell_summaries) < 2:
        print("[INFO] Fewer than 2 cell summaries found. Skipping multisample report.",
              file=sys.stdout)
        return True

    prefix = getattr(args, 'multisample_report_prefix', 'SQANTI_sc_multisample_report')
    files_arg = ",".join(cell_summaries)
    out_dir = os.path.abspath(args.out_dir)
    report_fmt = args.multisample_report
    mode = args.mode

    class_files_flag = ""
    if len(class_files) >= 2:
        class_files_flag = f' --class_files "{",".join(class_files)}"'

    pca_features_flag = ""
    pca_features = getattr(args, 'pca_features', None)
    if pca_features:
        pca_features_flag = f' --pca_features "{os.path.abspath(pca_features)}"'

    group_flags = ""
    if color_groups and any(v for v in color_groups):
        group_flags += f' --color_group "{",".join(color_groups)}"'
    if shape_groups and any(v for v in shape_groups):
        group_flags += f' --shape_group "{",".join(shape_groups)}"'
    if shade_groups and any(v for v in shade_groups):
        group_flags += f' --shade_group "{",".join(shade_groups)}"'

    cmd = (
        f"Rscript {reportAssetsPath}/SQANTI-sc_multisample_report.R "
        f"--files \"{files_arg}\" --out_dir \"{out_dir}\" "
        f"--mode {mode} --report {report_fmt} --prefix \"{prefix}\""
        f"{class_files_flag}{pca_features_flag}{group_flags}"
    )

    print("**** Generating multisample SQANTI-sc report...", file=sys.stdout)
    try:
        subprocess.run(cmd, shell=True, check=True)
        print("**** Multisample SQANTI-sc report generated.", file=sys.stdout)
    except subprocess.CalledProcessError as e:
        print(f"[ERROR] Multisample report generation failed: {e}", file=sys.stderr)
        return False
    return True


