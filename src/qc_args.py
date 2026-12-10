import argparse
import sys


def add_clustering_args(group):
    """Shared by the QC parser and the filter parser. Filtering changes which cells
    exist, so clustering has to be re-run rather than carried over -- and it must be
    re-runnable with the same settings the QC run used, which is why the filter takes
    the full set rather than only the toggle."""
    group.add_argument('--run_clustering', action='store_true', default=False,
                       help='Run cell clustering and UMAP analysis.')
    group.add_argument('--normalization', choices=['log1p', 'sqrt', 'pearson'], default='log1p',
                       help='Normalization method. Default: log1p.')
    group.add_argument('--n_neighbors', type=int, default=15,
                       help='Number of neighbors for UMAP. Default: 15.')
    group.add_argument('--n_pc', type=int, default=30,
                       help='Number of principal components. Default: 30.')
    group.add_argument('--resolution', type=float, default=0.5,
                       help='Resolution for Leiden clustering. Default: 0.5.')
    group.add_argument('--n_top_genes', type=int, default=2000,
                       help='Number of highly variable genes. Default: 2000.')
    group.add_argument('--clustering_method', choices=['leiden', 'louvain', 'kmeans'],
                       default='leiden', help='Clustering method. Default: leiden.')
    group.add_argument('--n_clusters', type=int, default=10,
                       help='Number of clusters for K-means. Default: 10.')
    return group


def add_output_args(group):
    """Shared by the QC run, both filters and rescue: each writes the same per-sample outputs
    for the data it leaves."""
    group.add_argument('--count_matrix', action='store_true', default=False,
                       help='Write a count matrix per sample in MEX format (matrix.mtx, '
                            'features.tsv, barcodes.tsv) to <sampleID>_counts/: isoforms x '
                            'cells in isoforms mode, genes x cells in reads mode.')
    group.add_argument('--export_h5ad', action='store_true', default=False,
                       help='Export an AnnData .h5ad file per sample with count matrix and cell '
                            'QC metadata, compatible with Scanpy and Seurat.')
    group.add_argument('--sqanti_reads_tables', action='store_true', default=False,
                       help='Write the SQANTI-reads per-cell tables for each sample: '
                            'gene_counts.csv, and in reads mode ujc_counts.csv and cv.csv.')


def add_cell_metrics_args(group):
    """Shared by the QC parser and the isoform filter, which recomputes the cell
    summary on the models it keeps and must be able to do so with the QC run's settings."""
    group.add_argument('--min_cov', type=int, default=1,
                       help='Minimum min_cov short read coverage to validate an isoform (default: 1).')
    group.add_argument('--ratio_TSS', type=float, default=2.0, dest="ratio_TSS_threshold",
                       help='Minimum ratio_TSS to validate a TSS (default: 2.0).')
    group.add_argument('--ref_cov_min_pct', type=float, default=45.0,
                       help='Minimum %% of reference transcript length a read must cover to count towards coverage plots (default: 45.0).')
    return group


def build_parser(version_str: str = '1.2.0'):
    ap = argparse.ArgumentParser(
        description="SQANTI-sc: Structural and Quality Annotation of Novel Transcript Isoforms at the Single-Cell level"
    )
    # Required arguments
    apr = ap.add_argument_group("Required arguments")
    apr.add_argument('--refFasta', required=True,
                     help='Reference genome (Fasta).')
    apr.add_argument('--refGTF', required=True,
                     help='Reference annotation (GTF).')
    apr.add_argument('-de', '--design', dest="inDESIGN", required=True,
                     help='Design file with sampleID and file_acc.')
    apr.add_argument('-m', '--mode', choices=["isoforms", "reads"],
                     required=True, help='Input data type.')

    # SQANTI-sc specific options
    apsc = ap.add_argument_group("SQANTI-sc specific options")
    apsc.add_argument('-d', '--out_dir', default=".",
                      help='Output directory. Default: current dir.')
    apsc.add_argument('-i', '--input_dir', default='.',
                      help='Input directory for fastq/gff/bam files.')
    apsc.add_argument('--report', choices=["pdf", "html", "both", "skip"],
                      default="pdf", help="Per-sample report format. Default: pdf.")
    apsc.add_argument('-@', '--samtools_cpus', default=10, type=int,
                      help='Threads for samtools. Default: 10.')
    apsc.add_argument('--verbose', action="store_true", default=False,
                      help='Print all steps.')
    apsc.add_argument('--skip_hash', dest="SKIPHASH", action='store_true',
                      help='Skip UJC hashing step.')
    apsc.add_argument('--ignore_cell_summary', action="store_true",
                      default=False,
                      help="Don't save cell summary table in report.")
    apsc.add_argument('--multisample_report', choices=["pdf", "html", "both", "skip"], default="skip",
                     help='Multisample cohort report format, from the per-sample cell summaries. '
                          'Independent of --report. Default: skip.')
    apsc.add_argument('--multisample_report_prefix', default='SQANTI_sc_multisample_report',
                     help='Output prefix for the multisample report (default: SQANTI_sc_multisample_report).')
    apsc.add_argument('--pca_features', default=None,
                     help='Optional file with one cell-summary column name per line, replacing the curated '
                          'feature set used for the multisample QC overview and PCA. Blank lines and '
                          'lines starting with # are ignored.')
    add_cell_metrics_args(apsc)
    add_output_args(ap.add_argument_group("SQANTI-sc output options"))

    apsh = ap.add_argument_group("SQANTI-sc large samples (reads mode)")
    apsh.add_argument('--shards', type=int, default=1,
                      help='Split each sample by cell barcode into this many shards, run SQANTI3 and the '
                           'per-cell steps on each, and merge them into one sample. Every read is '
                           'processed; memory then depends on the shard size, not the sample size. '
                           'Needs the aligned reads as a GTF/GFF input. -n is ignored (one SQANTI3 '
                           'process per shard). Default: 1 (no sharding).')
    apsh.add_argument('--shard_workers', type=int, default=4,
                      help='Shards run at the same time when --shards > 1. Default: 4.')
    apsh.add_argument('--keep_shards', action='store_true', default=False,
                      help='Keep the per-shard directories after merging (deleted by default).')

    # SQANTI3 Customization and filtering
    apc = ap.add_argument_group("SQANTI3 customization and filtering")
    apc.add_argument('--min_ref_len', type=int, default=0,
                     help="Min reference transcript length. Default: 0.")
    apc.add_argument('--genename', action='store_true',
                     help='Use gene_name tag instead of gene_id.')
    apc.add_argument('--novel_gene_prefix',
                     help='Prefix for novel gene IDs.')
    apc.add_argument('-s', '--sites', default="ATAC,GCAG,GTAG",
                     help='Canonical splice sites. Default: ATAC,GCAG,GTAG.')
    apc.add_argument('-w', '--window', default=20, type=int,
                     help='Window size for Adenine content screen. Default: 20.')

    # SQANTI3 Aligner and mapping options
    apa = ap.add_argument_group("SQANTI3 aligner and mapping options")
    apa.add_argument('--aligner_choice', default='minimap2',
                     choices=['minimap2', "uLTRA", "gmap", "deSALT"],
                     help="Aligner to use. Default: minimap2.")
    apa.add_argument('-x', '--gmap_index',
                     help='Path to gmap_build index prefix.')

    # SQANTI3 ORF prediction
    apo = ap.add_argument_group("SQANTI3 ORF prediction")
    apo.add_argument('--include_ORF', action="store_true", default=False,
                     help="Include ORF prediction. Isoforms mode only: ignored in reads "
                          "mode, where predicting an ORF for every read is prohibitively "
                          "slow, so the coding, non-coding and NMD columns are NA.")
    apo.add_argument('--orf_input',
                     help="Input fasta for ORF prediction.")

    # SQANTI3 Orthogonal data inputs
    apod = ap.add_argument_group("SQANTI3 orthogonal data inputs")
    apod.add_argument('--CAGE_peak', help="FANTOM5 CAGE Peak (BED).")
    apod.add_argument('--polyA_motif_list',
                     help="Ranked list of polyA motifs (text).")
    apod.add_argument('--polyA_peak', help="PolyA Peak (BED).")
    apod.add_argument('--phyloP_bed', help="PhyloP conservation scores (BED).")

    # SQANTI3 Functional annotation
    apf = ap.add_argument_group("SQANTI3 functional annotation")
    apf.add_argument('--isoAnnotLite', action='store_true',
                     help='Run isoAnnot Lite for tappAS compatibility.')
    apf.add_argument('--gff3',
                     help='Precomputed tappAS GFF3 for functional transfer.')

    # SQANTI3 Output options
    apout = ap.add_argument_group("SQANTI3 output options")
    apout.add_argument('--isoform_hits', action='store_true',
                       help='Report all FSM/ISM hits in a separate file.')
    apout.add_argument('--ratio_TSS_metric', default='max',
                       choices=['max', 'mean', 'median', '3quartile'],
                       help='Metric for ratio_TSS column. Default: max.')

    # SQANTI3 Performance options
    app = ap.add_argument_group("SQANTI3 performance options")
    app.add_argument('-t', '--mapping_cpus', default=10, type=int,
                     help='Threads for alignment. Default: 10.')
    app.add_argument('-n', '--chunks', default=10, type=int,
                     help='Number of chunks for analysis. Default: 10.')
    app.add_argument('-l', '--log_level', default='INFO',
                     choices=['ERROR', 'WARNING', 'INFO', 'DEBUG'],
                     help='Set logging level. Default: INFO.')

    # SQANTI3 Optional arguments
    apm = ap.add_argument_group("SQANTI3 optional arguments")
    apm.add_argument('--is_fusion', action="store_true",
                     help="Input are fusion isoforms (GTF required).")
    apm.add_argument('-v', '--version', action='version',
                     version='sqanti-sc ' + version_str)

    # SQANTI-sc Clustering and UMAP options
    add_clustering_args(ap.add_argument_group("SQANTI-sc clustering and UMAP options"))

    return ap


def warn_ignored_options(args):
    # Warn rather than reject: an ignored flag is harmless, and erroring would break
    # design files and scripts that carry it for both modes.
    if getattr(args, 'mode', None) == 'isoforms' and getattr(args, 'shards', 1) > 1:
        print("[WARNING] --shards is ignored in isoforms mode; it splits reads-mode samples "
              "by cell barcode.", file=sys.stderr)
    if getattr(args, 'mode', None) == 'reads' and getattr(args, 'include_ORF', False):
        print("[WARNING] --include_ORF is ignored in reads mode. Predicting an ORF for "
              "every read is prohibitively slow, so SQANTI-sc never runs it there, and "
              "the coding, non-coding and NMD columns of the cell summary will be NA. "
              "Use --mode isoforms if you need ORF predictions.", file=sys.stderr)
