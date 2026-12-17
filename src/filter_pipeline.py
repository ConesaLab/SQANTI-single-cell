import sys

import filter_io
from cell_filter import run_cell_filter
from filter_args import build_filter_parser, isoform_method
from isoform_filter import run_isoform_filter


def run_downstream(args, df, mode, evidence):
    """Re-run clustering, the optional outputs and the reports on the filtered data. The
    filter's out_dir has the same <dir>/<file_acc>/<sampleID>_* layout as a QC run, so the
    existing functions need the original design and no path rewriting. Imported lazily so
    the filter stays usable without scanpy or R installed."""
    wanted = (args.report != 'skip', args.multisample_report != 'skip', args.run_clustering,
              args.count_matrix, args.export_h5ad, args.sqanti_reads_tables)
    if mode is None or not any(wanted):
        return
    args.mode = mode
    for flag, was_measured in evidence.items():
        setattr(args, flag, was_measured)

    # Before the reports, not after: SQANTI-sc_report.R locates umap_results.csv by
    # looking next to its own output, so the file has to exist by the time it runs.
    if args.run_clustering:
        from sc_clustering import run_clustering_analysis
        for _, row in df.iterrows():
            run_clustering_analysis(args, row)

    from qc_outputs import write_outputs
    write_outputs(args, df)

    failed = False
    if args.report != 'skip':
        from qc_reports import generate_report
        failed |= generate_report(args, df) is False

    if args.multisample_report != 'skip':
        from qc_reports import generate_multisample_report
        failed |= generate_multisample_report(args, df) is False

    if failed:
        print("Error: report generation failed (see above); the other outputs were written.",
              file=sys.stderr)
        sys.exit(1)


def main():
    args = build_filter_parser(method=isoform_method(sys.argv[1:])).parse_args()
    if args.subcommand is None:
        build_filter_parser().print_help()
        sys.exit(1)

    try:
        if args.subcommand == 'cells':
            df = filter_io.read_sample_table(args.inDESIGN, args.qc_dir)
            mode, evidence = run_cell_filter(args, df)
        else:
            df = filter_io.read_sample_table(args.inDESIGN, args.qc_dir,
                                             labelled_summary_ok=True)
            mode, evidence = run_isoform_filter(args, df)
    except ValueError as exc:
        print(exc, file=sys.stderr)
        sys.exit(1)

    run_downstream(args, df, mode, evidence)


if __name__ == "__main__":
    main()
