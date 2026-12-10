"""Reads mode on large samples: split each sample by cell barcode, run every shard
through the usual per-sample steps, and merge the shards back into one sample."""

import csv
import gzip
import hashlib
import os
import shutil
import sys
from array import array
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from sqanti3_qc_runner import run_sqanti3_qc
from classification_enrichment import (
    annotate_with_ujc_hash, annotate_with_cell_metadata, annotate_with_sample_support)
from cell_metrics import calculate_metrics_per_cell
from qc_outputs import SHARD_CLASSIFICATION_ROWS, SHARD_JUNCTION_ROWS

CB_TAGS = ("CB", "CR", "XC")
UMI_TAGS = ("XM", "UB", "UR", "RX")
TRANSCRIPT_FEATURES = {"transcript", "mRNA", "match", "cDNA_match"}
CHILD_FEATURES = {"exon", "CDS", "five_prime_UTR", "three_prime_UTR", "start_codon", "stop_codon",
                  "UTR", "cDNA_match_part", "match_part"}
# SQANTI3's rename_novel_genes gives every read of these categories its own novel gene.
NOVEL_GENE_CATEGORIES = {"intergenic", "genic_intron"}
# pandas' default NA tokens: the per-sample steps read the association with read_csv.
PANDAS_NA = {"", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND",
             "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null"}


def id_hash(read_id):
    return int.from_bytes(hashlib.blake2b(read_id.encode(), digest_size=8).digest(), "little")


def iter_association(path):
    """Yield (read id, cell barcode or None, UMI or None) the way
    annotate_with_cell_metadata reads a BAM or TSV cell association."""
    if path.endswith(".bam"):
        import pysam
        with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
            for read in bam:
                cb = next((read.get_tag(t) for t in CB_TAGS if read.has_tag(t)), None)
                if not cb:
                    continue
                umi = next((read.get_tag(t) for t in UMI_TAGS if read.has_tag(t)), None)
                yield read.query_name, str(cb), (str(umi) if umi else None)
        return

    with open(path, newline="") as fh:
        reader = csv.reader((line.split("#", 1)[0].rstrip("\r\n") for line in fh
                             if not line.startswith("#")), delimiter="\t")
        header = next(reader)
        if "id" not in header or "cell_barcode" not in header:
            raise ValueError(f"{path} needs 'id' and 'cell_barcode' columns")
        i_id, i_cb = header.index("id"), header.index("cell_barcode")
        i_umi = header.index("umi") if "umi" in header else None
        for rec in reader:
            if len(rec) <= max(i_id, i_cb):
                continue
            read_id = rec[i_id]
            if read_id in PANDAS_NA:
                continue
            cb = rec[i_cb] if rec[i_cb] not in PANDAS_NA else None
            umi = rec[i_umi] if i_umi is not None and i_umi < len(rec) and rec[i_umi] not in PANDAS_NA else None
            yield read_id, cb, umi


class ShardRouter:
    """Read id -> shard. A cell's reads all go to one shard; barcodes are dealt
    round-robin so every shard has cells, and reads without one go to hash(id) % n.
    Ids are held as sorted 64-bit hashes, not as a dict of every read."""

    def __init__(self, assoc_path, n_shards, shard_assoc_paths):
        self.n = n_shards
        barcodes = sorted({cb for _, cb, _ in iter_association(assoc_path) if cb})
        if len(barcodes) < n_shards:
            raise ValueError(f"--shards {n_shards} is more than the {len(barcodes)} cell barcodes "
                             f"in {assoc_path}")
        shard_of_cb = {cb: i % n_shards for i, cb in enumerate(barcodes)}

        hashes, shards = array("Q"), array("H")
        outs = [open(p, "w", buffering=1 << 20) for p in shard_assoc_paths]
        try:
            for o in outs:
                o.write("id\tcell_barcode\tumi\n")
            for read_id, cb, umi in iter_association(assoc_path):
                h = id_hash(read_id)
                s = shard_of_cb[cb] if cb else h % n_shards
                outs[s].write(f"{read_id}\t{cb or ''}\t{umi or ''}\n")
                hashes.append(h)
                shards.append(s)
        finally:
            for o in outs:
                o.close()

        h = np.frombuffer(hashes, dtype=np.uint64)
        s = np.frombuffer(shards, dtype=np.uint16)
        order = np.argsort(h, kind="stable")
        self.h, self.s = h[order], s[order]
        del hashes, shards, order

        same = self.h[1:] == self.h[:-1]
        clash = same & (self.s[1:] != self.s[:-1])
        self.clashing = set(self.h[1:][clash].tolist())
        self.exact = {}
        if self.clashing:
            for read_id, cb, _ in iter_association(assoc_path):
                hh = id_hash(read_id)
                if hh in self.clashing:
                    self.exact[read_id] = shard_of_cb[cb] if cb else hh % n_shards
        self.n_barcodes = len(barcodes)

    def shard_of(self, read_id):
        h = id_hash(read_id)
        if h in self.clashing:
            return self.exact.get(read_id, h % self.n)
        i = int(np.searchsorted(self.h, np.uint64(h)))
        if i < len(self.h) and int(self.h[i]) == h:
            return int(self.s[i])
        return h % self.n


def _attr_value(attrs, key):
    """Value of a GTF (key "v";) or GFF3 (key=v;) attribute, or None."""
    i = attrs.find(key + ' "')
    if i >= 0 and (i == 0 or attrs[i - 1] in " ;\t"):
        j = i + len(key) + 2
        return attrs[j:attrs.find('"', j)]
    i = attrs.find(key + "=")
    while i > 0 and attrs[i - 1] not in ";\t ":
        i = attrs.find(key + "=", i + 1)
    if i >= 0:
        j = i + len(key) + 1
        k = attrs.find(";", j)
        return attrs[j:k if k >= 0 else len(attrs)].strip()
    return None


def line_transcript_id(line):
    """Transcript id a GTF/GFF line belongs to, or None for lines above transcripts
    (gene features), which every shard gets."""
    cols = line.rstrip("\n").split("\t", 8)
    if len(cols) < 9:
        return None
    feature, attrs = cols[2], cols[8]
    tid = _attr_value(attrs, "transcript_id")
    if tid is not None:
        return tid
    if feature in TRANSCRIPT_FEATURES:
        return _attr_value(attrs, "ID")
    if feature in CHILD_FEATURES:
        return _attr_value(attrs, "Parent")
    return None


def split_transcripts(gtf_path, router, shard_paths):
    outs = [open(p, "w", buffering=1 << 20) for p in shard_paths]
    counts = [0] * len(outs)
    last_id, last_shard = None, None
    try:
        with open(gtf_path) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    for o in outs:
                        o.write(line)
                    continue
                tid = line_transcript_id(line)
                if tid is None:
                    for o in outs:
                        o.write(line)
                    continue
                if tid != last_id:
                    last_id, last_shard = tid, router.shard_of(tid)
                    counts[last_shard] += 1
                outs[last_shard].write(line)
    finally:
        for o in outs:
            o.close()
    return counts


def sample_input_gtf(args, row):
    """The sample's GTF/GFF of aligned reads, resolved as run_sqanti3_qc resolves it."""
    input_file = row.get("input_file")
    if pd.notna(input_file) and input_file:
        candidates = [input_file]
    else:
        import glob
        candidates = glob.glob(os.path.join(args.input_dir, f"{row['file_acc']}*.g*f"))
    for path in candidates:
        name = path.lower()[:-3] if path.lower().endswith(".gz") else path.lower()
        if name.split(".")[-1] in ("gtf", "gff", "gff3") and os.path.isfile(path):
            if path.lower().endswith(".gz"):
                raise ValueError(f"--shards reads the input GTF/GFF uncompressed: {path}")
            return path
    raise ValueError(f"--shards needs the aligned reads as a GTF/GFF input for sample "
                     f"{row['sampleID']}; FASTQ and BAM inputs are aligned inside SQANTI3. "
                     f"Align them first or run without --shards.")


def _run_shard(args, shard_row):
    df = pd.DataFrame([shard_row])
    run_sqanti3_qc(args, df)
    if not args.SKIPHASH:
        annotate_with_ujc_hash(args, df)
    annotate_with_cell_metadata(args, df)
    annotate_with_sample_support(args, df)
    calculate_metrics_per_cell(args, df)
    prefix = os.path.join(args.out_dir, shard_row["file_acc"], shard_row["sampleID"])
    for suffix in ("_classification.txt", "_junctions.txt", "_SQANTI_cell_summary.txt.gz"):
        if not os.path.isfile(prefix + suffix):
            raise RuntimeError(f"shard {shard_row['file_acc']} did not write {prefix + suffix}")
    return shard_row["file_acc"]


def _read_header(path, opener=open):
    with opener(path, "rt") as fh:
        return fh.readline().rstrip("\n").split("\t")


def _union_header(paths, opener=open):
    columns = []
    for p in paths:
        for c in _read_header(p, opener):
            if c not in columns:
                columns.append(c)
    return columns


def _concat_tables(paths, out_path, opener=open, out_opener=open, na="NA"):
    """Concatenate tab-separated tables, aligning columns by name (header written once).
    Returns the data rows taken from each path."""
    paths = [p for p in paths if os.path.isfile(p)]
    if not paths:
        return []
    columns = _union_header(paths, opener)
    rows = []
    with out_opener(out_path, "wt") as out:
        out.write("\t".join(columns) + "\n")
        for p in paths:
            n = 0
            with opener(p, "rt") as fh:
                header = fh.readline().rstrip("\n").split("\t")
                if header == columns:
                    for buf in iter(lambda: fh.read(1 << 24), ""):
                        out.write(buf)
                        n += buf.count("\n")
                else:
                    pos = [header.index(c) if c in header else None for c in columns]
                    for line in fh:
                        vals = line.rstrip("\n").split("\t")
                        out.write("\t".join(vals[i] if i is not None and i < len(vals) else na
                                            for i in pos) + "\n")
                        n += 1
            rows.append(n)
    return rows


def _concat_plain(paths, out_path):
    with open(out_path, "w") as out:
        for p in paths:
            if os.path.isfile(p):
                with open(p) as fh:
                    shutil.copyfileobj(fh, out)


def merge_classification(paths, out_path, novel_gene_prefix=None):
    """Concatenate shard classifications and redo SQANTI3's two cross-read steps over
    the whole sample: novel-gene numbering (rename_novel_genes) and FSM_class from
    per-gene read counts (classify_fsm). Returns the rows taken from each path."""
    columns = _union_header(paths)
    i_cat, i_gene, i_fsm = (columns.index(c) for c in
                            ("structural_category", "associated_gene", "FSM_class"))
    last = max(i_cat, i_gene, i_fsm)
    novel = f"novelGene_{novel_gene_prefix}_" if novel_gene_prefix else "novelGene_"

    def rows(p):
        # Only the leading fields up to `last` are split; the rest of the line is carried whole.
        with open(p) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            pos = None if header == columns else [header.index(c) if c in header else None
                                                  for c in columns]
            for line in fh:
                if pos is None:
                    yield line.rstrip("\n").split("\t", last + 1)
                else:
                    vals = line.rstrip("\n").split("\t")
                    yield [vals[i] if i is not None and i < len(vals) else "NA" for i in pos]

    count, has_fsm = {}, set()
    for p in paths:
        for vals in rows(p):
            if vals[i_cat] in NOVEL_GENE_CATEGORIES:
                continue
            gene = vals[i_gene]
            count[gene] = count.get(gene, 0) + 1
            if vals[i_cat] == "full-splice_match":
                has_fsm.add(gene)

    def fsm_class(gene):
        if count.get(gene, 1) == 1:
            return "A"
        return "C" if gene in has_fsm else "B"

    index, per_path = 1, []
    with open(out_path, "w", buffering=1 << 20) as out:
        out.write("\t".join(columns) + "\n")
        for p in paths:
            n = 0
            for vals in rows(p):
                if vals[i_cat] in NOVEL_GENE_CATEGORIES:
                    vals[i_gene] = f"{novel}{index}"
                    index += 1
                    vals[i_fsm] = "A"
                else:
                    vals[i_fsm] = fsm_class(vals[i_gene])
                out.write("\t".join(vals) + "\n")
                n += 1
            per_path.append(n)
    return per_path


def merge_shards(args, row, shards_root, shard_names):
    file_acc, sample = row["file_acc"], row["sampleID"]
    sample_dir = os.path.join(args.out_dir, file_acc)
    prefix = os.path.join(sample_dir, sample)
    shard_prefixes = [os.path.join(shards_root, s, sample) for s in shard_names]

    print(f"**** Merging {len(shard_names)} shards of {sample}", file=sys.stdout)
    class_rows = merge_classification([p + "_classification.txt" for p in shard_prefixes],
                                      prefix + "_classification.txt",
                                      getattr(args, "novel_gene_prefix", None))
    junction_rows = _concat_tables([p + "_junctions.txt" for p in shard_prefixes],
                                   prefix + "_junctions.txt")
    _concat_plain([p + "_corrected.gtf" for p in shard_prefixes], prefix + "_corrected.gtf")
    _concat_plain([p + "_corrected.fasta" for p in shard_prefixes], prefix + "_corrected.fasta")
    _concat_tables([p + "_SQANTI_cell_summary.txt.gz" for p in shard_prefixes],
                   prefix + "_SQANTI_cell_summary.txt.gz", opener=gzip.open, out_opener=gzip.open)

    rts = [os.path.join(shards_root, s, "RTS", "sj.rts.results.tsv") for s in shard_names]
    if any(os.path.isfile(p) for p in rts):
        os.makedirs(os.path.join(sample_dir, "RTS"), exist_ok=True)
        _concat_tables(rts, os.path.join(sample_dir, "RTS", "sj.rts.results.tsv"))

    params = os.path.join(shards_root, shard_names[0], f"{sample}.qc_params.txt")
    with open(prefix + ".qc_params.txt", "w") as out:
        if os.path.isfile(params):
            with open(params) as fh:
                for line in fh:
                    key = line.split("\t", 1)[0]
                    if key == "Input":
                        line = f"Input\t{sample_input_gtf(args, row)}\n"
                    elif key == "OutputDirectory":
                        line = f"OutputDirectory\t{os.path.abspath(sample_dir)}\n"
                    out.write(line)
        out.write(f"Shards\t{len(shard_names)}\n")
        # Where each shard's whole cells sit in the merged tables: qc_outputs reads them so.
        out.write(f"{SHARD_CLASSIFICATION_ROWS}\t{','.join(map(str, class_rows))}\n")
        if len(junction_rows) == len(shard_names):
            out.write(f"{SHARD_JUNCTION_ROWS}\t{','.join(map(str, junction_rows))}\n")

    logs = os.path.join(sample_dir, "logs", "shards")
    os.makedirs(logs, exist_ok=True)
    for s in shard_names:
        src = os.path.join(shards_root, s, "logs")
        if os.path.isdir(src):
            shutil.copytree(src, os.path.join(logs, s), dirs_exist_ok=True)


def run_reads_sharded(args, df):
    """Per sample: split by cell barcode, run the shards a few at a time, merge."""
    n = args.shards
    workers = max(1, min(args.shard_workers, n))
    for _, row in df.iterrows():
        file_acc, sample = row["file_acc"], row["sampleID"]
        sample_dir = os.path.join(args.out_dir, file_acc)
        shards_root = os.path.join(sample_dir, "shards")
        os.makedirs(shards_root, exist_ok=True)
        names = [f"shard_{i:03d}" for i in range(n)]
        for s in names:
            os.makedirs(os.path.join(shards_root, s), exist_ok=True)

        gtf = sample_input_gtf(args, row)
        assoc = row.get("cell_association")
        print(f"**** Splitting {sample} into {n} shards by cell barcode", file=sys.stdout)
        router = ShardRouter(assoc, n, [os.path.join(shards_root, s, f"{s}_cell_association.tsv")
                                        for s in names])
        ext = os.path.splitext(gtf)[1]
        shard_inputs = [os.path.join(shards_root, s, f"{s}{ext}") for s in names]
        counts = split_transcripts(gtf, router, shard_inputs)
        print(f"**** {router.n_barcodes} barcodes; reads per shard: "
              f"{min(counts)}-{max(counts)} (total {sum(counts)})", file=sys.stdout)
        del router

        shard_args = _shard_args(args, shards_root)
        shard_rows = []
        for s, path in zip(names, shard_inputs):
            r = row.to_dict()
            r.update(file_acc=s, input_file=path,
                     cell_association=os.path.join(shards_root, s, f"{s}_cell_association.tsv"))
            shard_rows.append(r)

        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(_run_shard, shard_args, r) for r in shard_rows]
            for f in futures:
                f.result()

        merge_shards(args, row, shards_root, names)
        if not getattr(args, "keep_shards", False):
            shutil.rmtree(shards_root)


def _shard_args(args, shards_root):
    import copy
    a = copy.copy(args)
    a.out_dir = shards_root
    # One SQANTI3 process per shard: SQANTI3 runs all its chunks at once and merges them in
    # memory, so its own parallelism would bring back the memory sharding removes.
    a.chunks = 1
    return a
