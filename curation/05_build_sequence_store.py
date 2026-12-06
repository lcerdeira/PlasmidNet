#!/usr/bin/env python3
"""
Step 05 - read every FASTA once, build a random-access sequence store and
compute the fingerprints used for de-duplication.

For each sequence (upper-cased, whitespace removed):

    seq_md5    md5 of the sequence as deposited
    lin_key    strand-invariant key:  sha256(min(seq, reverse complement))
    circ_key   rotation- AND strand-invariant key: sha256 of a canonical
               rotation/strand of the molecule treated as a circle
               (see curlib.canonical_circular; linear time per sequence)

plus length, base composition and the number of non-IUPAC characters.

The sequences are written once, uncompressed, one per line, to
<out-dir>/sequences.fa with their byte offsets in <out-dir>/index.tsv, so that
later steps can fetch any sequence with a single seek (needed for the exact
verification of duplicate candidates and for writing the final FASTA).

Inputs may be plain, .gz or .bz2 FASTA files, or directories containing
*.fa / *.fasta / *.fna files (optionally .gz/.bz2), e.g. the batch directory
written by step 03 or sequences.fasta.bz2 from step 01.

The step is atomic: outputs appear only when everything succeeded, and a
second run with unchanged inputs is skipped.

Usage:
    python3 05_build_sequence_store.py --plsdb-fasta WORK/01_plsdb/sequences.fasta.bz2 \
        --ncbi-fasta WORK/03_ncbi_fasta --out-dir WORK/05_store --threads 8
"""

import argparse
import glob
import hashlib
import json
import multiprocessing
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import log  # noqa: E402

FASTA_GLOBS = ("*.fa", "*.fasta", "*.fna", "*.fa.gz", "*.fasta.gz", "*.fna.gz",
               "*.fa.bz2", "*.fasta.bz2", "*.fna.bz2")
_METHOD = "minhash"


def expand_inputs(paths):
    files = []
    for p in paths:
        if os.path.isdir(p):
            found = []
            for g in FASTA_GLOBS:
                found.extend(glob.glob(os.path.join(p, g)))
            files.extend(sorted(set(found)))
        elif os.path.exists(p):
            files.append(p)
        else:
            raise SystemExit("ERROR: input not found: %s" % p)
    return files


def _init(method):
    global _METHOD
    _METHOD = method


def _work(seq):
    k = curlib.sequence_keys(seq, _METHOD)
    a, c, g, t, other = curlib.base_counts(seq)
    k.update({"n_A": a, "n_C": c, "n_G": g, "n_T": t, "n_other": other,
              "n_non_iupac": curlib.count_non_iupac(seq)})
    return k


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plsdb-fasta", nargs="+", required=True, help="FASTA file(s) or directory(ies) of the PLSDB set")
    ap.add_argument("--ncbi-fasta", nargs="+", required=True, help="FASTA file(s) or directory(ies) of the NCBI set")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--method", choices=curlib.CANON_METHODS, default="minhash",
                    help="minhash = numpy-vectorised (default); booth = pure Python, ~10x slower")
    ap.add_argument("--batch-bases", type=int, default=64000000,
                    help="bases handed to the worker pool at a time (bounds memory)")
    ap.add_argument("--force", action="store_true", help="rebuild even if the store is up to date")
    args = ap.parse_args()

    if args.method == "minhash" and curlib.np is None:
        log("WARNING: numpy not available - falling back to --method booth (slow)")
        args.method = "booth"

    inputs = [("plsdb", f) for f in expand_inputs(args.plsdb_fasta)] + \
             [("ncbi", f) for f in expand_inputs(args.ncbi_fasta)]
    if not inputs:
        raise SystemExit("ERROR: no FASTA input files")
    signature = {"method": args.method, "pipeline": curlib.PIPELINE_VERSION, "kmer": curlib.KMER,
                 "inputs": [[lab, os.path.abspath(f), os.path.getsize(f), int(os.path.getmtime(f))]
                            for lab, f in inputs]}
    curlib.ensure_dir(args.out_dir)
    ok_path = os.path.join(args.out_dir, "store.ok")
    fa_path = os.path.join(args.out_dir, "sequences.fa")
    idx_path = os.path.join(args.out_dir, "index.tsv")
    if not args.force and os.path.exists(ok_path) and os.path.exists(fa_path) and os.path.exists(idx_path):
        try:
            with open(ok_path) as fh:
                old = json.load(fh)
            if old.get("signature") == signature:
                log("store is up to date (%d sequences) - nothing to do; use --force to rebuild"
                    % old.get("n_sequences", -1))
                return
        except ValueError:
            pass
    if os.path.exists(ok_path):
        os.remove(ok_path)

    log("%d input files (%d PLSDB, %d NCBI); method %s; %d thread(s)"
        % (len(inputs), sum(1 for l, _ in inputs if l == "plsdb"),
           sum(1 for l, _ in inputs if l == "ncbi"), args.method, args.threads))
    pool = None
    if args.threads > 1:
        pool = multiprocessing.Pool(args.threads, initializer=_init, initargs=(args.method,))
    else:
        _init(args.method)

    rows = []                 # index rows in store order
    by_acc = {}               # accession -> row
    warnings = []
    t0 = time.time()
    total_bp = 0
    t_hash = 0.0
    offset = 0
    with open(fa_path + ".part", "wb") as store:
        batch, batch_rows, batch_bp = [], [], 0

        def flush():
            nonlocal batch, batch_rows, batch_bp, t_hash
            if not batch:
                return
            th = time.time()
            res = pool.map(_work, batch, chunksize=max(1, len(batch) // (args.threads * 8))) \
                if pool else [_work(s) for s in batch]
            t_hash += time.time() - th
            for row, k in zip(batch_rows, res):
                row.update(k)
            batch, batch_rows, batch_bp = [], [], 0

        for label, path in inputs:
            n_file = 0
            for acc, title, seq in curlib.iter_fasta(path):
                n_file += 1
                if not acc:
                    warnings.append(("", label, path, "record without identifier skipped"))
                    continue
                if not seq:
                    warnings.append((acc, label, path, "empty sequence skipped"))
                    continue
                md5 = hashlib.md5(seq).hexdigest()
                prev = by_acc.get(acc)
                if prev is not None:
                    if prev["seq_md5"] == md5:
                        if label == "plsdb":
                            prev["in_plsdb"] = 1
                        else:
                            prev["in_ncbi"] = 1
                        prev["source_label"] = curlib.set_label(prev["in_plsdb"], prev["in_ncbi"])
                        if label not in prev["_labels"]:
                            prev["_labels"].add(label)
                        else:
                            warnings.append((acc, label, path, "accession repeated with identical sequence"))
                    else:
                        warnings.append((acc, label, path,
                                         "accession repeated with a DIFFERENT sequence - first one kept"))
                    continue
                header = (">%s\n" % acc).encode("ascii", "replace")
                store.write(header)
                seq_offset = offset + len(header)
                store.write(seq)
                store.write(b"\n")
                offset = seq_offset + len(seq) + 1
                row = {"accession": acc, "in_plsdb": int(label == "plsdb"), "in_ncbi": int(label == "ncbi"),
                       "source_label": label, "length": len(seq), "seq_offset": seq_offset,
                       "seq_md5": md5, "fasta_title": title, "_labels": set([label])}
                by_acc[acc] = row
                rows.append(row)
                batch.append(seq)
                batch_rows.append(row)
                batch_bp += len(seq)
                total_bp += len(seq)
                if batch_bp >= args.batch_bases or len(batch) >= 5000:
                    flush()
                    dt = time.time() - t0
                    log("  %d sequences, %.2f Gbp, %.1f Mbp/s overall (hashing %.1f Mbp/s wall)"
                        % (len(rows), total_bp / 1e9, total_bp / 1e6 / dt, total_bp / 1e6 / max(t_hash, 1e-6)))
            flush()
            log("  %s: %d records (%s)" % (os.path.basename(path), n_file, label))
        store.flush()
        os.fsync(store.fileno())
    if pool:
        pool.close()
        pool.join()

    for r in rows:
        r["source_label"] = curlib.set_label(r["in_plsdb"], r["in_ncbi"])
    curlib.write_tsv(idx_path + ".tmp", rows, curlib.INDEX_COLUMNS)
    os.replace(fa_path + ".part", fa_path)
    os.replace(idx_path + ".tmp", idx_path)
    curlib.write_tsv(os.path.join(args.out_dir, "store_warnings.tsv"),
                     [{"accession": a, "set": l, "file": f, "warning": w} for a, l, f, w in warnings],
                     ["accession", "set", "file", "warning"])
    dt = time.time() - t0
    stats = {"signature": signature, "n_sequences": len(rows), "total_bases": total_bp,
             "seconds": round(dt, 1), "hash_seconds_wall": round(t_hash, 1), "threads": args.threads,
             "mbp_per_s_overall": round(total_bp / 1e6 / max(dt, 1e-6), 2),
             "mbp_per_s_hashing_wall": round(total_bp / 1e6 / max(t_hash, 1e-6), 2),
             "n_plsdb": sum(1 for r in rows if r["in_plsdb"]), "n_ncbi": sum(1 for r in rows if r["in_ncbi"]),
             "n_both": sum(1 for r in rows if r["in_plsdb"] and r["in_ncbi"]),
             "n_warnings": len(warnings),
             "canon_methods": dict((m, sum(1 for r in rows if r.get("canon_method") == m))
                                   for m in set(r.get("canon_method") for r in rows))}
    curlib.atomic_write_text(ok_path, json.dumps(stats, indent=1) + "\n")
    log("store: %d sequences, %.3f Gbp, %.0fs (%.1f Mbp/s overall; hashing alone %.1f Mbp/s wall with %d thread(s)); "
        "%d warnings" % (len(rows), total_bp / 1e9, dt, stats["mbp_per_s_overall"],
                         stats["mbp_per_s_hashing_wall"], args.threads, len(warnings)))


if __name__ == "__main__":
    main()
