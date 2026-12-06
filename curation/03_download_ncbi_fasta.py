#!/usr/bin/env python3
"""
Step 03 - download nucleotide FASTA for a list of accessions from NCBI.

Uses E-utilities efetch (db=nuccore, rettype=fasta) with POST, in batches,
with gzip transfer encoding (about 3.3x fewer bytes on the wire).

* Rate limit: at most 3 requests/s without an API key, 10/s with
  NCBI_API_KEY (read from the environment).  NCBI_EMAIL is optional and, if
  set, is sent as the 'email' parameter.  Large jobs should preferably run on
  weekends or between 21:00 and 05:00 US Eastern time (NCBI usage policy).
* Retries: exponential backoff on 429/5xx/network errors; a batch that is
  rejected or returns fewer records than asked is split in halves down to
  single accessions, so one bad accession never blocks the others.
* Validation: every returned record must be one of the requested
  accession.version strings, contain only IUPAC nucleotide letters and - when
  --metadata from step 02 is given - have exactly the length NCBI reports.
* Resume: finished batches are files batch_<shard>_<n>.fa.gz plus rows in
  manifest.tsv.  On restart, accessions with status 'ok' in the manifest are
  skipped; rows that point to a missing batch file are dropped and re-fetched;
  stray *.part files are deleted.  Accessions recorded as failed are only
  retried with --retry-failed.

Usage:
    python3 03_download_ncbi_fasta.py --accessions ncbi_accessions.txt \
        --out-dir WORK/03_ncbi_fasta [--metadata WORK/02_metadata/metadata.tsv] \
        [--batch-size 100] [--shard 0/1]
"""

import argparse
import glob
import gzip
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import log  # noqa: E402

MANIFEST_COLUMNS = ["accession", "status", "length", "batch_file", "note", "title"]


def parse_fasta_text(body):
    """Parse an efetch FASTA response -> list of (id, title, seq)."""
    recs = []
    cur_id, cur_title, chunks = None, "", []
    for line in body.split(b"\n"):
        line = line.strip()
        if not line:
            continue
        if line.startswith(b">"):
            if cur_id is not None:
                recs.append((cur_id, cur_title, b"".join(chunks).upper()))
            head = line[1:].decode("utf-8", "replace").split(None, 1)
            cur_id = head[0] if head else ""
            cur_title = head[1] if len(head) > 1 else ""
            chunks = []
        else:
            if cur_id is None:
                raise curlib.EutilsError("efetch returned non-FASTA text: %r" % line[:120])
            chunks.append(line)
    if cur_id is not None:
        recs.append((cur_id, cur_title, b"".join(chunks).upper()))
    return recs


def efetch_fasta(client, accs):
    body = client.call("efetch.fcgi", {"db": "nuccore", "id": ",".join(accs),
                                       "rettype": "fasta", "retmode": "text"})
    return parse_fasta_text(body)


def fetch_batch(client, accs, expected_len, depth=0):
    """
    Fetch a batch; returns (good dict acc -> (title, seq), failed dict acc -> reason).
    Splits recursively when the batch is rejected or records are missing/invalid.
    """
    good, failed = {}, {}
    try:
        recs = efetch_fasta(client, accs)
    except curlib.EutilsError as e:
        if len(accs) == 1:
            return {}, {accs[0]: "efetch_error: %s" % str(e)[:150]}
        recs = []
        log("  batch of %d rejected (%s) - splitting" % (len(accs), str(e)[:120]))
    wanted = set(accs)
    for rid, title, seq in recs:
        if rid not in wanted:
            continue                      # never accept something we did not ask for
        if rid in good:
            continue
        bad = curlib.count_non_iupac(seq)
        if bad or not seq:
            failed[rid] = "invalid_sequence (%d non-IUPAC characters, length %d)" % (bad, len(seq))
            continue
        exp = expected_len.get(rid)
        if exp and exp != len(seq):
            failed[rid] = "length_mismatch (got %d, NCBI says %d)" % (len(seq), exp)
            continue
        good[rid] = (title, seq)
    missing = [a for a in accs if a not in good]
    if not missing:
        return good, {}
    if len(accs) == 1:
        a = accs[0]
        return good, {a: failed.get(a, "not_returned")}
    # retry the ones we did not get, in halves (single accessions at the end)
    retry_failed = {}
    if len(missing) == 1:
        parts = [missing]
    else:
        mid = len(missing) // 2
        parts = [missing[:mid], missing[mid:]]
    for part in parts:
        g, f = fetch_batch(client, part, expected_len, depth + 1)
        good.update(g)
        retry_failed.update(f)
    return good, retry_failed


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--accessions", nargs="+", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--metadata", default="", help="metadata.tsv from step 02 (length validation; "
                    "accessions NCBI does not know are skipped)")
    ap.add_argument("--batch-size", type=int, default=100)
    ap.add_argument("--max-batch-bp", type=int, default=40000000,
                    help="close a batch early when the expected total length exceeds this (needs --metadata)")
    ap.add_argument("--shard", default="0/1", help="i/n: process every n-th accession starting at i "
                    "(run several shards in parallel only with an API key and --max-rps)")
    ap.add_argument("--max-rps", type=float, default=None)
    ap.add_argument("--no-compress", action="store_true", help="write plain .fa instead of .fa.gz")
    ap.add_argument("--retry-failed", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    shard_i, shard_n = [int(x) for x in args.shard.split("/")]
    curlib.ensure_dir(args.out_dir)
    # leftovers of an interrupted run of THIS shard (other shards may be running in the same directory)
    for stray in glob.glob(os.path.join(args.out_dir, "batch_%02d_*.part" % shard_i)):
        os.remove(stray)

    wanted, seen = [], set()
    for path in args.accessions:
        for a in curlib.read_accession_list(path):
            if a not in seen:
                seen.add(a)
                wanted.append(a)
    wanted = [a for k, a in enumerate(wanted) if k % shard_n == shard_i]

    expected_len, unknown = {}, set()
    if args.metadata and os.path.exists(args.metadata):
        for r in curlib.iter_tsv(args.metadata):
            if r["meta_status"] == "not_found":
                unknown.add(r["accession"])
            elif r.get("slen", "").isdigit():
                expected_len[r["accession"]] = int(r["slen"])
        log("metadata: expected length for %d accessions; %d unknown to NCBI" % (len(expected_len), len(unknown)))

    manifest_path = os.path.join(args.out_dir, "manifest.tsv" if shard_n == 1
                                 else "manifest.shard%d.tsv" % shard_i)
    man = curlib.AppendTSV(manifest_path, MANIFEST_COLUMNS)
    rows = man.existing
    # drop rows whose batch file vanished, and (optionally) failed rows
    keep = []
    for r in rows:
        if r["status"] == "ok" and not os.path.exists(os.path.join(args.out_dir, r["batch_file"])):
            continue
        if r["status"] != "ok" and args.retry_failed:
            continue
        keep.append(r)
    if len(keep) != len(rows):
        log("manifest: dropping %d stale rows" % (len(rows) - len(keep)))
        man.close()
        curlib.write_tsv(manifest_path, keep, MANIFEST_COLUMNS)
        man = curlib.AppendTSV(manifest_path, MANIFEST_COLUMNS)
    done = set(r["accession"] for r in man.existing)
    used_files = set(r["batch_file"] for r in man.existing if r["batch_file"])
    # batch files not referenced by the manifest are leftovers of an interrupted run
    ext = ".fa" if args.no_compress else ".fa.gz"
    for f in glob.glob(os.path.join(args.out_dir, "batch_%02d_*.fa*" % shard_i)):
        if os.path.basename(f) not in used_files:
            log("removing unreferenced batch file %s" % os.path.basename(f))
            os.remove(f)
    next_no = 1
    for f in used_files:
        try:
            next_no = max(next_no, int(f.split("_")[2].split(".")[0]) + 1)
        except (IndexError, ValueError):
            pass

    todo = [a for a in wanted if a not in done]
    skipped_unknown = [a for a in todo if a in unknown]
    for a in skipped_unknown:
        man.write({"accession": a, "status": "failed", "length": "", "batch_file": "",
                   "note": "not_found_in_ncbi (step 02)", "title": ""})
    man.flush()
    todo = [a for a in todo if a not in unknown]
    if args.limit:
        todo = todo[:args.limit]
    log("shard %d/%d: %d accessions, %d already done, %d to download"
        % (shard_i, shard_n, len(wanted), len(wanted) - len(todo) - len(skipped_unknown), len(todo)))

    client = curlib.Eutils.from_env(max_rps=args.max_rps)
    log("E-utilities: %s API key, min interval %.2fs" % ("with" if client.api_key else "no", client.min_interval))

    # build batches (by count and, when lengths are known, by expected size)
    batches, cur, cur_bp = [], [], 0
    for a in todo:
        l = expected_len.get(a, 0)
        if cur and (len(cur) >= args.batch_size or (l and cur_bp + l > args.max_batch_bp)):
            batches.append(cur)
            cur, cur_bp = [], 0
        cur.append(a)
        cur_bp += l
    if cur:
        batches.append(cur)

    t0 = time.time()
    n_ok = n_fail = 0
    total_bp = 0
    for bi, batch in enumerate(batches):
        good, failed = fetch_batch(client, batch, expected_len)
        fname = ""
        if good:
            fname = "batch_%02d_%06d%s" % (shard_i, next_no, ext)
            next_no += 1
            path = os.path.join(args.out_dir, fname)
            tmp = path + ".part"
            with open(tmp, "wb") as raw:
                fh = raw if args.no_compress else gzip.GzipFile(
                    filename="", fileobj=raw, mode="wb", compresslevel=1, mtime=0)
                for a in batch:
                    if a in good:
                        title, seq = good[a]
                        fh.write((">%s %s\n" % (a, title)).encode("utf-8"))
                        fh.write(seq)
                        fh.write(b"\n")
                if fh is not raw:
                    fh.close()
                raw.flush()
                os.fsync(raw.fileno())
        # manifest first, then rename: a row never points to a half-written file
        for a in batch:
            if a in good:
                title, seq = good[a]
                man.write({"accession": a, "status": "ok", "length": len(seq),
                           "batch_file": fname, "note": "", "title": title})
                n_ok += 1
                total_bp += len(seq)
            else:
                man.write({"accession": a, "status": "failed", "length": "", "batch_file": "",
                           "note": failed.get(a, "not_returned"), "title": ""})
                n_fail += 1
        man.flush()
        if good:
            os.replace(tmp, path)
        dt = time.time() - t0
        if bi % 5 == 0 or bi == len(batches) - 1:
            log("  batch %d/%d: %d ok, %d failed so far; %.1f Mbp in %.0fs = %.2f Mbp/s; %.1f MB on the wire"
                % (bi + 1, len(batches), n_ok, n_fail, total_bp / 1e6, dt,
                   total_bp / 1e6 / max(dt, 1e-6), client.bytes_wire / 1e6))
    man.close()
    dt = time.time() - t0
    log("done: %d sequences (%.1f Mbp), %d failed, %.0fs, %d requests, %.1f MB transferred"
        % (n_ok, total_bp / 1e6, n_fail, dt, client.n_requests, client.bytes_wire / 1e6))
    stats = os.path.join(args.out_dir, "download_stats.tsv")
    new = not os.path.exists(stats)
    with open(stats, "a") as fh:
        if new:
            fh.write("finished\tshard\tsequences\tfailed\tbases\tseconds\trequests\tbytes_wire\tapi_key\n")
        fh.write("%s\t%s\t%d\t%d\t%d\t%.1f\t%d\t%d\t%s\n" % (
            time.strftime("%Y-%m-%dT%H:%M:%S"), args.shard, n_ok, n_fail, total_bp, dt,
            client.n_requests, client.bytes_wire, "yes" if client.api_key else "no"))
    if n_fail:
        log("WARNING: %d accessions failed - see status/note in %s" % (n_fail, manifest_path))


if __name__ == "__main__":
    main()
