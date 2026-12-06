#!/usr/bin/env python3
"""
Step 02 - light NCBI metadata for every accession (PLSDB set and NCBI set).

Two cheap E-utilities calls per batch of accessions (no sequence download):

  esummary (version 2.0, JSON)
      title, length, TOPOLOGY, completeness, source db, genome tag
      ('plasmid'), biomol, record STATUS (live / replaced / suppressed ...),
      'replacedby', BioSample, taxid, and - for RefSeq records - 'assemblyacc',
      the INSDC record the RefSeq record was made from (this is what resolves
      NC_ accessions to their INSDC twin).

  efetch rettype=gb with seq_start=1&seq_stop=1
      the GenBank flat-file *header* only (about 4 kB per record instead of
      roughly 2.5x the sequence length): taxonomic lineage, DBLINK, the
      "REFSEQ INFORMATION: ... identical to X" comment and the structured
      comment ##Genome-Assembly-Data## with "Sequencing Technology",
      "Assembly Method" and "Genome Coverage".
      NB: with a 1-bp range the LOCUS line reports length 1 and 'linear', so
      length and topology are always taken from esummary, never from here.

Restartable: rows are appended to metadata.tsv batch by batch; accessions
already present are skipped on the next run.

Environment (both optional): NCBI_API_KEY (10 requests/s instead of 3),
NCBI_EMAIL (sent as the 'email' E-utilities parameter).  Nothing personal is
stored in this script.

Usage:
    python3 02_fetch_ncbi_metadata.py --accessions plsdb_accessions.txt ncbi_accessions.txt \
        --out WORK/02_metadata/metadata.tsv
"""

import argparse
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import log  # noqa: E402

ESUMMARY_FIELDS = ["uid", "title", "slen", "topology", "completeness", "sourcedb", "genome",
                   "biomol", "moltype", "tech", "assemblyacc", "status", "replacedby",
                   "comment", "createdate", "updatedate", "taxid", "organism", "strain",
                   "biosample", "subtype", "subname"]
META_COLUMNS = (["accession", "meta_status"] +
                [("ncbi_comment" if f == "comment" else f) for f in ESUMMARY_FIELDS] +
                curlib.GB_COLUMNS)


def esummary(client, accs):
    """Return dict accession.version -> esummary record for the given accessions."""
    out = {}
    body = client.call("esummary.fcgi", {"db": "nuccore", "id": ",".join(accs),
                                         "retmode": "json", "version": "2.0"})
    try:
        data = json.loads(body.decode("utf-8", "replace"))
    except ValueError:
        raise curlib.EutilsError("esummary returned non-JSON (%r...)" % body[:80])
    res = data.get("result") or {}
    for uid in res.get("uids", []):
        r = res.get(uid) or {}
        if r.get("error"):
            continue
        av = r.get("accessionversion") or ""
        if av:
            out[av] = r
    return out


def gb_headers(client, accs):
    """Return dict accession.version -> parsed GenBank header."""
    body = client.call("efetch.fcgi", {"db": "nuccore", "id": ",".join(accs), "rettype": "gb",
                                       "retmode": "text", "seq_start": "1", "seq_stop": "1"})
    out = {}
    for rec in curlib.split_genbank_records(body.decode("utf-8", "replace")):
        d = curlib.parse_genbank_header(rec)
        if d.get("accession"):
            out[d["accession"]] = d
    return out


TRANSPORT_FAILURES = set()     # accessions whose request failed after all retries (network / server)


def fetch_with_split(fn, client, accs, what, depth=0):
    """
    Call fn(client, accs); if the request is rejected or some accessions are
    missing from the answer, retry the missing ones in halves down to single
    accessions.  Returns (results dict, set of accessions that could not be
    fetched).
    """
    try:
        got = fn(client, accs)
    except curlib.EutilsError as e:
        if len(accs) == 1:
            log("  %s: %s not retrievable (%s)" % (what, accs[0], e))
            if "failed after" in str(e):          # retries exhausted: a transport problem, not an answer
                TRANSPORT_FAILURES.add(accs[0])
            return {}, set(accs)
        got = {}
        log("  %s: batch of %d rejected (%s) - splitting" % (what, len(accs), e))
    missing = [a for a in accs if a not in got]
    if not missing:
        return got, set()
    if len(accs) == 1:
        return got, set(missing)
    if len(missing) == len(accs) and depth == 0 and not got:
        pass  # whole batch failed: fall through to splitting
    failed = set()
    if len(missing) == 1:
        g, f = fetch_with_split(fn, client, missing, what, depth + 1)
        got.update(g)
        failed |= f
    else:
        mid = len(missing) // 2
        for part in (missing[:mid], missing[mid:]):
            g, f = fetch_with_split(fn, client, part, what, depth + 1)
            got.update(g)
            failed |= f
    return got, failed


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--accessions", nargs="+", required=True, help="one or more accession list files")
    ap.add_argument("--out", required=True, help="metadata.tsv (appended to on restart)")
    ap.add_argument("--batch-size", type=int, default=200)
    ap.add_argument("--max-rps", type=float, default=None,
                    help="cap requests/second (default 3 without NCBI_API_KEY, 10 with)")
    ap.add_argument("--limit", type=int, default=0, help="stop after this many accessions (testing)")
    ap.add_argument("--retry-failed", action="store_true",
                    help="re-query accessions recorded earlier as not_found / gb_missing")
    args = ap.parse_args()

    wanted, seen = [], set()
    for path in args.accessions:
        for a in curlib.read_accession_list(path):
            if a not in seen:
                seen.add(a)
                wanted.append(a)
    out = curlib.AppendTSV(args.out, META_COLUMNS)
    done = {}
    for r in out.existing:
        done[r["accession"]] = r["meta_status"]
    if args.retry_failed:
        bad = set(a for a, s in done.items() if s != "ok")
        if bad:
            # rewrite the file without the failed rows, then continue appending
            keep = [r for r in out.existing if r["accession"] not in bad]
            out.close()
            curlib.write_tsv(args.out, keep, META_COLUMNS)
            out = curlib.AppendTSV(args.out, META_COLUMNS)
            done = dict((r["accession"], r["meta_status"]) for r in out.existing)
    todo = [a for a in wanted if a not in done]
    if args.limit:
        todo = todo[:args.limit]
    log("accessions: %d requested, %d already in %s, %d to fetch"
        % (len(wanted), len(wanted) - len([a for a in wanted if a not in done]), args.out, len(todo)))
    client = curlib.Eutils.from_env(max_rps=args.max_rps)
    log("E-utilities: %s API key, min interval %.2fs%s"
        % ("with" if client.api_key else "no", client.min_interval,
           ", email parameter set" if client.email else ""))

    t0 = time.time()
    n_ok = n_bad = 0
    for i in range(0, len(todo), args.batch_size):
        batch = todo[i:i + args.batch_size]
        summ, f1 = fetch_with_split(esummary, client, batch, "esummary")
        have = [a for a in batch if a in summ]
        gbs, f2 = fetch_with_split(gb_headers, client, have, "efetch gb") if have else ({}, set())
        for a in batch:
            row = dict((c, "") for c in META_COLUMNS)
            row["accession"] = a
            s = summ.get(a)
            if s is None:
                # 'not_found': NCBI answered and does not know the accession;
                # 'fetch_failed': no answer after all retries (re-run with --retry-failed)
                row["meta_status"] = "fetch_failed" if a in TRANSPORT_FAILURES else "not_found"
                n_bad += 1
                out.write(row)
                continue
            for f in ESUMMARY_FIELDS:
                v = s.get(f, "")
                row["ncbi_comment" if f == "comment" else f] = "" if v is None else v
            if not row["status"]:
                row["status"] = "live"      # esummary omits the field for live records
            g = gbs.get(a)
            if g is None:
                row["meta_status"] = "gb_missing"
                n_bad += 1
            else:
                row["meta_status"] = "ok"
                n_ok += 1
                for c in curlib.GB_COLUMNS:
                    row[c] = g.get(c, "")
            out.write(row)
        out.flush()
        n = i + len(batch)
        dt = time.time() - t0
        if (i // args.batch_size) % 10 == 0 or n == len(todo):
            log("  %d/%d accessions (%.0f/s), %d requests, %.1f MB on the wire"
                % (n, len(todo), n / max(dt, 1e-6), client.n_requests, client.bytes_wire / 1e6))
    out.close()
    dt = time.time() - t0
    log("done: %d ok, %d incomplete/not found, %.0fs, %d requests, %.2f MB transferred (%.2f MB decoded)"
        % (n_ok, n_bad, dt, client.n_requests, client.bytes_wire / 1e6, client.bytes_text / 1e6))
    stats = os.path.join(os.path.dirname(os.path.abspath(args.out)), "metadata_fetch_stats.tsv")
    new = not os.path.exists(stats)
    with open(stats, "a") as fh:
        if new:
            fh.write("finished\taccessions\tok\tfailed\tseconds\trequests\tbytes_wire\tbytes_decoded\tapi_key\n")
        fh.write("%s\t%d\t%d\t%d\t%.1f\t%d\t%d\t%d\t%s\n" % (
            time.strftime("%Y-%m-%dT%H:%M:%S"), len(todo), n_ok, n_bad, dt, client.n_requests,
            client.bytes_wire, client.bytes_text, "yes" if client.api_key else "no"))


if __name__ == "__main__":
    main()
