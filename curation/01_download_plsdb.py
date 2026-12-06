#!/usr/bin/env python3
"""
Step 01 - download the PLSDB 2025 release (version 2024_05_31_v2) from Figshare.

Figshare record: https://doi.org/10.6084/m9.figshare.27252609.v2
Files fetched:
    sequences.fasta.bz2   all PLSDB plasmid sequences (~2.06 GB, bzip2 FASTA)
    nuccore.csv           PLSDB record table (17 MB): gives the accession list,
                          PLSDB's declared INSDC twin of every RefSeq record
                          (NUCCORE_DuplicatedEntry) and PLSDB's STATUS column
    nucc_identical.csv    records PLSDB flagged as identical to another (0.8 MB)

The file list (id, size, MD5) is read from the public Figshare API; the values
recorded on 2026-12-06 are kept below as a fallback and as a cross-check.
Downloads resume with HTTP Range requests and are verified by size and MD5.

Usage:
    python3 01_download_plsdb.py --out-dir WORK/01_plsdb                # everything
    python3 01_download_plsdb.py --out-dir WORK/01_plsdb --check-only   # no download
    python3 01_download_plsdb.py --out-dir WORK/01_plsdb --skip-fasta   # small files only

Network: api.figshare.com, ndownloader.figshare.com and the storage host
Figshare redirects to.  Needs a node with outbound HTTPS.
"""

import argparse
import csv
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import log  # noqa: E402

ARTICLE_ID = 27252609
ARTICLE_VERSION = 2
API_URL = "https://api.figshare.com/v2/articles/%d/versions/%d" % (ARTICLE_ID, ARTICLE_VERSION)

# name -> (figshare file id, size in bytes, md5) as listed by the Figshare API on 2026-12-06
KNOWN_FILES = {
    "sequences.fasta.bz2": (49859772, 2055633972, "11e4e64f972e61f3183fd0af26163f2a"),
    "nuccore.csv": (49859742, 16972243, "b38597fbcf9c00ec76f40c55c2211ba7"),
    "nucc_identical.csv": (49859718, 793612, "a942e1a3020a7d32fb52548b1f3708a7"),
}
UA = "curation-pipeline/%s (python-urllib)" % curlib.PIPELINE_VERSION


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k):
        return None


def figshare_file_table():
    """Return name -> (url, size, md5) from the Figshare API (fallback: KNOWN_FILES)."""
    table = {}
    try:
        req = urllib.request.Request(API_URL, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=60) as resp:
            meta = json.loads(resp.read().decode("utf-8"))
        for f in meta.get("files", []):
            table[f["name"]] = (f["download_url"], int(f["size"]), f.get("computed_md5") or f.get("supplied_md5") or "")
        log("Figshare API: '%s' (doi %s), %d files" % (meta.get("title"), meta.get("doi"), len(table)))
    except Exception as e:
        log("WARNING: Figshare API not reachable (%s); using the recorded file ids" % e)
    for name, (fid, size, md5) in KNOWN_FILES.items():
        if name not in table:
            table[name] = ("https://ndownloader.figshare.com/files/%d" % fid, size, md5)
        else:
            url, s, m = table[name]
            if s != size or (m and m != md5):
                log("NOTE: %s on Figshare (size %d, md5 %s) differs from the values recorded in this "
                    "script (size %d, md5 %s) - the release may have been updated" % (name, s, m, size, md5))
    return table


def probe(url):
    """
    Check that a download URL exists without downloading it.
    1. HEAD on the Figshare URL, redirects not followed (expects 302 + filename);
    2. GET of a single byte (Range: bytes=0-0) through the redirect, which
       reveals the total size in Content-Range.  (A plain HEAD on the redirect
       target is refused because the storage URL is pre-signed for GET only.)
    """
    out = {"url": url, "head_status": None, "filename": "", "size": None}
    opener = urllib.request.build_opener(_NoRedirect)
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": UA})
    try:
        resp = opener.open(req, timeout=60)
        out["head_status"] = resp.status
        headers = resp.headers
    except urllib.error.HTTPError as e:
        out["head_status"] = e.code
        headers = e.headers
    cd = headers.get("Content-Disposition") or ""
    if "filename=" in cd:
        out["filename"] = cd.split("filename=", 1)[1].strip().strip('"')
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Range": "bytes=0-0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        cr = resp.headers.get("Content-Range") or ""
        resp.read()
        if "/" in cr:
            out["size"] = int(cr.rsplit("/", 1)[1])
        out["range_status"] = resp.status
    return out


def md5_of(path, chunk=4 << 20):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def download(url, dest, size, md5, max_retries=10, chunk=1 << 20):
    """Resumable download to ``dest`` (via dest + '.part'), verified by size and MD5."""
    ok_marker = dest + ".ok"
    if os.path.exists(dest) and os.path.exists(ok_marker):
        log("  %s already complete - skipping" % os.path.basename(dest))
        return
    part = dest + ".part"
    t0 = time.time()
    got_this_run = 0
    for attempt in range(max_retries + 1):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if size and have == size:
            break
        if size and have > size:
            log("  partial file larger than expected - restarting")
            os.remove(part)
            have = 0
        headers = {"User-Agent": UA}
        if have:
            headers["Range"] = "bytes=%d-" % have
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=120) as resp:
                mode = "ab"
                if have and resp.status != 206:
                    log("  server ignored the Range request - restarting from zero")
                    mode, have = "wb", 0
                last = time.time()
                with open(part, mode) as fh:
                    while True:
                        buf = resp.read(chunk)
                        if not buf:
                            break
                        fh.write(buf)
                        got_this_run += len(buf)
                        if time.time() - last > 30:
                            last = time.time()
                            done = have + got_this_run
                            log("  %s: %.1f%% (%.1f MB/s)" % (
                                os.path.basename(dest), 100.0 * done / size if size else 0,
                                got_this_run / 1e6 / max(1e-6, time.time() - t0)))
        except Exception as e:
            wait = min(120, 5 * (attempt + 1))
            log("  download interrupted (%s: %s); retry %d/%d in %ds"
                % (type(e).__name__, e, attempt + 1, max_retries, wait))
            time.sleep(wait)
            continue
        have = os.path.getsize(part)
        if not size or have == size:
            break
    have = os.path.getsize(part) if os.path.exists(part) else 0
    if size and have != size:
        raise SystemExit("ERROR: %s incomplete (%d of %d bytes); re-run to resume" % (dest, have, size))
    if md5:
        got = md5_of(part)
        if got != md5:
            raise SystemExit("ERROR: MD5 mismatch for %s (got %s, expected %s); delete %s and re-run"
                             % (dest, got, md5, part))
    os.replace(part, dest)
    curlib.atomic_write_text(ok_marker, "size=%d\nmd5=%s\nurl=%s\n" % (have, md5, url))
    dt = time.time() - t0
    log("  %s: %d bytes, md5 ok, %.0fs (%.1f MB/s this run)"
        % (os.path.basename(dest), have, dt, got_this_run / 1e6 / max(1e-6, dt)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--check-only", action="store_true",
                    help="verify that the files exist on Figshare (HEAD + 1-byte range) and exit")
    ap.add_argument("--skip-fasta", action="store_true", help="download only the small CSV files")
    args = ap.parse_args()
    curlib.ensure_dir(args.out_dir)

    table = figshare_file_table()
    wanted = ["nuccore.csv", "nucc_identical.csv"] + ([] if args.skip_fasta else ["sequences.fasta.bz2"])

    if args.check_only:
        rows = []
        for name in ["sequences.fasta.bz2", "nuccore.csv", "nucc_identical.csv"]:
            url, size, md5 = table[name]
            p = probe(url)
            ok = (p["head_status"] in (200, 302)) and (p["size"] == size)
            rows.append("%s\t%s\tHEAD=%s\tfilename=%s\tsize=%s\texpected=%s\tmd5=%s\t%s"
                        % (name, url, p["head_status"], p["filename"], p["size"], size, md5,
                           "OK" if ok else "MISMATCH"))
            log(rows[-1].replace("\t", "  "))
        curlib.atomic_write_text(os.path.join(args.out_dir, "figshare_check.tsv"), "\n".join(rows) + "\n")
        return

    for name in wanted:
        url, size, md5 = table[name]
        log("downloading %s (%.1f MB) from %s" % (name, size / 1e6, url))
        download(url, os.path.join(args.out_dir, name), size, md5)

    # accession list of the PLSDB set
    nuccore = os.path.join(args.out_dir, "nuccore.csv")
    accs = []
    with open(nuccore, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            accs.append(r["NUCCORE_ACC"])
    curlib.atomic_write_text(os.path.join(args.out_dir, "plsdb_accessions.txt"), "\n".join(accs) + "\n")
    log("plsdb_accessions.txt: %d accessions" % len(accs))


if __name__ == "__main__":
    main()
