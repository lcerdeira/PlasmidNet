#!/usr/bin/env python3
"""
Shared helpers for the PlasmidNet curation pipeline.

Python >= 3.9, standard library only, plus numpy for the fast
rotation/strand-invariant fingerprint (a slow pure-Python fallback exists).

Nothing in this module talks to the network except the ``Eutils`` class, and
that class only ever contacts https://eutils.ncbi.nlm.nih.gov.
"""

import bz2
import csv
import gzip
import hashlib
import io
import json
import os
import random
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

try:  # numpy is optional (needed only for the fast fingerprint)
    import numpy as np
except Exception:  # pragma: no cover
    np = None

PIPELINE_VERSION = "1.0.0"

csv.field_size_limit(1 << 30)


# --------------------------------------------------------------------------
# logging / small file helpers
# --------------------------------------------------------------------------
def log(msg):
    sys.stderr.write("[%s] %s\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg))
    sys.stderr.flush()


def ensure_dir(path):
    if path:
        os.makedirs(path, exist_ok=True)
    return path


def atomic_write_text(path, text):
    """Write a text file atomically (temp file + rename)."""
    ensure_dir(os.path.dirname(os.path.abspath(path)))
    tmp = path + ".part"
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(text)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def read_tsv(path):
    """Read a TSV with a header line into a list of dicts."""
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


def iter_tsv(path):
    with open(path, "r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            yield row


def clean_field(value):
    """Make a value safe for an unquoted TSV cell."""
    if value is None:
        return ""
    s = str(value)
    if "\t" in s or "\n" in s or "\r" in s:
        s = s.replace("\t", " ").replace("\r", " ").replace("\n", " ")
    return s


def write_tsv(path, rows, columns):
    """Atomically write rows (dicts) as TSV."""
    ensure_dir(os.path.dirname(os.path.abspath(path)))
    tmp = path + ".part"
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join(clean_field(r.get(c, "")) for c in columns) + "\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


class AppendTSV(object):
    """
    Append-only TSV used for restartable steps.

    On open, a truncated last line (crash in the middle of a write) is removed,
    so a file is always a whole number of rows.  ``existing`` holds the rows
    that were already present.
    """

    def __init__(self, path, columns):
        self.path = path
        self.columns = list(columns)
        self.existing = []
        ensure_dir(os.path.dirname(os.path.abspath(path)))
        if os.path.exists(path) and os.path.getsize(path) > 0:
            with open(path, "rb") as fh:
                data = fh.read()
            if not data.endswith(b"\n"):
                cut = data.rfind(b"\n") + 1
                log("WARNING: %s ended with a partial line; truncating %d bytes"
                    % (path, len(data) - cut))
                with open(path, "r+b") as fh:
                    fh.truncate(cut)
            with open(path, "r", encoding="utf-8", newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
                if reader.fieldnames and list(reader.fieldnames) != self.columns:
                    raise SystemExit(
                        "ERROR: %s has a different column layout than this version of "
                        "the pipeline expects; move it away or use a fresh work dir."
                        % path)
                self.existing = list(reader)
            self.fh = open(path, "a", encoding="utf-8", newline="")
        else:
            self.fh = open(path, "w", encoding="utf-8", newline="")
            self.fh.write("\t".join(self.columns) + "\n")
            self.flush()

    def write(self, row):
        self.fh.write("\t".join(clean_field(row.get(c, "")) for c in self.columns) + "\n")

    def flush(self):
        self.fh.flush()
        os.fsync(self.fh.fileno())

    def close(self):
        self.flush()
        self.fh.close()


def read_accession_list(path):
    """Read accessions: one per line, or first column of a TSV/CSV. '#' = comment."""
    out, seen = [], set()
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            acc = re.split(r"[\t,; ]", line, 1)[0].strip()
            if acc.lower() in ("accession", "nuccore_acc", "acc"):
                continue
            if acc and acc not in seen:
                seen.add(acc)
                out.append(acc)
    return out


# --------------------------------------------------------------------------
# accessions
# --------------------------------------------------------------------------
_ACC_RE = re.compile(r"^(?:([A-Z]{2})_)?([A-Z0-9]+?)(?:\.(\d+))?$")

# RefSeq accession prefixes (https://www.ncbi.nlm.nih.gov/books/NBK21091/table/
# ch18.T.refseq_accession_numbers_and_mole/).  Anything with "XX_" is RefSeq.
REFSEQ_PREFIXES = ("NC", "NZ", "NG", "NT", "NW", "AC", "NM", "NR", "XM", "XR", "NP", "XP", "WP")


def parse_accession(acc):
    """
    'NZ_CP157109.1' -> ('NZ', 'CP157109', 1)
    'CP157109.1'    -> ('',   'CP157109', 1)
    'NC_024970.2'   -> ('NC', '024970',   2)
    Returns None if the string does not look like an accession.
    """
    m = _ACC_RE.match(acc.strip())
    if not m:
        return None
    return (m.group(1) or "", m.group(2), int(m.group(3)) if m.group(3) else None)


def is_refseq(acc):
    p = parse_accession(acc)
    return bool(p and p[0])


def source_db(acc):
    return "refseq" if is_refseq(acc) else "insdc"


def strip_version(acc):
    return acc.rsplit(".", 1)[0] if re.search(r"\.\d+$", acc) else acc


def acc_version(acc):
    p = parse_accession(acc)
    return p[2] if p and p[2] is not None else 0


def insdc_twin_by_prefix(acc):
    """
    For RefSeq accessions that embed their INSDC source accession
    (NZ_CP157109.1 -> CP157109.1; also NZ_ of WGS contigs) return the INSDC
    accession *with the same version number*; '' otherwise.
    NC_/NG_/NT_/NW_ accessions do not embed their source: use NCBI metadata.
    """
    p = parse_accession(acc)
    if not p or p[0] != "NZ":
        return ""
    return p[1] + ("." + str(p[2]) if p[2] is not None else "")


# --------------------------------------------------------------------------
# sequences
# --------------------------------------------------------------------------
_IUPAC = b"ACGTURYSWKMBDHVN"
_COMP_SRC = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn"
_COMP_DST = b"TGCAAYRSWMKVHDBNTGCAAYRSWMKVHDBN"
COMP_TABLE = bytes.maketrans(_COMP_SRC, _COMP_DST)
_WS_DELETE = b" \t\r\n\x0b\x0c0123456789"


def revcomp(seq):
    """Reverse complement of an upper-case IUPAC nucleotide bytes object."""
    return seq.translate(COMP_TABLE)[::-1]


def count_non_iupac(seq):
    """Number of characters that are not (upper-case) IUPAC nucleotide codes."""
    return len(seq.translate(None, _IUPAC))


def base_counts(seq):
    a = seq.count(b"A")
    c = seq.count(b"C")
    g = seq.count(b"G")
    t = seq.count(b"T")
    return a, c, g, t, len(seq) - a - c - g - t


def open_maybe_compressed(path, mode="rb"):
    """Open a plain, gzip or bzip2 file.  When reading, the format is taken
    from the magic bytes (a renamed or '.part' file is still read correctly)."""
    kind = "gz" if path.endswith(".gz") else ("bz2" if path.endswith(".bz2") else "")
    if "r" in mode and os.path.exists(path):
        with open(path, "rb") as fh:
            magic = fh.read(3)
        kind = "gz" if magic[:2] == b"\x1f\x8b" else ("bz2" if magic == b"BZh" else "")
    if kind == "gz":
        return gzip.open(path, mode)
    if kind == "bz2":
        return bz2.open(path, mode)
    return open(path, mode)


def iter_fasta(path, chunk_size=8 << 20):
    """
    Fast streaming FASTA parser (plain / .gz / .bz2).

    Yields (seq_id, title, sequence_bytes).  seq_id is the first word of the
    header, title the rest.  Sequence is upper-cased with whitespace removed.
    """
    with open_maybe_compressed(path, "rb") as fh:
        buf = b""
        started = False
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            buf += chunk
            if not started:
                i = buf.find(b">")
                if i < 0:
                    if buf.strip():
                        raise ValueError("%s: not FASTA (no '>' found)" % path)
                    buf = b""
                    continue
                if buf[:i].strip():
                    raise ValueError("%s: text before first FASTA header" % path)
                buf = buf[i:]
                started = True
            # emit all complete records (terminated by "\n>")
            pos = 0
            while True:
                nxt = buf.find(b"\n>", pos)
                if nxt < 0:
                    break
                rec = _parse_fasta_record(buf[pos:nxt])
                if rec:
                    yield rec
                pos = nxt + 1
            buf = buf[pos:]
        if started and buf.strip():
            rec = _parse_fasta_record(buf)
            if rec:
                yield rec


def _parse_fasta_record(block):
    nl = block.find(b"\n")
    if nl < 0:
        header, body = block, b""
    else:
        header, body = block[:nl], block[nl + 1:]
    header = header.strip()
    if not header.startswith(b">"):
        return None
    header = header[1:].decode("utf-8", "replace")
    parts = header.split(None, 1)
    seq_id = parts[0] if parts else ""
    title = parts[1] if len(parts) > 1 else ""
    seq = body.translate(None, _WS_DELETE).upper()
    return seq_id, title, seq


def wrap_sequence(seq, width=80):
    if width <= 0:
        return seq + b"\n"
    return b"\n".join(seq[i:i + width] for i in range(0, len(seq), width)) + b"\n"


# --------------------------------------------------------------------------
# rotation- and strand-invariant canonical form of a (circular) sequence
# --------------------------------------------------------------------------
KMER = 21                     # 21 bases x 3 bits = 63 bits per k-mer
TIE_WORK_CAP = 400000000      # max (number of candidate rotations x length)
CANON_METHODS = ("minhash", "booth")


def least_rotation(s):
    """
    Index of the lexicographically smallest rotation of bytes ``s``.
    Classic O(n) two-pointer 'minimal representation' algorithm, pure Python.
    """
    n = len(s)
    if n < 2:
        return 0
    d = s + s
    i, j, k = 0, 1, 0
    while i < n and j < n and k < n:
        a = d[i + k]
        b = d[j + k]
        if a == b:
            k += 1
            continue
        if a > b:
            i += k + 1
        else:
            j += k + 1
        if i == j:
            j += 1
        k = 0
    return i if i < j else j


def _canonical_booth(seq, rc):
    i = least_rotation(seq)
    f = seq[i:] + seq[:i]
    j = least_rotation(rc)
    r = rc[j:] + rc[:j]
    if f <= r:
        return f, "+", i
    return r, "-", j


if np is not None:
    _LUT = np.full(256, 4, dtype=np.uint64)
    for _ch, _code in ((b"A", 0), (b"C", 1), (b"G", 2), (b"T", 3), (b"U", 3)):
        _LUT[_ch[0]] = _code
    _U = np.uint64
    _MIX1 = _U(0x9E3779B97F4A7C15)
    _MIX2 = _U(0xBF58476D1CE4E5B9)


def _circular_kmers(seq):
    """uint64 code of every circular 21-mer of ``seq`` (len(seq) values)."""
    n = len(seq)
    a1 = _LUT[np.frombuffer(seq + seq[:KMER - 1], dtype=np.uint8)]
    a2 = (a1[:-1] << _U(3)) | a1[1:]
    a4 = (a2[:-2] << _U(6)) | a2[2:]
    del a2
    a8 = (a4[:-4] << _U(12)) | a4[4:]
    a16 = (a8[:-8] << _U(24)) | a8[8:]
    del a8
    out = a16[:n] << _U(15)
    del a16
    out |= a4[16:16 + n] << _U(3)
    out |= a1[20:20 + n]
    return out


def _canonical_minhash(seq, rc):
    """
    Canonical form anchored at the circular k-mer with the smallest hash.

    1. hash every circular canonical 21-mer (canonical = min of the k-mer and
       its reverse complement), vectorised with numpy;
    2. the positions holding the smallest hash value are the same physical
       loci for every rotation and for the reverse complement of the molecule;
    3. for each such locus build the rotation that starts there, on both
       strands, and keep the lexicographically smallest string.
    If the smallest hash is so repetitive that step 3 would be expensive, the
    next-smallest hash value is used instead (the choice only depends on the
    multiset of hashes, which is itself rotation/strand invariant); if no
    value qualifies we fall back to Booth-style least rotation.
    """
    n = len(seq)
    kf = _circular_kmers(seq)
    kr = _circular_kmers(rc)
    # reverse-strand k-mer aligned to forward coordinates
    kr = np.roll(kr[::-1], -(KMER - 1))
    h = np.minimum(kf, kr)
    del kf, kr
    h *= _MIX1
    h ^= h >> _U(29)
    h *= _MIX2
    h ^= h >> _U(32)
    m = h.min()
    pos = np.flatnonzero(h == m)
    if pos.size * n > TIE_WORK_CAP:
        vals, counts = np.unique(h, return_counts=True)
        ok = np.flatnonzero(counts.astype(np.int64) * n <= TIE_WORK_CAP)
        if ok.size == 0:
            c, strand, off = _canonical_booth(seq, rc)
            return c, strand, off, -1
        pos = np.flatnonzero(h == vals[ok[0]])
    best = None
    best_strand = "+"
    best_off = 0
    for p in pos.tolist():
        cand = seq[p:] + seq[:p]
        if best is None or cand < best:
            best, best_strand, best_off = cand, "+", p
        q = (n - p - KMER) % n
        cand = rc[q:] + rc[:q]
        if cand < best:
            best, best_strand, best_off = cand, "-", q
    return best, best_strand, best_off, int(pos.size)


def canonical_circular(seq, method="minhash"):
    """
    Return (canonical_bytes, strand, offset, n_anchor_ties, method_used).

    Two sequences are rotations and/or reverse complements of one another
    *iff* their canonical bytes are equal.  ``strand``/``offset`` say how the
    canonical form is obtained: take ``seq`` ('+') or its reverse complement
    ('-') and rotate it left by ``offset``.
    """
    n = len(seq)
    rc = revcomp(seq)
    if method == "minhash" and np is not None and n >= 4 * KMER:
        c, strand, off, ties = _canonical_minhash(seq, rc)
        return c, strand, off, ties, ("minhash" if ties >= 0 else "booth-fallback")
    c, strand, off = _canonical_booth(seq, rc)
    return c, strand, off, 0, "booth"


def sequence_keys(seq, method="minhash"):
    """
    Hash keys of one sequence (upper-case bytes):
      seq_md5   md5 of the sequence exactly as given
      lin_key   strand-invariant key      = sha256(min(seq, revcomp))[:32]
      circ_key  rotation+strand-invariant = sha256(canonical_circular)[:32]
    """
    rc = revcomp(seq)
    canon, strand, off, ties, used = canonical_circular(seq, method)
    return {
        "seq_md5": hashlib.md5(seq).hexdigest(),
        "lin_key": hashlib.sha256(seq if seq <= rc else rc).hexdigest()[:32],
        "circ_key": hashlib.sha256(canon).hexdigest()[:32],
        "canon_strand": strand,
        "canon_offset": off,
        "canon_ties": ties,
        "canon_method": used,
    }


def classify_pair(member, rep):
    """
    Exact relation of ``member`` to ``rep`` (both upper-case bytes).

    Returns (relation, offset) with relation one of
      identical | reverse_complement | rotation | rotation_revcomp | different
    ``offset`` is the 0-based position in ``rep`` where ``member`` (or its
    reverse complement) starts.  Verification is done by searching the member
    in the doubled representative, so it is exact, not hash based.
    """
    if len(member) != len(rep):
        return "different", -1
    if member == rep:
        return "identical", 0
    rc = revcomp(member)
    if rc == rep:
        return "reverse_complement", 0
    doubled = rep + rep[:-1]
    i = doubled.find(member)
    if i >= 0:
        return "rotation", i
    i = doubled.find(rc)
    if i >= 0:
        return "rotation_revcomp", i
    return "different", -1


def is_circular_subsequence(short, long_seq, long_is_circular=True):
    """
    Is ``short`` (or its reverse complement) an exact subsequence of
    ``long_seq``?  When the longer molecule is circular the match may span its
    linearisation point (cf. Schmartz et al. 2022).  Returns (strand, offset)
    or None.
    """
    if len(short) > len(long_seq):
        return None
    hay = long_seq + long_seq[:len(short) - 1] if long_is_circular else long_seq
    i = hay.find(short)
    if i >= 0:
        return "+", i
    i = hay.find(revcomp(short))
    if i >= 0:
        return "-", i
    return None


# --------------------------------------------------------------------------
# sequence store (uncompressed, one sequence per line, random access by offset)
# --------------------------------------------------------------------------
INDEX_COLUMNS = [
    "accession", "in_plsdb", "in_ncbi", "source_label", "length", "seq_offset",
    "seq_md5", "lin_key", "circ_key", "canon_strand", "canon_offset",
    "canon_ties", "canon_method", "n_A", "n_C", "n_G", "n_T", "n_other",
    "n_non_iupac", "fasta_title",
]


class SequenceStore(object):
    """Random access to sequences written by 05_build_sequence_store.py."""

    def __init__(self, store_dir):
        self.fa_path = os.path.join(store_dir, "sequences.fa")
        self.index_path = os.path.join(store_dir, "index.tsv")
        self.index = {}
        self.order = []
        for row in iter_tsv(self.index_path):
            row["length"] = int(row["length"])
            row["seq_offset"] = int(row["seq_offset"])
            self.index[row["accession"]] = row
            self.order.append(row["accession"])
        self._fh = open(self.fa_path, "rb")

    def get(self, accession):
        row = self.index[accession]
        self._fh.seek(row["seq_offset"])
        seq = self._fh.read(row["length"])
        if len(seq) != row["length"]:
            raise IOError("store truncated at %s" % accession)
        return seq

    def close(self):
        self._fh.close()


# --------------------------------------------------------------------------
# which record of a duplicate group is kept
# --------------------------------------------------------------------------
DEFAULT_PRIORITY = "plsdb,refseq,version,accession"
PRIORITY_KEYS = ("plsdb", "refseq", "version", "circular", "has_platform",
                 "oldest", "newest", "accession")


def _date_key(d):
    d = (d or "").replace("-", "/")
    m = re.match(r"^(\d{4})/(\d{1,2})/(\d{1,2})", d)
    if not m:
        return 99999999
    return int(m.group(1)) * 10000 + int(m.group(2)) * 100 + int(m.group(3))


def rank_key(rec, priority=DEFAULT_PRIORITY):
    """
    Sort key: the record with the SMALLEST key is the one that is kept.

    rec needs: accession, in_plsdb (bool); optional: topology, createdate,
    has_platform (bool).
    """
    key = []
    for crit in [c.strip() for c in priority.split(",") if c.strip()]:
        if crit == "plsdb":
            key.append(0 if rec.get("in_plsdb") else 1)
        elif crit == "refseq":
            key.append(0 if is_refseq(rec["accession"]) else 1)
        elif crit == "version":
            key.append(-acc_version(rec["accession"]))
        elif crit == "circular":
            key.append(0 if (rec.get("topology") or "").lower() == "circular" else 1)
        elif crit == "has_platform":
            key.append(0 if rec.get("has_platform") else 1)
        elif crit == "oldest":
            key.append(_date_key(rec.get("createdate")))
        elif crit == "newest":
            key.append(-_date_key(rec.get("createdate")) if rec.get("createdate") else 0)
        elif crit == "accession":
            key.append(rec["accession"])
        else:
            raise SystemExit("ERROR: unknown priority criterion '%s' (allowed: %s)"
                             % (crit, ", ".join(PRIORITY_KEYS)))
    key.append(rec["accession"])   # always deterministic
    return tuple(key)


def truthy(v):
    return str(v).strip().lower() in ("1", "true", "yes", "y", "t")


# --------------------------------------------------------------------------
# NCBI E-utilities client (rate limited, retries, gzip transfer)
# --------------------------------------------------------------------------
class EutilsError(Exception):
    pass


class Eutils(object):
    """
    Minimal E-utilities client.

    * at most 3 requests/second without an API key, 10/second with one
      (https://www.ncbi.nlm.nih.gov/books/NBK25497/); override with max_rps;
    * optional NCBI_API_KEY / NCBI_EMAIL are read from the environment by the
      calling scripts - nothing personal is ever hard-coded;
    * POST for every call, gzip transfer encoding, exponential backoff with
      jitter on 429/5xx/network errors.
    """

    BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

    def __init__(self, api_key=None, email=None, tool=None,
                 max_rps=None, timeout=300, max_retries=6):
        self.api_key = api_key or ""
        self.email = email or ""
        # generic client name by default; nothing identifying the user or project is sent
        self.tool = tool or os.environ.get("NCBI_TOOL", "").strip() or "curation_pipeline"
        limit = 10.0 if self.api_key else 3.0
        if max_rps:
            limit = min(float(max_rps), limit)
        # stay a little below the hard limit
        self.min_interval = 1.0 / limit * 1.1
        self.timeout = timeout
        self.max_retries = max_retries
        self._last = 0.0
        self.n_requests = 0
        self.bytes_wire = 0
        self.bytes_text = 0

    @classmethod
    def from_env(cls, **kw):
        return cls(api_key=os.environ.get("NCBI_API_KEY", "").strip(),
                   email=os.environ.get("NCBI_EMAIL", "").strip(), **kw)

    def _wait(self):
        delta = time.time() - self._last
        if delta < self.min_interval:
            time.sleep(self.min_interval - delta)
        self._last = time.time()

    def call(self, endpoint, params):
        """POST to an E-utility; returns the decoded response body (bytes)."""
        p = dict(params)
        p["tool"] = self.tool
        if self.email:
            p["email"] = self.email
        if self.api_key:
            p["api_key"] = self.api_key
        data = urllib.parse.urlencode(p).encode("ascii")
        url = self.BASE + endpoint
        last_err = None
        for attempt in range(self.max_retries + 1):
            self._wait()
            req = urllib.request.Request(url, data=data, method="POST")
            req.add_header("Accept-Encoding", "gzip")
            req.add_header("User-Agent", "curation-pipeline/%s (python-urllib)" % PIPELINE_VERSION)
            try:
                self.n_requests += 1
                with urllib.request.urlopen(req, timeout=self.timeout) as resp:
                    raw = resp.read()
                    enc = (resp.headers.get("Content-Encoding") or "").lower()
                self.bytes_wire += len(raw)
                body = gzip.decompress(raw) if enc == "gzip" else raw
                self.bytes_text += len(body)
                return body
            except urllib.error.HTTPError as e:
                code = e.code
                try:
                    raw_err = e.read()
                    if raw_err[:2] == b"\x1f\x8b":          # error bodies are gzip-encoded too
                        raw_err = gzip.decompress(raw_err)
                    detail = raw_err[:300].decode("utf-8", "replace")
                    detail = re.sub(r"<[^>]+>", " ", detail)
                    detail = "".join(ch if ch.isprintable() else " " for ch in detail)
                except Exception:
                    detail = ""
                last_err = "HTTP %s %s" % (code, " ".join(detail.split())[:200])
                if code == 400:
                    # bad request (e.g. an ID NCBI does not know): do not retry blindly
                    raise EutilsError(last_err)
                wait = None
                if code == 429:
                    ra = e.headers.get("Retry-After")
                    if ra and ra.isdigit():
                        wait = float(ra) + 1.0
            except Exception as e:  # URLError, timeout, IncompleteRead, gzip errors
                last_err = "%s: %s" % (type(e).__name__, e)
                wait = None
            if attempt >= self.max_retries:
                break
            if wait is None:
                wait = min(120.0, (2.0 ** attempt) * 2.0) + random.uniform(0, 1.0)
            log("  E-utilities %s failed (%s); retry %d/%d in %.0fs"
                % (endpoint, last_err, attempt + 1, self.max_retries, wait))
            time.sleep(wait)
        raise EutilsError("%s failed after %d retries: %s"
                          % (endpoint, self.max_retries, last_err))


# --------------------------------------------------------------------------
# GenBank flat-file header parsing (records fetched with seq_start=1&seq_stop=1)
# --------------------------------------------------------------------------
_REFSEQ_SRC_RE = re.compile(
    r"REFSEQ(?: INFORMATION)?:\s*The reference sequence (is identical to|was derived from)\s+"
    r"([A-Z0-9_]+(?:\.\d+)?)", re.I)
_STRUCT_START_RE = re.compile(r"^##(.+?)-START##\s*$")
_STRUCT_END_RE = re.compile(r"^##(.+?)-END##\s*$")
_QUAL_RE = re.compile(r'^/([A-Za-z_]+)=(.*)$')

GB_COLUMNS = [
    "gb_definition", "gb_keywords", "gb_bioproject", "gb_biosample", "gb_assembly",
    "gb_lineage", "gb_domain", "gb_refseq_source", "gb_refseq_relation",
    "gb_plasmid_name", "gb_mol_type", "gb_host", "gb_country", "gb_collection_date",
    "gb_isolation_source", "seq_tech_raw", "assembly_method_raw",
    "genome_coverage_raw", "structured_comment",
]


def split_genbank_records(text):
    """Split concatenated GenBank flat files into single-record strings."""
    out, cur = [], []
    for line in text.splitlines():
        if line.startswith("//"):
            if cur:
                out.append("\n".join(cur))
            cur = []
        else:
            cur.append(line)
    if any(l.strip() for l in cur) and any(l.startswith("LOCUS") for l in cur):
        out.append("\n".join(cur))
    return out


def parse_genbank_header(rec_text):
    """
    Parse one GenBank flat-file record (header + source feature) into a dict.
    Only the cheap header fields are read; the sequence is ignored.
    """
    sections = {}       # top-level keyword -> list of text lines
    order = []
    cur = None
    organism_lines = []
    in_organism = False
    feature_lines = []
    in_features = False
    for line in rec_text.splitlines():
        if in_features:
            if line.startswith("ORIGIN") or line.startswith("CONTIG") or line.startswith("//"):
                in_features = False
                cur = None
                continue
            feature_lines.append(line)
            continue
        if line.startswith("FEATURES"):
            in_features = True
            in_organism = False
            continue
        if line[:12].strip() and not line.startswith(" "):
            key = line[:12].strip()
            cur = key
            in_organism = False
            sections.setdefault(key, []).append(line[12:].rstrip())
            order.append(key)
        elif line.startswith("  ORGANISM"):
            in_organism = True
            cur = None
            organism_lines.append(line[12:].strip())
        elif line[:12].strip() and line.startswith("  "):
            # other sub-keywords (AUTHORS, TITLE, JOURNAL, PUBMED ...)
            in_organism = False
            cur = None
        elif in_organism:
            organism_lines.append(line.strip())
        elif cur is not None:
            sections[cur].append(line[12:].rstrip() if len(line) > 12 else "")

    d = dict((c, "") for c in GB_COLUMNS)
    d["accession"] = " ".join(sections.get("VERSION", [""])).split()[0] if sections.get("VERSION") else ""
    d["gb_definition"] = " ".join(x.strip() for x in sections.get("DEFINITION", [])).strip().rstrip(".")
    kw = " ".join(x.strip() for x in sections.get("KEYWORDS", [])).strip().rstrip(".")
    d["gb_keywords"] = kw
    for l in sections.get("DBLINK", []):
        l = l.strip()
        if l.startswith("BioProject:"):
            d["gb_bioproject"] = l.split(":", 1)[1].strip()
        elif l.startswith("BioSample:"):
            d["gb_biosample"] = l.split(":", 1)[1].strip()
        elif l.startswith("Assembly:"):
            d["gb_assembly"] = l.split(":", 1)[1].strip()
    # lineage = organism continuation lines from the first one containing ';'
    # (or the last line, for single-rank lineages such as 'Bacteria.')
    lin = []
    for i, l in enumerate(organism_lines[1:], 1):
        if lin or ";" in l or i == len(organism_lines) - 1:
            lin.append(l)
    lineage = " ".join(lin).strip().rstrip(".")
    d["gb_lineage"] = lineage
    d["gb_domain"] = lineage.split(";")[0].strip() if lineage else ""

    comment_lines = sections.get("COMMENT", [])
    comment_flat = " ".join(x.strip() for x in comment_lines)
    m = _REFSEQ_SRC_RE.search(comment_flat)
    if m:
        d["gb_refseq_relation"] = "identical" if "identical" in m.group(1).lower() else "derived"
        d["gb_refseq_source"] = m.group(2)
    blocks = {}
    block = None
    last_key = None
    for l in comment_lines:
        s = l.strip()
        ms = _STRUCT_START_RE.match(s)
        if ms:
            block = ms.group(1)
            blocks.setdefault(block, {})
            last_key = None
            continue
        if _STRUCT_END_RE.match(s):
            block = None
            last_key = None
            continue
        if block is None:
            continue
        if "::" in s:
            k, v = s.split("::", 1)
            last_key = k.strip()
            blocks[block][last_key] = v.strip()
        elif last_key and s:
            blocks[block][last_key] = (blocks[block][last_key] + " " + s).strip()
    d["structured_comment"] = ";".join(sorted(blocks.keys()))
    for name in ("Genome-Assembly-Data", "Assembly-Data"):
        b = blocks.get(name)
        if not b:
            continue
        low = dict((k.lower(), v) for k, v in b.items())
        if not d["seq_tech_raw"]:
            d["seq_tech_raw"] = low.get("sequencing technology", "")
        if not d["assembly_method_raw"]:
            d["assembly_method_raw"] = low.get("assembly method", "")
        if not d["genome_coverage_raw"]:
            d["genome_coverage_raw"] = low.get("genome coverage", low.get("coverage", ""))

    # qualifiers of the first 'source' feature
    quals = {}
    in_source = False
    qkey = None
    for l in feature_lines:
        if len(l) > 5 and l[5] != " ":
            if in_source:
                break
            in_source = l[5:21].strip() == "source"
            qkey = None
            continue
        if not in_source:
            continue
        s = l.strip()
        mq = _QUAL_RE.match(s)
        if mq:
            qkey = mq.group(1)
            if qkey not in quals:
                quals[qkey] = mq.group(2)
            else:
                qkey = None
        elif qkey:
            quals[qkey] += " " + s
    def q(name):
        return quals.get(name, "").strip().strip('"')
    d["gb_plasmid_name"] = q("plasmid")
    d["gb_mol_type"] = q("mol_type")
    d["gb_host"] = q("host")
    d["gb_country"] = q("geo_loc_name") or q("country")
    d["gb_collection_date"] = q("collection_date")
    d["gb_isolation_source"] = q("isolation_source")
    return d


# --------------------------------------------------------------------------
# sequencing platform normalisation
# --------------------------------------------------------------------------
PLATFORM_CATEGORIES = ("Illumina", "PacBio", "Oxford Nanopore", "hybrid", "Sanger",
                       "454", "Ion Torrent", "other", "unknown")

# (family, read class, regex).  Order matters only for readability.  The
# patterns tolerate the misspellings that occur in real records ("IIIumina",
# "nanopre", "MinlON", "454FLX", ...).
_PLATFORM_RULES = [
    ("Illumina", "short", re.compile(
        r"il+[uie]m+i+n+a|\b[il]{2,4}umin[aus]|illumia|illumnia|illunima|illumina|solexa|hi-?seq|"
        r"mi-?seq|next-?seq|nova-?seq|mini-?seq|\biseq\b|truseq|nextera|genome\s?analy[sz]er|\bGA\s?IIx?\b|\bGAIIx?\b", re.I)),
    ("PacBio", "long", re.compile(
        r"pac\s?-?bio|pacific\s?bio|\bsmrt\b|\bRS\s?-?II\b|\bRSII\b|sequel|revio|\bhifi\b|"
        r"single[- ]molecule,? real[- ]time", re.I)),
    ("Oxford Nanopore", "long", re.compile(
        r"nanopore|na[nr]+o?po?re|\bONT\b|min-?i+on\b|\bmin?lon\b|grid-?ion|prometh-?ion|flongle|"
        r"oxford", re.I)),
    ("Sanger", "sanger", re.compile(
        r"sanger|dideoxy|capillary|\bABI\s?-?(?:PRISM\s?)?3\d{2,3}(?:x[l1])?\b|\b3730(?:xl)?\b|"
        r"\b3130(?:xl)?\b|\b3500(?:xl)?\b|\b3100\b|primer[- ]walking|megabace|big\s?dye|"
        r"applied biosystems 3\d{3}|genetic analy[sz]er|cycle sequencing|alfexpress", re.I)),
    ("454", "short", re.compile(
        r"\b454(?!\d)|roche|pyroseq|\bGS[- ]?FLX\b|\bGS[- ]?Junior\b|\bGS[- ]?20\b|titanium|\bFLX\b", re.I)),
    ("Ion Torrent", "short", re.compile(
        r"ion[\s-]?torrent|ion[\s-]?proton|\bPGM\b|ion[\s-]?s5|genestudio|ion\s?5\d\d|"
        r"ion\s?gene\s?studio|ion\s?chef", re.I)),
    # recognised platforms outside the main list -> category "other"
    ("MGI/BGI", "short", re.compile(r"\bBGI|\bMGI|dnbseq|bgiseq|mgiseq|complete genomics", re.I)),
    ("SOLiD", "short", re.compile(r"\bSOLiD\b", re.I)),
    ("Element", "short", re.compile(r"\baviti\b|element biosciences", re.I)),
    ("Ultima", "short", re.compile(r"\bultima\b|\bUG\s?100\b", re.I)),
    ("Helicos", "short", re.compile(r"helicos|heliscope", re.I)),
]
_MAIN_FAMILIES = ("Illumina", "PacBio", "Oxford Nanopore", "Sanger", "454", "Ion Torrent")
_UNKNOWN_RE = re.compile(
    r"^\s*(?:|unknown|unspecified|n/?a|na|none|missing|not (?:applicable|provided|available|"
    r"specified|collected|determined)|-+|\?+|other|null|nan)\s*\.?\s*$", re.I)
_COVERAGE_RE = re.compile(r"(\d[\d,]*(?:\.\d+)?)")


def normalise_platform(raw):
    """
    Normalise the free text of 'Sequencing Technology' into
    (category, families, read_classes).

    category      one of PLATFORM_CATEGORIES
    families      '+'-joined sorted list of every platform family recognised
    read_classes  '+'-joined sorted list of short / long / sanger

    Rule: no usable text -> unknown; exactly one family -> that family
    (families outside the six main ones -> other); two or more distinct
    families -> hybrid (the families column says which); non-empty text with
    no recognised platform -> other.
    """
    text = (raw or "").strip()
    if _UNKNOWN_RE.match(text):
        return "unknown", "", ""
    fams, classes = [], set()
    for fam, cls, rx in _PLATFORM_RULES:
        if rx.search(text):
            fams.append(fam)
            classes.add(cls)
    fams = sorted(set(fams))
    if not fams:
        return "other", "", ""
    if len(fams) > 1:
        cat = "hybrid"
    elif fams[0] in _MAIN_FAMILIES:
        cat = fams[0]
    else:
        cat = "other"
    return cat, "+".join(fams), "+".join(sorted(classes))


def parse_coverage(raw):
    """'317x' -> 317.0 ; '100.0x' -> 100.0 ; '' -> ''."""
    m = _COVERAGE_RE.search(raw or "")
    if not m:
        return ""
    try:
        return "%g" % float(m.group(1).replace(",", ""))
    except ValueError:
        return ""


# --------------------------------------------------------------------------
# accession-level reconciliation (shared by step 00 and step 04)
# --------------------------------------------------------------------------
def reconcile_accessions(plsdb_accs, ncbi_accs, declared_twins=None):
    """
    Accession-level comparison of two accession sets.

    declared_twins: optional dict RefSeq accession.version -> (INSDC
    accession[.version], evidence), or a list of such tuples, coming from NCBI metadata ('assemblyacc' /
    'REFSEQ INFORMATION') or from PLSDB's NUCCORE_DuplicatedEntry column.
    Needed for NC_ records, whose INSDC source cannot be derived by removing
    a prefix.

    Returns a dict with
      pairs:  list of dicts (relation, acc_a, set_a, acc_b, set_b, same_version, evidence)
      per_accession: dict acc -> info dict
    """
    declared_twins = declared_twins or {}
    P = set(plsdb_accs)
    N = set(ncbi_accs)
    allacc = P | N

    def sets_of(a):
        s = []
        if a in P:
            s.append("plsdb")
        if a in N:
            s.append("ncbi")
        return "+".join(s)

    by_base = {}        # (prefix, base) -> [acc]
    for a in allacc:
        p = parse_accession(a)
        if not p:
            continue
        by_base.setdefault((p[0], p[1]), []).append(a)

    pairs = []
    info = dict((a, {"accession": a, "in_plsdb": a in P, "in_ncbi": a in N,
                     "source_db": source_db(a), "twin": "", "twin_evidence": "",
                     "twin_sets": "", "twin_same_version": "",
                     "other_versions": ""}) for a in allacc)

    # 1. same accession, different versions
    for (prefix, base), accs in by_base.items():
        if len(accs) < 2:
            continue
        accs = sorted(accs, key=acc_version)
        for i in range(len(accs)):
            for j in range(i + 1, len(accs)):
                pairs.append({"relation": "version_difference", "acc_a": accs[i],
                              "set_a": sets_of(accs[i]), "acc_b": accs[j],
                              "set_b": sets_of(accs[j]), "same_version": "no",
                              "evidence": "same_accession"})
        for a in accs:
            info[a]["other_versions"] = ";".join(x for x in accs if x != a)

    # 2. RefSeq / INSDC twins
    seen_pairs = set()
    for a in sorted(allacc):
        p = parse_accession(a)
        if not p or not p[0]:
            continue
        candidates = []     # (insdc accession.version, evidence)
        guess = insdc_twin_by_prefix(a)
        if guess:
            candidates.append((guess, "prefix"))
        if a in declared_twins:
            decl = declared_twins[a]
            if decl and isinstance(decl[0], str):
                decl = [decl]           # a single (twin, evidence) tuple
            for tw, ev in decl:
                if tw:
                    candidates.append((tw, ev))
        merged = {}
        for tw, ev in candidates:
            merged.setdefault(tw, [])
            if ev not in merged[tw]:
                merged[tw].append(ev)
        # a declaration without version adds nothing when the same accession
        # is also declared with a version: fold its evidence into that one
        for tw in [t for t in merged if parse_accession(t) and parse_accession(t)[2] is None]:
            versioned = [t for t in merged if t != tw and strip_version(t) == tw]
            if versioned:
                for ev in merged.pop(tw):
                    for t in versioned:
                        if ev not in merged[t]:
                            merged[t].append(ev)
        for tw, evs in merged.items():
            tp = parse_accession(tw)
            if not tp:
                continue
            # the twin itself, or another version of the twin, present?
            present = [x for x in by_base.get((tp[0], tp[1]), [])]
            for x in sorted(present, key=acc_version):
                key = (a, x)
                if key in seen_pairs:
                    continue
                seen_pairs.add(key)
                # "same version" = this is exactly the INSDC record NCBI/PLSDB
                # name as the source (or, for NZ_, the same version number);
                # "unknown" = the declared source carries no version number
                if tp[2] is None:
                    same = "unknown"
                else:
                    same = "yes" if x == tw else "no"
                pairs.append({"relation": "refseq_insdc_twin", "acc_a": a,
                              "set_a": sets_of(a), "acc_b": x, "set_b": sets_of(x),
                              "same_version": same,
                              "evidence": "+".join(evs)})
                for me, other in ((a, x), (x, a)):
                    d = info[me]
                    if d["twin"] and (same == "no" or d["twin_same_version"] == "yes"):
                        continue
                    d["twin"] = other
                    d["twin_evidence"] = "+".join(evs)
                    d["twin_sets"] = sets_of(other)
                    d["twin_same_version"] = same
    return {"pairs": pairs, "per_accession": info, "plsdb": P, "ncbi": N}


def relation_from_keys(a, b):
    """
    Relation of record ``a`` to record ``b`` from their index rows alone
    (both must share circ_key): identical | reverse_complement | rotation |
    rotation_revcomp.  Exact for the first two; for rotations the strand is
    inferred from the canonical-form strand (ambiguous only for molecules that
    are their own reverse complement).
    """
    if a["circ_key"] != b["circ_key"]:
        return "different"
    if a["seq_md5"] == b["seq_md5"]:
        return "identical"
    if a["lin_key"] == b["lin_key"]:
        return "reverse_complement"
    return "rotation" if a["canon_strand"] == b["canon_strand"] else "rotation_revcomp"


def load_metadata(path, columns=None):
    """Load metadata.tsv (step 02) as dict accession -> dict of selected columns."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    for r in iter_tsv(path):
        if columns is None:
            out[r["accession"]] = r
        else:
            out[r["accession"]] = dict((c, r.get(c, "")) for c in columns)
    return out


def load_index(path):
    """Load the sequence-store index (step 05) as an ordered list of dicts."""
    rows = []
    for r in iter_tsv(path):
        r["length"] = int(r["length"])
        r["in_plsdb"] = truthy(r["in_plsdb"])
        r["in_ncbi"] = truthy(r["in_ncbi"])
        rows.append(r)
    return rows


def set_label(in_plsdb, in_ncbi):
    if in_plsdb and in_ncbi:
        return "plsdb+ncbi"
    return "plsdb" if in_plsdb else "ncbi"


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] * len(header)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def fmt_int(n):
    return "{:,}".format(int(n))


# --------------------------------------------------------------------------
# title (description) rules taken from the literature - see README, section
# "Quality filters", for the exact citations
# --------------------------------------------------------------------------
# Orlek et al. 2017 (Plasmid 91:42-52), Supplementary Methods S1, verbatim.
# Adopted by PLSDB (Galata et al. 2019; Molano et al. 2025: "descriptions were
# scanned as previously described").  The paper gives the pattern but not the
# regex flags; we match case-insensitively.
ORLEK_EXCLUDE_PATTERN = (
    r"contig|\sgene(?!tic|ral|rat|ric)|integron|transposon|scaffold|insertion sequence|"
    r"insertion element|phage|operon|partial sequence|partial plasmid|region|fragment|locus|"
    r"complete (?!sequence|genome|plasmid|\.|,)|(?<!complete sequence, )whole genome shotgun|"
    r"artificial|synthetic|vector")
ORLEK_INCLUDE_PATTERN = r"complete(?= sequence| genome| plasmid)"
ORLEK_EXCLUDE_RE = re.compile(ORLEK_EXCLUDE_PATTERN, re.I)
ORLEK_INCLUDE_RE = re.compile(ORLEK_INCLUDE_PATTERN, re.I)

# PLSDB 2025 Entrez query (Molano et al. 2025, "Data collection"): every
# "NOT <phrase>[TITL]" term.  ("partial","plasmid") is the AND-term
# NOT (partial[TITL] AND plasmid[TITL]).
PLSDB_QUERY_NOT_TITLE = [
    ("complete cds",), ("gene",), ("genes",), ("contig",), ("scaffold",),
    ("whole genome map",), ("partial sequence",), ("partial", "plasmid"), ("locus",),
    ("region",), ("fragment",), ("integron",), ("transposon",), ("insertion sequence",),
    ("insertion element",), ("phage",), ("operon",),
]
_NON_ALNUM_RE = re.compile(r"[^a-z0-9_]+")


def _title_tokens(title):
    """Entrez-like normalisation: lower case, punctuation (except '_') -> blanks."""
    return " " + _NON_ALNUM_RE.sub(" ", (title or "").lower()).strip() + " "


def title_rule_hits(title):
    """
    Evaluate the literature-derived title rules on one record description.
    Returns dict rule_id -> matched text ('' = rule not triggered).
    """
    t = title or ""
    low = t.lower()
    hits = {}
    m = ORLEK_EXCLUDE_RE.search(t)
    hits["title_orlek_exclusion"] = m.group(0).strip().lower() if m else ""
    hits["title_orlek_inclusion_match"] = "yes" if ORLEK_INCLUDE_RE.search(t) else ""
    norm = _title_tokens(t)
    matched = []
    for term in PLSDB_QUERY_NOT_TITLE:
        if all((" " + w + " ") in norm for w in term):
            matched.append(" AND ".join(term))
    hits["title_plsdb_query_terms"] = "|".join(matched)
    pat = []
    if low.count("origin") == 1:
        pat.append("single 'origin'")
    if low.count("cds") == 1:
        pat.append("single 'cds'")
    hits["title_patlas_origin_cds"] = "|".join(pat)
    hits["title_patlas_no_plasmid_keyword"] = "" if "plasmid" in low else "no 'plasmid'"
    return hits
