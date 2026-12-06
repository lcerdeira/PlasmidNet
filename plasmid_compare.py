"""
Plasmid comparison: all-vs-all BLASTn, similarity matrix, clustering and a
pyCirclize circular (reference-based ring) plot for up to 10 plasmids.

The interactive linear (Easyfig-style) figure is built in app.py from the
alignments returned here.
"""

import base64
import io
import os
import shutil
import subprocess
import tempfile

MAX_PLASMIDS = 10

BLAST_OK = "ok"
BLAST_MISSING = "not_installed"
BLAST_FAILED = "failed"

# Ribbon colours, light -> dark with rising identity.  Same-strand matches
# are grey, inverted matches orange (the Easyfig convention).
IDENTITY_BINS = [  # (lower bound %, label, same-strand colour, inverted colour)
    (99.0, "≥ 99%", "#4d4d4d", "#b8431a"),
    (95.0, "95–99%", "#7a7a7a", "#d9632e"),
    (90.0, "90–95%", "#a3a3a3", "#ea8a5c"),
    (80.0, "80–90%", "#c4c4c4", "#f3b193"),
    (0.0, "< 80%", "#dedede", "#f9d5c2"),
]


def identity_bin(identity):
    """Index into IDENTITY_BINS for a percent identity."""
    for i, (low, _, _, _) in enumerate(IDENTITY_BINS):
        if identity >= low:
            return i
    return len(IDENTITY_BINS) - 1


# ---------------------------------------------------------------------------
# BLAST
# ---------------------------------------------------------------------------

def blastn_path():
    """Path of the blastn executable, or None when BLAST+ is not installed."""
    override = os.environ.get("BLASTN_PATH")
    if override and os.path.exists(override):
        return override
    return shutil.which("blastn")


def blast_available():
    return blastn_path() is not None


def run_blast_all_vs_all(sequences, names, evalue="1e-10", timeout=420):
    """BLASTn of every plasmid against every other one.

    Returns ``(hsps, status, detail)``.  ``status`` is BLAST_OK (the search
    ran; ``hsps`` may still be empty when nothing aligns), BLAST_MISSING
    (no blastn executable) or BLAST_FAILED (``detail`` says why).

    Each HSP is a dict with ``q`` and ``s`` (indices into ``sequences``),
    ``query`` and ``subject`` (names), identity, length, coordinates on both
    plasmids, e-value, bit score and ``inverted`` (match on opposite strands).
    Hits of a plasmid against itself are dropped.
    """
    exe = blastn_path()
    if not exe:
        return [], BLAST_MISSING, "blastn executable not found"

    hsps = []
    with tempfile.TemporaryDirectory() as tmpdir:
        fasta = os.path.join(tmpdir, "all.fasta")
        with open(fasta, "w") as f:
            for i, seq in enumerate(sequences):
                f.write(f">s{i}\n{seq}\n")
        cmd = [
            exe, "-task", "blastn", "-query", fasta, "-subject", fasta,
            "-evalue", evalue, "-max_hsps", "500",
            "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send "
                       "evalue bitscore",
        ]
        try:
            result = subprocess.run(cmd, capture_output=True, text=True,
                                    timeout=timeout)
        except subprocess.TimeoutExpired:
            return [], BLAST_FAILED, f"BLASTn timed out after {timeout} s"
        except OSError as e:
            return [], BLAST_FAILED, str(e)
        if result.returncode != 0:
            return [], BLAST_FAILED, (result.stderr or "").strip()[:300]

        for line in result.stdout.splitlines():
            parts = line.split("\t")
            if len(parts) < 10:
                continue
            q, s = int(parts[0][1:]), int(parts[1][1:])
            if q == s:
                continue
            s_start, s_end = int(parts[6]), int(parts[7])
            hsps.append({
                "q": q, "s": s,
                "query": names[q], "subject": names[s],
                "identity": float(parts[2]),
                "length": int(parts[3]),
                "q_start": int(parts[4]), "q_end": int(parts[5]),
                "s_start": s_start, "s_end": s_end,
                "evalue": float(parts[8]),
                "bitscore": float(parts[9]),
                "inverted": s_start > s_end,
            })
    return hsps, BLAST_OK, ""


# ---------------------------------------------------------------------------
# Similarity and clustering
# ---------------------------------------------------------------------------

def _best_hits(hits):
    """Covered positions and their summed identity, one hit per position.

    ``hits`` is a list of (identity, start, end) on one plasmid.  Repeats
    (IS elements, for instance) give several hits over the same stretch;
    each position counts once, with the identity of its best hit, so that a
    95% match to a second IS copy does not lower the identity of two
    plasmids that are otherwise the same.
    """
    covered = []  # disjoint (start, end)
    bases, weighted = 0, 0.0
    for identity, start, end in sorted(hits, key=lambda x: -x[0]):
        lo, hi = min(start, end), max(start, end)
        new = hi - lo + 1
        for c0, c1 in covered:
            overlap = min(hi, c1) - max(lo, c0) + 1
            if overlap > 0:
                new -= overlap
        if new <= 0:
            continue
        bases += new
        weighted += new * identity
        merged = []
        for c0, c1 in sorted(covered + [(lo, hi)]):
            if merged and c0 <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], c1))
            else:
                merged.append((c0, c1))
        covered = merged
    return bases, weighted


def similarity(hsps, lengths):
    """Pairwise homology summary from all-vs-all HSPs.

    Returns a dict of n x n nested lists:

    ``coverage[i][j]``  fraction of plasmid i that aligns to plasmid j
    ``identity[i][j]``  mean identity (%) of the aligned positions of both
                        plasmids, each position taking its best hit; the
                        same for [i][j] and [j][i]; 0 if nothing aligns
    ``similarity[i][j]``  shared fraction x identity: aligned bases of both
                          plasmids over their summed length, times identity.
                          1 on the diagonal, 0 when nothing aligns.
    ``n_hsps[i][j]``    number of HSPs between the two (either direction)
    """
    n = len(lengths)
    on_i = [[[] for _ in range(n)] for _ in range(n)]  # hits on i vs j
    count = [[0] * n for _ in range(n)]
    for h in hsps:
        q, s = h["q"], h["s"]
        on_i[q][s].append((h["identity"], h["q_start"], h["q_end"]))
        on_i[s][q].append((h["identity"], h["s_start"], h["s_end"]))
        count[q][s] += 1
        count[s][q] += 1

    cov = [[0.0] * n for _ in range(n)]
    ident = [[0.0] * n for _ in range(n)]
    sim = [[0.0] * n for _ in range(n)]
    bases = [[0] * n for _ in range(n)]
    weighted = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                cov[i][j], ident[i][j], sim[i][j] = 1.0, 100.0, 1.0
                continue
            bases[i][j], weighted[i][j] = _best_hits(on_i[i][j])
            cov[i][j] = min(bases[i][j] / lengths[i], 1.0) if lengths[i] else 0.0
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            both = bases[i][j] + bases[j][i]
            if both:
                ident[i][j] = (weighted[i][j] + weighted[j][i]) / both
            if lengths[i] + lengths[j]:
                shared = both / (lengths[i] + lengths[j])
                sim[i][j] = min(shared, 1.0) * ident[i][j] / 100.0
    return {"coverage": cov, "identity": ident, "similarity": sim,
            "n_hsps": count}


def cluster(sim, threshold=0.8):
    """Average-linkage clustering of the similarity matrix.

    Returns ``{"order", "labels", "linkage"}``: leaf order of the tree,
    a cluster number per plasmid (plasmids joined at similarity >= threshold
    share a number, numbered from 1 in leaf order) and the SciPy linkage
    matrix (None for fewer than 2 plasmids).
    """
    n = len(sim)
    if n < 2:
        return {"order": list(range(n)), "labels": [1] * n, "linkage": None}
    import numpy as np
    from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
    from scipy.spatial.distance import squareform

    dist = 1.0 - np.array(sim, dtype=float)
    dist = (dist + dist.T) / 2.0
    np.fill_diagonal(dist, 0.0)
    dist = np.clip(dist, 0.0, 1.0)
    Z = linkage(squareform(dist, checks=False), method="average")
    order = [int(i) for i in leaves_list(Z)]
    raw = fcluster(Z, t=1.0 - threshold, criterion="distance")
    renumber, labels = {}, [0] * n
    for i in order:
        labels[i] = renumber.setdefault(int(raw[i]), len(renumber) + 1)
    return {"order": order, "labels": labels, "linkage": Z}


def pair_table(lengths, names, sim):
    """One row per plasmid pair, most similar first."""
    rows = []
    n = len(lengths)
    for i in range(n):
        for j in range(i + 1, n):
            rows.append({
                "a": names[i], "b": names[j],
                "similarity": sim["similarity"][i][j],
                "identity": sim["identity"][i][j],
                "cov_a": sim["coverage"][i][j],
                "cov_b": sim["coverage"][j][i],
                "n_hsps": sim["n_hsps"][i][j],
            })
    rows.sort(key=lambda r: -r["similarity"])
    return rows


def auto_orient(order, hsps, n):
    """Decide which plasmids to show reverse-complemented.

    Sequences are deposited in arbitrary orientation, so two near-identical
    plasmids often align almost entirely on opposite strands.  Walking down
    the display ``order``, a plasmid is flipped when most of its aligned
    bases to the plasmid above it would otherwise be inverted.  Returns a
    list of booleans indexed like the input plasmids.
    """
    flips = [False] * n
    for k in range(1, len(order)):
        a, b = order[k - 1], order[k]
        direct = inverted = 0
        for h in hsps:
            if (h["q"], h["s"]) == (a, b):
                if h["inverted"]:
                    inverted += h["length"]
                else:
                    direct += h["length"]
        flips[b] = flips[a] != (inverted > direct)
    return flips


def _flipped(pos, length, flip):
    return length - pos + 1 if flip else pos


def _display(pos, length, shift):
    # Base ``shift + 1`` becomes position 1.  The half-base offsets put the
    # break between two bases, so fractional positions wrap there as well.
    return (pos - 0.5 - shift) % length + 0.5


def display_pieces(start, end, length, flip=False, shift=0):
    """Where a gene at start..end of a plasmid is drawn.

    ``flip`` shows the plasmid reverse-complemented and ``shift`` moves its
    origin (a circular plasmid drawn from base shift + 1 of the flipped
    sequence).  ``start > end`` is a gene that runs through the deposited
    origin.  Returns one or two (x_start, x_end) pieces in display
    coordinates: two when the gene runs across the displayed origin.
    x_start > x_end on a flipped plasmid.
    """
    n = (end - start if end >= start else end + length - start) + 1
    n = min(n, length)
    d0 = _display(_flipped(start, length, flip), length, shift)
    if flip:
        if d0 - n + 1 >= 1:
            return [(d0, d0 - n + 1)]
        return [(d0, 1), (length, d0 - n + 1 + length)]
    if d0 + n - 1 <= length:
        return [(d0, d0 + n - 1)]
    return [(d0, length), (1, d0 + n - 1 - length)]


def ribbon_pieces(h, lengths, flips, shifts):
    """Quadrilaterals for one HSP between two display tracks.

    Returns a list of ((a0, a1), (b0, b1)): matching stretches on the query
    and subject plasmid in display coordinates.  An HSP that runs across the
    moved origin of either plasmid is cut there, so no ribbon is drawn
    across the whole figure.
    """
    q, s = h["q"], h["s"]
    ends = {q: (h["q_start"], h["q_end"]), s: (h["s_start"], h["s_end"])}
    cuts = {0.0, 1.0}
    for i in (q, s):
        f0 = _flipped(ends[i][0], lengths[i], flips[i])
        f1 = _flipped(ends[i][1], lengths[i], flips[i])
        if shifts[i] and min(f0, f1) <= shifts[i] < max(f0, f1):
            cuts.add((shifts[i] + 0.5 - f0) / (f1 - f0))
    ts = sorted(cuts)

    def at(i, t):
        f0 = _flipped(ends[i][0], lengths[i], flips[i])
        f1 = _flipped(ends[i][1], lengths[i], flips[i])
        return _display(f0 + t * (f1 - f0), lengths[i], shifts[i])

    eps = 1e-9
    return [((at(q, t0 + eps), at(q, t1 - eps)), (at(s, t0 + eps), at(s, t1 - eps)))
            for t0, t1 in zip(ts, ts[1:]) if t1 - t0 > 1e-6]


def _aligned_share(pair_hsps, lengths, flips, shifts, tolerance):
    """Aligned bases whose two ends sit within ``tolerance`` of each other."""
    total = 0.0
    for h in pair_hsps:
        for (a0, a1), (b0, b1) in ribbon_pieces(h, lengths, flips, shifts):
            if abs((a0 + a1) - (b0 + b1)) / 2.0 <= tolerance:
                total += abs(a1 - a0)
    return total


def auto_rotate(order, hsps, lengths, flips, circular, candidates=25):
    """Origin shift per plasmid so that neighbouring tracks line up.

    Circular plasmids are deposited from an arbitrary first base, so two
    near-identical plasmids can look rearranged when drawn as lines.  Walking
    down the display ``order``, each circular plasmid is rotated to the
    origin that puts most of its aligned bases directly under their match on
    the plasmid above.  The origins tried are the ones that would align each
    of the longest matches; the plasmid stays as deposited when none of them
    improves on that.  Linear plasmids are never rotated.

    Returns a list of shifts (bases, applied after flipping) indexed like
    the input plasmids.
    """
    shifts = [0] * len(lengths)
    for k in range(1, len(order)):
        a, b = order[k - 1], order[k]
        if not circular[b]:
            continue
        pair = [h for h in hsps if (h["q"], h["s"]) == (a, b)]
        same_strand_shown = flips[a] == flips[b]
        # Matches drawn as parallel ribbons with the current orientation.
        anchors = sorted((h for h in pair if h["inverted"] != same_strand_shown),
                         key=lambda h: h["length"], reverse=True)
        # A short chance match is no reason to move the origin.
        floor = max(500, 0.02 * min(lengths[a], lengths[b]))
        anchors = [h for h in anchors if h["length"] >= floor][:candidates]
        if not anchors:
            continue
        tolerance = 0.03 * max(lengths[a], lengths[b])
        best_shift = 0
        best = _aligned_share(pair, lengths, flips, shifts, tolerance)
        for h in anchors:
            a_left = _display(min(_flipped(h["q_start"], lengths[a], flips[a]),
                                  _flipped(h["q_end"], lengths[a], flips[a])),
                              lengths[a], shifts[a])
            b_left = min(_flipped(h["s_start"], lengths[b], flips[b]),
                         _flipped(h["s_end"], lengths[b], flips[b]))
            shifts[b] = int(b_left - a_left) % lengths[b]
            score = _aligned_share(pair, lengths, flips, shifts, tolerance)
            if score > best * 1.02:
                best, best_shift = score, shifts[b]
        shifts[b] = best_shift
    return shifts


# ---------------------------------------------------------------------------
# Circular comparison (pyCirclize)
# ---------------------------------------------------------------------------

def circular_plot(sequences, names, hsps, features_list=None, reference=0,
                  ring_order=None, gene_legend=None):
    """Reference-based ring plot (the BRIG layout) drawn with pyCirclize.

    The reference plasmid is the circle.  From the outside in: its genes
    (forward strand outer half, reverse strand inner half), its GC content,
    then one ring per other plasmid showing where that plasmid aligns to the
    reference, shaded by BLASTn identity.  Rings are numbered in the gap at
    the top and named in the legend.

    ``features_list[i]`` may carry ``_color`` per gene (set by the caller so
    gene colours match the other views).  ``gene_legend`` is an optional
    list of (label, colour) for the gene categories present.
    Returns a ``data:image/png;base64,...`` URI.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pycirclize import Circos

    n = len(sequences)
    features_list = features_list or [[] for _ in sequences]
    ref_seq = sequences[reference]
    size = len(ref_seq)
    others = [i for i in (ring_order or range(n)) if i != reference]

    gap = 9  # degrees left open at the top for the ring numbers
    circos = Circos({names[reference]: size}, start=gap, end=360 - gap)
    sector = circos.sectors[0]

    # Genes of the reference
    gene_track = sector.add_track((90, 99))
    gene_track.axis(fc="#f7f7f7", ec="#bdbdbd", lw=0.4)
    for f in features_list[reference] or []:
        start, end = f.get("start", 0), f.get("end", 0)
        if start > end:  # gene spanning the origin: draw the larger part
            start, end = (start, size) if size - start >= end else (1, end)
        start, end = max(0, start), min(size, end)
        if end <= start:
            continue
        r_lim = (94.5, 99) if f.get("strand", 1) == 1 else (90, 94.5)
        gene_track.rect(start, end, r_lim=r_lim, fc=f.get("_color", "#9c9c9c"),
                        ec="white", lw=0.15)
    step = _tick_interval(size)
    ticks = list(range(0, size, step))
    gene_track.xticks(ticks, [f"{t // 1000} kb" if t else "0" for t in ticks],
                      label_size=6, label_margin=0.8, tick_length=1)

    # GC content of the reference
    gc_track = sector.add_track((83, 89))
    gc_track.axis(fc="#fbfbfb", ec="#e0e0e0", lw=0.3)
    window = max(size // 200, 100)
    positions, gc_vals = [], []
    for start in range(0, max(size - window, 1), window):
        chunk = ref_seq[start:start + window]
        if chunk:
            positions.append(start + len(chunk) // 2)
            gc_vals.append(sum(1 for c in chunk if c in "GC") / len(chunk) * 100)
    if len(positions) > 1 and max(gc_vals) > min(gc_vals):
        gc_track.line(positions, gc_vals, vmin=min(gc_vals), vmax=max(gc_vals),
                      color="#6b7280", lw=0.5)

    # One ring per other plasmid
    outer, inner = 81.0, 22.0
    width = min(7.0, (outer - inner) / max(len(others), 1))
    for k, i in enumerate(others):
        r_hi = outer - k * width
        r_lo = r_hi - width * 0.72
        ring = sector.add_track((r_lo, r_hi))
        # A visible outline keeps neighbouring rings apart, also where a
        # plasmid has no match to the reference.
        ring.axis(fc="#ffffff", ec="#a8a8a8", lw=0.4)
        hits = [h for h in hsps if h["q"] == reference and h["s"] == i]
        # low identity first, so that better matches are drawn on top
        for h in sorted(hits, key=lambda h: h["identity"]):
            start, end = sorted((h["q_start"], h["q_end"]))
            color = IDENTITY_BINS[identity_bin(h["identity"])][2]
            ring.rect(start, end, fc=color, ec="none", lw=0)
        circos.text(str(k + 1), r=(r_lo + r_hi) / 2, deg=0, size=6,
                    color="#1e293b")
    circos.text("genes", r=94.5, deg=0, size=5, color="#64748b")
    circos.text("GC", r=86, deg=0, size=5, color="#64748b")
    circos.text(f"{_plain(names[reference])}\n{size:,} bp", r=0, size=8)

    fig = circos.plotfig(dpi=150)
    try:
        return _finish_circular_figure(fig, names, sequences, others, gene_legend)
    finally:
        plt.close(fig)  # also when drawing fails, or figures pile up in pyplot


def _plain(text):
    """Text for matplotlib with "$" escaped, so a name is never read as maths."""
    return str(text).replace("$", r"\$")


def _finish_circular_figure(fig, names, sequences, others, gene_legend):
    """Add the three legends to the circular figure and return it as a PNG URI."""
    import matplotlib.patches as mpatches

    ring_handles = [
        mpatches.Patch(color="none", label=f"{k + 1}  {_plain(names[i])} "
                                           f"({len(sequences[i]):,} bp)")
        for k, i in enumerate(others)
    ]
    leg1 = fig.legend(handles=ring_handles, loc="lower left",
                      bbox_to_anchor=(0.02, -0.07), fontsize=6, frameon=False,
                      title="Rings, outside to inside", title_fontsize=6,
                      handlelength=0, handletextpad=0, alignment="left")
    fig.add_artist(leg1)
    id_handles = [mpatches.Patch(color=same, label=label)
                  for _, label, same, _ in IDENTITY_BINS]
    leg2 = fig.legend(handles=id_handles, loc="lower right",
                      bbox_to_anchor=(0.98, -0.07), fontsize=6, frameon=False,
                      title="BLASTn identity to reference", title_fontsize=6,
                      alignment="left")
    fig.add_artist(leg2)
    if gene_legend:
        gene_handles = [mpatches.Patch(color=color, label=label)
                        for label, color in gene_legend]
        fig.legend(handles=gene_handles, loc="lower center",
                   bbox_to_anchor=(0.5, -0.07), fontsize=6, frameon=False,
                   title="Reference genes", title_fontsize=6, alignment="left")

    buf = io.BytesIO()
    fig.savefig(buf, format="png", bbox_inches="tight", facecolor="white", dpi=150)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def _tick_interval(size):
    for step in (1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000):
        if size / step <= 8:
            return step
    return 1000000


# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------

def export_genbank(accession, sequence, features=None, organism="Unknown"):
    """Generate a GenBank format string for a plasmid."""
    length = len(sequence)

    lines = []
    lines.append(f"LOCUS       {accession:16s} {length:>8d} bp    DNA     circular     UNK")
    lines.append(f"DEFINITION  {accession} plasmid, complete sequence.")
    lines.append(f"ACCESSION   {accession}")
    lines.append(f"SOURCE      {organism}")
    lines.append(f"  ORGANISM  {organism}")
    lines.append("FEATURES             Location/Qualifiers")
    lines.append(f"     source          1..{length}")
    lines.append(f'                     /organism="{organism}"')
    lines.append(f'                     /mol_type="genomic DNA"')

    if features:
        for f in features:
            start = f.get("start", 1)
            end = f.get("end", length)
            strand = f.get("strand", 1)
            gene = f.get("gene", "")
            product = f.get("product", "")
            if strand == -1:
                loc = f"complement({start}..{end})"
            else:
                loc = f"{start}..{end}"
            lines.append(f"     CDS             {loc}")
            if gene:
                lines.append(f'                     /gene="{gene}"')
            if product:
                lines.append(f'                     /product="{product}"')

    lines.append("ORIGIN")
    for i in range(0, length, 60):
        chunk = sequence[i:i + 60].lower()
        parts = " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10))
        lines.append(f"{i + 1:>9d} {parts}")
    lines.append("//")

    return "\n".join(lines)


def export_fasta(accession, sequence, description=""):
    """Generate FASTA format string."""
    lines = [f">{accession} {description}".rstrip()]
    for i in range(0, len(sequence), 70):
        lines.append(sequence[i:i + 70])
    return "\n".join(lines) + "\n"
