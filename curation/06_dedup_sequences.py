#!/usr/bin/env python3
"""
Step 06 - sequence-level de-duplication that is correct for circular plasmids.

Two records are duplicates when one sequence is

    identical            to the other,
    reverse_complement   of the other,
    rotation             of the other (same circular molecule, linearised at a
                         different position),
    rotation_revcomp     a rotation of the other's reverse complement.

How it scales to ~180,000 sequences / ~18 Gbp:

  1. Candidate groups: records sharing the rotation- and strand-invariant
     fingerprint `circ_key` computed in step 05 (linear time per sequence, no
     all-against-all comparison).
  2. Exact verification: every member of a candidate group is compared with
     the group's seed by searching it (and its reverse complement) in the
     doubled seed sequence.  A member that does not verify is split off and
     reported (this would mean a hash collision or a corrupt store; none is
     expected).
  3. Only groups with two or more members are read from disk.

Topology: a pure rotation is only biologically meaningful for a circular
molecule.  --rotation-policy decides what happens when a rotation match
involves a record that NCBI annotates as linear (or with unknown topology):

    merge          (default) merge anyway and report it in column
                   `rotation_topology_note`.  An exact rotation of a complete
                   sequence of identical length is in practice the same
                   circular molecule submitted with the wrong topology flag.
    circular-only  merge rotations only between records annotated circular;
                   identical / reverse-complement matches are always merged.

Which record is kept: the `seed` written here is the best-ranked member
according to --priority (default: plsdb,refseq,version,accession - see
README).  Step 10 applies the same ranking again among the members that
passed the quality filters, so the final representative can differ from the
seed when the seed is removed by a filter.

Second task (can be switched off with --skip-subsequence-check): the PLSDB
2021 rule (Schmartz et al. 2022) that removes sequences which are an exact
sub-sequence of a longer plasmid from the same BioSample or with the same
description, allowing the match to span the linearisation point of a circular
plasmid.

Outputs (in --out-dir):
    dup_groups.tsv        one row per record
    subsequence_hits.tsv  one row per (shorter record, longer record) hit
    dedup_stats.json

Usage:
    python3 06_dedup_sequences.py --store WORK/05_store --metadata WORK/02_metadata/metadata.tsv \
        --out-dir WORK/06_dedup
"""

import argparse
import collections
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curlib  # noqa: E402
from curlib import log  # noqa: E402

GROUP_COLUMNS = ["accession", "dup_group", "group_size", "seed", "relation_to_seed",
                 "rotation_offset", "verified", "rotation_topology_note", "length",
                 "topology", "in_plsdb", "in_ncbi", "circ_key"]
SUBSEQ_COLUMNS = ["accession", "contained_in", "strand", "offset", "spans_origin",
                  "length", "container_length", "shared", "container_topology"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--store", required=True, help="directory written by step 05")
    ap.add_argument("--metadata", default="", help="metadata.tsv from step 02 (topology, BioSample, title)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--priority", default=curlib.DEFAULT_PRIORITY,
                    help="comma list from: %s (default %s)" % (", ".join(curlib.PRIORITY_KEYS), curlib.DEFAULT_PRIORITY))
    ap.add_argument("--rotation-policy", choices=("merge", "circular-only"), default="merge")
    ap.add_argument("--skip-subsequence-check", action="store_true")
    ap.add_argument("--max-subseq-group", type=int, default=200,
                    help="skip the pairwise sub-sequence test for BioSample/description groups larger than this")
    args = ap.parse_args()
    curlib.ensure_dir(args.out_dir)
    t0 = time.time()

    store = curlib.SequenceStore(args.store)
    index = store.index
    meta = curlib.load_metadata(args.metadata, ["topology", "biosample", "gb_biosample", "title",
                                                "createdate", "seq_tech_raw"])
    log("store: %d sequences; metadata for %d" % (len(index), sum(1 for a in index if a in meta)))

    def rec_for_rank(a):
        r = index[a]
        m = meta.get(a, {})
        return {"accession": a, "in_plsdb": curlib.truthy(r["in_plsdb"]),
                "topology": m.get("topology", ""), "createdate": m.get("createdate", ""),
                "has_platform": bool(m.get("seq_tech_raw"))}

    def topo(a):
        return (meta.get(a, {}).get("topology") or "").lower()

    # ---- 1. candidate groups -------------------------------------------------
    by_key = collections.defaultdict(list)
    for a in store.order:
        by_key[index[a]["circ_key"]].append(a)
    multi = dict((k, v) for k, v in by_key.items() if len(v) > 1)
    log("candidate groups with >1 member: %d (%d records, %.2f Gbp to read)"
        % (len(multi), sum(len(v) for v in multi.values()),
           sum(index[a]["length"] for v in multi.values() for a in v) / 1e9))

    out = {}          # accession -> row
    n_unverified = 0
    rel_counts = collections.Counter()
    bp_verified = 0
    t_verify = time.time()

    def emit(a, group, size, seed, rel, off, verified, note):
        r = index[a]
        out[a] = {"accession": a, "dup_group": group, "group_size": size, "seed": seed,
                  "relation_to_seed": rel, "rotation_offset": off, "verified": verified,
                  "rotation_topology_note": note, "length": r["length"], "topology": topo(a),
                  "in_plsdb": r["in_plsdb"], "in_ncbi": r["in_ncbi"], "circ_key": r["circ_key"]}

    for key in sorted(by_key):
        members = by_key[key]
        gid = "DG_" + key[:16]
        if len(members) == 1:
            emit(members[0], gid, 1, members[0], "self", 0, "n/a", "")
            continue
        ranked = sorted(members, key=lambda a: curlib.rank_key(rec_for_rank(a), args.priority))
        seed = ranked[0]
        seed_seq = store.get(seed)
        bp_verified += len(seed_seq)
        rels = {seed: ("self", 0)}
        failed = []
        for a in ranked[1:]:
            seq = store.get(a)
            bp_verified += len(seq)
            rel, off = curlib.classify_pair(seq, seed_seq)
            if rel == "different":
                failed.append(a)
            else:
                rels[a] = (rel, off)
        del seed_seq
        if failed:
            n_unverified += len(failed)
            log("ERROR: %d member(s) of candidate group %s share the fingerprint but are NOT exact "
                "rotations/reverse complements of %s: %s - kept as separate records"
                % (len(failed), gid, seed, ", ".join(failed[:5])))

        # sub-groups according to the rotation policy
        good = [a for a in ranked if a in rels]
        if args.rotation_policy == "merge":
            comps = [good]
        else:
            # union-find: same lin_key (identical / reverse complement) always joins;
            # rotations join only among records annotated circular
            parent = dict((a, a) for a in good)

            def find(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            first_lin, first_circ = {}, None
            for a in good:
                lk = index[a]["lin_key"]
                if lk in first_lin:
                    parent[find(a)] = find(first_lin[lk])
                else:
                    first_lin[lk] = a
                if topo(a) == "circular":
                    if first_circ is None:
                        first_circ = a
                    else:
                        parent[find(a)] = find(first_circ)
            cd = collections.defaultdict(list)
            for a in good:
                cd[find(a)].append(a)
            comps = sorted(cd.values(), key=lambda c: curlib.rank_key(rec_for_rank(c[0]), args.priority))
        for ci, comp in enumerate(comps):
            cgid = gid if len(comps) == 1 else "%s.%d" % (gid, ci + 1)
            cseed = comp[0]                   # comp keeps the ranking order
            for a in comp:
                if a == cseed:
                    emit(a, cgid, len(comp), cseed, "self", 0, "n/a", "")
                    continue
                if cseed == seed:
                    rel, off = rels[a]
                    ver = "yes"
                else:
                    # relation to a sub-group seed other than the verified seed:
                    # derived from the keys (both were verified against the seed)
                    rel, off, ver = curlib.relation_from_keys(index[a], index[cseed]), "", "yes (via group seed)"
                note = ""
                if rel.startswith("rotation"):
                    ta, ts = topo(a) or "unknown", topo(cseed) or "unknown"
                    if ta != "circular" or ts != "circular":
                        note = "rotation match with non-circular annotation (%s vs %s)" % (ta, ts)
                rel_counts[rel] += 1
                emit(a, cgid, len(comp), cseed, rel, off, ver, note)
        for fi, a in enumerate(failed):
            emit(a, "%s.x%d" % (gid, fi + 1), 1, a, "self", 0, "FAILED (fingerprint collision)", "")
    t_verify = time.time() - t_verify

    rows = [out[a] for a in store.order]
    curlib.write_tsv(os.path.join(args.out_dir, "dup_groups.tsv"), rows, GROUP_COLUMNS)
    n_groups = len(set(r["dup_group"] for r in rows))
    n_multi = len(set(r["dup_group"] for r in rows if int(r["group_size"]) > 1))
    log("groups: %d (%d with duplicates); redundant records: %d; relations: %s; verification %.1fs (%.1f Mbp/s)"
        % (n_groups, n_multi, len(rows) - n_groups, dict(rel_counts), t_verify,
           bp_verified / 1e6 / max(t_verify, 1e-6)))

    # ---- 2. exact sub-sequences within a BioSample / identical description ----
    hits = []
    n_pairs = 0
    skipped_groups = []
    t_sub = time.time()
    if not args.skip_subsequence_check:
        groups = collections.defaultdict(set)
        for a in store.order:
            m = meta.get(a, {})
            bs = (m.get("biosample") or m.get("gb_biosample") or "").strip()
            if bs:
                groups[("biosample", bs)].add(a)
            title = (m.get("title") or index[a]["fasta_title"] or "").strip().lower()
            if title:
                groups[("description", title)].add(a)
        seen_pairs = {}
        for (kind, name) in sorted(groups):
            members = groups[(kind, name)]
            # one record per distinct molecule; duplicates are handled above
            distinct = {}
            for a in sorted(members):
                distinct.setdefault(index[a]["circ_key"], a)
            accs = sorted(distinct.values(), key=lambda a: (index[a]["length"], a))
            if len(accs) < 2 or len(set(index[a]["length"] for a in accs)) < 2:
                continue
            if len(accs) > args.max_subseq_group:
                skipped_groups.append((kind, name, len(accs)))
                continue
            cache = {}

            def seq_of(a):
                if a not in cache:
                    cache[a] = store.get(a)
                return cache[a]

            for i in range(len(accs)):
                for j in range(i + 1, len(accs)):
                    s, l = accs[i], accs[j]
                    if index[s]["length"] >= index[l]["length"]:
                        continue
                    if (s, l) in seen_pairs:
                        if seen_pairs[(s, l)] is not None:
                            seen_pairs[(s, l)]["shared"] += "+" + kind
                        continue
                    n_pairs += 1
                    circ = topo(l) != "linear"
                    hit = curlib.is_circular_subsequence(seq_of(s), seq_of(l), circ)
                    if hit is None:
                        seen_pairs[(s, l)] = None
                        continue
                    strand, off = hit
                    row = {"accession": s, "contained_in": l, "strand": strand, "offset": off,
                           "spans_origin": "yes" if off + index[s]["length"] > index[l]["length"] else "no",
                           "length": index[s]["length"], "container_length": index[l]["length"],
                           "shared": kind, "container_topology": topo(l) or "unknown"}
                    seen_pairs[(s, l)] = row
                    hits.append(row)
        # propagate a hit to the other members of the shorter record's duplicate group
        extra = []
        for h in hits:
            for a in by_key[index[h["accession"]]["circ_key"]]:
                if a != h["accession"] and out[a]["dup_group"] == out[h["accession"]]["dup_group"]:
                    e = dict(h)
                    e["accession"] = a
                    e["shared"] = h["shared"] + " (via duplicate %s)" % h["accession"]
                    extra.append(e)
        hits.extend(extra)
        # ... and to the other members of the LONGER record's duplicate group, so that step 09 can
        # still apply the rule when the container itself is removed but an identical record is kept
        extra = []
        for h in hits:
            c = h["contained_in"]
            for b in by_key[index[c]["circ_key"]]:
                if b != c and b != h["accession"] and out[b]["dup_group"] == out[c]["dup_group"]:
                    e = dict(h)
                    e["contained_in"] = b
                    e["strand"], e["offset"] = "", ""
                    e["container_topology"] = topo(b) or "unknown"
                    e["shared"] = h["shared"] + " (container is a duplicate of %s)" % c
                    extra.append(e)
        hits.extend(extra)
    t_sub = time.time() - t_sub
    curlib.write_tsv(os.path.join(args.out_dir, "subsequence_hits.tsv"),
                     sorted(hits, key=lambda h: (h["accession"], h["contained_in"])), SUBSEQ_COLUMNS)
    if skipped_groups:
        log("sub-sequence check skipped for %d oversized groups (largest: %s)"
            % (len(skipped_groups), max(skipped_groups, key=lambda x: x[2])))
    log("sub-sequence check: %d pairs tested, %d hit rows (%d distinct contained records), %.1fs"
        % (n_pairs, len(hits), len(set(h["accession"] for h in hits)), t_sub))

    stats = {"n_records": len(rows), "n_groups": n_groups, "n_groups_with_duplicates": n_multi,
             "n_redundant_records": len(rows) - n_groups, "relations": dict(rel_counts),
             "n_unverified": n_unverified, "rotation_policy": args.rotation_policy,
             "priority": args.priority, "verify_seconds": round(t_verify, 2),
             "verify_bases": bp_verified, "subsequence_pairs_tested": n_pairs,
             "subsequence_hits": len(hits), "subsequence_seconds": round(t_sub, 2),
             "subsequence_groups_skipped": len(skipped_groups),
             "seconds": round(time.time() - t0, 2)}
    curlib.atomic_write_text(os.path.join(args.out_dir, "dedup_stats.json"), json.dumps(stats, indent=1) + "\n")
    store.close()
    if n_unverified:
        log("WARNING: %d records failed exact verification - inspect dup_groups.tsv (verified column)" % n_unverified)


if __name__ == "__main__":
    main()
