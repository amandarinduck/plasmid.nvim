"""Recompute the consensus from the placements alone and compare.

    nvim -l tests/tools/consensus_dump.lua dump.json
    python tests/tools/consensus_check.py dump.json

The dump carries, per placed read, the residues in the orientation they were
aligned in, the scores in that same orientation, the reference position the
alignment starts at and the alignment's operation list. That is enough to
rebuild the per-position table from scratch, which is what this script does:
nothing is read from the consensus the plugin produced except to compare
against it at the end.

This is a second implementation, not a reimplementation: it is written from
the description of the rules (a base votes its score, capped and floored; the
winner is the allele with the most evidence, ties to the reference base then
to the one more reads saw then by letter; the margin is the difference to the
runner-up) rather than from the Lua.
"""

import json
import sys
from collections import defaultdict


def walk(p, length, circular):
    """Yield (ref_pos, base, qual) for every reference position the read covers,
    and ("ins", after_pos, inserted_seq, qual) for every insertion."""
    seq, qual = p["seq"], p.get("qual")
    i, j = p["ref_start"], p["query_start"]
    first = last = None
    for op in p["ops"]:
        kind, n = op["op"], op["n"]
        if kind == "M":
            for k in range(n):
                yield ("base", i + k, seq[j + k - 1].upper(), qual[j + k - 1] if qual else None)
                first = i + k if first is None else first
                last = i + k
            i, j = i + n, j + n
        elif kind == "D":
            a = qual[j - 2] if qual and j - 2 >= 0 else None
            b = qual[j - 1] if qual and j - 1 < len(qual) else None
            gq = min(a, b) if (a is not None and b is not None) else (a if a is not None else b)
            for k in range(n):
                yield ("base", i + k, "-", gq)
                first = i + k if first is None else first
                last = i + k
            i += n
        else:
            lo = None
            if qual:
                lo = min(qual[j - 1 + k] for k in range(n))
            yield ("ins", i - 1, seq[j - 1:j - 1 + n].upper(), lo)
            j += n
    yield ("span", first, last, None)


def build(ds, defaults):
    L, circular = ds["length"], ds["circular"]
    ref = ds["reference"].upper()
    assumed = defaults["assumed_qual"]
    cap, floor = defaults["max_qual"], defaults["min_qual"]
    min_score, min_minor, minor_qual = (defaults["min_score"], defaults["min_minor"],
                                        defaults["minor_qual"])

    def wrap(p):
        return (p - 1) % L + 1 if circular else p

    def vote(q):
        v = assumed if q is None else q
        return max(floor, min(cap, v))

    cols = {}
    ins_sites = {}
    spans = []
    no_quality = 0
    for p in ds["placements"]:
        if not p.get("qual"):
            no_quality += 1
        strand = -1 if p["strand"] == -1 else 1
        for item in walk(p, L, circular):
            if item[0] == "span":
                if item[1] is not None:
                    spans.append((item[1], item[2]))
                continue
            if item[0] == "base":
                _, pos, base, q = item
                w = wrap(pos)
                if w < 1 or w > L:
                    continue
                c = cols.setdefault(w, {"cov": 0, "fwd": 0, "rev": 0, "alleles": {}})
                c["cov"] += 1
                c["fwd" if strand == 1 else "rev"] += 1
                a = c["alleles"].setdefault(base, {"n": 0, "fwd": 0, "rev": 0, "qsum": 0,
                                                   "maxq": None})
                a["n"] += 1
                a["fwd" if strand == 1 else "rev"] += 1
                a["qsum"] += vote(q)
                if q is not None and (a["maxq"] is None or q > a["maxq"]):
                    a["maxq"] = q
            else:
                _, after, s, q = item
                w = wrap(after)
                if w < 1 or w > L:
                    continue
                site = ins_sites.setdefault(w, {"alleles": {}, "with": 0, "with_q": 0})
                a = site["alleles"].setdefault(s, {"n": 0, "fwd": 0, "rev": 0, "qsum": 0})
                a["n"] += 1
                a["fwd" if strand == 1 else "rev"] += 1
                a["qsum"] += vote(q)
                site["with"] += 1
                site["with_q"] += vote(q)

    out = {}
    variants, discordant, uncovered = [], [], []
    run_start = None
    seq_parts = []
    covered = depth_sum = 0
    for pos in range(1, L + 1):
        c = cols.get(pos)
        rbase = ref[pos - 1]
        if not c:
            seq_parts.append("N")
            if run_start is None:
                run_start = pos
            continue
        if run_start is not None:
            uncovered.append({"from": run_start, "to": pos - 1})
            run_start = None
        covered += 1
        depth_sum += c["cov"]
        order = sorted(c["alleles"].items(),
                       key=lambda kv: (-kv[1]["qsum"], kv[0] != rbase, -kv[1]["n"], kv[0]))
        best_b, best = order[0]
        second = order[1][1] if len(order) > 1 else None
        score = round(best["qsum"] - (second["qsum"] if second else 0))
        one_strand = (c["fwd"] > 0 and c["rev"] > 0) and (best["fwd"] == 0 or best["rev"] == 0)
        entry = {"cov": c["cov"], "fwd": c["fwd"], "rev": c["rev"], "base": best_b,
                 "score": score, "support": best["n"], "one_strand": one_strand,
                 "disagree": False, "confidence": None,
                 "alleles": {b: {"n": a["n"], "fwd": a["fwd"], "rev": a["rev"],
                                 "qsum": a["qsum"]} for b, a in c["alleles"].items()}}
        if second is not None:
            entry["disagree"] = bool(second["n"] >= min_minor
                                     or (second["maxq"] is not None and second["maxq"] >= minor_qual))
            if entry["disagree"]:
                discordant.append(pos)
        if best_b != rbase:
            entry["confidence"] = ("single read" if c["cov"] == 1
                                   else "weak" if score < min_score
                                   else "one strand" if one_strand
                                   else "confirmed")
            variants.append(pos)
        seq_parts.append(best_b)
        out[pos] = entry
    if run_start is not None:
        uncovered.append({"from": run_start, "to": L})

    insertions = []
    for pos, site in sorted(ins_sites.items()):
        spanning = 0
        for a, b in spans:
            if circular:
                covers = (pos - a) % L <= (b - a) - 1
            else:
                covers = a <= pos and pos + 1 <= b
            if covers:
                spanning += 1
        without = max(0, spanning - site["with"])
        best_s = max(site["alleles"].items(), key=lambda kv: kv[1]["qsum"])
        insertions.append({"pos": pos, "seq": best_s[0], "n": best_s[1]["n"],
                           "fwd": best_s[1]["fwd"], "rev": best_s[1]["rev"],
                           "without": without,
                           "called": site["with_q"] > without * assumed,
                           "score": round(site["with_q"] - without * assumed)})

    stats = {"reads": len(ds["placements"]), "reads_without_quality": no_quality,
             "covered": covered, "variants": len(variants), "discordant": len(discordant),
             "insertions": len(insertions), "uncovered": L - covered}
    return {"columns": out, "variants": variants, "discordant": discordant,
            "insertions": insertions, "uncovered": uncovered,
            "sequence": "".join(seq_parts), "stats": stats}


def compare(name, mine, theirs, L):
    bad = []
    tcols = theirs["columns"]
    for pos in range(1, L + 1):
        a = mine["columns"].get(pos)
        b = tcols.get(str(pos))
        if (a is None) != (b is None):
            bad.append(f"{pos}: covered {a is not None} here, {b is not None} there")
            continue
        if a is None:
            continue
        for k in ("cov", "fwd", "rev", "base", "score", "support"):
            if a[k] != b[k]:
                bad.append(f"{pos}.{k}: {a[k]} != {b[k]}")
        if a["disagree"] != b["disagree"]:
            bad.append(f"{pos}.disagree: {a['disagree']} != {b['disagree']}")
        if a["one_strand"] != b["one_strand"]:
            bad.append(f"{pos}.one_strand: {a['one_strand']} != {b['one_strand']}")
        if (a["confidence"] or "") != (b.get("confidence") or ""):
            bad.append(f"{pos}.confidence: {a['confidence']} != {b.get('confidence')}")
        if a["alleles"] != b["alleles"]:
            bad.append(f"{pos}.alleles: {a['alleles']} != {b['alleles']}")
    if mine["variants"] != theirs["variants"]:
        bad.append(f"variants: {mine['variants']} != {theirs['variants']}")
    if mine["discordant"] != theirs["discordant"]:
        bad.append(f"discordant: {mine['discordant']} != {theirs['discordant']}")
    if mine["sequence"] != theirs["sequence"]:
        first = next(i for i, (x, y) in enumerate(zip(mine["sequence"], theirs["sequence"]))
                     if x != y)
        bad.append(f"sequence differs first at {first + 1}")
    if len(mine["insertions"]) != len(theirs["insertions"]):
        bad.append(f"insertion sites: {len(mine['insertions'])} != {len(theirs['insertions'])}")
    else:
        for x, y in zip(mine["insertions"], theirs["insertions"]):
            for k in ("pos", "seq", "n", "fwd", "rev", "without", "called", "score"):
                if x[k] != y[k]:
                    bad.append(f"insertion {x['pos']}.{k}: {x[k]} != {y[k]}")
    checked = sum(1 for p in range(1, L + 1) if mine["columns"].get(p))
    return checked, bad


def digest(ds, mine):
    """The part of the result a reader acts on, in the shape the Lua suite
    compares against (tests/tools/consensus_data.lua, D.digest)."""
    L = ds["length"]
    depth, score, conf = [], [], []
    for pos in range(1, L + 1):
        c = mine["columns"].get(pos)
        depth.append(c["cov"] if c else 0)
        score.append(c["score"] if c else 0)
        if not c:
            conf.append("")
        else:
            conf.append(c["confidence"] or ("disagree" if c["disagree"] else ""))
    return {"sequence": mine["sequence"], "variants": mine["variants"],
            "discordant": mine["discordant"], "uncovered": mine["uncovered"],
            "insertions": mine["insertions"], "depth": depth, "score": score,
            "confidence": ",".join(conf), "stats": mine["stats"]}


def main(path, oracle_path=None):
    doc = json.load(open(path))
    total, failed = 0, 0
    oracle = {"note": "computed by tests/tools/consensus_check.py from the placements alone",
              "sets": {}}
    for ds in doc["datasets"]:
        mine = build(ds, doc["defaults"])
        oracle["sets"][ds["name"]] = digest(ds, mine)
        checked, bad = compare(ds["name"], mine, ds["consensus"], ds["length"])
        total += checked
        failed += len(bad)
        print(f"{ds['name']}\t{ds['length']} {'circular' if ds['circular'] else 'linear'}"
              f"\t{len(ds['placements'])} reads\t{checked} positions checked"
              f"\t{len(bad)} disagreements")
        for line in bad[:10]:
            print("   ", line)
    print(f"total\t{total} positions\t{failed} disagreements")
    if oracle_path:
        with open(oracle_path, "w") as fh:
            json.dump(oracle, fh, sort_keys=True)
        print(f"wrote {oracle_path}")
    return 1 if failed else 0


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--oracle=")), None)
    sys.exit(main(args[0] if args else "consensus_dump.json", out))
