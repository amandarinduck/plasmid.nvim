"""Generate oracle JSON from Biopython's Abi parser for every .ab1 fixture.

Development-only: the plugin never depends on Python. The JSON written here is
committed to tests/oracle/expected/ and tests/spec/abif_spec.lua compares the
pure-Lua reader against it, entry by entry.

    python tests/oracle/dump_abif.py

Every directory entry Biopython decodes is written out, not just the ones the
plugin interprets, so the comparison covers the whole container and not only
the fields the chromatogram happens to need. Long values are compared by
sha256 of a canonical rendering rather than inline, because four channels of
sixteen thousand samples do not belong in a JSON file.
"""

import hashlib
import json
import pathlib
import warnings

from Bio import SeqIO
from Bio.SeqIO.AbiIO import _abi_parse_header, _HEADFMT
import struct

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIX = ROOT / "fixtures" / "ab1"
OUT = ROOT / "oracle" / "expected"
OUT.mkdir(parents=True, exist_ok=True)

INLINE_LIMIT = 16  # elements shown in full; longer values are hashed


def sha(s):
    return hashlib.sha256(s.encode() if isinstance(s, str) else s).hexdigest()


def canon(value):
    """A canonical JSON form the Lua side can reproduce exactly.

    Strings become hex (an ABIF string is bytes with no declared encoding, and
    one fixture's sample comment is not valid UTF-8, so hex is the only form
    that survives the trip through JSON). Numeric arrays shorter than
    INLINE_LIMIT are written out; longer ones become the sha256 of their
    values joined with commas, plus the length and the extremes, so a
    mismatch says something about where it is.
    """
    if value is None:
        return {"kind": "none"}
    if isinstance(value, bytes):
        if len(value) <= 64:
            return {"kind": "bytes", "hex": value.hex(), "n": len(value)}
        # hashed as hex, not as raw bytes: the Lua side hashes with
        # vim.fn.sha256, and a Lua string with an embedded NUL reaches Vim as
        # a Blob rather than a string
        return {"kind": "bytes", "sha256": sha(value.hex()), "n": len(value)}
    if isinstance(value, bool):
        return {"kind": "bool", "v": value}
    if isinstance(value, str):
        return {"kind": "str", "v": value}
    if isinstance(value, (int, float)):
        value = (value,)
    if isinstance(value, tuple):
        nums = list(value)
        d = {"kind": "nums", "n": len(nums)}
        if len(nums) <= INLINE_LIMIT or not all(isinstance(x, int) for x in nums):
            # floats are written out rather than hashed: there is no decimal
            # rendering Python and Lua are guaranteed to agree on
            d["v"] = nums
        else:
            d["sha256"] = sha(",".join("%d" % x for x in nums))
            d["first"] = nums[0]
            d["last"] = nums[-1]
            d["min"] = min(nums)
            d["max"] = max(nums)
        return d
    raise AssertionError("unhandled value type %r" % type(value))


def entries(path):
    """Every directory entry, as Biopython's own header walk yields them."""
    out = {}
    with open(path, "rb") as fh:
        assert fh.read(4) == b"ABIF"
        header = struct.unpack(_HEADFMT, fh.read(struct.calcsize(_HEADFMT)))
        for name, number, data in _abi_parse_header(header, fh):
            out[name + str(number)] = canon(data)
    return out


def dump(path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rec = SeqIO.read(str(path), "abi")
    seq = str(rec.seq)
    qual = rec.letter_annotations.get("phred_quality")
    a = rec.annotations
    d = {
        "file": path.name,
        "id": rec.id,
        "name": rec.name,
        "description": rec.description,
        "length": len(seq),
        "sequence": seq if len(seq) <= 64 else None,
        "sha256": sha(seq),
        "quality": {
            "n": len(qual),
            "sha256": sha(",".join(str(q) for q in qual)),
            "min": min(qual),
            "max": max(qual),
            "sum": sum(qual),
            "first": qual[:8],
        } if qual else None,
        "run_start": a["run_start"],
        "run_finish": a["run_finish"],
        "machine_model": a["machine_model"].decode("latin-1") if a["machine_model"] else None,
        "sample_well": a["sample_well"].decode("latin-1") if a["sample_well"] else None,
        "dye": a["dye"].decode("latin-1") if a["dye"] else None,
        "polymer": a["polymer"].decode("latin-1") if a["polymer"] else None,
        "entries": entries(path),
    }
    d["n_entries"] = len(d["entries"])
    return d


def main():
    files = sorted(FIX.glob("*.ab1"))
    assert files, "no .ab1 fixtures; run tests/tools/fetch_ab1.sh first"
    total = 0
    for path in files:
        try:
            data = dump(path)
        except Exception as exc:  # fake.ab1 is 26 bytes of nothing
            data = {"file": path.name, "error": f"{type(exc).__name__}: {exc}",
                    "size": path.stat().st_size}
        out = OUT / ("ab1__" + path.name + ".json")
        out.write_text(json.dumps(data, indent=1, sort_keys=True) + "\n")
        n = data.get("n_entries", 0)
        total += n
        print(f"{path.name:<24} {n:>4} entries  {data.get('length', '-'):>6} bases"
              f"  -> {out.relative_to(ROOT)}")
    print(f"{len(files)} files, {total} directory entries")


if __name__ == "__main__":
    main()
