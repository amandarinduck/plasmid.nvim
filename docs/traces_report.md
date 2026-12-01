# Sanger traces: the ABIF reader and the chromatogram

plasmid.nvim v0.12. Everything below was measured in the session that wrote
it, on the eight `.ab1` files in `tests/fixtures/ab1` (1,803,930 bytes), with
Neovim 0.12.2 and Biopython 1.88.

Until now the verification loop the alignment engine was built for started
with the user converting a trace to FASTA by hand, which throws away the two
things that make it a trace: the quality values and the peaks. This track
reads the ABIF container in pure Lua, opens a trace as a record, and draws the
chromatogram — including at a difference in the alignment view, which is where
a disagreement actually gets judged.

New files:

| file | lines | what it is |
|---|---|---|
| `lua/plasmid/io/abif.lua` | 485 | the ABIF container, read-only |
| `lua/plasmid/view/chromatogram.lua` | 333 | the drawing: window, scale, canvas |
| `lua/plasmid/trace.lua` | 365 | `:DnaTrace`, the buffer, the alignment hook |
| `tests/spec/abif_spec.lua` | 344 | 13 cases |
| `tests/spec/chromatogram_spec.lua` | 411 | 10 cases |
| `tests/oracle/dump_abif.py` | 145 | the Biopython oracle |

Everything else is additive: four entries in `io/init.lua`, a `trace` block
and one pattern in `config.lua`, six highlight groups, one command in
`init.lua`, and the hook in `alignment.lua` described under *the minus strand*
below. `bio/align.lua` is untouched.

---

## 1. What the reader extracts, and what it ignores

The container is a header — `ABIF`, a version, and a 28-byte record describing
the directory — followed by the data, with the directory itself usually at the
end of the file. Each directory entry is a name, a number, an element type, an
element size, an element count, a data size, a data offset and a handle. An
entry is identified by name *and* number: `PBAS1` and `PBAS2` are different
entries. The number does not carry one meaning across the format — `AEPt1`
and `AEPt2` are the analysis end scan on the first and on the last analysis,
`RUND1`–`RUND4` are four different dates — so the reader reads no general
meaning into it, only the documented edited/called split for the three pairs
it uses (see section 3).

**Everything is decoded, not only what the chromatogram needs.** Across the
seven readable files there are 768 directory entries of twelve element types:

```
short 255   pString 179   cString 102   char 60   long 53   float 34
date 24     time 24       user 28       byte 6    thumb 2   bool 1
```

Eleven of those twelve are interpreted. `user` (type 1024) is by definition
opaque — the specification says its layout is private to whoever wrote it — so
those 28 entries keep their bytes verbatim and are listed by `:DnaRaw` as
`<N bytes of user>`, the way `io/snapgene.lua` keeps packets it does not
understand. The legacy types the specification marks unsupported (rational,
point, rect, vPoint, vRect, tag) do not occur in the corpus and have no reader
here; an entry of one of those types would also keep its bytes and be listed.

Pulled out for the record and the chromatogram: the base calls (`PBAS2`), the
per-base quality (`PCON2`), the peak position of each base in scan units
(`PLOC2`), the four dye channels (`DATA9`–`DATA12`), the dye-to-base order
(`FWO_`), and the run metadata worth showing — sample name (`SMPL`),
instrument name and serial (`MCHN`), model (`MODL`), run and collection dates
and times (`RUND1-4`, `RUNT1-4`), well (`TUBE`), lane, polymer (`GTyp`), dye
set (`DySN`), software version (`SVER`), container (`CTID`) and the sample
comment (`CMNT`). Where `PBAS1` differs from `PBAS2` both are kept.

**The inline trap.** An entry whose data is four bytes or fewer stores its
value *in* the directory record, in the four bytes the data offset would
otherwise occupy. 347 of the 768 entries do — 45% of them, including `FWO_`,
`MODL`, and most dye names. A reader that always seeks to the offset does not
fail on these; it reads four plausible-looking bytes from somewhere in the
middle of the trace data. `FWO_1` in `310.ab1` has `GATC` in its offset field,
which as an offset is 1,195,463,747 — five thousand times the length of the
file. `entry.inline` records which path was taken, and the spec asserts both
that it was taken and that it had to be.

**Text has no declared encoding.** An ABIF string is bytes.
`nonascii_encoding.ab1` has a sample comment with six bytes that are not
valid UTF-8. The reader keeps them as they are; `abif.display()` replaces any
byte that is not part of a valid UTF-8 sequence, and every control character,
with `·`, and that happens only where something is drawn. A Neovim buffer line
has to be text; the file does not.

**What is read but not interpreted further:** the `APrX`/`RMdX` analysis and
run-module XML strings (kept as text, not parsed), the electrophoresis
telemetry channels `DATA5`–`DATA8` (volts, current, power, oven temperature —
decoded as the short arrays they are, but nothing draws them), the colour
matrices (`MTRX`), the mobility and spacing parameters, and the raw
pre-processing channels `DATA1`–`DATA4`. The chromatogram draws the processed
channels `DATA9`–`DATA12`, which is what the basecaller called from.

**Not implemented:** writing ABIF; the `.fsa` fragment-analysis flavour of the
same container (a file with no `PBAS` is refused with a message naming
`.fsa` as the likely explanation rather than being half-read); Mott trimming
(Biopython's `abi-trim`); and `DATA105`–`DATA299`, the extra channels a 3530
can write.

Reading is 2.9 ms per file averaged over 70 reads of the seven readable
fixtures (250 kB and ~15,000 scans each). Drawing 100 chromatogram windows of
30 bases at 140 columns takes 129 ms.

---

## 2. Checked against Biopython

`tests/oracle/dump_abif.py` walks each file with Biopython's own
`_abi_parse_header` and writes every entry it decodes to
`tests/oracle/expected/ab1__<file>.json`, canonicalised: strings as hex,
numeric arrays inline up to 16 elements and otherwise as a sha256 of their
decimal rendering with the length and extremes. `tests/spec/abif_spec.lua`
decodes the same files in Lua and compares entry by entry. The comparison
covers the whole directory, not the handful of fields the chromatogram uses,
because the fields that are easy to get wrong are the ones nobody looks at.

| what | count | result |
|---|---|---|
| files | 8 (1.72 MB) | 7 parse, 1 refused by both |
| directory entries | 768 | **767 identical, 1 divergence** |
| entries stored inline | 347 | all identical |
| base calls | 4,912 | sha256 identical per file |
| quality values | 4,912 | sha256, min, max and sum identical per file |
| channel samples | 351,472 | sha256 identical per channel per file |
| run metadata | 7 files × 6 fields | identical (see the two trims below) |

Per file:

| file | bytes | entries | bases | quality | scans | instrument | sample name |
|---|---|---|---|---|---|---|---|
| `310.ab1` | 222,099 | 113 | 868 | q0–q0 | 9,826 | 310 | D11F |
| `3100.ab1` | 209,224 | 130 | 795 | q1–q62 | 10,303 | 3100 | 16S_S2_1387R |
| `3730.ab1` | 299,987 | 123 | 1,165 | q0–q55 | 16,302 | 3730 | 226032_C-ME-18_pCAGseqF |
| `A6_1-DB3.ab1` | 261,660 | 130 | 839 | q2–q62 | 10,014 | 3730 | A6_1-DB3 |
| `empty.ab1` | 261,522 | 123 | 5 | q0–q0 | 12,654 | 3730 | 226041_C-ME-19_pCAGseqF |
| `no_smpl1.ab1` | 253,428 | 19 | 164 | q4–q52 | 15,716 | not recorded | none |
| `nonascii_encoding.ab1` | 295,984 | 130 | 1,076 | q1–q62 | 13,053 | 3730 | 8s11-KO-F1 |
| `fake.ab1` | 26 | — | — | — | — | — | refused |

### The one divergence

`no_smpl1.ab1` stores `APXV1` — the analysis-protocol XML schema version,
which every other file writes as a two-byte cString `"2"` — with element type
13 (`bool`) and a count of 2. Biopython's `_parse_tag_data` unwraps a
single-element tuple but not a two-element one, then calls `bool()` on what
is left, so a two-element bool array becomes `True`. This reader decodes it as
the array the specification says it is, `{true, false}`. The file is wrong,
both readers do something defensible with it, and `KNOWN_DIVERGENCE` in the
spec names it so the other 767 comparisons stay exact.

### What cannot be compared

- **The container itself.** Biopython yields decoded values and nothing else:
  no element type, no element size, no data offset, and no indication of
  whether an entry was stored inline. The inline decision is therefore checked
  *indirectly* — a wrong decision produces garbage, and 347 entries agree —
  plus directly by assertion in the spec against the known values of `FWO_1`,
  `MODL1` and `DyeN1` in `310.ab1`.
- **Quality above 127.** Biopython reads `PCON` as a char array and then does
  `[ord(v) for v in data.decode()]`; `decode()` is UTF-8, so a quality byte of
  128 or more would raise `UnicodeDecodeError` there. This reader takes the
  byte. No fixture reaches it (the maximum is q62), so above 127 the two
  cannot be compared, only reasoned about.
- **The legacy element types.** rational, point, rect, vPoint, vRect and tag
  occur in neither direction in this corpus. Biopython has readers for them;
  this one does not. Nothing is known about either.
- **`user` (1024) entries.** Biopython returns `None`; this reader also
  returns no value, and additionally keeps the bytes. The 28 bytes-kept
  payloads have no Biopython counterpart to compare against.
- **The record.** `name`, `description` and `topology` are this plugin's
  decisions (section 3), not Biopython's; only the fields that mean the same
  thing in both — the sequence, its length, and the sample id — are compared.
- **Two deliberate trims.** Biopython hands back `MODL1` as `b"310 "` and
  `GTyp1` as `POP7` followed by 28 spaces, both padded by the instrument. The
  reader strips trailing whitespace because these are printed in a header; the
  spec compares after trimming the oracle the same way.
- **`abi-trim`.** Mott's trimming algorithm is not implemented, so there is
  nothing to compare.
- **The chromatogram.** Biopython draws nothing.

### A corrupt file is refused

`fake.ab1` is 26 bytes beginning `This`. Biopython raises
`ValueError: File should start with ABIF`; this reader returns
`nil, "not an ABIF trace: the file is 26 bytes, too short even for the
header"`, and `plasmid.io.read` passes that message up rather than producing
a half-filled record. Three more refusals are asserted in the spec, each
constructed from a real file so the failure is where it would really be:

```
truncated to 5 kB:     truncated ABIF file: the directory wants 3640 bytes
                       from offset 205192, the file is 5000 bytes
directory past the end: truncated ABIF file: the directory wants 3640 bytes
                       from offset 2147483647, the file is 209224 bytes
ABIF magic over zeros:  not an ABIF trace: the header's directory record is
                       tagged "····", not "tdir"
```

The directory lives at the end of an ABIF file, which is why a truncated trace
loses it entirely and why truncation is caught rather than survived.

---

## 3. What a trace record looks like

`:e read.ab1` gives a record like any other, so search, the linear view, the
alignment engine and everything else work on a read without knowing it is one.

| field | value | why |
|---|---|---|
| `name` | the sample name (`SMPL`), else the file stem | that is what the read is called on the plate and in `:DnaAlignReads`. Biopython uses the file stem for `name` and `SMPL` for `id`; a facility that names 96 files `A01.ab1 … H12.ab1` makes the file stem useless as a label |
| `id` | the file stem, always | so name and id can never swap, whatever the file carries |
| `description` | instrument, model, run date and time, then the sample comment | `ABI 3730 (ABI-3730-XL-1404-021), run 2009-12-12 09:56:53 · 1565127-C12-brodigan, thomas-10-264763806-TB01` |
| `topology` | **linear**, always | a read is one strand of one fragment that came off a capillary. There is nothing in ABIF that could make it circular, and `Record:is_circular()` is consulted by the aligner, the search and both views — claiming circular would make all three wrong |
| `alphabet` | `dna` | |
| `seq` | the basecaller's call (`PBAS2`), verbatim, case included | see below |
| `date` | `RUND1` | |
| `rec.trace` | bases, quality, peaks, four channels, the metadata, and every directory entry | |
| `rec.raw.bytes` | the whole `.ab1` | nothing is lost by opening it |

**`PBAS2`, not `PBAS1`.** For the three pairs that have one, entry 1 is the
sequence, quality or peak positions as the user left them and entry 2 is what
the basecaller called. That direction is not inferred from the suffix — the
suffix means different things on other tags — but from the documented meaning
of these three, and it is how Biopython's Abi parser reads them too, in its
own words: *"PBAS2 is base-called sequence"*, *"PCON2 is quality values of
base-called sequence"*. The oracle comparison in section 2 is against that
parser, so a reader that had the two the wrong way round would disagree with
it on `PBAS1`/`PBAS2` in `no_smpl1.ab1`, the one file where they differ, and
the spec asserts that case specifically.

The record carries the basecaller's, because that is the sequence the peaks in
the *same file* support: a chromatogram drawn under a hand-edited sequence
would be a picture of one thing captioned as another. Where they differ the
reader keeps `PBAS1` on `trace.edited` so nothing is thrown away. One fixture
differs — `no_smpl1.ab1`, where a third-party writer stored the called bases
in lower case and the edited ones in upper — and the spec asserts both that it
is the only one and that it differs only by case.

**Read-only.** ABIF is what the sequencer wrote. `plasmid.io.format` on an
abif record returns

> a trace is what the sequencer wrote; plasmid does not write ABIF. Save as
> .fasta or .gb instead.

`:w copy.fasta` and `:w copy.gb` convert through the existing writers; `:w` on
the trace itself is refused before anything opens the file, and the spec
checks that the `.ab1` on disk is byte-for-byte unchanged afterwards.
`:DnaRaw` on a trace lists the whole directory instead of the file's bytes.

**An empty trace is still a trace.** `empty.ab1` is a run where the basecaller
found five bases, all `N`, in 12,654 scans. It opens, draws, and reports five
bases — rather than being treated as an error, which it is not.

---

## 4. The chromatogram

`:DnaTrace [base]` opens a window of `trace.bases` (default 30) bases around
the given base, drawn on the same braille canvas as the circular map and the
genome ring. Top to bottom: a two-row quality bar chart, the called bases on
their own peak columns, a ruler, then twelve rows of dye traces with a dotted
axis at zero. `h`/`l` move a base, `{`/`}` a window, `+`/`-` widen and narrow
it, `gg`/`G` go to the ends, `<CR>` centres on the base under the cursor.

A base is drawn in the cell its own peak scan maps to, not at an even spacing:
the window covers scans `PLOC[from] - s/2` to `PLOC[to] + s/2`, where `s` is
the median peak spacing (13 scans in `3730.ab1`), and that scan range maps
linearly onto the dot columns. Peaks crowd and spread along a read, and the
picture shows that. Where more than one sample falls in a dot column the
largest is drawn rather than the mean: at thirty bases across a terminal a
sharp peak is one or two samples wide, and averaging would shave the very
thing the picture is read for.

### The vertical scale

Fluorescence is not calibrated — not between runs, not between capillaries,
and not along one read, where the signal decays and the basecaller rescales as
it goes. There is no absolute unit to draw against, so two scales are honest
and they answer different questions:

- **window** (the default, `trace.scale`): the tallest sample *inside this
  window* is full height. A weak region stays legible, and the relative
  heights of the four dyes — which is what decides whether a peak is mixed —
  are read correctly.
- **trace**: the tallest sample *anywhere in the read* is full height, so one
  window can be compared with another and a dying signal looks like one.

`s` switches. Whichever is in force, the header prints the number the top of
the picture corresponds to **and** the other one, because a picture whose
scale is not stated is not a measurement:

```
bases 286–315 of 1165  ·  vertical scale 0–1,581, this window's tallest
sample (whole trace is 2,544)
```

A sample above the ceiling is clipped at the top rather than drawn off the
canvas, and the count is appended to the same line. This is rare but real: the
ceiling is measured over `[scan_from, scan_to]`, while each dot column is
drawn from the largest sample in the half-column either side of it, so the two
end columns can reach one sample beyond the measured range. Sweeping both
scales across all seven traces every seventh base — 1,408 windows — five
windows clip exactly one sample each. The line says so when it happens, which
is the point of counting.

Quality bars are *not* rescaled. They run against a fixed ceiling of 60,
because a phred value means the same thing everywhere and a chart that
rescaled per window would make a run of q20 look like a run of q60. Bars are
coloured at q20 and q40.

### Mixed peaks

A mixed peak — two dyes at one scan, the signature of a heterozygote or a
mixed template — has to be visibly a mixed peak. Each dye is its own polyline
in its own colour (the same `PlasmidBaseA/C/G/T` groups the linear view
colours residues with), never a filled or stacked area, so two peaks at one
position are two curves of comparable height crossing the same column. An
ambiguous call is drawn in `PlasmidTraceMixed` rather than a base colour, and
the header gives the ratio of the second-tallest channel to the tallest at the
called base: a clean call is a few percent, a heterozygote around a half, a
50/50 mixed template approaches one.

`3730.ab1` opens `GGGCGAGCKYYAY` — the basecaller itself called four ambiguity
codes in the first thirteen bases. Measured at their peaks:

```
K9  G/T 0.70    Y10 C/T 0.47    Y11 C/T 0.61    Y13 T/C 0.97
```

and base 500, a clean call, is 0.01. The spec asserts that every ambiguous
call in that window has a ratio ≥ 0.4, that the two tallest channels are the
two bases the IUPAC code stands for, and that the clean base is below 0.2.

### What the picture says about itself

`310.ab1` is an ABI PRISM 310 of 2009 that writes a `PCON` entry of the right
length full of zeros rather than omitting it. "No quality" and "quality zero"
are different claims, so the view tells them apart and says which:

> every quality value in this file is zero: this basecaller stored none, so
> the bar row is empty

---

## 5. The trace under an alignment, and the minus strand

In the alignment view, `gt` opens the chromatogram at the difference under the
cursor. It is live whenever the query came from a `.ab1` and silent otherwise.

The hook in `alignment.lua` is four marked touch-points and no logic:
`place_read` carries the read's record on its row, `align_context` takes and
stores a `query_rec`, its two callers pass it, and `set_keymaps` ends with
`require("plasmid.trace").attach(b)`, which adds a keymap when the query has a
trace and returns `false` when it does not. Nothing else in `alignment.lua`
changed and `bio/align.lua` was not touched.

### The hard case

`plasmid.alignment` places a read by aligning its reverse complement when that
scores better, and then shows the query reverse-complemented with coordinates
running along that strand. **The trace does not reverse.** A peak belongs to
the base the instrument called, which is on the read's own strand. So for an
`n`-base read placed on the minus strand, query position `p` is read base
`n - p + 1`, and the base the chromatogram shows there is the *complement* of
the one on the alignment row. Showing the complement's position instead would
put the reader in front of a peak for a base that was never called.

Both facts are printed, so the swap can be seen rather than assumed:

```
 base 300 of 1165: C  ·  q55  ·  scan 3650  ·  C 829  T 0  A 0  G 0  ·  second/first 0.00
 minus strand: the alignment shows G at query 866; the trace is base 300 of the read, called C
```

### How it was checked

`chromatogram_spec.lua` builds the case from the real trace rather than
asserting against a remembered answer.

1. It finds a base of `3730.ab1` that is called *cleanly* — unambiguous,
   q ≥ 40, and the tallest dye at its own peak is the dye of the base that was
   called, with a second/first ratio below 0.15. (It lands on base 300: C,
   q55, C 829 against T 0, A 0, G 0.) The check is only meaningful at a base
   whose peak can be recognised, so the base is chosen by measurement.
2. It builds a reference: the read with that one base changed to another,
   reverse-complemented, between two 60-base flanks — 1,285 bp.
3. It opens the reference as a FASTA buffer and runs `:DnaAlign` on the
   `.ab1` file.
4. It then asserts, in order: `aln.strand == -1`; exactly one difference;
   `#aln.query_seq == #trace.bases` (the mapping is only valid if the aligned
   query is the whole read); the query position of the difference is
   `n - i + 1` (866 of 1,165); `Tr.read_index` returns `i` (300); the base
   there is the called base `C`; the base the alignment row shows is its
   complement `G`; and — the point of the whole exercise — that those two are
   **not** the same, so a reader that silently used the query base would fail
   this test.
5. It then asserts on the drawing itself: the tallest channel at that base's
   peak is the called base's dye; the chromatogram opens centred on base 300;
   the header contains `minus strand` and `called C`; and the letter actually
   drawn in the marked cell of the base row is `C`.

A plus-strand control runs the same construction without the reverse
complement and asserts `read_index == query_pos` and that the shown and called
bases are then the same.

`docs/screenshots/trace_alignment.png` is that case in a real terminal.

---

## 6. What the specs cover

**`abif_spec.lua`, 13 cases** — corpus size; the 768-entry oracle comparison;
the inline-value path (63 of the 113 entries of `310.ab1`, and that the offset
field of an inline entry is not a usable offset); record fields against the
oracle; quality and peaks (including that peak positions are strictly
increasing, which a basecaller guarantees and a mis-parse does not); the four
channels against the oracle by sha256; the run metadata; called vs. edited
calls; four refusals and that none of them reaches a record; non-UTF-8 text
kept and sanitised; read-only; detection by content and by extension; and
`:DnaRaw`'s listing including the entries whose type is not interpreted.

**`chromatogram_spec.lua`, 10 cases** — window clamping at both ends and the
half-base scan padding; the vertical scale recomputed independently from the
channel arrays under both modes, plus that both numbers appear in the line the
reader sees, and that the five of 1,408 swept windows that clip a sample say
so; base-to-column mapping recomputed from the peak scans for 180 base calls
across six traces, and that the letters across the row spell the window's own
subsequence; mixed peaks; quality bars (a better window draws more bar; the
all-zero file draws none and says why); every fixture rendered at three
positions; `:e` on a `.ab1` giving a working record, `:DnaTrace` drawing it,
and `:w` on it refused with the file left byte-for-byte unchanged; the
plus-strand and minus-strand cases above; and the message a record with no
trace gets.

**Suite:** 496 specs, 23 of them new, pass in both sequence layouts:

```
nvim -l tests/run.lua                        496 passed, 0 failed (168271 ms)
PLASMID_TEST_GROUP=0 nvim -l tests/run.lua   496 passed, 0 failed (191346 ms)
```

**Fixtures.** The eight `.ab1` files are committed rather than fetched on
demand: 1.72 MB for all eight, the largest 293 kB, the same order as the
SnapGene fixtures already in the tree (`sgffp_legacy_v13.dna` is 218 kB), and
committing them is what lets the suite run offline against real instrument
output instead of something synthetic. `tests/tools/fetch_ab1.sh` rebuilds the
corpus from Biopython's `Tests/Abi` and records its provenance, and
`tests/fixtures/ab1/README.md` says what each file is there for.

---

## 7. What could not be done

- **The `.fsa` flavour.** Fragment analysis uses the same container with no
  `PBAS` entry. Such a file is refused with a message naming `.fsa` as the
  likely reason rather than being read as a zero-base trace. Reading it
  properly means a different view — peaks against size standards, not base
  calls — and that is not this track.
- **Quality above 127 is untested against Biopython** for the reason in
  section 2; the reader handles it, nothing proves so.
- **Basecalling.** The reader shows what the instrument called. It does not
  re-call bases from the channels, and so it cannot disagree with the
  basecaller about where a peak is or what it was.
- **The secondary/primary ratio is measured at the called base's peak scan
  only**, not integrated over the peak. For a shoulder offset from the peak
  maximum, that number understates the mixture; the curves still show it, but
  the single number does not.
- **No Mott trimming**, no per-base confidence shading of the sequence in the
  linear view, and no quality track beside the alignment rows — the second
  track is doing quality-aware placement, and putting a competing version of
  it here would have been worse than leaving the hook.
- **`:DnaRaw` on a trace** lists the directory and the decoded values, but
  does not pretty-print the `APrX`/`RMdX` XML payloads the way the SnapGene
  dump prints its XML packets. They are long and the value of doing so was not
  obvious enough to spend the lines on.
