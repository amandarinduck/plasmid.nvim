# Quality, trimming, and a consensus across a run of reads

v0.12 track: what a phred score is used for, how a read's unreliable ends are
trimmed before it is placed, and what a set of placed reads says the molecule
is. Everything below was measured in the session that wrote it; the commands
that produce each number are named beside it.

Suite: **500 passed, 0 failed** in 155.5 s with the default sequence layout
and **500 passed, 0 failed** in 156.0 s with `PLASMID_TEST_GROUP=0`
(Neovim 0.12.2, `nvim -l tests/run.lua < /dev/null`). 473 of those specs
existed before this track; 27 are new (11 in `quality_spec`, 16 in
`consensus_spec`).

---

## 1. What a quality score is used for

A phred score is `Q = -10 log10 P(the base call is wrong)`. Q20 is one error
in a hundred, Q30 one in a thousand. A capillary read is unusable for the
first twenty-odd bases, good for several hundred in the middle, and decays at
the 3' end as the peaks broaden and merge. The scores are the only honest
record of where that read can be believed, and this track uses them for three
things and no others. The list is written at the head of
`lua/plasmid/bio/quality.lua`, which is where it is meant to be read.

| use | what happens | where |
| --- | --- | --- |
| **trimming** | the unreliable ends are cut off before the read is placed, because aligning noise against a reference invents differences that are not in the molecule. The cut is reported, never silent, and the untrimmed extent is reported beside it. | `Q.trim`, `AL.prepare_query` |
| **the claim** | a difference under `quality.good` (Q20) is a weaker claim than the same change in clean sequence. It is shown with its score and marked `low`, and dimmed in the difference list — a reason to look at the trace, not a reason to hide the base. | `Q.annotate`, `AL.quality_tag` |
| **the vote** | in a consensus, a base votes with its score. Q is a log probability, so adding scores for the same base multiplies independent likelihoods, and the margin between the winner and the runner-up is itself in phred units. | `CO.build` |

Quality is **not** used to drop a read, to reject a placement, or to weight the
alignment's own scoring matrix. A read that aligns badly is still reported as
unplaced for the reasons it was before (`align.min_identity`,
`align.min_coverage`); quality does not get a vote on that.

**A read with no quality at all behaves exactly as it did in v0.11.** It is
not trimmed (`t.method == "none"`, `t.quality == false`), its differences carry
no `qual` and no `weak` flag, and the alignment view shows what it always
showed. In a consensus every one of its bases votes `quality.assumed` (Q20) and
the view says how many reads that number was invented for. That is the only
place a number is invented, and it is invented visibly.
`consensus_spec :: a_read_with_no_quality_votes_the_assumed_score` and
`quality_spec :: quality_changes_nothing_for_a_read_that_has_none` hold that
line.

### Where quality comes from, and the merge with the ABIF track

This track reads quality off **`rec.quality`**: an array of integers, one per
base of `rec.seq`, in the record's own 5'→3' orientation. Nothing in
`bio/quality.lua`, `bio/consensus.lua` or `consensus.lua` knows or cares which
reader produced it. `Q.of(rec)` returns it, and **refuses an array whose length
does not match the sequence** — an array silently off by a base is worse than
none (`quality_spec :: scores_that_do_not_line_up_with_the_residues_are_refused`).

That is the whole contract with the ABIF track. When
`lua/plasmid/io/abif.lua` lands and sets `rec.quality` on the record it
returns, `:DnaAlign read.ab1`, `:DnaAlignReads run/*.ab1` and
`:DnaConsensus run/*.ab1` become quality-aware with no further change here.
No file in `lua/plasmid/io/` was touched by this track.

Because there is no ABIF reader yet, a second source was needed to exercise
the path end to end: a **Phred `.qual` sidecar** beside a FASTA
(`reads.fa.qual` or `reads.qual`), which is what capillary facilities have
sent beside FASTA for as long as they have sent FASTA and what Biopython calls
the `qual` format. `Q.parse_qual` and `Q.sidecar` live in the quality module,
not in `plasmid.io`: they answer "are there scores for this read", which is a
quality question, not a sequence-format question. A record that already
carries `rec.quality` wins; a sidecar whose length disagrees with the residues
is ignored.

---

## 2. Trimming

### The algorithm, and why this one

**Richard Mott's algorithm**, as `phred` runs it and as Biopython's `abi-trim`
implements it. Each base is given the score `cutoff - P(error)`, which is
positive while the base is better than the cutoff and negative when it is
worse; the kept stretch is the contiguous run whose running sum is highest. It
is a maximum-subarray problem, so one pass finds the answer.

It was chosen because it is the algorithm the ABI tooling uses. A read trimmed
here and the same read trimmed by the facility's own software should start and
end at the same base, and that is a claim that can be checked — which §5 does.

A sliding-window alternative is also implemented (`quality.method = "window"`):
walk in from each end until `window` consecutive bases average
`window_min_qual` or better. It reacts more sharply to one dirty patch with
clean sequence beyond it, which is sometimes what is wanted. It is not the
default because nothing standard defines its parameters.

### Defaults and their provenance

| key | default | where it comes from |
| --- | --- | --- |
| `quality.method` | `"mott"` | the algorithm phred and `abi-trim` use |
| `quality.cutoff` | `0.05` | phred's own default error-probability cutoff, i.e. Q13; the literal in `Bio/SeqIO/AbiIO.py::_abi_trim` |
| `quality.min_length` | `20` | `segment = 20` in the same function: shorter reads are returned untrimmed |
| `quality.window` | `10` | this implementation's choice |
| `quality.window_min_qual` | `20` | this implementation's choice (Q20 = `quality.good`) |
| `quality.good` | `20` | one error in a hundred, the conventional line between a base you argue from and one you check |
| `quality.assumed` | `20` | the score a base with no score votes in a consensus |

`trim=mott|window|none` on `:DnaAlign`, `:DnaAlignReads` and `:DnaConsensus`
overrides `quality.method` for that run.

### Two warts copied deliberately

Biopython's implementation has two quirks that are not in Mott's description,
and this implementation copies both so the two agree exactly:

* the running sum starts at zero **after** the first base, so base 1 is always
  outside the kept stretch;
* the end is the index of the highest running sum taken as an **exclusive**
  bound, so the last base of the stretch is dropped too.

On a real capillary read both bases are noise anyway. On a synthetic read of
uniform quality it means a perfect 600-base read comes back as 2..599. Both are
documented at `Q.mott`.

### The trimmed region is not thrown away

A trimmed read is placed by its good part, and the view says so in two lines:

```
 mott-trimmed to 31..569 of 600 bp (30 cut at 5', 31 at 3'); mean Q14 over the read, Q40 over the kept part
 the untrimmed read would reach SYNPUC19CV 401..1000 (30 bp before the placement, 31 after); trim=none aligns it
```

(a 600 bp read off pUC19 with 30 Q4 bases at each end and Q40 in between,
placed at 431..969. Note the mean over the whole read is Q14, not the Q36 the
scores themselves average to: the mean is taken over error probabilities, so
one hopeless stretch is not cancelled by a clean one.)

The second line is an extrapolation along the reference — the trimmed bases
were not aligned, which is the point of trimming them — and it is labelled as
the read's full extent rather than used for anything. `trim=none` places the
whole read. The read table in `:DnaAlignReads` carries both numbers in
separate columns (`placed` and `of`) plus the mean quality of the kept part, so
a short placement off a long read reads as trimming rather than as a short
read.

When trimming keeps nothing at all — which happens, see `310.ab1` in §5 — the
read is **not** discarded. `t.empty` is set, the whole read is used, and the
view says `mott trimming keeps nothing, so the whole read is used`.

---

## 3. Quality-aware placement and the difference list

`:DnaAlign` and `:DnaAlignReads` now place the **trimmed** read.
`AL.prepare_query` cleans the residues, refuses mismatched scores, trims, and
hands back the kept residues with their scores; `AL.oriented_quality` reverses
the scores for a minus-strand placement, because the aligned string is the
reverse complement and a per-base array has to follow it.

`plasmid.bio.align.M.differences` gained one field, `qpos`: the index in the
query **as it was aligned** that each difference corresponds to — the first
substituted or inserted base, and for a deletion the query base that follows
the gap. That is the only change to the engine, and it is what makes a
difference addressable in a quality array.

From it, `Q.annotate` attaches to every difference:

* `qual` — the lowest phred score behind it. A substitution is judged by its
  own bases, an insertion by the inserted bases, and a deletion by the two
  bases that **flank** the gap, because the deleted base has no call of its own
  and the claim rests on its neighbours.
* `qual_mean` — the mean over error probabilities, not over scores.
* `weak` — `qual < quality.good`.

The difference list then reads (a 600 bp read off pUC19 with two planted
substitutions, one in a Q40 stretch and one in a Q9 stretch):

```
 differences (2)
  1  500 T>C  [Q40]
  2  920 A>G  [Q9 low]

  1 of 2 differences is under Q20, where the read is not to be trusted without looking at the trace
```

The weak line is dimmed (`PlasmidAlignLowQual`) **whatever it would do to the
protein**: the first question about a Q9 base is whether it is there at all,
not what it would change. The read table in `:DnaAlignReads` carries the same
count across the whole run, beside how much each read's trimming cut.

---

## 4. The consensus

`:DnaConsensus {file|glob}...` places every read exactly as `:DnaAlignReads`
does — the same `AL.place_read`, so the two views can never disagree about
where a read sits (`consensus_spec ::
placing_a_read_here_and_in_the_read_table_gives_the_same_answer`) — and pools
them per reference position.

### How quality weighs in

Each read contributes at most one observation per reference position. The base
votes with its phred score, capped at `consensus.max_qual` (60) and floored at
`consensus.min_qual` (3). The cap stops one instrument's optimistic Q60 from
outvoting a crowd; the floor keeps a hopeless base from voting at all without
making its vote negative, which phred scores cannot express.

The winner is the allele with the largest summed score. **`margin` is the
winner's sum minus the runner-up's** — a log-odds ratio in phred units,
because summing Q over independent observations of the same base is summing
log probabilities. A call needs `consensus.min_score` (Q20) to be called
confident.

Ties go to the reference base, then to the allele more reads saw, then by
letter, so the same reads always give the same answer.

This arithmetic is visible in the spec: one Q40 read calling A against one Q12
read calling G gives A by a margin of Q28; reverse the scores and G wins by
Q28. Two Q15 reads calling G lose to one Q35 read calling A (30 against 35);
raise them to Q30 and they carry it (60 against 35, margin Q25).

### How strand weighs in

**Strand is counted, never weighted.** A disagreement seen on both strands is
a different claim from one seen on a single read — a compression or a dye blob
is strand-specific — but there is no defensible number for *how much* more.
Inventing one would be the kind of silent approximation this codebase is
supposed to refuse. So the strand counts are carried to the call and reported,
and the verdict names the distinction:

| verdict | when |
| --- | --- |
| `confirmed` | depth ≥ 2, margin ≥ `min_score`, and not resting on one strand |
| `one strand` | both strands reach the position, but every read supporting the winner is on one of them |
| `weak` | margin below `min_score` |
| `single read` | depth 1 |

Where only one strand reached the position at all, `one_strand` is false: there
was no other strand to have agreed.

### Coverage one, and coverage zero

At **depth 1** there is no agreement to measure. The consensus is that read's
base, `single` is set, and a difference from the reference is labelled
`single read` — never `confirmed`, whatever its score.

At **depth 0** there is no consensus at all. The position is uncovered, the
consensus sequence carries `N`, the uncovered stretches are listed
(`not read: 1..643, 1281..1705, 2279..2686`), and `:DnaConsensusWrite` writes
`N` there. Nothing is copied from the reference to fill a gap: a run that did
not read a stretch has not confirmed it, and a consensus that quietly echoes
the reference there would claim it had.

### Indels

A deletion is a vote like any other — the reads say there is no base at that
reference position, and the gap votes with the lower of the two bases flanking
it. Insertions live between reference positions, so they are collected
separately per junction and weighed against **the reads that span the junction
without inserting**: those reads are evidence against. A spanning read that did
not insert carries no score for a base that is not there, so it votes
`assumed_qual`. Two Q36 reads inserting an A beat one spanning read; one
inserting read loses to three spanning reads.

---

## 5. Trimming checked against Biopython's `abi-trim`

Real `.ab1` files from Biopython's own test suite — three instrument models
(310, 3100, 3730), a real sample (`A6_1-DB3`), and the awkward ones (`empty`,
`no_smpl1`, `nonascii_encoding`). Reading ABIF is the other track's job, so the
base calls and the phred scores were extracted **once** with Biopython 1.85 and
committed as FASTA plus a `.qual` sidecar in `tests/fixtures/sanger/`, with
`abi-trim`'s answer for each file in `tests/oracle/expected/abi_trim.json`.
`quality_spec :: mott_trimming_agrees_with_biopython_abi_trim` replays them.

| file | bases | mean Q | abi-trim keeps | `Q.mott` keeps |
| --- | --: | --: | --- | --- |
| `310` | 868 | 0.00 | nothing | nothing |
| `3100` | 795 | 46.82 | 19..696 (678) | 19..696 (678) |
| `3730` | 1165 | 44.84 | 15..1089 (1075) | 15..1089 (1075) |
| `A6_1-DB3` | 839 | 51.96 | 18..837 (820) | 18..837 (820) |
| `empty` | 5 | 0.00 | all 5 (under the 20-base minimum) | all 5 |
| `no_smpl1` | 164 | 20.48 | 34..162 (129) | 34..162 (129) |
| `nonascii_encoding` | 1076 | 46.63 | 14..1034 (1021) | 14..1034 (1021) |

**Seven of seven agree exactly**, start and end. `fake.ab1` (26 bytes that are
not an ABIF file) is not in the table: Biopython refuses it too, and parsing
ABIF is not this track's job.

`310.ab1` is the interesting one — it carries a base call for every peak and a
quality of zero for all of them, and `abi-trim` returns an empty record. This
implementation keeps nothing either, but reports that rather than returning an
empty read: `310.ab1: 868 bases, every one Q0; Mott keeps nothing and the read
is used whole`.

The sliding-window algorithm was run on the same five usable reads for
comparison (`mott 5'..3' / window 5'..3'`):

```
3100 19..696/28..697   3730 15..1089/15..1081   A6_1-DB3 18..837/26..838
nonascii_encoding 14..1034/31..1024   no_smpl1 34..162/45..149
```

The two disagree about where exactly to cut — the window is up to 17 bases
more conservative at the 5' end — but both throw away the primer peak and stop
before the decayed tail.

---

## 6. The consensus checked against an independent calculation

`tests/tools/consensus_check.py` is a **second implementation, in Python**,
written from the description of the rules rather than from the Lua. It reads
only the placements — each read's residues in the orientation it was aligned
in, its scores in that orientation, the reference position it starts at, and
the alignment's operation list — and rebuilds the per-position table from
scratch.

```
nvim -l tests/tools/consensus_dump.lua dump.json
python tests/tools/consensus_check.py dump.json --oracle=tests/oracle/expected/consensus.json
```

| set | reference | reads | positions checked | disagreements |
| --- | --- | --: | --: | --: |
| `puc19_linear` | 2000 bp linear | 24 | 1939 | 0 |
| `pbr322_circular` | 4361 bp circular, reads through the origin | 40 | 4361 | 0 |
| `puc19_no_quality` | 1200 bp linear, no scores at all | 12 | 1084 | 0 |
| **total** | | 76 | **7384** | **0** |

Compared per position: depth, forward and reverse counts, the called base, the
margin, the support count, the disagreement flag, the one-strand flag, the
verdict, and the full allele table (count, forward, reverse and summed score
per allele). Compared per set: the consensus sequence, the variant list, the
disagreement list, the uncovered ranges and every insertion site with its
counts, its opposing count and its verdict.

Python's answer is committed as `tests/oracle/expected/consensus.json`, and
`consensus_spec :: the_consensus_matches_an_independent_calculation` rebuilds
the three sets and compares against it, so the agreement is re-checked on every
suite run rather than only when someone remembers to run Python.

---

## 7. Simulated reads with known errors

`tests/tools/consensus_sim.lua`, run by `tests/tools/consensus_report.lua`.

The molecule being read differs from the reference at known positions — 20
substitutions and 2 single-base deletions, drawn per seed. Reads are cut from
it, given a capillary quality profile (ramp over the first 35 bases, plateau,
decay over the last 120), **miscalled with exactly the probability their own
score declares**, and reverse-complemented half the time. That is the point of
the design: a consensus that weighs quality is tested against a world where
quality is the truth, which is the world a phred score describes.

2000 bp of pUC19, 400 bp reads, three seeds per cell, five depths, three
quality plateaus. `nvim -l tests/tools/consensus_report.lua 3`, 17.7 s.

### Trimmed (Mott, cutoff 0.05)

| middle Q | depth | covered bp | real changes called | confirmed | wrong calls | per 10 kb | wrong and confirmed | disagreements flagged |
| --: | --: | --: | --- | --: | --: | --: | --: | --: |
| 40 | 1 | 3582 | 43/45 (96%) | 18 | 7 | 19.5 | 0 | 0 |
| 40 | 2 | 5069 | 56/59 (95%) | 30 | 5 | 9.9 | 0 | 2 |
| 40 | 3 | 5354 | 60/63 (95%) | 47 | 3 | 5.6 | 2 | 0 |
| 40 | 5 | 5568 | 59/62 (95%) | 57 | 7 | 12.6 | 3 | 2 |
| 40 | 8 | 5596 | 59/62 (95%) | 56 | 4 | 7.1 | 3 | 6 |
| 30 | 1 | 3019 | 28/28 (100%) | 16 | 7 | 23.2 | 0 | 1 |
| 30 | 2 | 4526 | 49/51 (96%) | 35 | 8 | 17.7 | 2 | 7 |
| 30 | 3 | 4676 | 48/50 (96%) | 41 | 5 | 10.7 | 2 | 8 |
| 30 | 5 | 5258 | 58/61 (95%) | 56 | 4 | 7.6 | 3 | 15 |
| 30 | 8 | 5553 | 61/64 (95%) | 56 | 10 | 18.0 | 4 | 27 |
| 22 | 1 | 3029 | 29/31 (94%) | 15 | 22 | 72.6 | 0 | 0 |
| 22 | 2 | 4542 | 42/44 (95%) | 29 | 14 | 30.8 | 0 | 0 |
| 22 | 3 | 5096 | 59/62 (95%) | 37 | 19 | 37.3 | 2 | 0 |
| 22 | 5 | 5210 | 58/61 (95%) | 51 | 7 | 13.4 | 2 | 3 |
| 22 | 8 | 5490 | 58/60 (97%) | 55 | 7 | 12.8 | 2 | 10 |

**Totals: 767 of 803 real changes called (95.5%); 129 wrong calls over
71,568 covered bp — 18.0 per 10 kb — of which 25 were labelled `confirmed`
(3.5 per 10 kb).**
By kind: substitutions **729/729**, deletions **38/74**.

### The same reads, untrimmed

**Totals: 789 of 827 real changes called (95.4%); 501 wrong calls over
74,630 covered bp — 67.1 per 10 kb — 27 of them `confirmed`.**
By kind: substitutions 750/751, deletions 39/76.

### Reading these numbers

* **Trimming is worth 3.7×.** 67.1 wrong calls per 10 kb untrimmed against
  18.0 trimmed, for the same reads, at the cost of 4% less covered sequence
  (71,568 bp against 74,630) and no loss of recall at all (95.5% against
  95.4%). That is the single number that justifies trimming by default.
* **Depth buys accuracy, quality buys more.** At Q22 the wrong-call rate falls
  from 72.6 per 10 kb at depth 1 to 12.8 at depth 8; at Q40 it starts at 19.5
  and ends at 7.1. Depth 2 at Q40 (9.9) is better than depth 8 at Q22 (12.8):
  two good reads are worth more than eight ragged ones.
* **`confirmed` is the useful column.** Of 129 wrong calls, 25 were
  `confirmed` — 3.5 per 10 kb, five times fewer than the raw rate. A reader who
  acts only on `confirmed` calls is wrong about five times less often, and the
  rest are still visible, labelled `single read`, `one strand` or `weak`.
* **Recall is flat at ~95% and it is the deletions that cost it.** Every
  substitution was recovered (729/729). Deletions scored 38/74, and a separate
  count in the same tool says why:

  ```
  deleted bases covered 74: called at that base 36, called within 3 bp 37, not called 1
  ```

  **73 of 74 deletions are found; only 36 are at the exact reference base.**
  The other 37 are one to three bases away, because a single-base deletion
  inside a homopolymer run has several equally good placements and the aligner
  picks one. The consensus reports where the alignment put the gap and does
  **not** left-normalise indels. That is a real limitation, not a scoring
  artefact, and §9 lists it.
* **Flagged disagreements track depth, not error rate.** They rise with depth
  because a minority allele needs two reads (or one read at Q30+) to count;
  that threshold is what keeps the list short enough to act on, and it is also
  why a single bad base call in a 3-read run at Q22 is not flagged.

---

## 8. The view, and what the specs cover

![the consensus across a run of reads](screenshots/consensus_consensus.png)

Six capillary reads off pUC19 with a `.qual` sidecar, generated by
`tests/tools/make_sanger_demo.lua` and committed as
`tests/fixtures/sanger_demo/clone7.fa`; captured with
`tests/tools/tui_capture.py ... --script tests/tools/consensus_shots.txt`. The
clone carries one real change at 905 which four reads see, two on each strand;
one read has a bad call of its own at 752; the bases between the two primer
walks were never read.

Reading down: the header fact line; the coverage profile, one block per bin
scaled to the deepest bin, with `╷` where a bin has a hole in it and a blank
where nothing was read, markers underneath (`!` disagreement, `▲` variant) and
a coordinate ruler; the stretches not read; the positions where the reads
disagree with each other; the positions where the consensus disagrees with the
record; then the reads with both their lengths and their mean quality. `]d` and
`[d` walk the positions that need a decision and `<CR>` selects that base in
the record — `screenshots/consensus_goto.png` is the second shot, after
`]d ]d <CR>`.

### Specs

`tests/spec/quality_spec.lua`, 11 cases: phred arithmetic (including that the
mean is taken over probabilities, so nine Q40 bases and one Q0 average Q10 and
not Q36); Mott against the `abi-trim` oracle on all seven real reads; the
all-zero read; the under-minimum read; window against Mott on five real reads;
a read with no quality; scores that do not line up; a `.qual` sidecar found and
a mismatched one refused; the trimmed read placed with both extents reported
and `trim=none` restoring the whole read; a Q40 difference and a Q9 difference
in one read; and quality changing nothing for a read that has none.

`tests/spec/consensus_spec.lua`, 16 cases: the per-position table; quality
deciding which base wins and the margin it wins by; coverage of one; the
minority-read threshold at Q15, Q40 and two reads; one strand against both;
deletions as votes; insertions weighed against spanning reads; reads with no
quality; pooling across the origin of a circular record; the command and its
view; `]d`/`[d`/`<CR>`; `:DnaConsensusWrite`; reads that will not place; the
simulation in miniature; the independent-calculation oracle; and the two
commands agreeing about where a read sits.

---

## 9. What this track did not do

* **No ABIF reader and no chromatogram.** Owned by the other track. Nothing in
  `lua/plasmid/io/` was touched. The contract is `rec.quality`, §1.
* **Indels are not left-normalised.** A deletion is reported where the aligner
  put the gap. In a homopolymer run that is one of several equally good
  positions, and §7 measures the cost: half the recovered deletions land one to
  three bases from the planted one. `tests/tools/align_reads.lua` already
  carries a homopolymer-sliding comparison for exactly this reason; applying it
  to the consensus means deciding whether the *reported* coordinate should
  move, which changes what `:DnaConsensusWrite` emits, and that was out of
  scope here.
* **No insertion simulation.** The simulated truth molecule carries
  substitutions and deletions. An insertion lives between two reference
  positions and has no entry in the per-position table the harness compares
  against, so inserted truth was not simulated. Insertions the *reads* invent
  are still counted, and the insertion arithmetic is covered by specs and by
  the independent check (3 insertion sites in the circular set).
* **No multiple alignment.** The consensus is built from independent pairwise
  placements. Where two reads disagree about where an indel sits, the pooled
  table shows both, and no realignment reconciles them.
* **No mixed-population model.** A position where the reads split cleanly is
  reported as a disagreement with its allele counts and strand counts. Nothing
  tries to call a heterozygote or estimate an allele fraction — the view puts
  the evidence in front of the reader and stops.
* **Quality does not reach the alignment's scoring matrix.** A low-scoring base
  costs the same mismatch penalty as a high-scoring one during placement; the
  score only affects trimming, the label on a difference, and the consensus
  vote. Quality-weighted alignment scoring is a larger change to
  `bio/align.lua` than this track's remit.
* **`consensus.min_score`, `min_minor` and `minor_qual` are this
  implementation's choices**, not borrowed from a standard tool. Q20 margin,
  two reads, Q30 for a lone read: §7 measures what they buy, but they are not
  provenanced the way the Mott defaults are.
* **The quality on the simulated reads is a model**, not a measurement. The
  profile shape is taken from what capillary reads look like; the plateau
  values (Q40/Q30/Q22) are the experiment's knob. The real reads in
  `tests/fixtures/sanger` are used for trimming only, because they have no
  known reference to be a consensus of.
