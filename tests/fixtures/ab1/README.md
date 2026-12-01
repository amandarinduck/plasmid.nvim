Third-party ABIF (.ab1) Sanger traces, vendored for tests only.

All eight are from Biopython `Tests/Abi/` (Biopython License Agreement /
BSD 3-Clause), https://github.com/biopython/biopython — fetched by
`tests/tools/fetch_ab1.sh`, which is what to run if they ever need rebuilding.

They are committed rather than fetched on demand, unlike the large-record
corpus `tests/tools/fetch_big.sh` downloads: 1.72 MB for all eight, the
largest 293 kB, which is the same order as the SnapGene fixtures already in
the tree (`sgffp_legacy_v13.dna` is 218 kB) and small enough that the suite
runs offline with real instrument output rather than something synthetic.

| file | what it is here for |
|---|---|
| `310.ab1` | ABI PRISM 310, 2009: an instrument that writes a PCON entry of the right length full of zeros rather than omitting it, and names its dyes Joe/Fam/Tamra/Rox |
| `3100.ab1` | ABI 3100 |
| `3730.ab1` | ABI 3730. Opens `GGGCGAGCKYYAY`: the basecaller itself called four ambiguity codes, so this is the mixed-peak fixture |
| `A6_1-DB3.ab1` | a real sample from a 3730, sample name and file name alike |
| `empty.ab1` | a run where the basecaller found five bases, all N, in 12,654 scans |
| `no_smpl1.ab1` | no sample name, no instrument, no run date — 19 entries in all — and the only file whose edited call (PBAS1) differs from the basecaller's (PBAS2): a third-party writer stored the latter in lower case |
| `nonascii_encoding.ab1` | a sample comment that is not valid UTF-8 |
| `fake.ab1` | 26 bytes of nothing. Not a trace, and must be refused as one |
