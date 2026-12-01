-- Phred quality: the arithmetic, Mott trimming against Biopython's abi-trim
-- on real capillary reads, the sliding-window alternative, and what the
-- alignment commands do with a read that carries scores -- and with one that
-- does not, which has to behave exactly as it did before any of this existed.
--
-- The reads in tests/fixtures/sanger are the base calls and phred scores of
-- the .ab1 files in Biopython's own test suite, written out as FASTA and a
-- Phred .qual sidecar; tests/oracle/expected/abi_trim.json holds what
-- Biopython's abi-trim makes of each one. Reading the .ab1 files themselves
-- is another track's job, so the scores are committed rather than parsed.
local H = require("helpers")

require("plasmid").setup({})
local buffer = require("plasmid.buffer")
local Q = require("plasmid.bio.quality")
local AL = require("plasmid.alignment")
local config = require("plasmid.config")

local T = { _order = {} }
local function case(name, fn) T[name] = fn; table.insert(T._order, name) end
local tmp = vim.fn.tempname()
vim.fn.mkdir(tmp, "p")

vim.o.columns, vim.o.lines, vim.o.hidden = 150, 50, true

local function reset()
  vim.cmd("silent! only")
  vim.cmd("silent! %bwipeout!")
  config.setup({})
end

local function open(rel)
  local dst = tmp .. "/" .. vim.fn.fnamemodify(rel, ":t")
  local fh = assert(io.open(dst, "wb")); fh:write(H.read(H.fixture(rel))); fh:close()
  vim.cmd("silent edit! " .. vim.fn.fnameescape(dst))
  local buf = vim.api.nvim_get_current_buf()
  local st = buffer.get(buf)
  if st.view ~= "linear" then buffer.set_view(buf, "linear") end
  return buf, st, buffer.record(st)
end

local function write_file(name, text)
  local p = tmp .. "/" .. name
  local fh = assert(io.open(p, "wb")); fh:write(text); fh:close()
  return p
end

--- The committed scores of one Sanger fixture.
local function scores_of(stem)
  local by_name = Q.parse_qual(H.read(H.fixture("sanger/" .. stem .. ".fa.qual")))
  return assert(by_name[stem], stem)
end

local function oracle()
  return vim.json.decode(H.read(H.root .. "/tests/oracle/expected/abi_trim.json"),
    { luanil = { object = true, array = true } })
end

---------------------------------------------------------------------------

case("a_phred_score_is_an_error_probability", function()
  H.eq(0.01, Q.p_error(20))
  H.eq(0.001, Q.p_error(30))
  H.eq(20, Q.from_p(0.01))
  H.eq(30, Q.from_p(0.001))
  -- the mean is taken over probabilities, not over the logarithms: a run of
  -- nine perfect bases and one hopeless one is not a good run
  H.eq(20, Q.mean({ 20, 20, 20, 20 }))
  local mixed = { 40, 40, 40, 40, 40, 40, 40, 40, 40, 0 }
  local naive = 0
  for _, q in ipairs(mixed) do naive = naive + q end
  naive = naive / #mixed
  local honest = Q.mean(mixed)
  H.ok(honest < naive - 20, ("mean of the probabilities %d, mean of the scores %.1f"):format(honest, naive))
  H.log(("    [quality] nine Q40 bases and one Q0: mean Q%d, not Q%.0f"):format(honest, naive))
end)

case("mott_trimming_agrees_with_biopython_abi_trim", function()
  local doc = oracle()
  local n, same, lines = 0, 0, {}
  for stem, want in pairs(doc.cases) do
    local scores = scores_of(stem)
    H.eq(want.length, #scores, stem .. ": the committed scores are a different length")
    local from, to = Q.mott(scores, { cutoff = 0.05, min_length = 20 })
    local got_len = (from and to and to >= from) and (to - from + 1) or 0
    n = n + 1
    if got_len == want.trimmed_length and (got_len == 0 or from == want.mott_start) then
      same = same + 1
    else
      lines[#lines + 1] = ("%s: %s..%s (%d) vs %d..%d (%d)"):format(stem, tostring(from), tostring(to),
        got_len, want.mott_start, want.mott_stop, want.trimmed_length)
    end
  end
  H.eq(0, #lines, table.concat(lines, "\n"))
  H.eq(7, n)
  H.log(("    [quality] Mott: %d of %d real capillary reads trimmed exactly as Biopython's abi-trim (%s %s)")
    :format(same, n, "Biopython", doc.biopython))
end)

case("mott_keeps_nothing_when_every_base_is_hopeless", function()
  -- 310.ab1 carries a base call for every peak and a quality of zero for all
  -- of them, and abi-trim returns an empty record. Nothing is dropped here:
  -- the trim is reported as keeping nothing and the whole read is used.
  local scores = scores_of("310")
  H.eq(nil, Q.mott(scores))
  local t = Q.trim(scores, { method = "mott" })
  H.ok(t.empty, "a read of Q0 bases is marked as keeping nothing")
  H.eq(#scores, t.kept)
  H.ok(Q.describe(t):find("keeps nothing", 1, true), Q.describe(t))
  H.log(("    [quality] 310.ab1: %d bases, every one Q0; Mott keeps nothing and the read is used whole")
    :format(#scores))
end)

case("a_read_shorter_than_the_minimum_is_left_alone", function()
  local scores = scores_of("empty")
  H.eq(5, #scores)
  local from, to = Q.mott(scores)
  H.eq(1, from)
  H.eq(5, to)
end)

case("the_window_algorithm_cuts_the_same_ragged_ends", function()
  local rows = {}
  for _, stem in ipairs({ "3100", "3730", "A6_1-DB3", "nonascii_encoding", "no_smpl1" }) do
    local s = scores_of(stem)
    local m1, m2 = Q.mott(s, { cutoff = 0.05 })
    local w1, w2 = Q.window_trim(s, { window = 10, window_min_qual = 20 })
    H.ok(m1 and w1, stem .. ": both algorithms keep something")
    -- the two disagree about where exactly to cut, but both throw away the
    -- primer peak at the start and stop before the decayed tail
    H.ok(math.abs(m1 - w1) <= 30, ("%s: 5' ends %d and %d"):format(stem, m1, w1))
    rows[#rows + 1] = ("%s %d..%d/%d..%d"):format(stem, m1, m2, w1, w2)
  end
  H.log("    [quality] mott vs window (5'..3'): " .. table.concat(rows, "  "))
end)

case("a_read_with_no_quality_is_not_trimmed", function()
  local t = Q.trim(nil, { length = 700, method = "mott" })
  H.eq("none", t.method)
  H.eq(700, t.kept)
  H.eq(false, t.quality)
  H.ok(Q.describe(t):find("no quality", 1, true), Q.describe(t))
  -- and the alignment path hands the whole read through unchanged
  local kept, qual, rec = AL.prepare_query("acgtacgtacgt", nil, { trim = "mott" })
  H.eq("ACGTACGTACGT", kept)
  H.eq(nil, qual)
  H.eq(0, rec.dropped_start + rec.dropped_stop)
end)

case("scores_that_do_not_line_up_with_the_residues_are_refused", function()
  -- an array off by a base is worse than no array at all
  local kept, qual = AL.prepare_query("ACGTACGTAC", { 30, 30, 30 }, { trim = "mott" })
  H.eq("ACGTACGTAC", kept)
  H.eq(nil, qual)
  local rec = { seq = { len = function() return 4 end }, quality = { 10, 10, 10 } }
  H.eq(nil, Q.of(rec))
end)

case("a_qual_sidecar_is_read_beside_a_fasta", function()
  reset()
  local buf = open("ncbi/L09137.gb")
  local rec = buffer.record(buffer.get(buf))
  local seq = rec.seq:tostring():upper():sub(201, 600)
  write_file("sc.fa", ">sc read\n" .. seq .. "\n")
  local qs = {}
  for i = 1, #seq do qs[i] = (i <= 20 or i > #seq - 20) and 6 or 38 end
  write_file("sc.fa.qual", ">sc\n" .. table.concat(qs, " ") .. "\n")
  local reads = AL.read_files(buf, { tmp .. "/sc.fa" }, rec)
  H.eq(1, #reads)
  H.eq(#seq, #reads[1].quality)
  H.eq(38, reads[1].quality[100])
  -- a sidecar whose length disagrees is ignored rather than misapplied
  write_file("bad.fa", ">bad read\n" .. seq .. "\n")
  write_file("bad.fa.qual", ">bad\n30 30 30\n")
  local reads2 = AL.read_files(buf, { tmp .. "/bad.fa" }, rec)
  H.eq(nil, reads2[1].quality)
  H.log(("    [quality] a .qual beside a FASTA: %d scores attached to a %d bp read; a 3-score file refused")
    :format(#reads[1].quality, #seq))
end)

case("the_trimmed_read_is_placed_and_both_extents_reported", function()
  reset()
  local buf = open("ncbi/L09137.gb")
  local rec = buffer.record(buffer.get(buf))
  local seq = rec.seq:tostring():upper():sub(401, 1000)
  -- a capillary read: 30 unusable bases at each end, clean in between
  local qs = {}
  for i = 1, #seq do qs[i] = (i <= 30 or i > #seq - 30) and 4 or 40 end
  write_file("read.fa", ">read1 a read\n" .. seq .. "\n")
  write_file("read.fa.qual", ">read1\n" .. table.concat(qs, " ") .. "\n")
  local vb, aln = AL.align(buf, { tmp .. "/read.fa" })
  H.ok(aln.trim.quality, "the read came with scores")
  H.eq("mott", aln.trim.method)
  H.ok(aln.trim.dropped_start >= 29, ("5' cut %d"):format(aln.trim.dropped_start))
  H.ok(aln.trim.dropped_stop >= 29, ("3' cut %d"):format(aln.trim.dropped_stop))
  local text = table.concat(vim.api.nvim_buf_get_lines(vb, 0, -1, false), "\n")
  H.ok(text:find("mott%-trimmed to %d+%.%.%d+ of 600 bp"), text:sub(1, 600))
  H.ok(text:find("the untrimmed read would reach", 1, true), text:sub(1, 600))
  local a, z = AL.full_extent(rec, aln, aln.trim)
  H.eq(401, a)
  H.eq(1000, z)
  -- and trim=none brings the ragged ends back
  local vb2, aln2 = AL.align(buf, { tmp .. "/read.fa", "trim=none" })
  H.eq(600, aln2.query_stop - aln2.query_start + 1 + (aln2.query_start - 1)
    + (#aln2.query_seq - aln2.query_stop))
  H.eq("none", aln2.trim.method)
  local _ = vb2
  H.log(("    [quality] a 600 bp read with 30 bad bases at each end: placed %d..%d, whole read reaches %d..%d")
    :format(aln.ref_start, aln.ref_stop, a, z))
end)

case("a_difference_carries_the_quality_of_the_base_behind_it", function()
  reset()
  local buf = open("ncbi/L09137.gb")
  local rec = buffer.record(buffer.get(buf))
  local base = rec.seq:tostring():upper():sub(401, 1000)
  local t = {}
  for i = 1, #base do t[i] = base:sub(i, i) end
  -- one change where the read is clean, one where it is not
  local flip = { A = "G", G = "A", C = "T", T = "C" }
  t[100] = flip[t[100]] or "A"
  t[520] = flip[t[520]] or "A"
  local seq = table.concat(t)
  local qs = {}
  for i = 1, #seq do qs[i] = 40 end
  for i = 500, #seq do qs[i] = 9 end
  write_file("q2.fa", ">q2 read\n" .. seq .. "\n")
  write_file("q2.fa.qual", ">q2\n" .. table.concat(qs, " ") .. "\n")
  local vb, _, diffs = AL.align(buf, { tmp .. "/q2.fa", "trim=none" })
  H.eq(2, #diffs)
  H.eq(40, diffs[1].qual)
  H.eq(nil, diffs[1].weak)
  H.eq(9, diffs[2].qual)
  H.eq(true, diffs[2].weak)
  local text = table.concat(vim.api.nvim_buf_get_lines(vb, 0, -1, false), "\n")
  H.ok(text:find("[Q40]", 1, true), text)
  H.ok(text:find("[Q9 low]", 1, true), text)
  H.ok(text:find("1 of 2 differences is under Q20", 1, true), text)
  H.log("    [quality] two substitutions in one read: Q40 stands, Q9 is marked as the weaker claim")
end)

case("quality_changes_nothing_for_a_read_that_has_none", function()
  reset()
  local buf = open("ncbi/L09137.gb")
  local rec = buffer.record(buffer.get(buf))
  local seq = rec.seq:tostring():upper():sub(401, 1000)
  write_file("plain.fa", ">plain read\n" .. seq .. "\n")
  local _, aln, diffs = AL.align(buf, { tmp .. "/plain.fa" })
  H.eq(0, #diffs)
  H.eq(401, aln.ref_start)
  H.eq(1000, aln.ref_stop)
  H.eq(false, aln.trim.quality)
  H.eq(nil, aln.quality)
end)

return T
