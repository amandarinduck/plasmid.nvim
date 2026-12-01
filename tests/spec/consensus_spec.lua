-- The consensus across a run of reads: the per-position table, what quality
-- and strand do to a call, what happens where coverage is one and where it is
-- zero, and the view and command that show it.
--
-- The arithmetic is also checked against an independent implementation in
-- Python (tests/tools/consensus_check.py over tests/tools/consensus_dump.lua)
-- and against simulated reads with known errors; the simulation runs here in
-- miniature and in full in tests/tools/consensus_report.lua.
local H = require("helpers")

require("plasmid").setup({})
local buffer = require("plasmid.buffer")
local CO = require("plasmid.bio.consensus")
local CU = require("plasmid.consensus")
local AL = require("plasmid.alignment")
local config = require("plasmid.config")
local alphabet = require("plasmid.model.alphabet")

local T = { _order = {} }
local function case(name, fn) T[name] = fn; table.insert(T._order, name) end
local tmp = vim.fn.tempname()
vim.fn.mkdir(tmp, "p")

vim.o.columns, vim.o.lines, vim.o.hidden = 160, 50, true

local function reset()
  CU.last = nil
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

--- A placement built by hand: `seq` sits on the reference from `at`, every
--- base matched, with the scores given. Enough to test the arithmetic without
--- running the aligner.
local function placement(seq, at, strand, qual)
  return { seq = seq:upper(), qual = qual, strand = strand or 1,
    ops = { { op = "M", n = #seq } }, ref_start = at, query_start = 1 }
end

local function build(ref, placements, o)
  return CO.build(vim.tbl_extend("force",
    { length = #ref, reference = ref, placements = placements }, o or {}))
end

local function flat(n, q)
  local t = {}
  for i = 1, n do t[i] = q end
  return t
end

local FLIP = { A = "G", G = "A", C = "T", T = "C" }

--- Write a run of reads off `seq` as FASTA with a .qual sidecar. Each read is
--- { at, len, strand, subs = { [offset] = base }, top = phred }.
local function write_run(name, seq, reads)
  local fa, qu = { }, { }
  for i, r in ipairs(reads) do
    local sub = seq:sub(r.at, r.at + r.len - 1):upper()
    local t = {}
    for k = 1, #sub do t[k] = sub:sub(k, k) end
    for off, b in pairs(r.subs or {}) do t[off] = b end
    local residues = table.concat(t)
    local q = {}
    for k = 1, #residues do
      q[k] = (k <= 20 or k > #residues - 20) and 5 or (r.top or 40)
    end
    for off, v in pairs(r.quals or {}) do q[off] = v end
    local id = ("%s_%d"):format(name, i)
    if r.strand == -1 then
      residues = alphabet.revcomp(residues)
      local rq = {}
      for k = #q, 1, -1 do rq[#rq + 1] = q[k] end
      q = rq
    end
    fa[#fa + 1] = (">%s %s\n%s"):format(id, r.strand == -1 and "minus" or "plus", residues)
    qu[#qu + 1] = (">%s\n%s"):format(id, table.concat(q, " "))
  end
  local p = write_file(name .. ".fa", table.concat(fa, "\n") .. "\n")
  write_file(name .. ".fa.qual", table.concat(qu, "\n") .. "\n")
  return p
end

local function view_text(b)
  b = b or CU.last
  H.ok(b and vim.api.nvim_buf_is_valid(b), "no consensus view")
  return table.concat(vim.api.nvim_buf_get_lines(b, 0, -1, false), "\n"), b
end

local function msgs_of(fn)
  local out = {}
  local orig = vim.notify
  vim.notify = function(m) out[#out + 1] = tostring(m) end
  local ok, err = pcall(fn)
  vim.notify = orig
  if not ok then error(err, 0) end
  return out, table.concat(out, "\n")
end

---------------------------------------------------------------------------

case("the_table_says_what_the_reads_say", function()
  local ref = "ACGTACGTACGTACGTACGT"
  local cons = build(ref, {
    placement("CGTACGTACG", 2, 1, flat(10, 30)),
    placement("CGTACGTACG", 2, -1, flat(10, 30)),
  })
  local c = cons.columns[5]
  H.eq(2, c.cov)
  H.eq(1, c.fwd)
  H.eq(1, c.rev)
  H.eq("A", c.base)
  H.eq(60, c.score)             -- two Q30 votes, nothing against
  H.eq(true, c.both_strands)
  H.eq(nil, cons.columns[1])    -- no read reaches the first base
  H.eq(2, #cons.uncovered)
  H.eq(1, cons.uncovered[1].from)
  H.eq(1, cons.uncovered[1].to)
  H.eq("N", cons.sequence:sub(1, 1))
  H.eq(0, cons.stats.variants)
  H.log(("    [consensus] 2 reads on a %d bp reference: %d covered, mean depth %.1f, margin Q%d at a clean base")
    :format(#ref, cons.stats.covered, cons.stats.mean_depth, c.score))
end)

case("quality_decides_which_base_wins", function()
  local ref = "ACGTACGTACGTACGTACGT"
  -- two reads, one calling G where the reference has A, the other calling A;
  -- the better-called base wins and the margin is the difference of the two
  local good = placement("CGTACGTACG", 2, 1, flat(10, 40))
  local bad = placement("CGTGCGTACG", 2, -1, flat(10, 12))
  local cons = build(ref, { good, bad })
  local c = cons.columns[5]
  H.eq("A", c.base)
  H.eq(28, c.score)
  H.eq(2, c.cov)
  -- turn the scores round and the other base wins by the same margin
  local cons2 = build(ref, {
    placement("CGTACGTACG", 2, 1, flat(10, 12)),
    placement("CGTGCGTACG", 2, -1, flat(10, 40)),
  })
  H.eq("G", cons2.columns[5].base)
  H.eq(28, cons2.columns[5].score)
  H.eq("one strand", cons2.columns[5].confidence)
  H.log("    [consensus] Q40 A against Q12 G: A by a margin of Q28; reverse the scores and G wins by Q28")
end)

case("coverage_of_one_is_not_corroborated", function()
  local ref = "ACGTACGTACGTACGTACGT"
  local cons = build(ref, { placement("CGTGCGTACG", 2, 1, flat(10, 40)) })
  local c = cons.columns[5]
  H.eq(1, c.cov)
  H.eq(true, c.single)
  H.eq("G", c.base)
  H.eq("single read", c.confidence)
  H.eq(1, #cons.variants)
  H.eq(0, #cons.discordant)     -- one read cannot disagree with itself
end)

case("a_lone_minority_read_needs_a_good_score_to_count_as_disagreement", function()
  local ref = ("ACGT"):rep(10)
  local function run(minor_q)
    return build(ref, {
      placement("CGTACGTACG", 2, 1, flat(10, 35)),
      placement("CGTACGTACG", 2, -1, flat(10, 35)),
      placement("CGTGCGTACG", 2, 1, flat(10, minor_q)),
    })
  end
  -- one read out of three, called badly: a base-call error, not a finding
  H.eq(0, #run(15).discordant)
  -- the same read, called as well as the machine can: worth adjudicating
  H.eq(1, #run(40).discordant)
  H.eq(true, run(40).columns[5].disagree)
  -- two reads saying it is a disagreement whatever their scores -- but the
  -- call still follows the evidence, and two Q15 bases are worth less than
  -- one Q35 base, which is what adding log probabilities means
  local two = build(ref, {
    placement("CGTACGTACG", 2, 1, flat(10, 35)),
    placement("CGTGCGTACG", 2, 1, flat(10, 15)),
    placement("CGTGCGTACG", 2, -1, flat(10, 15)),
  })
  H.eq(1, #two.discordant)
  H.eq("A", two.columns[5].base)
  H.eq(5, two.columns[5].score)
  -- raise the two reads to Q30 and they carry it by more than the margin a
  -- confident call needs
  local better = build(ref, {
    placement("CGTACGTACG", 2, 1, flat(10, 35)),
    placement("CGTGCGTACG", 2, 1, flat(10, 30)),
    placement("CGTGCGTACG", 2, -1, flat(10, 30)),
  })
  H.eq("G", better.columns[5].base)
  H.eq("confirmed", better.columns[5].confidence)
  H.log("    [consensus] a lone minority read is a disagreement at Q40 and not at Q15; two Q15 reads lose to one Q35 read, two Q30 reads win")
end)

case("a_variant_on_one_strand_is_a_different_claim_from_one_on_both", function()
  local ref = ("ACGT"):rep(10)
  -- three reads see G, all of them on the plus strand, with a minus read over
  -- the same base calling A: the call is flagged as resting on one strand
  local one = build(ref, {
    placement("CGTGCGTACG", 2, 1, flat(10, 30)),
    placement("CGTGCGTACG", 2, 1, flat(10, 30)),
    placement("CGTACGTACG", 2, -1, flat(10, 20)),
  })
  H.eq("G", one.columns[5].base)
  H.eq(true, one.columns[5].one_strand)
  H.eq("one strand", one.columns[5].confidence)
  -- the same evidence with one of the G reads on the other strand
  local both = build(ref, {
    placement("CGTGCGTACG", 2, 1, flat(10, 30)),
    placement("CGTGCGTACG", 2, -1, flat(10, 30)),
    placement("CGTACGTACG", 2, -1, flat(10, 20)),
  })
  H.eq("confirmed", both.columns[5].confidence)
  H.eq(true, both.columns[5].both_strands)
  -- where only one strand was read at all, there is no strand to have agreed
  local alone = build(ref, {
    placement("CGTGCGTACG", 2, 1, flat(10, 30)),
    placement("CGTGCGTACG", 2, 1, flat(10, 30)),
  })
  H.eq(false, alone.columns[5].one_strand)
  H.eq("confirmed", alone.columns[5].confidence)
  H.log("    [consensus] the same two G reads: 'one strand' against a minus read, 'confirmed' when one of them is minus")
end)

case("a_deletion_is_a_vote_like_any_other", function()
  local ref = "ACGTACGTACGTACGTACGT"
  local del = { seq = "CGTCGTACG", qual = flat(9, 36), strand = 1,
    ops = { { op = "M", n = 3 }, { op = "D", n = 1 }, { op = "M", n = 6 } },
    ref_start = 2, query_start = 1 }
  local cons = build(ref, { del, del })
  H.eq("-", cons.columns[5].base)
  H.eq(2, cons.columns[5].cov)
  H.eq(1, #cons.variants)
  H.eq(5, cons.variants[1])
  H.eq("-", cons.sequence:sub(5, 5))
  -- the molecule the reads describe has that base removed, and keeps N
  -- where no read reached rather than borrowing from the reference
  H.eq("N" .. ref:sub(2, 4) .. ref:sub(6, 11) .. ("N"):rep(9), CO.sequence(cons))
end)

case("an_insertion_is_weighed_against_the_reads_that_span_it", function()
  local ref = "ACGTACGTACGTACGTACGT"
  local ins = { seq = "CGTAACGTACG", qual = flat(11, 36), strand = 1,
    ops = { { op = "M", n = 4 }, { op = "I", n = 1 }, { op = "M", n = 6 } },
    ref_start = 2, query_start = 1 }
  local plain = placement("CGTACGTACG", 2, -1, flat(10, 36))
  local called = build(ref, { ins, ins, plain })
  H.eq(1, #called.insertions)
  H.eq(5, called.insertions[1].pos)
  H.eq("A", called.insertions[1].seq)
  H.eq(2, called.insertions[1].n)
  H.eq(1, called.insertions[1].without)
  H.eq(true, called.insertions[1].called)
  -- outvoted by the reads that read straight through
  local not_called = build(ref, { ins, plain, plain, plain })
  H.eq(false, not_called.insertions[1].called)
  H.eq(3, not_called.insertions[1].without)
  H.log("    [consensus] an inserted A: called with 2 reads against 1 spanning read, not called with 1 against 3")
end)

case("a_read_with_no_quality_votes_the_assumed_score", function()
  local ref = ("ACGT"):rep(10)
  local cons = build(ref, {
    placement("CGTACGTACG", 2, 1, nil),
    placement("CGTGCGTACG", 2, -1, nil),
  })
  H.eq(2, cons.stats.reads_without_quality)
  -- two equal votes: the tie goes to the reference base, and the margin is 0
  H.eq("A", cons.columns[5].base)
  H.eq(0, cons.columns[5].score)
  H.eq(20, cons.columns[5].alleles["G"].qsum)
end)

case("reads_pool_across_the_origin_of_a_circular_record", function()
  reset()
  local _, _, rec = open("ncbi/J01749.gb")
  local seq = rec.seq:tostring():upper()
  local L = rec:len()
  local doubled = seq .. seq
  local reads = {}
  for i, start in ipairs({ L - 200, L - 120, L - 40 }) do
    local sub = doubled:sub(start, start + 399)
    reads[i] = { name = "o" .. i, seq = sub, quality = flat(#sub, 38) }
  end
  local o = AL.parse_args({})
  local cons, rows = CU.build(rec, reads, o)
  H.eq(3, #rows)
  H.ok(cons.columns[L] and cons.columns[L].cov == 3, "the last base is read three times")
  H.ok(cons.columns[1] and cons.columns[1].cov == 3, "and so is the first")
  H.eq(0, cons.stats.variants)
  H.log(("    [consensus] 3 reads across the origin of pBR322: depth %d at %d, depth %d at 1, %d differences")
    :format(cons.columns[L].cov, L, cons.columns[1].cov, cons.stats.variants))
end)

case("the_command_builds_a_view_from_a_run_of_reads", function()
  reset()
  local buf, _, rec = open("ncbi/L09137.gb")
  local seq = rec.seq:tostring():upper()
  local want = FLIP[seq:sub(700, 700)] or "A"
  local path = write_run("run", seq, {
    { at = 500, len = 500, strand = 1, subs = { [201] = want } },
    { at = 560, len = 500, strand = -1, subs = { [141] = want } },
    { at = 620, len = 500, strand = 1, subs = { [81] = want } },
    { at = 1400, len = 420, strand = -1 },
  })
  local vb, cons, rows = CU.run(buf, { path })
  H.eq(4, #rows)
  H.eq(1, cons.stats.variants)
  H.eq(700, cons.variants[1])
  H.eq("confirmed", cons.columns[700].confidence)
  local text = view_text(vb)
  H.ok(text:find("Consensus on " .. rec.name, 1, true), text:sub(1, 200))
  H.ok(text:find("where the consensus differs from " .. rec.name .. " (1)", 1, true), text)
  H.ok(text:find("where the reads disagree with each other (0)", 1, true), text)
  H.ok(text:find("not read:", 1, true), "the stretches no read reached are listed")
  H.ok(text:find("one cell is", 1, true), "the coverage profile says what a cell means")
  H.ok(text:match("\n%s+700%s"), "the variant has a row")
  H.log(("    [consensus] 4 reads on pUC19: %s of %d bp covered, mean depth %.1f, 1 variant at 700 seen on both strands")
    :format(("%.1f%%"):format(100 * cons.stats.coverage), rec:len(), cons.stats.mean_depth))
end)

case("the_positions_to_adjudicate_are_navigable", function()
  reset()
  local buf, _, rec = open("ncbi/L09137.gb")
  local seq = rec.seq:tostring():upper()
  local v1 = FLIP[seq:sub(700, 700)] or "A"
  local v2 = FLIP[seq:sub(900, 900)] or "A"
  local path = write_run("nav", seq, {
    { at = 500, len = 500, strand = 1, subs = { [201] = v1 } },
    { at = 560, len = 500, strand = -1, subs = { [141] = v1, [341] = v2 } },
    { at = 620, len = 500, strand = 1, subs = { [81] = v1 } },
  })
  local vb, cons = CU.run(buf, { path })
  H.eq(1, #cons.variants)
  H.eq(1, #cons.discordant)
  H.eq(900, cons.discordant[1])
  local win = vim.fn.bufwinid(vb)
  H.ok(win ~= -1, "the view is on screen")
  vim.api.nvim_set_current_win(win)
  vim.api.nvim_win_set_cursor(win, { 1, 0 })
  local first = CU.jump(vb, 1)
  H.eq(900, first.pos)
  local second = CU.jump(vb, 1)
  H.eq(700, second.pos)
  local back = CU.jump(vb, -1)
  H.eq(900, back.pos)
  -- <CR> takes the reader to that base in the record
  vim.api.nvim_win_set_cursor(win, { second.line, 0 })
  local _, msg = msgs_of(function() H.eq(700, CU.goto_position(vb)) end)
  H.ok(msg:find("depth", 1, true), msg)
  local sel = require("plasmid.select").get(buf)
  H.eq(700, sel.start)
  local _ = rec
  H.log("    [consensus] ]d walks the disagreement at 900 then the variant at 700; <CR> selects base 700 in the record")
end)

case("the_consensus_can_be_written_as_fasta", function()
  reset()
  local buf, _, rec = open("ncbi/L09137.gb")
  local seq = rec.seq:tostring():upper()
  local path = write_run("w", seq, {
    { at = 300, len = 500, strand = 1 },
    { at = 700, len = 500, strand = -1 },
  })
  CU.run(buf, { path })
  local out = tmp .. "/cons.fa"
  local n = CU.write(buf, out)
  H.ok(n and n > 0, "something was written")
  local text = H.read(out)
  H.ok(text:find("^>" .. rec.name .. "_consensus "), text:sub(1, 80))
  local body = text:gsub("^[^\n]*\n", ""):gsub("%s", "")
  H.eq(rec:len(), #body)
  -- the stretches no read reached are N, not borrowed from the reference
  H.ok(body:sub(1, 100):match("^N+$"), "the unread start is N")
  H.eq(seq:sub(400, 500), body:sub(400, 500))
  local ns = select(2, body:gsub("N", ""))
  H.log(("    [consensus] written as FASTA: %d %s, %d of them N where no read reached")
    :format(#body, rec:unit(), ns))
end)

case("reads_that_will_not_place_are_reported_not_dropped", function()
  reset()
  local buf, _, rec = open("ncbi/L09137.gb")
  local seq = rec.seq:tostring():upper()
  local path = write_run("mix", seq, { { at = 300, len = 500, strand = 1 } })
  local junk = write_file("junk.fa", ">junk nothing like it\n" .. ("ACGGATTACA"):rep(40) .. "\n")
  local vb, cons = CU.run(buf, { path, junk })
  H.eq(1, cons.stats.reads)
  local text = view_text(vb)
  H.ok(text:find("reads (1 placed, 1 not)", 1, true), text)
  H.ok(text:find("junk", 1, true), "the read that would not place is named")
end)

case("simulated_reads_with_known_errors_recover_the_truth", function()
  local S = dofile(H.root .. "/tests/tools/consensus_sim.lua")
  local pio = require("plasmid.io")
  local ref = assert(pio.read(H.fixture("ncbi/L09137.gb"))).records[1].seq:tostring():upper():sub(1, 1500)
  local res = S.run({ seq = ref, len = 400, depths = { 1, 3, 6 }, tops = { 36 },
    n_sub = 15, n_del = 1, seed = 404 })
  local rows = {}
  for _, r in ipairs(res.rows) do
    rows[#rows + 1] = ("depth %d: %d/%d variants, %d false (%.0f per 10 kb)")
      :format(r.depth, r.variants_called, r.variants_covered, r.false_calls, r.false_per_10kb)
    H.ok(r.placed == r.reads, ("depth %d: %d of %d reads placed"):format(r.depth, r.placed, r.reads))
  end
  local one, three, six = res.rows[1], res.rows[2], res.rows[3]
  -- a run this clean should find almost every planted change where it reads
  H.ok(six.variants_called >= six.variants_covered - 1,
    ("depth 6 recovered %d of %d"):format(six.variants_called, six.variants_covered))
  -- and depth should buy fewer wrong calls, not more
  H.ok(six.false_per_10kb <= one.false_per_10kb,
    ("false calls per 10 kb: depth 1 %.1f, depth 6 %.1f"):format(one.false_per_10kb, six.false_per_10kb))
  H.ok(six.false_per_10kb < 20, ("depth 6 makes %.1f wrong calls per 10 kb"):format(six.false_per_10kb))
  local _ = three
  H.log("    [consensus] simulated reads (Q36 middle, errors at the rate the scores declare): " ..
    table.concat(rows, "; "))
end)

case("the_consensus_matches_an_independent_calculation", function()
  -- tests/oracle/expected/consensus.json is what tests/tools/consensus_check.py
  -- -- a second implementation, in Python, working from the placed
  -- coordinates alone -- makes of the same three read sets. Regenerate both
  -- with:
  --   nvim -l tests/tools/consensus_dump.lua dump.json
  --   python tests/tools/consensus_check.py dump.json --oracle=tests/oracle/expected/consensus.json
  package.path = H.root .. "/tests/tools/?.lua;" .. package.path
  local D = dofile(H.root .. "/tests/tools/consensus_data.lua")
  local want = vim.json.decode(H.read(H.root .. "/tests/oracle/expected/consensus.json"),
    { luanil = { object = true, array = true } })
  local checked, sets = 0, {}
  for _, set in ipairs(D.SETS) do
    local _, placements, cons = D.build(H.root, set)
    local got = D.digest(cons)
    local w = assert(want.sets[set.name], set.name)
    H.eq(w.sequence, got.sequence, set.name .. ": the consensus sequence")
    H.eq(w.confidence, got.confidence, set.name .. ": the per-position verdicts")
    H.eq(w.variants, got.variants, set.name .. ": the variant positions")
    H.eq(w.discordant, got.discordant, set.name .. ": the disagreements")
    H.eq(w.uncovered, got.uncovered, set.name .. ": the stretches no read reached")
    H.eq(w.insertions, got.insertions, set.name .. ": the insertion sites")
    H.eq(w.depth, got.depth, set.name .. ": the depth at every position")
    H.eq(w.score, got.score, set.name .. ": the margin at every position")
    checked = checked + cons.stats.covered
    sets[#sets + 1] = ("%s %d reads, %d covered, %d variants, %d disagreements")
      :format(set.name, #placements, cons.stats.covered, #got.variants, #got.discordant)
  end
  H.log(("    [consensus] %d positions agree with the independent calculation: %s")
    :format(checked, table.concat(sets, "; ")))
end)

case("placing_a_read_here_and_in_the_read_table_gives_the_same_answer", function()
  reset()
  local buf, _, rec = open("ncbi/L09137.gb")
  local seq = rec.seq:tostring():upper()
  local path = write_run("same", seq, {
    { at = 300, len = 500, strand = 1 },
    { at = 800, len = 500, strand = -1 },
  })
  local _, rows_table = AL.align_reads(buf, { path })
  reset()
  local buf2 = open("ncbi/L09137.gb")
  local _, _, rows_cons = CU.run(buf2, { path })
  H.eq(#rows_table, #rows_cons)
  for i = 1, #rows_table do
    H.eq(rows_table[i].aln.ref_start, rows_cons[i].aln.ref_start)
    H.eq(rows_table[i].aln.ref_stop, rows_cons[i].aln.ref_stop)
    H.eq(rows_table[i].aln.strand, rows_cons[i].aln.strand)
    H.eq(rows_table[i].trim.from, rows_cons[i].trim.from)
  end
end)

return T
