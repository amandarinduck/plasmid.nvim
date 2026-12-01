-- Simulated Sanger reads with known errors at known positions, and what the
-- consensus recovers from them.
--
-- The point of the exercise is the one number the feature lives or dies by:
-- when a run says a base has changed, how often is that true, and how often
-- does it say so when nothing changed? To ask that honestly the simulation
-- has to make quality mean what it claims to mean, so a base with score Q is
-- miscalled with probability 10^(-Q/10) and no other errors are introduced.
-- A consensus that weighs quality is then being tested against a world where
-- quality is the truth, which is the world a phred score describes.
--
-- The molecule being read ("truth") differs from the reference at known
-- positions: substitutions, and one single-base deletion. Reads are cut from
-- the truth, given a capillary quality profile (ragged start, good middle,
-- decaying end), mutated at the rate their own scores declare, and
-- reverse-complemented half the time. The consensus is then compared with
-- the truth position by position.
--
-- Insertions in the truth molecule are not simulated: an insertion lives
-- between two reference positions rather than at one, so it has no entry in
-- the per-position table this harness compares against. Insertions that the
-- reads invent are still seen -- they show up as spurious insertion sites --
-- and are counted.
--
-- The random numbers come from the same Lehmer generator tests/tools/
-- align_reads.lua uses, so a run is the same on every platform.
local S = {}

local A = require("plasmid.bio.align")
local CO = require("plasmid.bio.consensus")
local alphabet = require("plasmid.model.alphabet")

local BASES = { "A", "C", "G", "T" }

function S.rng(seed)
  local s = seed % 2147483647
  if s <= 0 then s = s + 2147483646 end
  return function(n)
    s = (s * 48271) % 2147483647
    local u = (s - 1) / 2147483646
    if n then return math.floor(u * n) + 1 end
    return u
  end
end

---------------------------------------------------------------------------
-- The molecule being read
---------------------------------------------------------------------------

--- `ref` with `n_sub` substitutions and `n_del` single-base deletions at
--- positions drawn from the generator. Returns the truth sequence, the
--- per-reference-position expectation (a base, or "-" where the molecule has
--- lost one) and the list of changed positions.
function S.truth(ref, n_sub, n_del, rnd)
  local expect = {}
  for i = 1, #ref do expect[i] = ref:sub(i, i):upper() end
  local changed = {}
  local picked = {}
  local function pick()
    for _ = 1, 100 do
      local p = rnd(#ref - 60) + 30
      if not picked[p] and not picked[p - 1] and not picked[p + 1] then picked[p] = true; return p end
    end
  end
  for _ = 1, n_sub or 0 do
    local p = pick()
    if p then
      local b = BASES[rnd(4)]
      while b == expect[p] do b = BASES[rnd(4)] end
      expect[p] = b
      changed[#changed + 1] = { pos = p, kind = "sub", base = b }
    end
  end
  for _ = 1, n_del or 0 do
    local p = pick()
    if p then
      expect[p] = "-"
      changed[#changed + 1] = { pos = p, kind = "del" }
    end
  end
  local parts = {}
  for i = 1, #ref do
    if expect[i] ~= "-" then parts[#parts + 1] = expect[i] end
  end
  table.sort(changed, function(a, b) return a.pos < b.pos end)
  return table.concat(parts), expect, changed
end

---------------------------------------------------------------------------
-- Reads
---------------------------------------------------------------------------

--- A capillary quality profile over `n` bases: the first `ramp` bases climb
--- out of the primer peak, the middle sits at `top`, and the last `decay`
--- bases fall away as the peaks broaden. The shape is what an ABI read looks
--- like; the numbers are the knobs an experiment turns.
function S.profile(n, top, ramp, decay)
  ramp, decay = ramp or 35, decay or 120
  local q = {}
  for i = 1, n do
    local v = top
    if i <= ramp then v = 6 + (top - 6) * (i - 1) / math.max(1, ramp - 1) end
    local from_end = n - i
    if from_end < decay then
      local w = 6 + (top - 6) * from_end / decay
      if w < v then v = w end
    end
    q[i] = math.floor(v + 0.5)
  end
  return q
end

--- One read off the truth molecule: residues, scores, and the strand it was
--- handed back on. Every base is miscalled with exactly the probability its
--- own score declares.
function S.read(truth, start, len, top, rnd)
  local q = S.profile(len, top)
  local out = {}
  for k = 1, len do
    local c = truth:sub(start + k - 1, start + k - 1):upper()
    if c == "" then break end
    if rnd() < 10 ^ (-q[k] / 10) then
      local b = BASES[rnd(4)]
      while b == c do b = BASES[rnd(4)] end
      out[k] = b
    else
      out[k] = c
    end
  end
  local seq = table.concat(out)
  local scores = {}
  for k = 1, #seq do scores[k] = q[k] end
  if rnd() < 0.5 then
    local rq = {}
    for k = #scores, 1, -1 do rq[#rq + 1] = scores[k] end
    return alphabet.revcomp(seq), rq, -1
  end
  return seq, scores, 1
end

---------------------------------------------------------------------------
-- One experiment
---------------------------------------------------------------------------

--- Place `reads` against `ref` and pool them. The band is forced (max_cells
--- = 1) so a few hundred placements run in seconds; tests/spec/align_spec
--- and the alignment report are where the band is checked against the full
--- matrix.
function S.place_all(ref, reads, opts)
  local placements = {}
  for _, r in ipairs(reads) do
    local aln = A.place(ref, r.seq, { circular = false, mode = "semi", max_cells = 1 })
    if aln then
      local qual = r.qual
      if aln.strand == -1 and qual then
        local rq = {}
        for k = #qual, 1, -1 do rq[#rq + 1] = qual[k] end
        qual = rq
      end
      -- A.place aligns the reverse complement on a minus-strand hit and
      -- leaves it in query_rc; the ops index that string, so the scores and
      -- the residues both have to be the reversed ones.
      placements[#placements + 1] = {
        name = r.name, seq = aln.query_rc or r.seq, qual = qual, strand = aln.strand,
        ops = aln.ops, ref_start = aln.ref_start, query_start = aln.query_start,
      }
    end
  end
  local _ = opts
  return placements
end

--- One cell of the experiment: `depth`-fold coverage of the reference by
--- reads cut from the truth molecule, `len` bases long, at quality `top`.
--- The reads are placed against the reference, which is what a reader has
--- and the only coordinate system the answer can be given in.
--- Returns the counts the report tabulates.
function S.trial(ref, truth, expect, depth, len, top, rnd, trim)
  local n = math.max(1, math.floor(depth * #ref / len + 0.5))
  local reads = {}
  for i = 1, n do
    local start = rnd(math.max(1, #truth - len + 1))
    local seq, qual, strand = S.read(truth, start, len, top, rnd)
    if trim then
      local Q = require("plasmid.bio.quality")
      local a, b = Q.mott(qual, { cutoff = 0.05, min_length = 20 })
      if a then
        -- the read comes off the machine in its own orientation; trimming
        -- happens before the strand is known, exactly as the plugin does it
        local s2, q2 = seq:sub(a, b), {}
        for k = a, b do q2[#q2 + 1] = qual[k] end
        seq, qual = s2, q2
      end
    end
    reads[i] = { name = ("r%d"):format(i), seq = seq, qual = qual, strand = strand }
  end
  local placements = S.place_all(ref, reads)
  local cons = CO.build({ length = #ref, reference = ref, circular = false, placements = placements })
  local r = { depth = depth, top = top, reads = n, placed = #placements, covered = 0,
    variants_covered = 0, variants_called = 0, variants_confirmed = 0,
    false_calls = 0, false_confirmed = 0, discordant = 0, insertions = #cons.insertions,
    by_depth = {} }
  for p = 1, #ref do
    local c = cons.columns[p]
    if c then
      r.covered = r.covered + 1
      local want, got = expect[p], c.base
      local d = r.by_depth[c.cov] or { n = 0, var = 0, called = 0, wrong = 0 }
      d.n = d.n + 1
      local is_variant = want ~= c.ref
      if is_variant then
        local kind = want == "-" and "del" or "sub"
        r.variants_covered = r.variants_covered + 1
        r[kind .. "_covered"] = (r[kind .. "_covered"] or 0) + 1
        d.var = d.var + 1
        if got == want then
          r.variants_called = r.variants_called + 1
          r[kind .. "_called"] = (r[kind .. "_called"] or 0) + 1
          d.called = d.called + 1
          if c.confidence == "confirmed" then r.variants_confirmed = r.variants_confirmed + 1 end
        end
      elseif got ~= c.ref then
        r.false_calls = r.false_calls + 1
        d.wrong = d.wrong + 1
        if c.confidence == "confirmed" then r.false_confirmed = r.false_confirmed + 1 end
      end
      r.by_depth[c.cov] = d
      if c.disagree then r.discordant = r.discordant + 1 end
    end
  end
  r.recall = r.variants_covered > 0 and r.variants_called / r.variants_covered or nil
  r.false_per_10kb = r.covered > 0 and r.false_calls * 10000 / r.covered or 0
  r.cons = cons
  return r
end

--- The whole experiment: every depth against every quality level.
--- `opts` = { seq, len, depths, tops, n_sub, n_del, seed, trim }.
function S.run(opts)
  opts = opts or {}
  local ref = assert(opts.seq, "consensus_sim needs a reference sequence"):upper()
  local rnd = S.rng(opts.seed or 20250812)
  local truth, expect, changed = S.truth(ref, opts.n_sub or 20, opts.n_del or 2, rnd)
  local rows = {}
  for _, top in ipairs(opts.tops or { 40, 30, 22 }) do
    for _, d in ipairs(opts.depths or { 1, 2, 3, 5, 8 }) do
      local r = S.trial(ref, truth, expect, d, opts.len or 400, top, rnd, opts.trim ~= false)
      r.cons = nil
      rows[#rows + 1] = r
    end
  end
  return { rows = rows, changed = changed, truth = truth, expect = expect, reference = ref }
end

return S
