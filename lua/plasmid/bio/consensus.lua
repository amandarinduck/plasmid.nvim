-- A consensus across a run of placed reads.
--
-- A sequencing run is read to answer one question: what is the molecule?
-- Placing the reads one at a time answers it one read at a time, and a
-- difference seen in a single read is not the same claim as the same
-- difference seen in four reads from both ends of the plate. This module
-- turns a set of placed reads into a per-position account of what they say.
--
-- The arithmetic, and why it is this arithmetic:
--
--   * A base votes with its phred score. Q is -10 log10 P(wrong), so adding
--     the scores of independent reads that call the same base adds log
--     probabilities: the sum is the evidence for that base, in phred units.
--     The margin between the winning base and the runner-up is a log-odds
--     ratio, also in phred units, and it is what `score` reports.
--   * Scores are capped at `max_qual` and floored at `min_qual`. The cap
--     stops one instrument's optimistic Q60 from outvoting a crowd; the
--     floor keeps a hopeless base from voting at all without making its vote
--     negative, which phred scores cannot express.
--   * A read with no quality votes `assumed` (Q20) per base. That number is
--     invented, so the view says how many reads it was invented for.
--   * Strand is counted, never weighted. The two strands of a capillary run
--     are not independent samples of the same error -- a compression or a
--     dye blob is strand-specific, which is exactly why a disagreement seen
--     on both strands is a different claim from one seen on a single read --
--     but there is no defensible number for "how much more". So the strand
--     counts are carried to the call and reported, and a variant that both
--     strands see is labelled differently from one that a single strand or a
--     single read sees. The weighing is left to the reader, with the
--     evidence in front of them.
--
-- Where coverage is one there is no agreement to measure: the consensus is
-- that read's base, and the position is marked as resting on a single read.
-- Where coverage is zero there is no consensus at all: the position is
-- uncovered, the consensus sequence carries N there, and the uncovered
-- stretches are listed. Nothing is copied from the reference to fill a gap.
local M = {}

local Q = require("plasmid.bio.quality")

M.defaults = {
  assumed_qual = 20,        -- a read with no scores votes this per base
  max_qual = 60,            -- cap on one base's vote
  min_qual = 3,             -- floor; below this a base barely votes
  min_score = 20,           -- phred margin a call needs to be called confident
  min_minor = 2,            -- reads needed for a minority allele to count as disagreement...
  minor_qual = 30,          -- ... unless one read calls it at this score or better
}

local function cfg()
  return require("plasmid.config").options.consensus or {}
end

local function opt(o, key)
  local v = o[key]
  if v ~= nil then return v end
  v = cfg()[key]
  if v ~= nil then return v end
  return M.defaults[key]
end

---------------------------------------------------------------------------
-- Observations
---------------------------------------------------------------------------

--- Walk one placed read and hand every reference position it covers to
--- `emit(pos, base, qual)`, and every insertion to `emit_ins(after, seq,
--- qual)`. A deletion is an observation too: the read says there is no base
--- at that reference position, and votes for "-" with the quality of the
--- bases that flank the gap, which are the only calls it has there.
---
--- `p` is a placement: { seq, qual, ops, ref_start, query_start }, where
--- `seq` and `qual` are in the orientation the read was aligned in (a
--- minus-strand read passes its reverse complement and its reversed scores)
--- and `ref_start` may run past `length` on a circular record.
--- Returns the first and last reference position covered, in absolute
--- (unwrapped) coordinates.
function M.walk(p, emit, emit_ins)
  local seq, qual = p.seq, p.qual
  local i, j = p.ref_start, p.query_start
  local first, last = nil, nil
  local function q_at(k)
    if not qual then return nil end
    return qual[k]
  end
  for _, op in ipairs(p.ops) do
    if op.op == "M" then
      for k = 0, op.n - 1 do
        emit(i + k, seq:sub(j + k, j + k):upper(), q_at(j + k))
        first = first or (i + k)
        last = i + k
      end
      i, j = i + op.n, j + op.n
    elseif op.op == "D" then
      -- the deleted bases have no call of their own; the claim rests on the
      -- two bases that flank the gap, so the gap votes with the lower of them
      local a, b = q_at(j - 1), q_at(j)
      local gq = (a and b) and math.min(a, b) or a or b
      for k = 0, op.n - 1 do
        emit(i + k, "-", gq)
        first = first or (i + k)
        last = i + k
      end
      i = i + op.n
    else
      local lo
      for k = 0, op.n - 1 do
        local v = q_at(j + k)
        if v and (not lo or v < lo) then lo = v end
      end
      if emit_ins then emit_ins(i - 1, seq:sub(j, j + op.n - 1):upper(), lo) end
      j = j + op.n
    end
  end
  return first, last
end

---------------------------------------------------------------------------
-- The table
---------------------------------------------------------------------------

local function vote(q, o)
  local assumed, maxq, minq = opt(o, "assumed_qual"), opt(o, "max_qual"), opt(o, "min_qual")
  local v = q or assumed
  if v > maxq then v = maxq end
  if v < minq then v = minq end
  return v
end

--- Build the consensus. `o` is
---   { length, reference, circular, placements, ... engine options }
--- where each placement is
---   { name, seq, qual, strand, ops, ref_start, query_start }
--- in the convention M.walk documents.
---
--- Returns { length, columns, sequence, coverage, variants, discordant,
--- insertions, uncovered, stats }. `columns[p]` is nil where no read reaches,
--- and otherwise
---   { cov, fwd, rev, base, ref, score, support, alleles, single, one_strand,
---     disagree, variant }
function M.build(o)
  local L = assert(o.length, "consensus needs the record length")
  local ref = (o.reference or ""):upper()
  local circular = o.circular and true or false
  local cols = {}
  local ins_sites = {}
  local spans = {}
  local no_quality = 0

  local function wrap(p)
    if not circular then return p end
    return (p - 1) % L + 1
  end

  for ri, p in ipairs(o.placements or {}) do
    if not p.qual then no_quality = no_quality + 1 end
    local strand = p.strand == -1 and -1 or 1
    local first, last = M.walk(p, function(pos, base, q)
      local w = wrap(pos)
      if w < 1 or w > L then return end
      local c = cols[w]
      if not c then
        c = { cov = 0, fwd = 0, rev = 0, alleles = {}, order = {} }
        cols[w] = c
      end
      c.cov = c.cov + 1
      if strand == 1 then c.fwd = c.fwd + 1 else c.rev = c.rev + 1 end
      local a = c.alleles[base]
      if not a then
        a = { base = base, n = 0, fwd = 0, rev = 0, qsum = 0, maxq = nil, reads = {} }
        c.alleles[base] = a
        c.order[#c.order + 1] = base
      end
      a.n = a.n + 1
      if strand == 1 then a.fwd = a.fwd + 1 else a.rev = a.rev + 1 end
      a.qsum = a.qsum + vote(q, o)
      if q and (not a.maxq or q > a.maxq) then a.maxq = q end
      if #a.reads < 8 then a.reads[#a.reads + 1] = ri end
    end, function(after, seq, q)
      local w = wrap(after)
      if w < 1 or w > L then return end
      local site = ins_sites[w]
      if not site then
        site = { pos = w, alleles = {}, order = {}, with = 0, with_q = 0 }
        ins_sites[w] = site
      end
      local a = site.alleles[seq]
      if not a then
        a = { seq = seq, n = 0, fwd = 0, rev = 0, qsum = 0 }
        site.alleles[seq] = a
        site.order[#site.order + 1] = seq
      end
      a.n = a.n + 1
      if strand == 1 then a.fwd = a.fwd + 1 else a.rev = a.rev + 1 end
      a.qsum = a.qsum + vote(q, o)
      site.with = site.with + 1
      site.with_q = site.with_q + vote(q, o)
    end)
    if first then spans[#spans + 1] = { from = first, to = last, strand = strand, read = ri } end
  end

  -- Call each covered position.
  local min_score = opt(o, "min_score")
  local min_minor, minor_qual = opt(o, "min_minor"), opt(o, "minor_qual")
  local seqparts = {}
  local variants, discordant, uncovered = {}, {}, {}
  local covered, depth_sum, agree_sum, run_start = 0, 0, 0, nil
  for p = 1, L do
    local c = cols[p]
    local rbase = ref:sub(p, p)
    if not c then
      seqparts[p] = "N"
      if not run_start then run_start = p end
    else
      if run_start then
        uncovered[#uncovered + 1] = { from = run_start, to = p - 1 }
        run_start = nil
      end
      covered = covered + 1
      depth_sum = depth_sum + c.cov
      c.ref = rbase
      -- the winner is the allele with the most evidence; ties go to the
      -- reference base, then to the one seen in more reads, then by letter,
      -- so the same reads always give the same answer
      local best, second
      table.sort(c.order, function(a, b)
        local A, B = c.alleles[a], c.alleles[b]
        if A.qsum ~= B.qsum then return A.qsum > B.qsum end
        if (a == rbase) ~= (b == rbase) then return a == rbase end
        if A.n ~= B.n then return A.n > B.n end
        return a < b
      end)
      best = c.alleles[c.order[1]]
      second = c.order[2] and c.alleles[c.order[2]]
      c.base = best.base
      c.support = best.n
      c.score = math.floor(best.qsum - (second and second.qsum or 0) + 0.5)
      c.fwd_support, c.rev_support = best.fwd, best.rev
      agree_sum = agree_sum + best.n
      c.single = c.cov == 1
      -- "one strand" only means something where the other strand is there to
      -- have agreed and did not reach this base
      c.one_strand = (c.fwd > 0 and c.rev > 0) and (best.fwd == 0 or best.rev == 0) or false
      c.both_strands = best.fwd > 0 and best.rev > 0
      if second then
        local counts_as_disagreement = second.n >= min_minor
          or (second.maxq ~= nil and second.maxq >= minor_qual)
        c.disagree = counts_as_disagreement or nil
        if counts_as_disagreement then
          discordant[#discordant + 1] = p
        end
      end
      if c.base ~= rbase then
        c.variant = true
        c.confidence = (c.cov == 1 and "single read")
          or (c.score < min_score and "weak")
          or (c.one_strand and "one strand")
          or "confirmed"
        variants[#variants + 1] = p
      end
      seqparts[p] = c.base
    end
  end
  if run_start then uncovered[#uncovered + 1] = { from = run_start, to = L } end

  -- Insertions: a read that spans the junction and did not insert there is
  -- evidence against the insertion, so those reads are counted too. A read
  -- spans junction p when it has a base on both sides of it, which on the
  -- absolute (unwrapped) span [from, to] means one of the junctions
  -- from..to-1 folds onto p.
  local insertions = {}
  for p, site in pairs(ins_sites) do
    local spanning = 0
    for _, s in ipairs(spans) do
      local covers
      if circular then
        covers = (p - s.from) % L <= (s.to - s.from) - 1
      else
        covers = p >= s.from and p + 1 <= s.to
      end
      if covers then spanning = spanning + 1 end
    end
    -- one insertion observation per read: the traceback merges a run of
    -- inserted bases into one op, and two insertions cannot follow the same
    -- reference base
    local without = math.max(0, spanning - site.with)
    -- A read that spans the junction without inserting carries no score for
    -- a base that is not there, so it votes `assumed_qual`, the same number
    -- a read with no quality votes anywhere.
    local without_q = without * opt(o, "assumed_qual")
    table.sort(site.order, function(a, b) return site.alleles[a].qsum > site.alleles[b].qsum end)
    local best = site.alleles[site.order[1]]
    site.without = without
    site.called = site.with_q > without_q
    site.score = math.floor(site.with_q - without_q + 0.5)
    site.seq = best.seq
    site.fwd, site.rev = best.fwd, best.rev
    site.n = best.n
    insertions[#insertions + 1] = site
  end
  table.sort(insertions, function(a, b) return a.pos < b.pos end)

  table.sort(variants)
  table.sort(discordant)
  local stats = {
    reads = #(o.placements or {}),
    reads_without_quality = no_quality,
    covered = covered,
    coverage = L > 0 and covered / L or 0,
    mean_depth = covered > 0 and depth_sum / covered or 0,
    total_depth = depth_sum,
    agreement = depth_sum > 0 and agree_sum / depth_sum or 1,
    variants = #variants,
    discordant = #discordant,
    insertions = #insertions,
    uncovered = L - covered,
  }
  return {
    length = L, circular = circular, columns = cols, sequence = table.concat(seqparts),
    variants = variants, discordant = discordant, insertions = insertions,
    uncovered = uncovered, stats = stats, spans = spans,
  }
end

---------------------------------------------------------------------------
-- Reading the result
---------------------------------------------------------------------------

--- Coverage profile in `bins` bins: the mean and the lowest depth in each.
--- The minimum is what matters when a run is checked for gaps, so both are
--- carried and the view can draw either.
function M.profile(cons, bins)
  bins = math.max(1, bins or 60)
  local L = cons.length
  local out = {}
  for b = 1, bins do
    local from = math.floor((b - 1) * L / bins) + 1
    local to = math.floor(b * L / bins)
    if to < from then to = from end
    local sum, lo, hi = 0, nil, 0
    for p = from, math.min(to, L) do
      local c = cons.columns[p]
      local d = c and c.cov or 0
      sum = sum + d
      if lo == nil or d < lo then lo = d end
      if d > hi then hi = d end
    end
    local n = math.min(to, L) - from + 1
    out[b] = { from = from, to = to, mean = n > 0 and sum / n or 0, min = lo or 0, max = hi }
  end
  return out
end

--- The consensus as a molecule rather than as a column per reference base:
--- deletions removed, called insertions spliced in, uncovered positions left
--- as N. It is only as long as the reads make it; nothing is borrowed from
--- the reference to fill a gap, because a run that did not read a stretch
--- has not confirmed it.
function M.sequence(cons)
  local parts = {}
  for p = 1, cons.length do
    local c = cons.columns[p]
    local base = c and c.base or "N"
    if base ~= "-" then parts[#parts + 1] = base end
    for _, site in ipairs(cons.insertions) do
      if site.pos == p and site.called then parts[#parts + 1] = site.seq end
    end
  end
  return table.concat(parts)
end

--- One line describing a position, for the lists and the notifications.
function M.describe(cons, p, unit)
  unit = unit or "bp"
  local c = cons.columns[p]
  if not c then return ("%d: no read covers this %s"):format(p, unit) end
  local parts = {}
  for _, b in ipairs(c.order) do
    local a = c.alleles[b]
    parts[#parts + 1] = ("%s %d (%d+/%d−, Q%d)"):format(b == "-" and "del" or b, a.n, a.fwd, a.rev, a.qsum)
  end
  local head
  if c.variant then
    head = ("%s%d%s"):format(c.ref, p, c.base == "-" and " deleted" or c.base)
  else
    head = ("%s%d"):format(c.ref, p)
  end
  return ("%s  depth %d (%d+/%d−)  %s"):format(head, c.cov, c.fwd, c.rev, table.concat(parts, ", "))
end

return M
