-- The three read sets the independent check is run over, built the same way
-- every time so the Lua suite and the Python script are looking at the same
-- reads. A linear reference, a circular one with reads through the origin,
-- and a set with no quality at all.
--
-- Used by tests/tools/consensus_dump.lua (which writes them out for
-- tests/tools/consensus_check.py) and by tests/spec/consensus_spec.lua
-- (which compares what the engine makes of them with what Python made of
-- them, committed in tests/oracle/expected/consensus.json).
local D = {}

local A = require("plasmid.bio.align")
local CO = require("plasmid.bio.consensus")
local S = require("consensus_sim")

D.SETS = {
  { name = "puc19_linear", fixture = "ncbi/L09137.gb", slice = 2000, circular = false,
    reads = 24, len = 400, top = 36, seed = 11, quality = true },
  { name = "pbr322_circular", fixture = "ncbi/J01749.gb", circular = true,
    reads = 40, len = 500, top = 32, seed = 23, quality = true },
  { name = "puc19_no_quality", fixture = "ncbi/L09137.gb", slice = 1200, circular = false,
    reads = 12, len = 350, top = 34, seed = 31, quality = false },
}

local function placements_for(ref, truth, circular, n, len, top, rnd)
  local placements = {}
  for i = 1, n do
    local start = rnd(#truth)
    local source = circular and (truth .. truth) or truth
    local at = circular and start or math.min(start, math.max(1, #truth - len + 1))
    local seq, qual = S.read(source, at, len, top, rnd)
    local aln = A.place(ref, seq, { circular = circular, mode = "semi", max_cells = 1 })
    if aln then
      local q = qual
      if aln.strand == -1 then
        local rq = {}
        for k = #q, 1, -1 do rq[#rq + 1] = q[k] end
        q = rq
      end
      local ops = {}
      for k, op in ipairs(aln.ops) do ops[k] = { op = op.op, n = op.n } end
      placements[#placements + 1] = {
        name = ("read%02d"):format(i),
        seq = aln.query_rc or seq,
        qual = q,
        strand = aln.strand,
        ref_start = aln.ref_start_abs or aln.ref_start,
        query_start = aln.query_start,
        ops = ops,
      }
    end
  end
  return placements
end

--- Build one set. `root` is the repository root.
function D.build(root, set)
  local pio = require("plasmid.io")
  local rec = assert(pio.read(root .. "/tests/fixtures/" .. set.fixture)).records[1]
  local ref = rec.seq:tostring():upper()
  if set.slice then ref = ref:sub(1, set.slice) end
  local rnd = S.rng(set.seed)
  local truth = S.truth(ref, 12, 1, rnd)
  local placements = placements_for(ref, truth, set.circular, set.reads, set.len, set.top, rnd)
  if not set.quality then
    for _, p in ipairs(placements) do p.qual = nil end
  end
  local cons = CO.build({ length = #ref, reference = ref, circular = set.circular,
    placements = placements })
  return ref, placements, cons
end

--- The part of a consensus the oracle compares: everything a reader would act
--- on, and nothing that is an artefact of how it is stored.
function D.digest(cons)
  local ins = {}
  for i, site in ipairs(cons.insertions) do
    ins[i] = { pos = site.pos, seq = site.seq, n = site.n, fwd = site.fwd, rev = site.rev,
      without = site.without, called = site.called and true or false, score = site.score }
  end
  local depth, score, conf = {}, {}, {}
  for p = 1, cons.length do
    local c = cons.columns[p]
    depth[p] = c and c.cov or 0
    score[p] = c and c.score or 0
    conf[p] = c and (c.confidence or (c.disagree and "disagree" or "")) or ""
  end
  return {
    sequence = cons.sequence,
    variants = cons.variants,
    discordant = cons.discordant,
    uncovered = cons.uncovered,
    insertions = ins,
    depth = depth,
    score = score,
    confidence = table.concat(conf, ","),
    stats = cons.stats,
  }
end

return D
