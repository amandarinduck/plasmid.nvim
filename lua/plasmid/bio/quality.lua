-- Phred quality: what a score is, and the three things this plugin does with
-- one.
--
-- A phred score is Q = -10 log10 P(the base call is wrong). Q20 is one error
-- in a hundred, Q30 one in a thousand. A Sanger read from a capillary
-- machine is unusable for the first twenty or so bases (the primer peak and
-- the dye blob are still coming off the column), good for several hundred in
-- the middle, and decays at the 3' end as the peaks broaden and merge. The
-- scores are the only honest record of where that read can be believed.
--
-- Three uses, and no others:
--
--   trimming      the unreliable ends are cut off before the read is placed,
--                 because aligning noise against a reference invents
--                 differences that are not in the molecule. The cut is
--                 reported, never silent, and the untrimmed extent is
--                 reported beside it.
--   the claim     a difference under a low score is a weaker claim than one
--                 in clean sequence. It is still shown, with its score, and
--                 marked as weak: it is a reason to look at the trace, not a
--                 reason to hide the base.
--   the vote      in a consensus across reads, a base votes with its score.
--                 Q is a log probability, so adding scores for the same base
--                 is multiplying independent likelihoods, and the margin
--                 between the winning base and the runner-up is itself in
--                 phred units.
--
-- A read with no quality at all -- a FASTA from the facility, a sequence
-- typed off a page -- is not trimmed, its differences are not marked weak,
-- and in a consensus every one of its bases votes with `assumed` (Q20 by
-- default, stated in the view). That is the one place a number is invented,
-- and it is invented visibly.
--
-- Quality reaches this module as `rec.quality`: an array of integers, one per
-- base of `rec.seq`, in the record's own 5'->3' orientation. Anything that
-- can produce that -- the ABIF reader, a FASTQ reader, a .qual sidecar -- is
-- a source; nothing here knows which.
local M = {}

local function cfg()
  local c = require("plasmid.config").options.quality or {}
  return c
end

M.defaults = {
  -- Mott's algorithm, as phred and the ABI base callers run it and as
  -- Biopython's "abi-trim" implements it. 0.05 is phred's own default error
  -- probability cutoff (Q13); 20 is the shortest read it will look at.
  method = "mott",          -- "mott" | "window" | "none"
  cutoff = 0.05,            -- mott: trim where P(error) is worse than this
  min_length = 20,          -- mott: shorter reads are left alone
  window = 10,              -- window: bases per sliding window
  window_min_qual = 20,     -- window: mean phred a window must reach
  good = 20,                -- at or above this a base is a strong claim
  assumed = 20,             -- a read with no quality votes with this
}

---------------------------------------------------------------------------
-- Scores
---------------------------------------------------------------------------

--- P(error) for a phred score.
function M.p_error(q)
  return 10 ^ (-q / 10)
end

--- The phred score of an error probability, rounded the way base callers do.
function M.from_p(p)
  if p <= 0 then return 93 end
  if p >= 1 then return 0 end
  return math.floor(-10 * math.log(p, 10) + 0.5)
end

--- Mean quality of scores[from..to], averaged over error probabilities and
--- turned back into a score. Averaging the scores themselves would average
--- logarithms, which makes a run containing one hopeless base look better
--- than it is.
function M.mean(scores, from, to)
  from, to = from or 1, to or #scores
  if to < from then return nil end
  local sum = 0
  for i = from, to do sum = sum + M.p_error(scores[i] or 0) end
  return M.from_p(sum / (to - from + 1))
end

--- Scores of a record, or nil. Accepts the array the ABIF reader attaches and
--- the one a FASTQ or .qual reader would; anything whose length does not
--- match the sequence is refused rather than silently misaligned.
function M.of(rec)
  if not rec then return nil end
  local q = rec.quality
  if type(q) ~= "table" or #q == 0 then return nil end
  if rec.seq and #q ~= rec.seq:len() then return nil end
  return q
end

--- "high" or "low", by `quality.good`. Used to say which kind of claim a
--- difference is.
function M.band(q, good)
  if q == nil then return nil end
  return q >= (good or cfg().good or M.defaults.good) and "high" or "low"
end

---------------------------------------------------------------------------
-- Trimming
---------------------------------------------------------------------------

--- Richard Mott's trimming algorithm, as phred runs it and as Biopython's
--- "abi-trim" implements it: give each base the score `cutoff - P(error)`,
--- which is positive while the base is better than the cutoff and negative
--- when it is worse, and keep the contiguous stretch whose running sum is
--- highest. It is a maximum-subarray problem, so one pass finds the answer.
---
--- This is the algorithm the ABI tooling uses, which is the point: a read
--- trimmed here and a read trimmed by the facility's own software should
--- start and end at the same base. Two details are copied from Biopython
--- rather than derived, so the two agree exactly:
---
---   * the running sum starts at zero *after* the first base, so base 1 is
---     always outside the kept stretch. On a real capillary read base 1 is
---     noise anyway, but on a synthetic read of uniform quality it is a
---     surprise, and it is the reason a perfect read comes back 1 bp short.
---   * the end is the index of the highest running sum, taken as an
---     exclusive bound, so the last base of the stretch is dropped too.
---
--- Returns from, to (1-based, inclusive) or nil when nothing survives.
function M.mott(scores, opts)
  opts = opts or {}
  local cutoff = opts.cutoff or cfg().cutoff or M.defaults.cutoff
  local n = #scores
  local min_length = opts.min_length or cfg().min_length or M.defaults.min_length
  if n <= min_length then return 1, n end
  local run, best, best_at = 0, 0, 0
  local start, started = 0, false
  for i = 2, n do
    run = run + cutoff - M.p_error(scores[i] or 0)
    if run < 0 then
      run = 0
    else
      if not started then start, started = i - 1, true end
      if run > best then best, best_at = run, i - 1 end
    end
  end
  if not started or best_at <= start then return nil end
  return start + 1, best_at
end

--- A sliding window over the scores, the other way sequencing software does
--- this: walk in from each end until `window` consecutive bases average
--- `window_min_qual` or better, and cut there. It reacts to a single bad
--- patch more sharply than Mott does, which is wanted when a read has one
--- dirty stretch and clean sequence beyond it.
--- Returns from, to (1-based, inclusive) or nil.
function M.window_trim(scores, opts)
  opts = opts or {}
  local c = cfg()
  local w = opts.window or c.window or M.defaults.window
  local thr = opts.window_min_qual or c.window_min_qual or M.defaults.window_min_qual
  local n = #scores
  if n < w then return 1, n end
  local from, to
  for i = 1, n - w + 1 do
    if (M.mean(scores, i, i + w - 1) or 0) >= thr then from = i break end
  end
  if not from then return nil end
  for i = n - w + 1, from, -1 do
    if (M.mean(scores, i, i + w - 1) or 0) >= thr then to = i + w - 1 break end
  end
  if not to or to < from then return nil end
  return from, to
end

--- Trim a read. `scores` may be nil (no quality): then the whole read is
--- kept and `method` is "none", which is how a FASTA read goes through here
--- unchanged.
---
--- Returns a table, always: { from, to, kept, method, dropped_start,
--- dropped_stop, length, mean, mean_kept, empty }. `empty` is true when the
--- algorithm kept nothing, in which case from/to still span the whole read --
--- a read that fails trimming entirely is reported, not discarded.
function M.trim(scores, opts)
  opts = opts or {}
  local c = cfg()
  local method = opts.method or c.method or M.defaults.method
  local n = scores and #scores or (opts.length or 0)
  local t = { length = n, method = "none", from = 1, to = n, dropped_start = 0, dropped_stop = 0 }
  if not scores or #scores == 0 then
    t.kept = n
    t.quality = false
    return t
  end
  t.quality = true
  t.mean = M.mean(scores)
  if method == "none" then
    t.kept = n
    t.mean_kept = t.mean
    return t
  end
  local from, to
  if method == "window" then
    from, to = M.window_trim(scores, opts)
  else
    from, to = M.mott(scores, opts)
    method = "mott"
  end
  t.method = method
  if not from then
    t.empty = true
    t.kept = n
    t.mean_kept = t.mean
    return t
  end
  t.from, t.to = from, to
  t.dropped_start, t.dropped_stop = from - 1, n - to
  t.kept = to - from + 1
  t.mean_kept = M.mean(scores, from, to)
  return t
end

--- A one-line account of a trim, for a view header. Reports both extents:
--- what was kept and what was cut, never just the kept part.
function M.describe(t, unit)
  unit = unit or "bp"
  if not t or not t.quality then return "no quality scores; the whole read is used" end
  if t.method == "none" then
    return ("%d %s, mean Q%d; trimming is off"):format(t.length, unit, t.mean or 0)
  end
  if t.empty then
    return ("%d %s, mean Q%d; %s trimming keeps nothing, so the whole read is used")
      :format(t.length, unit, t.mean or 0, t.method)
  end
  return ("%s-trimmed to %d..%d of %d %s (%d cut at 5', %d at 3'); mean Q%d over the read, Q%d over the kept part")
    :format(t.method, t.from, t.to, t.length, unit, t.dropped_start, t.dropped_stop,
      t.mean or 0, t.mean_kept or 0)
end

---------------------------------------------------------------------------
-- Quality of a difference
---------------------------------------------------------------------------

--- The scores behind a difference, in the orientation it was aligned in.
--- `d.qpos` is the query index plasmid.bio.align records for it. A
--- substitution is judged by its own bases, an insertion by the inserted
--- bases, a deletion by the two bases that flank the gap -- the deleted base
--- has no call of its own, so the claim rests on its neighbours.
--- Returns the lowest score involved and the mean, or nil without quality.
function M.of_difference(d, scores)
  if not scores or not d.qpos then return nil end
  local lo, acc, n = nil, 0, 0
  local function take(i)
    local q = scores[i]
    if not q then return end
    lo = (lo == nil or q < lo) and q or lo
    acc, n = acc + M.p_error(q), n + 1
  end
  if d.kind == "del" then
    take(d.qpos - 1)
    take(d.qpos)
  else
    for i = d.qpos, d.qpos + math.max(d.len, 1) - 1 do take(i) end
  end
  if n == 0 then return nil end
  return lo, M.from_p(acc / n)
end

--- Attach `qual` (the lowest score behind the difference), `qual_mean` and
--- `weak` to every difference in a list. `scores` are in the orientation the
--- query was aligned in, so a minus-strand read passes its reversed scores.
function M.annotate(diffs, scores, opts)
  opts = opts or {}
  local good = opts.good or cfg().good or M.defaults.good
  for _, d in ipairs(diffs) do
    local lo, mean = M.of_difference(d, scores)
    d.qual, d.qual_mean = lo, mean
    d.weak = lo ~= nil and lo < good or nil
  end
  return diffs
end

---------------------------------------------------------------------------
-- Reading quality that comes beside a FASTA
---------------------------------------------------------------------------

--- A Phred ".qual" file: FASTA-shaped, with whitespace-separated integers
--- instead of residues. Capillary facilities have sent these beside the
--- FASTA for as long as they have sent FASTA, and Biopython reads them as the
--- "qual" format. This is not a sequence reader and does not belong in
--- plasmid.io: it only answers "are there scores for this read", which is a
--- quality question.
--- Returns { [name] = { scores... }, ... } in file order, plus the order.
function M.parse_qual(text)
  local by_name, order = {}, {}
  local cur
  for line in (text:gsub("\r\n", "\n") .. "\n"):gmatch("(.-)\n") do
    if line:sub(1, 1) == ">" then
      local id = line:sub(2):match("^(%S+)") or ("record" .. (#order + 1))
      cur = {}
      by_name[id] = cur
      order[#order + 1] = id
    elseif cur then
      for tok in line:gmatch("%-?%d+") do cur[#cur + 1] = tonumber(tok) end
    end
  end
  return by_name, order
end

--- Quality beside a sequence file: `reads.fa` is accompanied by
--- `reads.fa.qual` or `reads.qual`. Returns the table parse_qual gives, or
--- nil when there is no sidecar.
function M.sidecar(path)
  if not path or path == "" then return nil end
  for _, cand in ipairs({ path .. ".qual", (path:gsub("%.[^.%/]*$", "")) .. ".qual" }) do
    if vim.fn.filereadable(cand) == 1 then
      local fh = io.open(cand, "rb")
      if fh then
        local text = fh:read("*a")
        fh:close()
        local by_name, order = M.parse_qual(text)
        if #order > 0 then return by_name, order, cand end
      end
    end
  end
  return nil
end

return M
