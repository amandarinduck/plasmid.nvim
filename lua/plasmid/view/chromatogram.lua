-- The chromatogram: four dye traces, the bases called from them, and the
-- quality of each call, drawn on the braille canvas.
--
-- The scale that matters is the one a disagreement is judged at. A whole
-- 1,100-base read across a terminal is four lines of scribble; what a reader
-- actually does with a trace is put one base in the middle of a window of a
-- few dozen and look at whether the peak under it is a peak. So the window is
-- a span of bases, the caller says which base is in the middle, and the
-- picture is drawn at whatever resolution that leaves.
--
-- Vertical scale. Fluorescence is not calibrated between runs, between
-- capillaries, or along one read -- signal decays towards the end of a read
-- and the basecaller rescales as it goes -- so there is no absolute unit to
-- draw against. Two scales are honest and they answer different questions:
--
--   window     the tallest sample inside this window is full height. A weak
--              region stays legible and the relative heights of the four
--              dyes, which is what decides whether a peak is mixed, are read
--              correctly. The default.
--   trace      the tallest sample anywhere in the read is full height, so
--              windows can be compared with each other and a dying signal
--              looks like one.
--
-- Whichever is in force, the number it corresponds to is printed, because a
-- picture whose scale is not stated is not a measurement. A sample above the
-- ceiling is clipped at the top rather than drawn off the canvas, and the
-- clipping is counted and reported.
--
-- A mixed peak -- two dyes at one position, a heterozygote or a mixed
-- template -- has to be visible as one. Each dye is its own polyline in its
-- own colour rather than a filled or stacked area, so two peaks at the same
-- scan are two curves of comparable height crossing the same column, and the
-- secondary-to-primary ratio at the called base is reported as a number.
local Canvas = require("plasmid.view.canvas")

local M = {}

-- Quality is drawn against a fixed ceiling rather than the window's own
-- maximum: phred values mean the same thing everywhere, and a bar chart that
-- rescaled per window would make a run of q20 look like a run of q60. 60 is
-- where modern basecallers top out (the fixtures reach 62).
M.QUALITY_CEILING = 60

-- Below `low` a base is not worth arguing about and above `high` it is not
-- worth doubting; these are the thresholds the bars are coloured at.
M.QUALITY_LOW = 20
M.QUALITY_HIGH = 40

--- Dye colours. The four bases already have highlight groups in this plugin
--- (the linear view colours residues with them), so a trace is the same
--- colour as the sequence it produced.
M.BASE_HL = {
  A = "PlasmidBaseA", C = "PlasmidBaseC", G = "PlasmidBaseG", T = "PlasmidBaseT",
  U = "PlasmidBaseT",
}

local AMBIGUOUS = {
  R = true, Y = true, S = true, W = true, K = true, M = true,
  B = true, D = true, H = true, V = true, N = true,
}

function M.base_hl(b)
  return M.BASE_HL[(b or ""):upper()] or "PlasmidBaseN"
end

---------------------------------------------------------------------------
-- The window
---------------------------------------------------------------------------

--- Median spacing between consecutive peaks, in scans. Used to decide how
--- much trace to show either side of the first and last base of a window:
--- half a base's worth, so a window of bases is a window of trace rather
--- than a picture that starts and ends exactly on two peak maxima.
function M.peak_spacing(peaks)
  local n = #peaks
  if n < 2 then return 12 end
  local gaps = {}
  for i = 2, n do gaps[i - 1] = peaks[i] - peaks[i - 1] end
  table.sort(gaps)
  local mid = gaps[math.ceil(#gaps / 2)]
  return math.max(1, mid)
end

--- The window around base `center`, `n` bases wide, clamped to the read.
--- Returns { from, to, scan_from, scan_to }.
function M.window(trace, center, n)
  local total = #trace.bases
  n = math.max(1, math.min(n, total))
  center = math.max(1, math.min(center or 1, total))
  local from = math.max(1, math.min(center - math.floor((n - 1) / 2), total - n + 1))
  local to = math.min(total, from + n - 1)
  local peaks = trace.peaks
  local pad = math.floor(M.peak_spacing(peaks) / 2)
  local scan_from, scan_to
  if peaks and peaks[from] and peaks[to] then
    scan_from = math.max(0, peaks[from] - pad)
    scan_to = peaks[to] + pad
  else
    -- no peak positions: fall back to an even split of the scans
    scan_from = math.floor((from - 1) / total * trace.scans)
    scan_to = math.ceil(to / total * trace.scans)
  end
  if scan_to <= scan_from then scan_to = scan_from + 1 end
  return { from = from, to = to, center = center, scan_from = scan_from, scan_to = scan_to }
end

--- Tallest sample in a scan range across all four channels. `s0`/`s1` are
--- scan positions as PLOC stores them (0-based); the arrays are 1-based.
function M.peak_max(trace, s0, s1)
  local max = 0
  for _, c in ipairs(trace.channels) do
    local a = math.max(1, (s0 or 0) + 1)
    local b = math.min(#c.data, (s1 or #c.data) + 1)
    for i = a, b do
      local v = c.data[i]
      if v > max then max = v end
    end
  end
  return max
end

--- Tallest sample in the whole read, cached on the trace.
function M.trace_max(trace)
  if not trace._max then trace._max = M.peak_max(trace, 0, trace.scans) end
  return trace._max
end

--- The four channel heights at one base's peak, tallest first:
--- { { base, value }, ... } plus the ratio of the second to the first.
--- That ratio is how a mixed peak is argued about: a clean call is a few
--- percent, a true heterozygote is around half, a 50/50 mixed template
--- approaches one.
function M.peak_heights(trace, i)
  local scan = trace.peaks and trace.peaks[i]
  if not scan then return nil end
  local out = {}
  for _, c in ipairs(trace.channels) do
    out[#out + 1] = { base = c.base, value = c.data[scan + 1] or 0 }
  end
  table.sort(out, function(a, b) return a.value > b.value end)
  local ratio = out[1] and out[1].value > 0 and (out[2].value / out[1].value) or 0
  return out, ratio
end

---------------------------------------------------------------------------
-- Drawing
---------------------------------------------------------------------------

local function round(x) return math.floor(x + 0.5) end

--- Draw a chromatogram. `opts`:
---   width, height   canvas size in cells (height is the trace area only)
---   center          base to put in the middle of the window
---   bases           bases across the window
---   scale           "window" (default) or "trace"
---   mark            base to mark as the current one (defaults to center)
---   quality_rows    cells of quality bar chart above the bases (default 2)
---
--- Returns lines, highlight runs { row0, byte0, byte1, group }, and a table
--- of what was drawn: the window, the scale used, the per-cell base index,
--- and how many samples were clipped.
function M.render(trace, opts)
  opts = opts or {}
  local w = math.max(20, opts.width or 100)
  local th = math.max(4, opts.height or 12)
  local qh = opts.quality_rows == 0 and 0 or math.max(1, opts.quality_rows or 2)
  local win = M.window(trace, opts.center, opts.bases or 30)
  local mark = opts.mark or win.center

  local scale_mode = opts.scale == "trace" and "trace" or "window"
  local ceiling = scale_mode == "trace" and M.trace_max(trace)
    or M.peak_max(trace, win.scan_from, win.scan_to)
  if ceiling <= 0 then ceiling = 1 end

  -- rows: quality bars, the called bases, the ruler, then the traces
  local base_row = qh
  local ruler_row = qh + 1
  local trace_top = qh + 2
  local rows = trace_top + th
  local cv = Canvas.new(w, rows)

  -- scan -> dot column, and back
  local span = win.scan_to - win.scan_from
  local dw = cv.dw
  local function col_of(scan) return (scan - win.scan_from) / span * (dw - 1) end
  local function scan_of(x) return win.scan_from + x / (dw - 1) * span end

  local floor_y = (trace_top + th) * 4 - 1   -- bottom dot row of the trace area
  local head_y = trace_top * 4               -- top dot row of the trace area
  local amp = floor_y - head_y

  -- Each dye as a polyline. Where more than one sample falls in a dot column
  -- the largest is drawn: at a few dozen bases across a terminal a sharp peak
  -- is one or two samples wide, and averaging would shave the very thing the
  -- picture is read for.
  local clipped = 0
  for _, ch in ipairs(trace.channels) do
    local group = M.base_hl(ch.base)
    local prev_y
    for x = 0, dw - 1 do
      local s0 = math.max(1, math.floor(scan_of(x - 0.5)) + 1)
      local s1 = math.min(#ch.data, math.ceil(scan_of(x + 0.5)) + 1)
      local v
      for i = s0, s1 do
        local d = ch.data[i]
        if d and (not v or d > v) then v = d end
      end
      if v then
        if v > ceiling then clipped = clipped + 1 end
        local frac = math.min(1, math.max(0, v / ceiling))
        local y = floor_y - frac * amp
        if prev_y then cv:line(x - 1, prev_y, x, y, group) else cv:dot(x, y, group) end
        prev_y = y
      end
    end
  end

  -- the baseline, so zero signal is visibly zero rather than the bottom of
  -- the picture
  for x = 0, dw - 1, 4 do cv:dot(x, floor_y, "PlasmidTraceAxis") end

  -- the called bases at their own peak positions, with quality above
  local base_cell = {}
  local qual = trace.quality
  for i = win.from, win.to do
    local scan = trace.peaks and trace.peaks[i]
    if scan then
      local c = round(col_of(scan) / 2)
      if c >= 0 and c < w then
        local b = trace.bases:sub(i, i)
        base_cell[c] = i
        local group = AMBIGUOUS[b:upper()] and "PlasmidTraceMixed" or M.base_hl(b)
        if i == mark then group = "PlasmidTraceCursor" end
        cv:put(c, base_row, b, group, i)
        if qh > 0 and qual and qual[i] then
          local q = math.min(qual[i], M.QUALITY_CEILING)
          local top = qh * 4 - 1
          local n = round(q / M.QUALITY_CEILING * (qh * 4))
          local qgroup = q >= M.QUALITY_HIGH and "PlasmidTraceQualHigh"
            or (q >= M.QUALITY_LOW and "PlasmidTraceQualMid" or "PlasmidTraceQualLow")
          for k = 0, n - 1 do
            cv:dot(2 * c, top - k, qgroup, i)
            cv:dot(2 * c + 1, top - k, qgroup, i)
          end
        end
      end
    end
  end

  -- the ruler: the base number every ten bases, left-aligned under its base
  for i = win.from, win.to do
    if i % 10 == 0 or i == win.from or i == win.to then
      local scan = trace.peaks and trace.peaks[i]
      local c = scan and round(col_of(scan) / 2)
      local label = tostring(i)
      if c and cv:text_free(c, ruler_row, #label) and c + #label <= w then
        cv:put(c, ruler_row, label, "PlasmidAlignCoord", i)
      end
    end
  end

  -- a dotted guide through the trace area at the marked base, so the eye can
  -- carry the base call down onto its peak
  local mscan = trace.peaks and trace.peaks[mark]
  if mscan and mark >= win.from and mark <= win.to then
    local x = round(col_of(mscan))
    cv:line(x, head_y, x, floor_y, "PlasmidTraceCursor", nil, true)
  end

  local lines, runs, cell_bytes, owners = cv:render()
  local hl = {}
  for r, rr in ipairs(runs) do
    for _, run in ipairs(rr) do hl[#hl + 1] = { r - 1, run[1], run[2], run[3] } end
  end
  return lines, hl, {
    window = win, scale = scale_mode, ceiling = ceiling, clipped = clipped,
    base_row = base_row, trace_top = trace_top, rows = rows,
    base_cell = base_cell, cell_bytes = cell_bytes, owners = owners,
    trace_ceiling = M.trace_max(trace),
  }
end

---------------------------------------------------------------------------
-- Prose about the picture
---------------------------------------------------------------------------

local function thousands(n)
  local s = ("%d"):format(math.floor(n + 0.5))
  local out = s:reverse():gsub("(%d%d%d)", "%1,"):reverse()
  return (out:gsub("^,", ""))
end

M.thousands = thousands

--- What the vertical axis means, in words, with both numbers in it.
function M.scale_text(info)
  local which = info.scale == "trace" and "the tallest sample in the read"
    or "this window's tallest sample"
  local other = info.scale == "trace"
    and ("window scale would be %s"):format(thousands(info.ceiling))
    or ("whole trace is %s"):format(thousands(info.trace_ceiling))
  local text = ("vertical scale 0–%s, %s (%s)"):format(thousands(info.ceiling), which, other)
  if info.clipped > 0 then
    text = text .. (" · %d sample%s clipped at the top"):format(info.clipped,
      info.clipped == 1 and "" or "s")
  end
  return text
end

--- The current base in one line: what was called, how good the call is, and
--- the four dye heights under it.
function M.base_text(trace, i)
  local b = trace.bases:sub(i, i)
  local parts = { ("base %d of %d: %s"):format(i, #trace.bases, b) }
  if trace.quality and trace.quality[i] then
    parts[#parts + 1] = ("q%d"):format(trace.quality[i])
  else
    parts[#parts + 1] = "no quality in this file"
  end
  local heights, ratio = M.peak_heights(trace, i)
  if heights then
    parts[#parts + 1] = ("scan %d"):format(trace.peaks[i])
    local bits = {}
    for _, h in ipairs(heights) do bits[#bits + 1] = ("%s %d"):format(h.base, h.value) end
    parts[#parts + 1] = table.concat(bits, "  ")
    local verdict = ratio >= 0.4 and " — a mixed peak"
      or (ratio >= 0.2 and " — a shoulder on the call" or "")
    parts[#parts + 1] = ("second/first %.2f%s"):format(ratio, verdict)
  end
  return table.concat(parts, "  ·  ")
end

return M
