-- The chromatogram: what the window is, what the vertical scale is, where a
-- base is drawn, and which base's peak is shown when a read is placed on the
-- minus strand.
local H = require("helpers")
local pio = require("plasmid.io")

require("plasmid").setup({})
local buffer = require("plasmid.buffer")
local AL = require("plasmid.alignment")
local C = require("plasmid.view.chromatogram")
local Tr = require("plasmid.trace")
local alphabet = require("plasmid.model.alphabet")

local T = { _order = {} }
local function case(name, fn) T[name] = fn; table.insert(T._order, name) end
local tmp = vim.fn.tempname()
vim.fn.mkdir(tmp, "p")

vim.o.columns, vim.o.lines, vim.o.hidden = 150, 50, true

local function reset()
  AL.last, AL.last_reads = nil, nil
  vim.cmd("silent! only")
  vim.cmd("silent! %bwipeout!")
end

local function trace_of(name)
  local rec = assert(pio.read(H.fixture("ab1/" .. name .. ".ab1"))).records[1]
  return rec.trace, rec
end

local function write_file(name, text)
  local p = tmp .. "/" .. name
  local fh = assert(io.open(p, "wb")); fh:write(text); fh:close()
  return p
end

local function copy_fixture(rel)
  local dst = tmp .. "/" .. vim.fn.fnamemodify(rel, ":t")
  local fh = assert(io.open(dst, "wb")); fh:write(H.read(H.fixture(rel))); fh:close()
  return dst
end

--- Non-space cells of a rendered row, as { cell, char }.
local function cells(line)
  local out, cell = {}, 0
  for ch in line:gmatch("[%z\1-\127\194-\244][\128-\191]*") do
    if ch ~= " " then out[#out + 1] = { cell, ch } end
    cell = cell + 1
  end
  return out
end

local function round(x) return math.floor(x + 0.5) end

---------------------------------------------------------------------------

case("window_clamps_to_the_read", function()
  local t = trace_of("3730")
  local n = #t.bases
  local a = C.window(t, 1, 30)
  H.eq(1, a.from); H.eq(30, a.to)
  local b = C.window(t, n, 30)
  H.eq(n - 29, b.from); H.eq(n, b.to)
  local c = C.window(t, 500, 30)
  H.eq(486, c.from); H.eq(515, c.to)
  -- asking for more bases than the read has gives the whole read
  local d = C.window(t, 500, n + 1000)
  H.eq(1, d.from); H.eq(n, d.to)
  -- the scan window reaches half a base either side of the end peaks
  local pad = math.floor(C.peak_spacing(t.peaks) / 2)
  H.eq(t.peaks[486] - pad, c.scan_from)
  H.eq(t.peaks[515] + pad, c.scan_to)
  H.log("chromatogram window", ("%d bases, median peak spacing %d scans"):format(n,
    C.peak_spacing(t.peaks)),
    ("window 500 covers bases %d-%d, scans %d-%d"):format(c.from, c.to, c.scan_from, c.scan_to))
end)

case("vertical_scale_is_measured_and_stated", function()
  local t = trace_of("3730")
  local _, _, win_info = C.render(t, { width = 100, center = 500, bases = 30, scale = "window" })
  local _, _, all_info = C.render(t, { width = 100, center = 500, bases = 30, scale = "trace" })
  -- the window ceiling is exactly the tallest sample inside the window...
  local w = win_info.window
  local measured = 0
  for _, ch in ipairs(t.channels) do
    for i = w.scan_from + 1, math.min(#ch.data, w.scan_to + 1) do
      measured = math.max(measured, ch.data[i])
    end
  end
  H.eq(measured, win_info.ceiling)
  -- ...and the trace ceiling the tallest anywhere in the read
  local whole = 0
  for _, ch in ipairs(t.channels) do
    for i = 1, #ch.data do whole = math.max(whole, ch.data[i]) end
  end
  H.eq(whole, all_info.ceiling)
  H.ok(whole >= measured, "the whole trace cannot be shorter than one window of it")
  -- nothing is drawn off the top under either scale
  H.eq(0, win_info.clipped)
  H.eq(0, all_info.clipped)
  -- and the number is in the line the reader sees
  local text = C.scale_text(win_info)
  H.ok(text:find(C.thousands(measured), 1, true), text)
  H.ok(text:find(C.thousands(whole), 1, true), text)
  -- Clipping is rare but real: the ceiling is measured over the window's scan
  -- range, while a dot column is drawn from the largest sample in the half
  -- column either side of it, so the two end columns can reach one sample
  -- beyond that range. Whenever it happens the scale line has to say so.
  local windows, clipping, samples = 0, 0, 0
  for _, name in ipairs({ "310", "3100", "3730", "A6_1-DB3", "empty", "no_smpl1", "nonascii_encoding" }) do
    local tr = trace_of(name)
    for c = 1, #tr.bases, 7 do
      for _, mode in ipairs({ "window", "trace" }) do
        local _, _, i = C.render(tr, { width = 120, center = c, bases = 30, scale = mode })
        windows = windows + 1
        if i.clipped > 0 then
          clipping = clipping + 1
          samples = samples + i.clipped
          H.ok(C.scale_text(i):find("clipped", 1, true), C.scale_text(i))
        end
      end
    end
  end
  H.log("chromatogram scale", ("window max %d, whole trace %d"):format(measured, whole), text,
    ("%d of %d windows clip, %d samples in all"):format(clipping, windows, samples))
end)

case("bases_sit_on_their_peaks", function()
  -- every called base is drawn in the cell its own peak scan maps to, and
  -- the letters across the row spell the window's own subsequence
  local total = 0
  for _, name in ipairs({ "310", "3100", "3730", "A6_1-DB3", "no_smpl1", "nonascii_encoding" }) do
    local t = trace_of(name)
    local width = 100
    local lines, _, info = C.render(t, { width = width, center = 200, bases = 30 })
    local w = info.window
    local span = w.scan_to - w.scan_from
    for cell, idx in pairs(info.base_cell) do
      local want = round((t.peaks[idx] - w.scan_from) / span * (2 * width - 1) / 2)
      H.eq(want, cell, ("%s base %d cell"):format(name, idx))
      total = total + 1
    end
    -- the letters across the row, in column order, are the bases of the
    -- window in sequence order (two bases sharing a cell leave one letter,
    -- and base_cell records which one survived)
    local got, expect = {}, {}
    for _, c in ipairs(cells(lines[info.base_row + 1])) do got[#got + 1] = c[2] end
    local seen = {}
    for cell, idx in pairs(info.base_cell) do seen[#seen + 1] = { cell, idx } end
    table.sort(seen, function(a, b) return a[1] < b[1] end)
    for _, s in ipairs(seen) do expect[#expect + 1] = t.bases:sub(s[2], s[2]) end
    H.eq(expect, got, name .. " base row")
  end
  H.log("chromatogram bases", ("%d base calls drawn at the cell their peak scan maps to"):format(total))
end)

case("a_mixed_peak_is_two_peaks", function()
  -- 3730.ab1 opens GGGCGAGCKYYAY: the basecaller itself called four
  -- ambiguity codes, which is what a mixed template looks like.
  local t = trace_of("3730")
  local mixed = {}
  for i = 1, 30 do
    local b = t.bases:sub(i, i)
    if b ~= "N" and not b:match("[ACGT]") then
      local heights, ratio = C.peak_heights(t, i)
      mixed[#mixed + 1] = ("%s%d %s/%s %.2f"):format(b, i, heights[1].base, heights[2].base, ratio)
      H.ok(ratio >= 0.4, ("base %d (%s) should be a visibly mixed peak, ratio %.2f"):format(i, b, ratio))
      -- the two dyes that make the call are the two tallest channels
      local pair = (heights[1].base .. heights[2].base)
      local want = ({ K = "GT", Y = "CT", R = "AG", S = "CG", W = "AT", M = "AC" })[b]
      if want then
        H.eq(want, table.concat(vim.fn.sort({ pair:sub(1, 1), pair:sub(2, 2) })),
          ("base %d called %s"):format(i, b))
      end
    end
  end
  H.ok(#mixed >= 4, "expected several ambiguous calls in the first 30 bases")
  -- a clean base is not mistaken for one
  local _, clean = C.peak_heights(t, 500)
  H.ok(clean < 0.2, ("base 500 should be a clean call, ratio %.2f"):format(clean))
  -- and an ambiguous call is drawn in its own colour, not a base colour
  local _, hl, info = C.render(t, { width = 100, center = 20, bases = 30 })
  local found = false
  for _, h in ipairs(hl) do
    if h[1] == info.base_row and h[4] == "PlasmidTraceMixed" then found = true end
  end
  H.ok(found, "an ambiguous base call should be highlighted as a mixed peak")
  H.log("chromatogram mixed", table.concat(mixed, "  "), ("clean base 500 ratio %.2f"):format(clean))
end)

case("quality_bars_scale_to_phred", function()
  local t = trace_of("3730")
  local function bar_cells(center)
    local lines, _, info = C.render(t, { width = 100, center = center, bases = 30, quality_rows = 2 })
    local n = 0
    for r = 1, info.base_row do n = n + #cells(lines[r]) end
    return n
  end
  local poor, good = bar_cells(10), bar_cells(300)
  local qp, qg = 0, 0
  for i = 1, 30 do qp = qp + t.quality[i] end
  for i = 286, 315 do qg = qg + t.quality[i] end
  H.ok(qg > qp, "bases 286-315 should be better than 1-30")
  H.ok(good > poor, ("a better-quality window should draw more bar: %d vs %d cells"):format(good, poor))
  -- an instrument that stored no quality gets an empty row and says so
  local old = trace_of("310")
  local lines, _, info = C.render(old, { width = 100, center = 200, bases = 30, quality_rows = 2 })
  local n = 0
  for r = 1, info.base_row do n = n + #cells(lines[r]) end
  H.eq(0, n)
  H.ok(Tr.no_quality(old):find("zero"), Tr.no_quality(old))
  H.eq(nil, Tr.no_quality(t))
  H.log("chromatogram quality", ("q sum 30 bases: 1-30 %d -> %d cells, 286-315 %d -> %d cells"):format(
    qp, poor, qg, good), "310.ab1: " .. Tr.no_quality(old))
end)

case("every_fixture_renders", function()
  local rows, drawn = 0, 0
  for _, name in ipairs({ "310", "3100", "3730", "A6_1-DB3", "empty", "no_smpl1", "nonascii_encoding" }) do
    local t, rec = trace_of(name)
    for _, where in ipairs({ 1, math.ceil(#t.bases / 2), #t.bases }) do
      local lines, _, info = C.render(t, { width = 110, center = where, bases = 30 })
      H.eq(info.rows, #lines, name .. " row count")
      for _, l in ipairs(lines) do
        H.ok(vim.fn.strchars(l, true) >= 0, name .. " line must be text")
      end
      rows = rows + #lines
      drawn = drawn + 1
      -- the header line a reader judges the picture by
      local S = { rec = rec, trace = t, center = where, bases = 30, scale = "window", key = name }
      local vlines = Tr.view_lines(S, 120)
      H.ok(vlines[2]:find("base " .. where .. " of " .. #t.bases, 1, true), vlines[2])
    end
  end
  H.log("chromatogram fixtures", ("%d windows over 7 traces, %d rows drawn"):format(drawn, rows))
end)

case("a_trace_opens_as_a_record", function()
  reset()
  local path = copy_fixture("ab1/3730.ab1")
  vim.cmd("silent edit! " .. vim.fn.fnameescape(path))
  local buf = vim.api.nvim_get_current_buf()
  local st = buffer.get(buf)
  H.ok(st, ".ab1 should open as a sequence buffer")
  H.eq("abif", st.format)
  local rec = buffer.record(st)
  H.eq(1165, rec:len())
  H.eq("linear", rec.topology)
  H.eq("226032_C-ME-18_pCAGseqF", rec.name)
  H.ok(rec.trace, "the record carries its trace")
  -- the rest of the plugin works on it like any other record
  local hits = require("plasmid.bio.search").find(rec, "GAGCTC")
  H.ok(#hits > 0, "search should work on a read")
  -- and :DnaTrace draws it
  vim.cmd("DnaTrace 500")
  local b = Tr.last
  H.ok(b and vim.api.nvim_buf_is_valid(b), "no chromatogram buffer")
  local text = table.concat(vim.api.nvim_buf_get_lines(b, 0, -1, false), "\n")
  H.ok(text:find("base 500 of 1165", 1, true), text:sub(1, 300))
  H.ok(text:find("vertical scale", 1, true), "the scale has to be stated")
  H.eq(500, Tr.state[b].center)
  -- moving the window moves the base, and stops at the ends
  Tr.goto_base(b, nil, 1)
  H.eq(501, Tr.state[b].center)
  Tr.goto_base(b, 1)
  Tr.goto_base(b, nil, -1)
  H.eq(1, Tr.state[b].center)
  H.eq("trace", Tr.toggle_scale(b))
  -- :w on a trace is refused, and the file is left exactly as it was: the
  -- writer declines before anything opens the path for writing
  local before = H.read(path)
  local msgs = {}
  local orig = vim.notify
  vim.notify = function(m) msgs[#msgs + 1] = tostring(m) end
  vim.api.nvim_set_current_buf(buf)
  pcall(vim.cmd, "silent! write")
  vim.notify = orig
  H.ok(table.concat(msgs, "\n"):find("does not write ABIF"), vim.inspect(msgs))
  H.eq(before, H.read(path), "the .ab1 must be untouched")
  H.log("chromatogram buffer", (":e 3730.ab1 -> %s, %d bases, %d search hits for GAGCTC")
    :format(rec.name, rec:len(), #hits), "and :w is refused with the file untouched")
  reset()
end)

---------------------------------------------------------------------------
-- The trace under an alignment
---------------------------------------------------------------------------

--- A base of the 3730 read that is called cleanly: unambiguous, high
--- quality, and the tallest channel at its peak is the base that was called.
--- The minus-strand check is only meaningful on a base whose peak can be
--- recognised, so it is chosen by measurement rather than picked by hand.
local function clean_base(t)
  for i = 300, 800 do
    local b = t.bases:sub(i, i)
    if b:match("[ACGT]") and t.quality[i] >= 40 then
      local heights, ratio = C.peak_heights(t, i)
      if heights[1].base == b and ratio < 0.15 then return i, b, heights, ratio end
    end
  end
  error("no cleanly called base in the 3730 read")
end

--- Open `ref_seq` as a FASTA record in a buffer and align the .ab1 read to it.
local function align_read_to(ref_seq, label)
  reset()
  local ref = write_file(label .. ".fasta", ">" .. label .. "\n" .. ref_seq .. "\n")
  vim.cmd("silent edit! " .. vim.fn.fnameescape(ref))
  local buf = vim.api.nvim_get_current_buf()
  local read = copy_fixture("ab1/3730.ab1")
  local vb, aln, diffs = AL.align(buf, { read })
  H.ok(vb, "the read did not align to " .. label)
  -- the chromatogram key reads the difference under the cursor, so put the
  -- cursor on one the way ]d would
  AL.jump(vb, 1)
  return vb, aln, diffs, buf
end

case("the_trace_at_a_difference_on_the_plus_strand", function()
  local t = trace_of("3730")
  local i, called = clean_base(t)
  local read = t.bases
  -- a reference that is the read with that one base changed, inside flanks
  local other = ({ A = "C", C = "A", G = "T", T = "G" })[called]
  local flank = ("ACGTTGCATGCA"):rep(5)
  local ref = flank .. read:sub(1, i - 1) .. other .. read:sub(i + 1) .. flank
  local vb, aln, diffs = align_read_to(ref, "plus_ref")
  H.eq(1, aln.strand)
  H.eq(1, #diffs)
  local qpos = Tr.query_position(AL.state[vb].ctx, 1)
  -- the query is the trimmed read, so read base i sits at qpos i - from + 1
  local from = (aln.trim and not aln.trim.empty) and aln.trim.from or 1
  H.eq(i - from + 1, qpos, "the query position should be the read base, less what was trimmed")
  local idx, got, shown = Tr.read_index(aln, t, qpos)
  H.eq(i, idx)
  H.eq(called, got)
  H.eq(called, shown, "the alignment row shows the called base unchanged")
  local b = Tr.from_alignment(vb)
  H.ok(b and Tr.state[b], "no chromatogram from the alignment view")
  H.eq(i, Tr.state[b].center)
  H.log("chromatogram plus strand", ("read base %d called %s, reference %s at %s %d")
    :format(i, called, other, "bp", diffs[1].pos))
  reset()
end)

case("the_trace_at_a_difference_on_the_minus_strand", function()
  -- The hard case. The read is placed by aligning its reverse complement, so
  -- the alignment shows the complement of every base; the trace does not
  -- reverse, because a peak belongs to the base the instrument called. The
  -- chromatogram must therefore show base (n - p + 1) of the read, and the
  -- base there must be the complement of the one on the alignment row.
  local t = trace_of("3730")
  local i, called, heights = clean_base(t)
  local read = t.bases
  local n = #read
  local other = ({ A = "C", C = "A", G = "T", T = "G" })[called]
  local flank = ("ACGTTGCATGCA"):rep(5)
  local changed = read:sub(1, i - 1) .. other .. read:sub(i + 1)
  local ref = flank .. alphabet.revcomp(changed) .. flank
  local vb, aln, diffs = align_read_to(ref, "minus_ref")
  H.eq(-1, aln.strand)
  H.eq(1, #diffs)
  local from = (aln.trim and not aln.trim.empty) and aln.trim.from or 1
  local to = (aln.trim and not aln.trim.empty) and aln.trim.to or n
  H.eq(to - from + 1, #aln.query_seq, "the query should be the trimmed read")
  local qpos = Tr.query_position(AL.state[vb].ctx, 1)
  H.eq(to - i + 1, qpos, "the difference sits on the reverse complement of the trimmed read")
  local idx, got, shown = Tr.read_index(aln, t, qpos)
  H.eq(i, idx, "the chromatogram must go to the base that was called")
  H.eq(called, got)
  H.eq(alphabet.revcomp(called), shown, "the alignment row shows the complement")
  H.ok(got ~= shown, "this check is only meaningful where the two differ")
  -- the peak under that base is the called base's dye, not its complement's
  H.eq(called, heights[1].base)
  local b = Tr.from_alignment(vb)
  H.ok(b and Tr.state[b], "no chromatogram from the alignment view")
  H.eq(i, Tr.state[b].center)
  local text = table.concat(vim.api.nvim_buf_get_lines(b, 0, -1, false), "\n")
  H.ok(text:find("minus strand", 1, true), "the header must say the strand was flipped")
  H.ok(text:find("called " .. called, 1, true), text:sub(1, 400))
  -- and the base drawn at the marked column is the called one
  local info = Tr.state[b].info
  local marked
  for cell, idx2 in pairs(info.base_cell) do
    if idx2 == i then marked = cell end
  end
  H.ok(marked, "the marked base was not drawn")
  local row = cells(vim.api.nvim_buf_get_lines(b, Tr.state[b].first + info.base_row,
    Tr.state[b].first + info.base_row + 1, false)[1])
  local drawn
  for _, c in ipairs(row) do if c[1] == marked + 1 then drawn = c[2] end end
  H.eq(called, drawn, "the letter drawn over the peak is the called base")
  H.log("chromatogram minus strand",
    ("read base %d called %s (q%d, peak %s %d)"):format(i, called, t.quality[i],
      heights[1].base, heights[1].value),
    ("query %d of %d shows %s; trace shows %s"):format(qpos, n, shown, got))
  reset()
end)

case("a_record_with_no_trace_says_so", function()
  reset()
  local msgs = {}
  local orig = vim.notify
  vim.notify = function(m) msgs[#msgs + 1] = tostring(m) end
  local rec = pio.read(H.fixture("ncbi/J01749.gb")).records[1]
  Tr.open(rec, 1)
  vim.notify = orig
  H.eq(1, #msgs)
  H.ok(msgs[1]:find("no trace"), msgs[1])
  H.log("chromatogram no trace", msgs[1])
  reset()
end)

return T
