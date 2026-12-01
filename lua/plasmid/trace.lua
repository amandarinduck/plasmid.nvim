-- Sanger traces: :DnaTrace, the chromatogram window, and the chromatogram at
-- a difference in the alignment view.
--
-- The drawing itself is plasmid.view.chromatogram; this module decides which
-- base is in the middle, which record's trace is being looked at, and what
-- the header says about it.
--
-- The minus strand is the case worth stating. plasmid.alignment places a read
-- by aligning its reverse complement when that scores better, and then shows
-- the query reverse-complemented with coordinates running along that strand.
-- The trace does not reverse: a peak belongs to the base the instrument
-- called, which is the base on the read's own strand. So a query position p
-- on a minus-strand placement is read base (n - p + 1), and the base the
-- chromatogram shows there is the complement of the one the alignment row
-- shows. Both are printed in the header so the reader can see the swap
-- happen rather than take it on trust.
local C = require("plasmid.view.chromatogram")
local abif = require("plasmid.io.abif")

local M = {}

local function buffer() return require("plasmid.buffer") end
local function notify(msg, level) require("plasmid.util").notify("plasmid: " .. msg, level or vim.log.levels.INFO) end
local function cfg() return require("plasmid.config").options.trace or {} end

--- chromatogram buffer -> { rec, trace, center, scale, bases, src, from }
M.state = {}
M.last = nil

local ns = vim.api.nvim_create_namespace("plasmid_trace")

local COMPLEMENT = {
  A = "T", C = "G", G = "C", T = "A", U = "A", N = "N",
  R = "Y", Y = "R", S = "S", W = "W", K = "M", M = "K",
  B = "V", V = "B", D = "H", H = "D",
}

local function complement(b)
  local up = (b or ""):upper()
  return COMPLEMENT[up] or up
end

--- The trace a record carries, or nil. Only records read from .ab1 have one.
function M.of(rec)
  return rec and rec.trace or nil
end

--- Why the quality row is empty, or nil when it is not. The ABI 310 of 2009
--- in the fixtures writes a PCON entry of the right length full of zeros
--- rather than omitting it, so "no quality" and "quality zero" have to be
--- told apart or the picture quietly claims every base is unreliable.
function M.no_quality(t)
  local q = t.quality
  if not q or #q == 0 then return "this file carries no per-base quality (no PCON entry)" end
  if t.quality_all_zero == nil then
    local sum = 0
    for i = 1, #q do sum = sum + q[i] end
    t.quality_all_zero = sum == 0
  end
  if t.quality_all_zero then
    return "every quality value in this file is zero: this basecaller stored none, so the bar row is empty"
  end
  return nil
end

---------------------------------------------------------------------------
-- The view
---------------------------------------------------------------------------

local function scratch(key)
  for b, s in pairs(M.state) do
    if s.key == key and vim.api.nvim_buf_is_valid(b) then return b end
  end
  local b = vim.api.nvim_create_buf(false, true)
  vim.bo[b].bufhidden = "wipe"
  vim.bo[b].filetype = "plasmid_trace"
  pcall(vim.api.nvim_buf_set_name, b, ("plasmid://trace/%s"):format(key))
  vim.api.nvim_create_autocmd("BufWipeout", { buffer = b, once = true,
    callback = function() M.state[b] = nil end })
  return b
end

local function paint(b, lines, hl)
  vim.bo[b].modifiable = true
  vim.api.nvim_buf_set_lines(b, 0, -1, false, lines)
  vim.bo[b].modifiable = false
  vim.api.nvim_buf_clear_namespace(b, ns, 0, -1)
  for _, h in ipairs(hl or {}) do
    pcall(vim.api.nvim_buf_set_extmark, b, ns, h[1], h[2], { end_col = h[3], hl_group = h[4] })
  end
end

--- Everything the chromatogram buffer shows. Returns lines, highlights and
--- the render info (so a spec can ask where a base was drawn).
function M.view_lines(S, width)
  local t = S.trace
  local c = cfg()
  local lines, hl = {}, {}
  local function put(s, group)
    lines[#lines + 1] = s
    if group then hl[#hl + 1] = { #lines - 1, 0, #s, group } end
    return #lines
  end

  put((" Chromatogram: %s (%d bases)  ·  %s"):format(S.rec.name, #t.bases, abif.run_description(t)),
    "PlasmidTitle")
  put(" " .. C.base_text(t, S.center), "Comment")
  if S.note then put(" " .. S.note, "PlasmidTraceMixed") end

  local body_w = math.max(20, (width or vim.o.columns) - 1)
  local info
  local blines, bhl
  blines, bhl, info = C.render(t, {
    width = body_w,
    height = c.height or 12,
    quality_rows = c.quality_rows or 2,
    bases = S.bases,
    center = S.center,
    scale = S.scale,
  })
  put((" bases %d–%d of %d  ·  %s"):format(info.window.from, info.window.to, #t.bases,
    C.scale_text(info)), "Comment")
  put("")
  local first = #lines
  for _, l in ipairs(blines) do put(" " .. l) end
  for _, h in ipairs(bhl) do
    -- the body is indented one column, so every run moves one byte right
    hl[#hl + 1] = { h[1] + first, h[2] + 1, h[3] + 1, h[4] }
  end
  local why = M.no_quality(t)
  if why then put(" " .. why, "Comment") end
  put("")
  local k = c.keymaps or {}
  put((" %s %s base   %s %s window   %s %s ends   %s scale   %s centre here   %s close")
    :format(k.prev_base or "h", k.next_base or "l", k.prev_window or "{", k.next_window or "}",
      k.first or "gg", k.last or "G", k.scale or "s", k.centre or "<CR>", k.close or "q"), "Comment")
  return lines, hl, info, first
end

local function view_width(b)
  local win = vim.fn.bufwinid(b)
  if win ~= -1 then return vim.api.nvim_win_get_width(win) end
  return vim.o.columns
end

--- Draw (or redraw) the chromatogram for a state table.
function M.show(S)
  local b = S.buf or scratch(S.key)
  S.buf = b
  M.state[b] = S
  local lines, hl, info, first = M.view_lines(S, view_width(b))
  paint(b, lines, hl)
  S.info, S.first = info, first
  M.last = b
  local win = vim.fn.bufwinid(b)
  if win == -1 then
    local srcwin = S.src and vim.fn.bufwinid(S.src) or -1
    if srcwin ~= -1 then vim.api.nvim_set_current_win(srcwin) end
    vim.cmd("botright " .. math.min(#lines + 1, math.floor(vim.o.lines * 0.6)) .. "split")
    vim.api.nvim_win_set_buf(0, b)
    win = vim.api.nvim_get_current_win()
    vim.wo[win].wrap = false
    vim.wo[win].number = false
    vim.wo[win].relativenumber = false
    M.set_keymaps(b)
  end
  pcall(vim.api.nvim_win_set_cursor, win, { 1, 0 })
  return b
end

--- Move the window. `to` is an absolute base, `by` a signed step.
function M.goto_base(b, to, by)
  local S = M.state[b]
  if not S then return end
  local n = #S.trace.bases
  S.center = math.max(1, math.min(to or (S.center + (by or 0)), n))
  S.note = nil
  M.show(S)
  return S.center
end

function M.toggle_scale(b)
  local S = M.state[b]
  if not S then return end
  S.scale = S.scale == "trace" and "window" or "trace"
  M.show(S)
  return S.scale
end

--- The base under the cursor, from the owner map the canvas returned.
function M.base_at_cursor(b)
  local S = M.state[b]
  local win = vim.fn.bufwinid(b)
  if not S or not S.info or win == -1 then return nil end
  local pos = vim.api.nvim_win_get_cursor(win)
  local row = pos[1] - S.first
  local owners = S.info.owners[row]
  if not owners then return nil end
  local bytes = S.info.cell_bytes[row]
  -- the body is indented by one column
  local col = pos[2] - 1
  local best
  for cell = 0, #bytes - 1 do
    if owners[cell] then
      if bytes[cell] <= col and col < (bytes[cell + 1] or math.huge) then return owners[cell] end
      if not best or math.abs(bytes[cell] - col) < math.abs(bytes[best] - col) then best = cell end
    end
  end
  return best and owners[best] or nil
end

function M.set_keymaps(b)
  local k = cfg().keymaps or {}
  local o = { buffer = b, nowait = true, silent = true }
  local function map(lhs, fn, desc)
    vim.keymap.set("n", lhs, fn, vim.tbl_extend("force", o, { desc = "plasmid: " .. desc }))
  end
  map(k.next_base or "l", function() M.goto_base(b, nil, 1) end, "next base")
  map(k.prev_base or "h", function() M.goto_base(b, nil, -1) end, "previous base")
  map(k.next_window or "}", function() M.goto_base(b, nil, M.state[b].bases) end, "next window")
  map(k.prev_window or "{", function() M.goto_base(b, nil, -M.state[b].bases) end, "previous window")
  map(k.first or "gg", function() M.goto_base(b, 1) end, "first base")
  map(k.last or "G", function() M.goto_base(b, #M.state[b].trace.bases) end, "last base")
  map(k.scale or "s", function() M.toggle_scale(b) end, "window / whole-trace scale")
  map(k.wider or "+", function()
    local S = M.state[b]; S.bases = math.min(#S.trace.bases, S.bases + 10); M.show(S)
  end, "more bases in the window")
  map(k.narrower or "-", function()
    local S = M.state[b]; S.bases = math.max(4, S.bases - 10); M.show(S)
  end, "fewer bases in the window")
  map(k.centre or "<CR>", function()
    local i = M.base_at_cursor(b)
    if i then M.goto_base(b, i) else notify("put the cursor on a base or its trace") end
  end, "centre on the base under the cursor")
  vim.keymap.set("n", k.close or "q", "<cmd>close<cr>", o)
end

---------------------------------------------------------------------------
-- Opening one
---------------------------------------------------------------------------

--- Open the chromatogram of `rec` at `base`. `opts.src` is the buffer the
--- record came from, `opts.note` a line to print under the header.
function M.open(rec, base, opts)
  opts = opts or {}
  local t = M.of(rec)
  if not t then
    return notify((#rec.name > 0 and rec.name or "this record") ..
      " has no trace: only a .ab1 read carries one", vim.log.levels.WARN)
  end
  local c = cfg()
  local key = opts.key or (rec.name .. "#" .. tostring(rec:len()))
  local S = M.state[opts.buf or -1]
  for b, s in pairs(M.state) do
    if s.key == key and vim.api.nvim_buf_is_valid(b) then S = s break end
  end
  S = S or { key = key, bases = c.bases or 30, scale = c.scale or "window" }
  S.rec, S.trace, S.src, S.note = rec, t, opts.src, opts.note
  S.center = math.max(1, math.min(base or 1, #t.bases))
  return M.show(S)
end

--- :DnaTrace [base] -- the chromatogram of the record in the current buffer.
function M.command(buf, fargs)
  local st = buffer().get(buf)
  if not st then return notify("current buffer is not a sequence file", vim.log.levels.WARN) end
  local rec = buffer().record(st)
  if not M.of(rec) then
    return notify((":DnaTrace needs a trace: %s came from %s, not from a .ab1 file")
      :format(rec.name, st.format or "an unknown format"), vim.log.levels.WARN)
  end
  local base = tonumber(fargs and fargs[1])
  if fargs and fargs[1] and not base then
    return notify(":DnaTrace [base]", vim.log.levels.ERROR)
  end
  if not base then
    local ok, bp = pcall(function() return buffer().cursor_info(vim.fn.bufwinid(buf)) end)
    base = (ok and type(bp) == "number") and bp or 1
  end
  return M.open(rec, base, { src = buf })
end

---------------------------------------------------------------------------
-- From the alignment view
---------------------------------------------------------------------------

--- The query position a difference sits at, from the alignment's own column
--- walk. A deletion has no query residue of its own, so the position of the
--- last residue before it is used.
function M.query_position(ctx, index)
  local A = require("plasmid.alignment")
  local last
  for _, col in ipairs(A.columns(ctx)) do
    if col.query_pos then last = col.query_pos end
    if col.diff == index then return col.query_pos or last, col end
  end
  return nil
end

--- Which base of the read a query position is, and what the alignment row
--- shows there. Two things sit between the two numbers. The query may be the
--- *trimmed* read, so its first position is read base `trim.from`, not base
--- one. And on a minus-strand placement the query is the reverse complement
--- of what was trimmed, so counting runs from the other end -- the trace
--- belongs to the base that was called, which is the base on the read's own
--- strand, not the position of its complement.
---@return integer|nil read_index, string called, string shown
function M.read_index(aln, trace, qpos)
  if not qpos then return nil end
  local n = #(aln.query_seq or "")
  local total = #trace.bases
  -- where the aligned query starts and ends in the read's own numbering
  local from, to = 1, total
  local t = aln.trim
  if t and t.from and t.to and not t.empty then from, to = t.from, t.to end
  if to - from + 1 ~= n then
    -- the query is neither the whole read nor the trimmed one: whatever it
    -- is, this mapping cannot speak for it
    return nil, nil, nil, n
  end
  local idx = aln.strand == -1 and (to - qpos + 1) or (from + qpos - 1)
  if idx < 1 or idx > total then return nil end
  local called = trace.bases:sub(idx, idx)
  local shown = aln.query_seq:sub(qpos, qpos)
  return idx, called, shown
end

--- The chromatogram at the difference under the cursor in an alignment view.
function M.from_alignment(b)
  local A = require("plasmid.alignment")
  local S = A.state[b]
  if not S then return notify("not an alignment view", vim.log.levels.WARN) end
  local rec = S.ctx and S.ctx.query_rec
  local t = M.of(rec)
  if not t then
    return notify("this query has no trace: align a .ab1 read to see its chromatogram",
      vim.log.levels.WARN)
  end
  local index = A.difference_at_cursor(b)
  if not index then
    return notify("put the cursor on a difference (]d finds the next one)", vim.log.levels.WARN)
  end
  local qpos = M.query_position(S.ctx, index)
  local idx, called, shown, n = M.read_index(S.aln, t, qpos)
  if not idx then
    if n then
      return notify(("the read is %d bases but its trace has %d; the chromatogram would not line up")
        :format(n, #t.bases), vim.log.levels.ERROR)
    end
    return notify("this difference has no residue in the read", vim.log.levels.WARN)
  end
  local d = S.diffs[index]
  local note
  if S.aln.strand == -1 then
    note = ("minus strand: the alignment shows %s at query %d; the trace is base %d of the read, called %s")
      :format(shown, qpos, idx, called)
  else
    note = ("difference %d of %d at %s %d; the trace is base %d of the read, called %s")
      :format(index, #S.diffs, S.ctx.unit, d and d.pos or 0, idx, called)
  end
  return M.open(rec, idx, { src = S.src, note = note })
end

--- Hook called by plasmid.alignment when it sets up an alignment view: adds
--- the chromatogram keymap when the query carries a trace, and nothing at all
--- when it does not.
function M.attach(b)
  local A = require("plasmid.alignment")
  local S = A.state[b]
  if not S or not M.of(S.ctx and S.ctx.query_rec) then return false end
  local k = cfg().keymaps or {}
  vim.keymap.set("n", k.from_alignment or "gt", function() M.from_alignment(b) end,
    { buffer = b, nowait = true, silent = true, desc = "plasmid: chromatogram at this difference" })
  return true
end

return M
