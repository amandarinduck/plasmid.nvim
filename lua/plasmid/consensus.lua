-- :DnaConsensus — what a run of reads says the molecule is.
--
-- :DnaAlignReads places a run and lists it read by read. That answers "did
-- this read align", not "what is the plasmid". This view answers the second
-- question: it places the same reads, pools them per reference position, and
-- shows the three things a reader has to act on.
--
--   coverage      where the run reached and where it did not. A clone is
--                 only confirmed over the stretch that was read, and the
--                 gaps are as much of the result as the agreements.
--   disagreements where the reads disagree with each other. Those are the
--                 positions a reader has to adjudicate -- a mixed population,
--                 a bad base call, a compression -- and no consensus rule
--                 settles them.
--   variants      where the reads agree with each other and disagree with
--                 the reference. Those are the changes in the molecule, and
--                 the view says for each one how deep the evidence is, which
--                 strands saw it, and how strong the margin is.
--
-- The arithmetic lives in plasmid.bio.consensus, the trimming and the scores
-- in plasmid.bio.quality, and the placement in plasmid.alignment, which this
-- module calls rather than repeats: a read is placed here exactly as
-- :DnaAlignReads places it, so the two views never disagree about where a
-- read sits.
local AL = require("plasmid.alignment")
local CO = require("plasmid.bio.consensus")
local Q = require("plasmid.bio.quality")

local M = {}

local function buffer() return require("plasmid.buffer") end
local function notify(msg, level)
  require("plasmid.util").notify("plasmid: " .. msg, level or vim.log.levels.INFO)
end
local function cfg() return require("plasmid.config").options.consensus or {} end

--- view buffer -> { src, rec, cons, rows, targets, line_pos }
M.state = {}
M.last = nil

local ns = vim.api.nvim_create_namespace("plasmid_consensus")

local function pad(s, w) return s .. (" "):rep(math.max(0, w - vim.fn.strdisplaywidth(s))) end
local function rpad(s, w) return (" "):rep(math.max(0, w - vim.fn.strdisplaywidth(s))) .. s end
local function pct(x) return ("%.1f%%"):format(100 * (x or 0)) end

---------------------------------------------------------------------------
-- Building
---------------------------------------------------------------------------

--- Place every read and pool them. Returns the consensus, the placed rows
--- (as :DnaAlignReads makes them) and the reads that would not place.
function M.build(rec, reads, o)
  local rows, unplaced = {}, {}
  for _, read in ipairs(reads) do
    local row, why = AL.place_read(rec, read, o)
    if row then rows[#rows + 1] = row else unplaced[#unplaced + 1] = { name = read.name, why = why } end
  end
  table.sort(rows, function(a, b)
    if a.aln.ref_start ~= b.aln.ref_start then return a.aln.ref_start < b.aln.ref_start end
    return a.name < b.name
  end)
  local placements = {}
  for i, r in ipairs(rows) do
    placements[i] = {
      name = r.name,
      seq = r.aln.query_seq,
      qual = r.aln.quality,
      strand = r.aln.strand,
      ops = r.aln.ops,
      ref_start = r.aln.ref_start_abs or r.aln.ref_start,
      query_start = r.aln.query_start,
    }
  end
  local cons = CO.build({
    length = rec:len(), reference = rec.seq:tostring(), circular = rec:is_circular(),
    placements = placements,
  })
  cons.placements = placements
  return cons, rows, unplaced
end

---------------------------------------------------------------------------
-- The coverage profile
---------------------------------------------------------------------------

local BLOCKS = { "▁", "▂", "▃", "▄", "▅", "▆", "▇", "█" }

--- The coverage along the record as one row of blocks, scaled to the deepest
--- bin, with an empty cell where nothing was read. The number a cell stands
--- for is the lowest depth in its bin, not the mean: a bin that is deep on
--- average and has a hole in it has a hole in it, and a reader scanning for
--- gaps must see the hole.
--- Returns the row, the per-cell bins, the scale that was used, and the byte
--- offset of each drawn cell (the block characters are multi-byte and a
--- highlight is placed in bytes).
function M.coverage_row(cons, cells)
  local bins = CO.profile(cons, cells)
  local top = 0
  for _, b in ipairs(bins) do top = math.max(top, b.min) end
  local out, drawn, at = {}, {}, 0
  for i, b in ipairs(bins) do
    local hole = false
    if b.min == 0 then
      out[i] = (b.max > 0) and "╷" or " "
      hole = b.max > 0
    else
      local k = top <= 1 and #BLOCKS or math.max(1, math.ceil(#BLOCKS * b.min / top))
      out[i] = BLOCKS[math.min(#BLOCKS, k)]
    end
    if out[i] ~= " " then drawn[#drawn + 1] = { col = at, len = #out[i], hole = hole } end
    at = at + #out[i]
  end
  return table.concat(out), bins, top, drawn
end

--- A row of markers under the profile: where the reads disagree with each
--- other, and where the consensus disagrees with the reference. Returns the
--- row and, for each marked cell, its byte offset in that row, because the
--- markers are multi-byte and a highlight is placed in bytes.
function M.marker_row(cons, bins)
  local out = {}
  for i = 1, #bins do out[i] = " " end
  local kind = {}
  local function mark(p, ch, what)
    for i, b in ipairs(bins) do
      if p >= b.from and p <= b.to then
        if out[i] == " " or what == "discord" then out[i], kind[i] = ch, what end
        return
      end
    end
  end
  for _, p in ipairs(cons.variants) do mark(p, "▲", "variant") end
  for _, p in ipairs(cons.discordant) do mark(p, "!", "discord") end
  local marks, at = {}, 0
  for i = 1, #out do
    if kind[i] then marks[#marks + 1] = { col = at, len = #out[i], kind = kind[i] } end
    at = at + #out[i]
  end
  return table.concat(out), marks
end

---------------------------------------------------------------------------
-- Lines
---------------------------------------------------------------------------

local function ruler(L, cells)
  local out = {}
  for i = 1, cells do out[i] = " " end
  local ring = require("plasmid.view.ring")
  local step = ring.nice_step(L, math.max(2, math.floor(cells / 16)))
  for p = step, L, step do
    local i = math.max(1, math.ceil(p * cells / L))
    local label = ring.fmt_bp(p)
    local at = i - math.floor(#label / 2)
    if at >= 1 and at + #label - 1 <= cells then
      for k = 1, #label do out[at + k - 1] = label:sub(k, k) end
    end
  end
  return table.concat(out)
end

--- The whole view. Returns lines, highlights, navigation targets and the
--- reference position each line stands for.
function M.view_lines(ctx, width)
  local cons, rec = ctx.cons, ctx.rec
  local st = cons.stats
  local unit = rec:unit()
  local lines, hl, targets, line_pos = {}, {}, {}, {}
  local function put(s) lines[#lines + 1] = s; return #lines end
  local function head(text)
    put("")
    local n = put(" " .. text)
    hl[#hl + 1] = { n - 1, 0, #lines[n], "PlasmidHeader" }
  end

  put((" Consensus on %s (%d %s %s) — %d read%s"):format(rec.name, rec:len(), unit, rec.topology,
    st.reads, st.reads == 1 and "" or "s"))
  hl[#hl + 1] = { 0, 0, #lines[1], "PlasmidTitle" }
  local facts = {
    ("covered %s (%d of %d %s)"):format(pct(st.coverage), st.covered, rec:len(), unit),
    ("mean depth %.1f where covered"):format(st.mean_depth),
    ("%d position%s where the reads disagree"):format(st.discordant, st.discordant == 1 and "" or "s"),
    ("%d where the consensus differs from %s"):format(st.variants, rec.name),
  }
  put(" " .. table.concat(facts, " · "))
  hl[#hl + 1] = { #lines - 1, 0, #lines[#lines], "Comment" }
  if st.reads_without_quality > 0 then
    put((" %d of %d read%s carry no quality scores; every base of those votes Q%d")
      :format(st.reads_without_quality, st.reads, st.reads == 1 and "" or "s",
        require("plasmid.config").options.quality.assumed or 20))
    hl[#hl + 1] = { #lines - 1, 0, #lines[#lines], "Comment" }
  end

  -- coverage ---------------------------------------------------------------
  head("coverage")
  local cells = cfg().bins or 0
  if cells == 0 then cells = math.max(20, math.min(240, (width or 100) - 10)) end
  local row, bins, top, cellwise = M.coverage_row(cons, cells)
  local n = put("  " .. row)
  -- the bars are coloured a cell at a time: a bin with a hole in it is not
  -- the same thing as a shallow bin, and it has to look different
  for _, c in ipairs(cellwise) do
    hl[#hl + 1] = { n - 1, 2 + c.col, 2 + c.col + c.len,
      c.hole and "PlasmidConsensusThin" or "PlasmidConsensusDepth" }
  end
  local markers, marks = M.marker_row(cons, bins)
  if markers:match("%S") then
    local mn = put("  " .. markers)
    for _, m in ipairs(marks) do
      hl[#hl + 1] = { mn - 1, 2 + m.col, 2 + m.col + m.len,
        m.kind == "discord" and "PlasmidConsensusDiscord" or "PlasmidConsensusMark" }
    end
  end
  put("  " .. ruler(rec:len(), cells))
  hl[#hl + 1] = { #lines - 1, 0, #lines[#lines], "PlasmidAlignCoord" }
  put(("  one cell is %d %s; a full block is depth %d, ╷ is a bin with a hole in it, a blank is not read")
    :format(math.max(1, math.ceil(rec:len() / cells)), unit, top))
  hl[#hl + 1] = { #lines - 1, 0, #lines[#lines], "Comment" }
  if #cons.uncovered > 0 then
    local parts = {}
    for i, u in ipairs(cons.uncovered) do
      if i > 6 then parts[#parts + 1] = ("and %d more"):format(#cons.uncovered - 6) break end
      parts[#parts + 1] = ("%d..%d"):format(u.from, u.to)
    end
    put(("  not read: %s"):format(table.concat(parts, ", ")))
    hl[#hl + 1] = { #lines - 1, 0, #lines[#lines], "PlasmidConsensusGap" }
  end

  -- the two lists ----------------------------------------------------------
  local function table_block(title, positions, kind)
    head(title)
    if #positions == 0 then
      put(("  (none)"))
      return
    end
    local header = { "pos", "ref", "consensus", "depth", "+/−", "reads say", "margin", "verdict" }
    local body = {}
    for i, p in ipairs(positions) do
      local c = cons.columns[p]
      local says = {}
      for _, b in ipairs(c.order) do
        local a = c.alleles[b]
        says[#says + 1] = ("%s×%d"):format(b == "-" and "del" or b, a.n)
      end
      body[i] = { tostring(p), c.ref, c.base == "-" and "del" or c.base, tostring(c.cov),
        ("%d/%d"):format(c.fwd, c.rev), table.concat(says, " "), ("Q%d"):format(c.score),
        c.confidence or (c.disagree and "reads disagree" or "agrees with the reference") }
    end
    local w = {}
    for ci = 1, #header do
      w[ci] = vim.fn.strdisplaywidth(header[ci])
      for _, b in ipairs(body) do w[ci] = math.max(w[ci], vim.fn.strdisplaywidth(b[ci])) end
    end
    local right = { true, false, false, true, true, false, true, false }
    local function fmt(r)
      local out = {}
      for ci = 1, #header do
        out[ci] = right[ci] and rpad(r[ci], w[ci]) or (ci < #header and pad(r[ci], w[ci]) or r[ci])
      end
      return "  " .. table.concat(out, "  ")
    end
    local hn = put(fmt(header))
    hl[#hl + 1] = { hn - 1, 0, #lines[hn], "PlasmidHeader" }
    for i, r in ipairs(body) do
      local rn = put(fmt(r))
      local p = positions[i]
      line_pos[rn] = p
      targets[#targets + 1] = { line = rn, col = 0, pos = p }
      local c = cons.columns[p]
      local group = (kind == "discord" and "PlasmidConsensusDiscord")
        or (c.confidence == "confirmed" and "PlasmidConsensusVariant")
        or "PlasmidAlignLowQual"
      hl[#hl + 1] = { rn - 1, 0, #lines[rn], group }
    end
  end

  table_block(("where the reads disagree with each other (%d)"):format(#cons.discordant),
    cons.discordant, "discord")
  table_block(("where the consensus differs from %s (%d)"):format(rec.name, #cons.variants),
    cons.variants, "variant")

  if #cons.insertions > 0 then
    head(("insertions seen between reference bases (%d)"):format(#cons.insertions))
    for _, site in ipairs(cons.insertions) do
      local rn = put(("  after %d: %s in %d read%s (%d+/%d−), %d read%s span the junction without it — %s")
        :format(site.pos, site.seq, site.n, site.n == 1 and "" or "s", site.fwd, site.rev,
          site.without, site.without == 1 and "" or "s", site.called and "called" or "not called"))
      line_pos[rn] = site.pos
      targets[#targets + 1] = { line = rn, col = 0, pos = site.pos }
      hl[#hl + 1] = { rn - 1, 0, #lines[rn], site.called and "PlasmidConsensusVariant" or "PlasmidAlignLowQual" }
    end
  end

  -- the reads --------------------------------------------------------------
  head(("reads (%d placed, %d not)"):format(#ctx.rows, #ctx.unplaced))
  for i, r in ipairs(ctx.rows) do
    local t = r.trim or {}
    put(("  %s  %s  %d..%d  %d of %d %s placed%s  %s identity")
      :format(rpad(tostring(i), 2), r.aln.strand == -1 and "−" or "+",
        r.aln.ref_start, r.aln.ref_stop, r.length, t.length or r.length, unit,
        t.quality and (", mean Q%d"):format(t.mean_kept or 0) or ", no quality",
        pct(r.aln.identity)))
  end
  for _, u in ipairs(ctx.unplaced) do
    put(("  %s — %s"):format(u.name, u.why))
    hl[#hl + 1] = { #lines - 1, 0, #lines[#lines], "ErrorMsg" }
  end

  local k = cfg().keymaps or {}
  put("")
  put((" %s / %s next / previous position to adjudicate   %s go to that base   %s close")
    :format(k.next_diff or "]d", k.prev_diff or "[d", k.goto_base or "<CR>", k.close or "q"))
  hl[#hl + 1] = { #lines - 1, 0, #lines[#lines], "Comment" }
  table.sort(targets, function(a, b) return a.line < b.line end)
  return lines, hl, targets, line_pos
end

---------------------------------------------------------------------------
-- The buffer
---------------------------------------------------------------------------

local function scratch(src)
  for b, s in pairs(M.state) do
    if s.src == src and vim.api.nvim_buf_is_valid(b) then return b end
  end
  local b = vim.api.nvim_create_buf(false, true)
  vim.bo[b].bufhidden = "wipe"
  vim.bo[b].filetype = "plasmid_consensus"
  pcall(vim.api.nvim_buf_set_name, b, ("plasmid://consensus/%s"):format(tostring(src or 0)))
  require("plasmid.util").case_insensitive_search(b)
  vim.api.nvim_create_autocmd("BufWipeout", { buffer = b, once = true,
    callback = function() M.state[b] = nil end })
  return b
end

function M.show(ctx)
  local b = scratch(ctx.src)
  local win = vim.fn.bufwinid(b)
  local guessed = win ~= -1 and vim.api.nvim_win_get_width(win) or vim.o.columns
  local lines, hl, targets, line_pos = M.view_lines(ctx, guessed)
  vim.bo[b].modifiable = true
  vim.api.nvim_buf_set_lines(b, 0, -1, false, lines)
  vim.bo[b].modifiable = false
  vim.api.nvim_buf_clear_namespace(b, ns, 0, -1)
  for _, h in ipairs(hl) do
    pcall(vim.api.nvim_buf_set_extmark, b, ns, h[1], h[2], { end_col = h[3], hl_group = h[4] })
  end
  M.state[b] = { src = ctx.src, rec = ctx.rec, cons = ctx.cons, rows = ctx.rows,
    unplaced = ctx.unplaced, targets = targets, line_pos = line_pos }
  M.last = b
  if win == -1 then
    local srcwin = ctx.src and vim.fn.bufwinid(ctx.src) or -1
    if srcwin ~= -1 then vim.api.nvim_set_current_win(srcwin) end
    vim.cmd("botright " .. math.min(#lines + 1, math.floor(vim.o.lines * 0.6)) .. "split")
    vim.api.nvim_win_set_buf(0, b)
    win = vim.api.nvim_get_current_win()
    vim.wo[win].wrap = false
    vim.wo[win].number = false
    vim.wo[win].relativenumber = false
  end
  vim.api.nvim_win_set_cursor(win, { 1, 0 })
  M.set_keymaps(b)
  return b
end

function M.set_keymaps(b)
  local k = cfg().keymaps or {}
  local o = { buffer = b, nowait = true, silent = true }
  vim.keymap.set("n", k.next_diff or "]d", function() M.jump(b, 1) end,
    vim.tbl_extend("force", o, { desc = "plasmid: next position to adjudicate" }))
  vim.keymap.set("n", k.prev_diff or "[d", function() M.jump(b, -1) end,
    vim.tbl_extend("force", o, { desc = "plasmid: previous position to adjudicate" }))
  vim.keymap.set("n", k.goto_base or "<CR>", function() M.goto_position(b) end,
    vim.tbl_extend("force", o, { desc = "plasmid: go to this base" }))
  vim.keymap.set("n", k.close or "q", "<cmd>close<cr>", o)
end

--- ]d / [d, the same motion the alignment view uses: the next row that needs
--- a decision, whether it is a disagreement or a variant.
function M.jump(b, dir)
  local S = M.state[b]
  if not S then return end
  if #S.targets == 0 then return notify("the reads agree with each other and with the record") end
  local win = vim.fn.bufwinid(b)
  local line = win ~= -1 and vim.api.nvim_win_get_cursor(win)[1] or 1
  local pick
  if dir > 0 then
    for _, t in ipairs(S.targets) do
      if t.line > line then pick = t break end
    end
    pick = pick or S.targets[1]
  else
    for i = #S.targets, 1, -1 do
      if S.targets[i].line < line then pick = S.targets[i] break end
    end
    pick = pick or S.targets[#S.targets]
  end
  if win ~= -1 then vim.api.nvim_win_set_cursor(win, { pick.line, pick.col }) end
  notify(CO.describe(S.cons, pick.pos, S.rec:unit()))
  return pick
end

--- <CR>: select that base in the record's buffer and go there.
function M.goto_position(b)
  local S = M.state[b]
  if not S then return end
  local win = vim.fn.bufwinid(b)
  local line = win ~= -1 and vim.api.nvim_win_get_cursor(win)[1] or 1
  local p = S.line_pos[line]
  if not p then
    return notify("put the cursor on a position (]d finds the next one)", vim.log.levels.WARN)
  end
  local src = S.src
  local st = src and vim.api.nvim_buf_is_valid(src) and buffer().get(src)
  if not st then return notify("the record's buffer is gone", vim.log.levels.WARN) end
  local srcwin = vim.fn.bufwinid(src)
  if srcwin == -1 then return notify("the record is not on screen", vim.log.levels.WARN) end
  local rec = buffer().record(st)
  vim.api.nvim_set_current_win(srcwin)
  local sel = require("plasmid.select")
  sel.set(src, sel.make(rec, p, p))
  buffer().goto_bp(srcwin, p)
  notify(CO.describe(S.cons, p, rec:unit()))
  return p
end

---------------------------------------------------------------------------
-- The command
---------------------------------------------------------------------------

--- :DnaConsensus {file|glob}... [trim=] [mode=] [strand=] [min_identity=]
function M.run(buf, fargs)
  local st = buffer().get(buf)
  if not st then return notify("current buffer is not a sequence file", vim.log.levels.WARN) end
  local rec = buffer().record(st)
  local o, rest, err = AL.parse_args(fargs)
  if not o then return notify(err, vim.log.levels.ERROR) end
  if #rest == 0 then
    return notify(":DnaConsensus {file|glob}... [trim=mott|window|none] [mode=] [strand=] [min_identity=]",
      vim.log.levels.WARN)
  end
  local reads, missing = AL.read_files(buf, rest, rec)
  if #reads == 0 then
    return notify(("no reads in %s"):format(table.concat(missing, ", ")), vim.log.levels.ERROR)
  end
  local cons, rows, unplaced = M.build(rec, reads, o)
  if #rows == 0 then
    return notify(("none of the %d read%s placed on %s"):format(#reads, #reads == 1 and "" or "s", rec.name),
      vim.log.levels.WARN)
  end
  local ctx = { src = buf, rec = rec, cons = cons, rows = rows, unplaced = unplaced, missing = missing }
  local b = M.show(ctx)
  local s = cons.stats
  notify(("%d of %d read%s placed; %s of %s covered, %d disagreement%s, %d difference%s from the record")
    :format(#rows, #reads, #reads == 1 and "" or "s", pct(s.coverage), rec.name,
      s.discordant, s.discordant == 1 and "" or "s", s.variants, s.variants == 1 and "" or "s"))
  return b, cons, rows
end

--- :DnaConsensusWrite {file} — the consensus as FASTA, for the record of what
--- the run said. Deletions are removed and called insertions spliced in;
--- stretches no read reached are N, because the run did not confirm them.
function M.write(buf, path)
  local b = M.state[vim.api.nvim_get_current_buf()] and vim.api.nvim_get_current_buf() or M.last
  local S = b and M.state[b]
  if not S then return notify("no consensus here (run :DnaConsensus first)", vim.log.levels.WARN) end
  if not path or path == "" then return notify(":DnaConsensusWrite {file}", vim.log.levels.WARN) end
  local seq = CO.sequence(S.cons)
  local s = S.cons.stats
  local header = (">%s_consensus %d reads, %s of %s covered, %d disagreements, %d differences")
    :format(S.rec.name, s.reads, pct(s.coverage), S.rec.name, s.discordant, s.variants)
  local out = { header }
  for i = 1, #seq, 60 do out[#out + 1] = seq:sub(i, i + 59) end
  local fh, ferr = io.open(vim.fn.expand(path), "wb")
  if not fh then return notify(tostring(ferr), vim.log.levels.ERROR) end
  fh:write(table.concat(out, "\n"), "\n")
  fh:close()
  notify(("wrote %d %s to %s"):format(#seq, S.rec:unit(), path))
  return #seq
end

return M
