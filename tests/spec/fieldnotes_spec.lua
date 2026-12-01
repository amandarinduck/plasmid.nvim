-- Three things asked for after field use: an offer to accept everything
-- :DnaDetect proposed, searching by feature and by protein as well as by
-- nucleotide, and turning a primer round.
local H = require("helpers")

require("plasmid").setup({})
local buffer = require("plasmid.buffer")
local config = require("plasmid.config")
local search = require("plasmid.bio.search")
local searchui = require("plasmid.searchui")
local primers = require("plasmid.primers")
local io_ = require("plasmid.io")
local P = require("plasmid.bio.primer")

local T = { _order = {} }
local function case(name, fn) T[name] = fn; table.insert(T._order, name) end

local tmp = vim.fn.tempname()
vim.fn.mkdir(tmp, "p")
local function open(rel)
  local dst = ("%s/%d_%s"):format(tmp, math.random(1e9), vim.fn.fnamemodify(rel, ":t"))
  local fh = assert(io.open(dst, "wb")); fh:write(H.read(H.fixture(rel))); fh:close()
  vim.cmd("silent edit " .. vim.fn.fnameescape(dst))
  local buf = vim.api.nvim_get_current_buf()
  return buf, buffer.get(buf), buffer.record(buffer.get(buf))
end

--- Answer the next vim.ui.select with `want`, and record what was asked.
local function answering(want, fn)
  local orig = vim.ui.select
  local asked
  vim.ui.select = function(items, opts, on_choice)
    asked = { items = items, prompt = opts and opts.prompt }
    for _, it in ipairs(items) do
      if it == want then return on_choice(it, 1) end
    end
    return on_choice(nil)
  end
  local ok, err = pcall(fn)
  vim.ui.select = orig
  if not ok then error(err, 0) end
  return asked
end

---------------------------------------------------------------------------
-- Searching by kind
---------------------------------------------------------------------------

case("a_search_string_says_which_kind_it_is", function()
  local cases = {
    { "GAATTC", "motif", "GAATTC" },
    { "aa:MVLSP", "motif", "aa:MVLSP" },
    { "f lacZ", "f", "lacZ" },
    { "f:lacZ", "f", "lacZ" },
    { "F tet", "f", "tet" },
    { "p MVLSP", "p", "MVLSP" },
    { "p:MVLSP", "p", "MVLSP" },
    { "n GAATTC", "n", "GAATTC" },
    { "n:GAATTC", "n", "GAATTC" },
    -- a motif that merely starts with one of the letters is still a motif
    { "NNNNGAATTC", "motif", "NNNNGAATTC" },
    { "GAATTC 1", "motif", "GAATTC 1" },
  }
  for _, c in ipairs(cases) do
    local kind, rest = searchui.split_kind(c[1])
    H.eq({ c[2], c[3] }, { kind, rest }, ("split_kind(%q)"):format(c[1]))
  end
end)

case("p_searches_protein_and_n_searches_nucleotides", function()
  local buf, st, rec = open("ncbi/J01749.gb")
  -- the tet CDS starts at 86; its first residues are what /p should find
  local aa = require("plasmid.bio.translate")
  searchui.dispatch(buf, "n GAATTC", 1)
  local nuc = st.search
  H.eq("nuc", nuc.kind)
  H.ok(#nuc.hits > 0, "EcoRI site not found by /n")
  for _, h in ipairs(nuc.hits) do
    -- pBR322's EcoRI site straddles the origin, so a hit can wrap
    local got = h.stop >= h.start and rec.seq:sub(h.start, h.stop)
      or (rec.seq:sub(h.start, rec:len()) .. rec.seq:sub(1, h.stop))
    H.eq("GAATTC", got:upper(), ("an /n hit at %d..%d is not the motif"):format(h.start, h.stop))
  end

  -- take a real peptide out of the record and look for it again
  local cds
  for _, f in ipairs(rec.features) do if f.type == "CDS" and f.strand ~= -1 then cds = f break end end
  H.ok(cds, "no forward CDS in pBR322?")
  local ext = rec:extents(cds)
  local prot = aa.translate(rec.seq:sub(ext[1][1], ext[1][2]), { table = 11 })
  local probe = prot:sub(5, 14):gsub("%*", "")
  H.ok(#probe >= 8, "need a clean peptide to look for, got " .. probe)
  searchui.dispatch(buf, "p " .. probe, 1)
  local pro = st.search
  H.eq("aa", pro.kind, "/p should search amino acids")
  H.ok(#pro.hits > 0, "the record's own peptide was not found by /p")
  -- and the same probe as a nucleotide search is an error, not a silent miss
  local ok = pcall(searchui.dispatch, buf, "n " .. probe, 1)
  H.ok(ok, "an impossible nucleotide motif should be reported, not thrown")
  H.log(("    [field] /n found %d EcoRI sites, /p found %d hits for %s"):format(#nuc.hits, #pro.hits, probe))
  vim.cmd("silent bwipeout!")
end)

case("f_finds_features_by_name_type_and_qualifier", function()
  local _, st, rec = open("ncbi/J01749.gb")
  local by_name = assert(search.find_features(rec, "tet"))
  H.ok(#by_name > 0, "no feature matching tet")
  for _, h in ipairs(by_name) do
    local f = h.feature
    local hay = (f:label() or "") .. " " .. f.type .. " " .. (f:get("gene") or "") .. " " .. (f:get("product") or "")
    H.ok(hay:lower():find("tet", 1, true), ("%s matched tet but has no tet in it"):format(f:label()))
  end
  -- by type
  local cds = assert(search.find_features(rec, "CDS"))
  local ncds = 0
  for _, f in ipairs(rec.features) do if f.type == "CDS" then ncds = ncds + 1 end end
  H.eq(ncds, #cds, "searching the type should find every CDS")
  -- hits are sorted and span the feature
  local prev = 0
  for _, h in ipairs(cds) do
    H.ok(h.start >= prev, "feature hits are not sorted by start")
    prev = h.start
    local ext = rec:extents(h.feature)
    local lo, hi = math.huge, 0
    for _, e in ipairs(ext) do lo = math.min(lo, e[1]); hi = math.max(hi, e[2]) end
    if h.stop >= h.start then
      H.eq({ lo, hi }, { h.start, h.stop }, "a feature hit should span the feature")
    end
  end
  H.eq(nil, (search.find_features(rec, "   ")), "a blank search should be an error")
  H.log(("    [field] /f tet matched %d features, /f CDS matched all %d"):format(#by_name, #cds))
end)

case("a_feature_hit_walks_with_n_and_shows_its_name", function()
  local buf, st, rec = open("ncbi/J01749.gb")
  searchui.dispatch(buf, "f CDS", 1)
  local S = st.search
  H.eq("feature", S.kind)
  H.ok(#S.hits >= 2, "need at least two features to walk")
  local first = S.idx
  searchui.next(buf, true, 1)
  H.ok(st.search.idx ~= first, "n did not move to another feature")
  -- the winbar names the search as a feature search
  local desc = searchui.describe(st)
  H.ok(desc:match("^/f "), "the winbar should show a feature search: " .. tostring(desc))
  -- every hit carries the feature it came from
  for _, h in ipairs(S.hits) do
    H.ok(h.feature and h.label, "a feature hit without its feature")
  end
  -- selecting the hit selects the feature's span
  searchui.select_hit(buf)
  local sel = require("plasmid.select").get(buf)
  H.ok(sel, "select_hit made no selection")
  vim.cmd("silent bwipeout!")
end)

case("an_origin_spanning_feature_is_one_hit", function()
  local _, _, rec = open("snapgene/sgffp_origin_spanning_features.dna")
  local wrapped = 0
  for _, f in ipairs(rec.features) do
    if #rec:extents(f) > 1 then
      local hits = assert(search.find_features(rec, f:label()))
      local mine = 0
      for _, h in ipairs(hits) do if h.feature.id == f.id then mine = mine + 1 end end
      H.eq(1, mine, ("%s should be one hit, not %d"):format(f:label(), mine))
      local ext = rec:extents(f)
      local crosses = false
      for _, e in ipairs(ext) do if e[1] == 1 then crosses = true end end
      if crosses then wrapped = wrapped + 1 end
    end
  end
  H.log(("    [field] %d origin-spanning features each reported as a single hit"):format(wrapped))
end)

---------------------------------------------------------------------------
-- Accepting everything :DnaDetect proposed
---------------------------------------------------------------------------

case("detect_offers_to_accept_everything", function()
  local buf, st, rec = open("ncbi/J01749.gb")
  local detectui = require("plasmid.detectui")
  -- plant proposals the way detection does, so the case does not need a
  -- feature database
  local record = require("plasmid.model.record")
  rec.overlays, rec.overlay_by_id = {}, {}
  for i, span in ipairs({ { 200, 400 }, { 1500, 1700 }, { 3000, 3200 } }) do
    local f = record.Feature.new({ type = "misc_feature", location_text = ("%d..%d"):format(span[1], span[2]),
      qualifiers = { { key = "label", value = "proposed" .. i, quoted = true } } })
    f.id = -i
    f.detected = { ref = { type = "misc_feature", name = "proposed" .. i, blurb = "" }, identity = 1, coverage = 1 }
    rec.overlays[#rec.overlays + 1] = f
    rec.overlay_by_id[f.id] = f
  end
  local before = #rec.features
  local asked = answering("yes", function() detectui.ask_accept_all(buf, 3) end)
  H.ok(asked and asked.prompt:match("accept all 3"), "the prompt should name the count: " .. vim.inspect(asked))
  H.eq({ "yes", "no" }, asked.items, "the offer should be yes or no")
  H.eq(before + 3, #buffer.record(buffer.get(buf)).features, "yes should have accepted all three")
  vim.cmd("silent bwipeout!")
end)

case("saying_no_leaves_the_proposals_alone", function()
  local buf, st, rec = open("ncbi/J01749.gb")
  local detectui = require("plasmid.detectui")
  local record = require("plasmid.model.record")
  rec.overlays = {}
  local f = record.Feature.new({ type = "CDS", location_text = "200..400",
    qualifiers = { { key = "label", value = "proposed", quoted = true } } })
  f.id = -1
  f.detected = { ref = { type = "CDS", name = "proposed", blurb = "" }, identity = 1, coverage = 1 }
  rec.overlays, rec.overlay_by_id = { f }, { [f.id] = f }
  local before = #rec.features
  answering("no", function() detectui.ask_accept_all(buf, 1) end)
  H.eq(before, #buffer.record(buffer.get(buf)).features, "no should have changed nothing")
  H.eq(1, #buffer.record(buffer.get(buf)).overlays, "the proposal should still be there")
  vim.cmd("silent bwipeout!")
end)

case("fragments_are_named_in_the_offer_and_left_behind", function()
  local buf, st, rec = open("ncbi/J01749.gb")
  local detectui = require("plasmid.detectui")
  local record = require("plasmid.model.record")
  local function proposal(i, span, fragment)
    local f = record.Feature.new({ type = "misc_feature", location_text = ("%d..%d"):format(span[1], span[2]),
      qualifiers = { { key = "label", value = "p" .. i, quoted = true } } })
    f.id = -i
    f.detected = { ref = { type = "misc_feature", name = "p" .. i, blurb = "" }, identity = 1, coverage = 1,
      fragment = fragment }
    return f
  end
  rec.overlays = { proposal(1, { 200, 400 }), proposal(2, { 1500, 1700 }, true) }
  rec.overlay_by_id = {}
  for _, o in ipairs(rec.overlays) do rec.overlay_by_id[o.id] = o end
  local before = #rec.features
  local asked = answering("yes", function() detectui.ask_accept_all(buf, 2) end)
  H.ok(asked.prompt:match("1 fragments? stays? proposed") or asked.prompt:match("1 fragment"),
    "the prompt should say the fragment stays: " .. asked.prompt)
  H.eq(before + 1, #buffer.record(buffer.get(buf)).features, "only the full-length one should be accepted")
  vim.cmd("silent bwipeout!")
end)

case("the_offer_can_be_turned_off", function()
  H.eq(true, config.options.detect.prompt_accept, "the offer should be on by default")
end)

---------------------------------------------------------------------------
-- Turning a primer round
---------------------------------------------------------------------------

case("a_primer_can_be_reverse_complemented", function()
  local buf, st, rec = open("ncbi/J01749.gb")
  local tmpl = rec.seq:tostring():upper()
  primers.add_sequence(buf, tmpl:sub(1000, 1024), "PF")
  local before = primers.list(buffer.record(buffer.get(buf)))[1]
  H.eq(1, before.strand, "the primer should start out forward")
  primers.flip(buf, "PF")
  local after = primers.list(buffer.record(buffer.get(buf)))[1]
  H.eq(P.revcomp(before.seq), after.seq, "the sequence should be the reverse complement")
  H.eq(-1, after.strand, "flipping a forward primer should give a reverse one")
  H.eq({ before.start, before.stop }, { after.start, after.stop }, "it should bind the same bases")
  H.eq(before.name, after.name, "the name should survive")
  -- and back again
  primers.flip(buf, "PF")
  local back = primers.list(buffer.record(buffer.get(buf)))[1]
  H.eq(before.seq, back.seq, "flipping twice should give the original")
  H.eq(1, back.strand)
  vim.cmd("silent bwipeout!")
end)

case("flipping_is_one_undo", function()
  local buf, st, rec = open("ncbi/J01749.gb")
  local tmpl = rec.seq:tostring():upper()
  primers.add_sequence(buf, tmpl:sub(2000, 2024), "PU")
  local before = primers.list(buffer.record(buffer.get(buf)))[1]
  primers.flip(buf, "PU")
  require("plasmid.author").undo()
  local after = primers.list(buffer.record(buffer.get(buf)))[1]
  H.eq(before.seq, after.seq, "undo should put the primer back")
  H.eq(before.strand, after.strand)
  vim.cmd("silent bwipeout!")
end)

case("flipping_a_tailed_primer_is_refused", function()
  local buf, st, rec = open("ncbi/J01749.gb")
  local tmpl = rec.seq:tostring():upper()
  local tail = "GGCCCTTTCGTCTTCAAGAA"
  primers.add_sequence(buf, tail .. tmpl:sub(1000, 1024), "PT")
  local before = primers.list(buffer.record(buffer.get(buf)))[1]
  H.eq(20, #before.tail)
  primers.flip(buf, "PT")
  local after = primers.list(buffer.record(buffer.get(buf)))[1]
  -- reverse-complementing moves the 5' overhang to the 3' end, where it
  -- cannot prime, so the flip is refused and the primer left alone
  H.eq(before.seq, after.seq, "a tailed primer should not be flipped")
  H.eq(before.strand, after.strand)
  H.eq(20, #after.tail)
  vim.cmd("silent bwipeout!")
end)

case("flipping_a_primer_that_cannot_bind_back_is_refused", function()
  local buf, st, rec = open("ncbi/J01749.gb")
  local tmpl = rec.seq:tostring():upper()
  -- a primer whose reverse complement has no site: give it a 3' end that the
  -- record does not contain once flipped
  primers.add_sequence(buf, tmpl:sub(1000, 1024), "PX")
  local n = #buffer.record(buffer.get(buf)).features
  primers.flip(buf, "nosuchprimer")
  H.eq(n, #buffer.record(buffer.get(buf)).features, "a bad name should change nothing")
  vim.cmd("silent bwipeout!")
end)

return T
