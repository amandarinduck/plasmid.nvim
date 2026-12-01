-- The ABIF (.ab1) reader, against Biopython's Abi parser.
--
-- tests/oracle/dump_abif.py writes one JSON per fixture holding every
-- directory entry Biopython decodes, canonicalised: short values inline,
-- long ones as a sha256 of a canonical rendering. This spec decodes the same
-- files in pure Lua and compares entry by entry, so the comparison covers the
-- whole container rather than the handful of fields the chromatogram needs.
local H = require("helpers")
local pio = require("plasmid.io")
local abif = require("plasmid.io.abif")

local T = { _order = {} }
local function case(name, fn) T[name] = fn; table.insert(T._order, name) end

local function files()
  local out = H.fixtures("ab1/*.ab1")
  return out
end

local function oracle(path)
  local p = H.root .. "/tests/oracle/expected/ab1__" .. vim.fn.fnamemodify(path, ":t") .. ".json"
  H.ok(vim.fn.filereadable(p) == 1, "no oracle for " .. path)
  return vim.json.decode(H.read(p), { luanil = { object = true, array = true } })
end

local function hex(s)
  return (s:gsub(".", function(c) return ("%02x"):format(c:byte()) end))
end

local STRING_TYPES = { [2] = true, [18] = true, [19] = true }

--- The same canonical form tests/oracle/dump_abif.py writes, computed from a
--- Lua entry. Long values are hashed through their hex / decimal rendering
--- because a Lua string with an embedded NUL reaches vim.fn as a Blob.
local function canon(e)
  local v = e.value
  if v == nil then return { kind = "none" } end
  if e.type == 10 or e.type == 11 then return { kind = "str", v = v } end
  if STRING_TYPES[e.type] then
    if #v <= 64 then return { kind = "bytes", hex = hex(v), n = #v } end
    return { kind = "bytes", sha256 = vim.fn.sha256(hex(v)), n = #v }
  end
  if type(v) == "boolean" then return { kind = "bool", v = v } end
  local d = { kind = "nums", n = #v }
  local float = false
  for i = 1, #v do
    if type(v[i]) == "number" and v[i] % 1 ~= 0 then float = true break end
  end
  if #v <= 16 or float then
    d.v = v
  else
    local parts, mn, mx = {}, v[1], v[1]
    for i = 1, #v do
      parts[i] = ("%d"):format(v[i])
      if v[i] < mn then mn = v[i] end
      if v[i] > mx then mx = v[i] end
    end
    d.sha256 = vim.fn.sha256(table.concat(parts, ","))
    d.first, d.last, d.min, d.max = v[1], v[#v], mn, mx
  end
  return d
end

-- Biopython collapses a multi-element bool array to a single `True`
-- (`bool(tuple)`); no_smpl1.ab1 is the only fixture with one, and it is an
-- Analysis Protocol XML schema version written with the wrong element type.
-- The reader here decodes it as the array the specification says it is.
local KNOWN_DIVERGENCE = { ["no_smpl1.ab1"] = { APXV1 = true } }

---------------------------------------------------------------------------

case("corpus_present", function()
  local bytes = 0
  for _, p in ipairs(files()) do bytes = bytes + #H.read(p) end
  H.eq(8, #files())
  H.log("abif corpus", ("%d files"):format(#files()), ("%.2f MB"):format(bytes / 1048576))
end)

case("entries_match_biopython", function()
  local compared, diverged, inline = 0, 0, 0
  for _, path in ipairs(files()) do
    local base = vim.fn.fnamemodify(path, ":t")
    local want = oracle(path)
    local entries, err = abif.entries(H.read(path))
    if want.error then
      H.ok(entries == nil, base .. " should not parse: " .. tostring(err))
    else
      H.ok(entries, base .. ": " .. tostring(err))
      H.eq(want.n_entries, #entries, base .. " entry count")
      for _, e in ipairs(entries) do
        compared = compared + 1
        if e.inline then inline = inline + 1 end
        local w = want.entries[e.key]
        H.ok(w, ("%s %s is not in the oracle"):format(base, e.key))
        if (KNOWN_DIVERGENCE[base] or {})[e.key] then
          diverged = diverged + 1
        else
          H.eq(w, canon(e), ("%s %s (type %d, %d elements)"):format(base, e.key, e.type, e.count))
        end
      end
    end
  end
  H.log("abif oracle", ("%d entries compared"):format(compared),
    ("%d stored in the directory record"):format(inline),
    ("%d known divergences"):format(diverged))
end)

case("short_values_live_in_the_directory_record", function()
  -- The classic ABIF bug: an entry of four bytes or fewer keeps its value in
  -- the directory record itself. Reading it from the offset field instead
  -- lands in the middle of the file -- here, inside the trace data -- so this
  -- checks both that the inline path is taken and that it had to be.
  local entries = assert(abif.entries(H.read(H.fixture("ab1/310.ab1"))))
  local by = abif.index(entries)
  H.eq("GATC", by.FWO_1.value)
  H.ok(by.FWO_1.inline, "FWO_ is four bytes and must be read in place")
  H.eq("310 ", by.MODL1.value)
  H.eq("Joe", by.DyeN1.value)
  H.ok(by.DyeN1.inline and by.DyeN1.size == 4, "a four-byte pString is inline")
  -- the same four bytes read as an offset: 0x4A6F6500 is past the end here,
  -- but 0x47415443 ("GATC") is 1,195,463,747, which is nowhere in a 222 kB file
  H.ok(by.FWO_1.offset > #H.read(H.fixture("ab1/310.ab1")),
    "the offset field of an inline entry is not an offset")
  local n = 0
  for _, e in ipairs(entries) do if e.inline then n = n + 1 end end
  H.log("abif inline", ("%d of %d entries of 310.ab1 hold their value in the record"):format(n, #entries))
end)

case("records_match_biopython", function()
  local bases = 0
  for _, path in ipairs(files()) do
    local want = oracle(path)
    if not want.error then
      local res, err = pio.read(path)
      H.ok(res, path .. ": " .. tostring(err))
      H.eq("abif", res.format, path .. " format")
      H.eq(1, #res.records, path .. " record count")
      local rec = res.records[1]
      H.eq(want.length, rec:len(), path .. " length")
      H.eq(want.sha256, vim.fn.sha256(rec.seq:tostring()), path .. " sequence")
      H.eq("linear", rec.topology, path .. " topology")
      H.eq("dna", rec.alphabet, path .. " alphabet")
      -- Biopython names the record after the file and ids it with the sample
      -- name; this reader uses the sample name where there is one, because
      -- that is what the read is called on the plate, and keeps the file stem
      -- as the id so the two never swap.
      H.eq(vim.fn.fnamemodify(path, ":t:r"), rec.id, path .. " id")
      if want.id ~= "<unknown id>" then
        H.eq(want.id, rec.name, path .. " name")
      else
        H.eq(rec.id, rec.name, path .. " name falls back to the file stem")
      end
      bases = bases + rec:len()
    end
  end
  H.log("abif records", ("%d files"):format(#files() - 1), ("%d bases called"):format(bases))
end)

case("quality_and_peaks_match_biopython", function()
  local total, zeroed = 0, 0
  for _, path in ipairs(files()) do
    local want = oracle(path)
    if not want.error then
      local rec = pio.read(path).records[1]
      local t = rec.trace
      H.eq(rec:len(), #t.quality, path .. " one quality per base")
      H.eq(rec:len(), #t.peaks, path .. " one peak per base")
      local parts, sum, mn, mx = {}, 0, t.quality[1], t.quality[1]
      for i, q in ipairs(t.quality) do
        parts[i] = tostring(q)
        sum = sum + q
        mn, mx = math.min(mn, q), math.max(mx, q)
      end
      H.eq(want.quality.sha256, vim.fn.sha256(table.concat(parts, ",")), path .. " quality")
      H.eq(want.quality.sum, sum, path .. " quality sum")
      H.eq(want.quality.min, mn, path .. " quality min")
      H.eq(want.quality.max, mx, path .. " quality max")
      -- peaks are strictly increasing: a basecaller never walks backwards
      for i = 2, #t.peaks do
        H.ok(t.peaks[i] > t.peaks[i - 1], ("%s peak %d is not after peak %d"):format(path, i, i - 1))
      end
      total = total + #t.quality
      if mx == 0 then zeroed = zeroed + 1 end
    end
  end
  H.log("abif quality", ("%d values compared"):format(total),
    ("%d files store quality of zero throughout"):format(zeroed))
end)

case("channels_match_biopython", function()
  local samples = 0
  for _, path in ipairs(files()) do
    local want = oracle(path)
    if not want.error then
      local t = pio.read(path).records[1].trace
      H.eq(4, #t.channels, path .. " four channels")
      H.eq(0, #t.missing_channels, path .. " no missing channel")
      H.eq("GATC", t.order, path .. " dye order")
      for i, ch in ipairs(t.channels) do
        H.eq(t.order:sub(i, i), ch.base, path .. " channel " .. i .. " base")
        local w = want.entries[ch.key]
        H.eq(w.n, #ch.data, path .. " " .. ch.key .. " length")
        local parts = {}
        for k, v in ipairs(ch.data) do parts[k] = ("%d"):format(v) end
        H.eq(w.sha256, vim.fn.sha256(table.concat(parts, ",")), path .. " " .. ch.key)
        samples = samples + #ch.data
      end
    end
  end
  H.log("abif channels", ("%d samples compared over 4 channels x %d files"):format(samples, #files() - 1))
end)

case("metadata_matches_biopython", function()
  local rows = {}
  for _, path in ipairs(files()) do
    local want = oracle(path)
    if not want.error then
      local t = pio.read(path).records[1].trace
      -- Biopython joins the date and the time with a space and leaves both
      -- empty when the file has neither
      local start = ("%s %s"):format(t.run_date or "", t.run_time or "")
      H.eq(want.run_start, start, path .. " run start")
      H.eq(want.run_finish, ("%s %s"):format(t.run_end_date or "", t.run_end_time or ""),
        path .. " run finish")
      -- Biopython keeps the model's trailing pad ("310 "); this reader trims
      -- it, because it is printed in a header
      H.eq(want.machine_model and (want.machine_model:gsub("%s+$", "")) or nil, t.model,
        path .. " model")
      H.eq(want.sample_well and (want.sample_well:gsub("%s+$", "")) or nil, t.well,
        path .. " well")
      H.eq(want.polymer and (want.polymer:gsub("%s+$", "")) or nil, t.polymer, path .. " polymer")
      H.eq(want.dye, t.dye_set, path .. " dye set")
      rows[#rows + 1] = ("%s=%s"):format(vim.fn.fnamemodify(path, ":t:r"), t.model or "none")
    end
  end
  H.log("abif metadata", table.concat(rows, " "))
end)

case("basecaller_and_edited_calls", function()
  -- PBAS2 is what the basecaller called and PBAS1 is that call as the user
  -- left it -- the direction Biopython's Abi parser also reads them in, which
  -- is why the oracle comparison above would catch the two being swapped.
  -- The record carries the basecaller's, because that is the
  -- sequence the peaks in the same file support; where they differ the
  -- reader keeps both so nothing is thrown away. One fixture differs: a
  -- third-party writer stored the called bases in lower case.
  local differ = {}
  for _, path in ipairs(files()) do
    if not oracle(path).error then
      local t = pio.read(path).records[1].trace
      H.eq("PBAS2", t.bases_key, path .. " uses the basecaller's call")
      if t.edited then
        differ[#differ + 1] = vim.fn.fnamemodify(path, ":t")
        H.eq(t.edited:upper(), t.bases:upper(), path .. " differs by more than case")
      end
    end
  end
  H.eq({ "no_smpl1.ab1" }, differ)
  H.log("abif called vs edited", ("%d of %d files differ: %s"):format(#differ, #files() - 1,
    table.concat(differ, ", ")))
end)

case("refuses_what_is_not_a_trace", function()
  local msgs = {}
  local function refused(bytes, what)
    local entries, err = abif.entries(bytes)
    H.ok(entries == nil, what .. " should have been refused")
    H.ok(type(err) == "string" and #err > 20, what .. " needs a message, got " .. vim.inspect(err))
    msgs[#msgs + 1] = what .. ": " .. err
    return err
  end
  -- 26 bytes of nothing
  local fake = H.read(H.fixture("ab1/fake.ab1"))
  H.eq(26, #fake)
  refused(fake, "fake.ab1")
  local real = H.read(H.fixture("ab1/3100.ab1"))
  -- a trace cut off part way through: the directory lives at the end of the
  -- file, so this loses it entirely
  refused(real:sub(1, 5000), "truncated to 5 kB")
  -- the header intact but the directory pointing past the end
  refused(real:sub(1, 26) .. "\127\255\255\255" .. real:sub(31), "directory past the end")
  -- the right magic, the wrong everything else
  refused("ABIF" .. ("\0"):rep(200), "ABIF magic over zeros")
  -- and the whole way in: a half-parse must not reach a record
  local res, err = pio.read(H.fixture("ab1/fake.ab1"))
  H.ok(res == nil, "fake.ab1 must not produce a record")
  H.ok(tostring(err):find("ABIF"), "the message should name the format: " .. tostring(err))
  for _, m in ipairs(msgs) do H.log("abif refusal", m) end
end)

case("text_with_no_encoding_is_kept_and_sanitised", function()
  -- One fixture's sample comment is not valid UTF-8. An ABIF string declares
  -- no encoding, so the bytes are kept as they are and only made safe where
  -- they are drawn.
  local by = abif.index(assert(abif.entries(H.read(H.fixture("ab1/nonascii_encoding.ab1")))))
  local raw = by.CMNT1.value
  H.ok(raw:find("[\128-\255]"), "this fixture should have high bytes in CMNT1")
  local shown = abif.display(raw)
  H.ok(vim.fn.strchars(shown, true) > 0, "the sanitised comment must be text")
  -- everything that survives is exactly what was printable to begin with
  H.eq((raw:gsub("[\128-\255%z\1-\31\127]", "")), (shown:gsub("·", "")),
    "only bytes that are not printable text are replaced")
  local rec = pio.read(H.fixture("ab1/nonascii_encoding.ab1")).records[1]
  H.ok(rec.description:find("·"), "the record description carries the sanitised comment")
  H.ok(vim.fn.strchars(rec.description, true) > 0, "the description must be text")
  H.log("abif non-utf8", ("CMNT1 is %d bytes, %d of them replaced for display"):format(
    #raw, select(2, raw:gsub("[\128-\255]", ""))))
end)

case("a_trace_is_read_only", function()
  local res = assert(pio.read(H.fixture("ab1/3100.ab1")))
  local text, err = pio.format(res.records, "abif", res.file, "abif")
  H.ok(text == nil, "ABIF must not be written")
  H.ok(tostring(err):find("does not write ABIF"), tostring(err))
  -- the bytes are kept, so nothing the file carries is lost by opening it
  H.eq(#H.read(H.fixture("ab1/3100.ab1")), #res.records[1].raw.bytes)
  H.log("abif read-only", err)
end)

case("detected_by_content_and_by_extension", function()
  local bytes = H.read(H.fixture("ab1/3100.ab1"))
  H.eq("abif", pio.detect(bytes, "/tmp/whatever.txt"))
  H.eq("abif", pio.detect(bytes, nil))
  H.eq("abif", pio.format_for_path("reads/A1_premix.ab1"))
  H.ok(abif.is_abif(bytes))
  H.ok(not abif.is_abif("LOCUS       x"))
  H.log("abif detection", "content first, then the .ab1 extension")
end)

case("describe_lists_every_entry", function()
  local text = abif.describe(H.read(H.fixture("ab1/310.ab1")))
  local lines = vim.split(text, "\n", { plain = true })
  H.eq(113 + 2, #lines, "two header lines and one per entry")
  H.ok(lines[1]:find("version 1.01"), lines[1])
  local uninterpreted = 0
  for _, l in ipairs(lines) do
    if l:find("bytes of user>") then uninterpreted = uninterpreted + 1 end
  end
  H.ok(uninterpreted > 0, "user-typed entries should still be listed")
  H.log("abif describe", ("113 entries listed, %d of a type this reader does not interpret"):format(
    uninterpreted))
end)

return T
