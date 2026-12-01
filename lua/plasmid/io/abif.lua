-- ABIF (.ab1): the container Applied Biosystems sequencers write a Sanger
-- trace into. Pure Lua, read-only.
--
-- The file is a 128-byte header followed by data, and somewhere in it a
-- directory: one 28-byte record per tagged entry.
--
--   header   "ABIF", version (uint16), then a directory record describing
--            the directory itself (its tag is "tdir")
--   entry    name (4 chars), number (int32), element type (int16),
--            element size (int16), element count (int32), data size (int32),
--            data offset (int32), handle (int32)
--
-- An entry is identified by name *and* number: PBAS1 and PBAS2 are different
-- entries. The number does not mean the same thing from tag to tag -- AEPt1
-- and AEPt2 are the analysis end scan on the first and on the last analysis,
-- RUND1..RUND4 are four different dates -- so nothing here reads a meaning
-- into it in general. For the three pairs this reader cares about it is the
-- documented edited/called split: PBAS1, PCON1 and PLOC1 are the sequence,
-- quality and peak positions as the user left them, and PBAS2, PCON2 and
-- PLOC2 are what the basecaller called. That is also how Biopython's Abi
-- parser reads them ("PBAS2 is base-called sequence", "PCON2 is quality
-- values of base-called sequence"), and this reader agrees with it entry for
-- entry; see docs/traces_report.md. Only one of the provided files has the
-- two differ, and `M.trace` falls back to whichever is present.
--
-- The classic bug in reading this format: when data size is 4 bytes or fewer
-- the value is stored *in* the directory record, in the four bytes the data
-- offset would otherwise occupy. Half the short entries in a real file --
-- FWO_, MODL, every short dye name -- are stored that way, so a reader that
-- always seeks to the offset reads garbage from the middle of the file rather
-- than failing. `entry.inline` says which happened.
--
-- Entries whose element type this reader does not interpret (thumb, user and
-- the legacy point/rect types) keep their bytes verbatim in `entry.raw`, the
-- way plasmid.io.snapgene keeps packets it does not understand: a reader that
-- can list what a file contains is worth more than one that quietly drops it.
local record = require("plasmid.model.record")

local M = {}

M.MAGIC = "ABIF"

-- Element type codes from the specification. The ones with no reader below
-- (6 rational, 12 thumb, 14 point, 15 rect, 16 vPoint, 17 vRect, 20 tag,
-- 1024 user) are listed so a dump can name them.
M.TYPES = {
  [1] = "byte", [2] = "char", [3] = "word", [4] = "short", [5] = "long",
  [6] = "rational", [7] = "float", [8] = "double", [10] = "date", [11] = "time",
  [12] = "thumb", [13] = "bool", [14] = "point", [15] = "rect", [16] = "vPoint",
  [17] = "vRect", [18] = "pString", [19] = "cString", [20] = "tag", [1024] = "user",
}

---------------------------------------------------------------------------
-- Big-endian byte readers
---------------------------------------------------------------------------

local function u8(s, i) return s:byte(i) end

local function u16(s, i)
  local a, b = s:byte(i, i + 1)
  return a * 256 + b
end

local function i16(s, i)
  local n = u16(s, i)
  return n >= 32768 and n - 65536 or n
end

local function u32(s, i)
  local a, b, c, d = s:byte(i, i + 3)
  return ((a * 256 + b) * 256 + c) * 256 + d
end

local function i32(s, i)
  local n = u32(s, i)
  return n >= 2147483648 and n - 4294967296 or n
end

local function i8(s, i)
  local n = s:byte(i)
  return n >= 128 and n - 256 or n
end

-- IEEE 754 by hand: LuaJIT has no string.unpack, and the plugin has no
-- dependencies. Denormals and infinities are handled because a float entry in
-- a real file is occasionally 0x80000000 (negative zero) or all-ones.
local function f32(s, i)
  local b1, b2, b3, b4 = s:byte(i, i + 3)
  local sign = b1 >= 128 and -1 or 1
  local expo = (b1 % 128) * 2 + math.floor(b2 / 128)
  local mant = ((b2 % 128) * 256 + b3) * 256 + b4
  if expo == 255 then
    if mant == 0 then return sign * math.huge end
    return 0 / 0
  elseif expo == 0 then
    if mant == 0 then return sign * 0 end
    return sign * math.ldexp(mant / 8388608, -126)
  end
  return sign * math.ldexp(1 + mant / 8388608, expo - 127)
end

local function f64(s, i)
  local b1, b2, b3, b4, b5, b6, b7, b8 = s:byte(i, i + 7)
  local sign = b1 >= 128 and -1 or 1
  local expo = (b1 % 128) * 16 + math.floor(b2 / 16)
  local mant = (b2 % 16)
  for _, b in ipairs({ b3, b4, b5, b6, b7, b8 }) do mant = mant * 256 + b end
  local scale = 4503599627370496 -- 2^52
  if expo == 2047 then
    if mant == 0 then return sign * math.huge end
    return 0 / 0
  elseif expo == 0 then
    if mant == 0 then return sign * 0 end
    return sign * math.ldexp(mant / scale, -1022)
  end
  return sign * math.ldexp(1 + mant / scale, expo - 1023)
end

---------------------------------------------------------------------------
-- Element decoding
---------------------------------------------------------------------------

local function numbers(data, n, width, reader)
  local out = {}
  for k = 1, n do out[k] = reader(data, (k - 1) * width + 1) end
  return out
end

--- Decode one entry's bytes. Returns the value, or nil when the element type
--- has no reader here (the caller keeps the bytes).
---
--- Strings come back as the bytes they are: an ABIF string has no declared
--- encoding, and one of the provided files has a sample comment that is not
--- valid UTF-8. Turning that into replacement characters here would lose what
--- the file says; `M.display` does it at the point where something is drawn.
local function decode(etype, count, data)
  if etype == 1 then return numbers(data, count, 1, i8) end
  if etype == 2 then return data end                     -- char array: the bytes
  if etype == 3 then return numbers(data, count, 2, u16) end
  if etype == 4 then return numbers(data, count, 2, i16) end
  if etype == 5 then return numbers(data, count, 4, i32) end
  if etype == 7 then return numbers(data, count, 4, f32) end
  if etype == 8 then return numbers(data, count, 8, f64) end
  if etype == 10 then
    local y, mo, d = i16(data, 1), u8(data, 3), u8(data, 4)
    return ("%04d-%02d-%02d"):format(y, mo, d)
  end
  if etype == 11 then
    return ("%02d:%02d:%02d"):format(u8(data, 1), u8(data, 2), u8(data, 3))
  end
  if etype == 12 then -- thumb: two longs and two bytes
    return { i32(data, 1), i32(data, 5), i8(data, 9), i8(data, 10) }
  end
  if etype == 13 then
    if count == 1 then return u8(data, 1) ~= 0 end
    local out = {}
    for k = 1, count do out[k] = u8(data, k) ~= 0 end
    return out
  end
  -- A pString carries its length in the first byte; a cString is terminated.
  -- Both declare a count one larger than the text, and both are trusted only
  -- as far as the bytes actually present.
  if etype == 18 then return data:sub(2, math.min(#data, 1 + (u8(data, 1) or 0))) end
  if etype == 19 then return (data:gsub("%z.*$", "")) end
  return nil
end

--- Text safe to put in a buffer line: a byte that is not part of a valid
--- UTF-8 sequence, and every control character, becomes "·". ABIF strings
--- carry no declared encoding -- one of the files here has a sample comment
--- that is not UTF-8 -- and a Neovim buffer line must be text, so the
--- substitution happens where something is drawn rather than where it is
--- read. Checked by hand because a string with an embedded NUL reaches
--- vim.fn as a Blob.
function M.display(s)
  if type(s) ~= "string" then return tostring(s) end
  local out, i, n = {}, 1, #s
  while i <= n do
    local b = s:byte(i)
    local len = 0
    if b < 0x80 then len = 1
    elseif b >= 0xC2 and b <= 0xDF then len = 2
    elseif b >= 0xE0 and b <= 0xEF then len = 3
    elseif b >= 0xF0 and b <= 0xF4 then len = 4 end
    for k = 1, len - 1 do
      local c = s:byte(i + k)
      if not c or c < 0x80 or c > 0xBF then len = 0 break end
    end
    if len == 0 then
      out[#out + 1] = "·"
      i = i + 1
    elseif len == 1 then
      out[#out + 1] = (b < 32 or b == 127) and "·" or s:sub(i, i)
      i = i + 1
    else
      out[#out + 1] = s:sub(i, i + len - 1)
      i = i + len
    end
  end
  return table.concat(out)
end

---------------------------------------------------------------------------
-- The container
---------------------------------------------------------------------------

function M.is_abif(text)
  return text:sub(1, 4) == M.MAGIC
end

local HEADER_BYTES = 34 -- "ABIF" + version + the 28-byte directory record

--- Read the header. Returns { version, count, dir_offset, entry_size } or
--- nil and why not.
function M.header(text)
  if #text < HEADER_BYTES then
    return nil, ("not an ABIF trace: the file is %d bytes, too short even for the header"):format(#text)
  end
  if not M.is_abif(text) then
    local head = M.display(text:sub(1, 4))
    return nil, ("not an ABIF trace: the file begins with %q, not \"ABIF\""):format(head)
  end
  -- the directory record: name(7..10) number(11..14) type(15..16)
  -- element size(17..18) element count(19..22) data size(23..26)
  -- data offset(27..30) handle(31..34)
  local tag = text:sub(7, 10)
  local entry_size = i16(text, 17)
  local count = i32(text, 19)
  local offset = i32(text, 27)
  if tag ~= "tdir" then
    return nil, ("not an ABIF trace: the header's directory record is tagged %q, not \"tdir\""):format(M.display(tag))
  end
  if entry_size < 28 or count < 0 or offset < HEADER_BYTES then
    return nil, ("corrupt ABIF directory: %d entries of %d bytes at offset %d"):format(count, entry_size, offset)
  end
  if offset + count * entry_size > #text then
    return nil, ("truncated ABIF file: the directory wants %d bytes from offset %d, the file is %d bytes")
      :format(count * entry_size, offset, #text)
  end
  return { version = u16(text, 5), count = count, dir_offset = offset, entry_size = entry_size }
end

--- Every directory entry, in file order. Each is
---   { name, number, key, type, type_name, elem_size, count, size, offset,
---     inline, raw, value }
--- `key` is name .. number ("PBAS2"), which is how the specification refers
--- to them. `raw` is always the entry's bytes; `value` is nil for the element
--- types this reader does not interpret.
--- Returns nil and a message when the file is not a readable container.
function M.entries(text)
  local h, err = M.header(text)
  if not h then return nil, err end
  local out = {}
  for k = 0, h.count - 1 do
    local at = h.dir_offset + k * h.entry_size + 1
    local name = text:sub(at, at + 3)
    local number = i32(text, at + 4)
    local etype = i16(text, at + 8)
    local esize = i16(text, at + 10)
    local n = i32(text, at + 12)
    local size = i32(text, at + 16)
    local offset = i32(text, at + 20)
    if size < 0 or n < 0 then
      return nil, ("corrupt ABIF entry %s%d: %d elements, %d bytes"):format(M.display(name), number, n, size)
    end
    local data, inline
    if size <= 4 then
      -- the value lives in the four bytes of the data-offset field itself
      data, inline = text:sub(at + 20, at + 23):sub(1, size), true
    else
      if offset < 0 or offset + size > #text then
        return nil, ("truncated ABIF file: entry %s%d wants %d bytes from offset %d, the file is %d bytes")
          :format(M.display(name), number, size, offset, #text)
      end
      data, inline = text:sub(offset + 1, offset + size), false
    end
    local ok, value = pcall(decode, etype, n, data)
    out[#out + 1] = {
      name = name, number = number, key = name .. number,
      type = etype, type_name = M.TYPES[etype] or "unknown",
      elem_size = esize, count = n, size = size, offset = offset,
      inline = inline, raw = data, value = ok and value or nil,
    }
  end
  return out
end

--- Index the entries by key, so `by.PBAS2` is the basecaller's sequence.
function M.index(entries)
  local by = {}
  for _, e in ipairs(entries) do by[e.key] = e end
  return by
end

--- The value of the first key present, or nil.
local function first(by, ...)
  for _, k in ipairs({ ... }) do
    local e = by[k]
    if e and e.value ~= nil then return e.value, k end
  end
  return nil
end

---------------------------------------------------------------------------
-- The trace
---------------------------------------------------------------------------

M.CHANNEL_KEYS = { "DATA9", "DATA10", "DATA11", "DATA12" }

--- Pull the trace out of a decoded directory. Returns a table or nil, err:
---
---   bases      the basecaller's call (PBAS2), or the edited one when that is
---              all the file has
---   edited     PBAS1 when it differs from `bases`, else nil
---   quality    phred value per base (PCON2), or nil when the file has none
---   peaks      scan position of each base's peak (PLOC2), 0-based as stored
---   channels   four { base, data } in DATA9..12 order
---   order      the dye-to-base order (FWO_), e.g. "GATC"
--- plus the run metadata worth showing.
function M.trace(entries)
  local by = M.index(entries)
  local bases, bases_key = first(by, "PBAS2", "PBAS1")
  if not bases then
    return nil, "no base calls in this ABIF file (no PBAS entry): it may be a fragment-analysis .fsa rather than a sequencing trace"
  end
  local other = bases_key == "PBAS2" and by.PBAS1 or by.PBAS2
  local quality = first(by, "PCON2", "PCON1")
  local peaks = first(by, "PLOC2", "PLOC1")

  -- PCON is a char array in the file; each byte is one phred value.
  local qual
  if type(quality) == "string" then
    qual = {}
    for i = 1, #quality do qual[i] = quality:byte(i) end
  end

  local order = first(by, "FWO_1")
  if type(order) ~= "string" or #order ~= 4 then order = nil end
  local channels, missing = {}, {}
  for i, key in ipairs(M.CHANNEL_KEYS) do
    local e = by[key]
    if e and type(e.value) == "table" then
      channels[i] = { base = order and order:sub(i, i) or "?", data = e.value, key = key }
    else
      missing[#missing + 1] = key
    end
  end

  local t = {
    bases = bases,
    bases_key = bases_key,
    edited = (other and other.value ~= bases) and other.value or nil,
    quality = qual,
    peaks = peaks,
    channels = channels,
    missing_channels = missing,
    order = order,
    sample = first(by, "SMPL1"),
    comment = first(by, "CMNT1"),
    machine = first(by, "MCHN1"),
    model = first(by, "MODL1"),
    software = first(by, "SVER1"),
    dye_set = first(by, "DySN1"),
    polymer = first(by, "GTyp1"),
    well = first(by, "TUBE1"),
    lane = first(by, "LANE1"),
    container = first(by, "CTID1"),
    run_date = first(by, "RUND1"),
    run_time = first(by, "RUNT1"),
    run_end_date = first(by, "RUND2"),
    run_end_time = first(by, "RUNT2"),
  }
  for _, k in ipairs({ "model", "machine", "well", "polymer", "dye_set", "software", "container" }) do
    if type(t[k]) == "string" then t[k] = (t[k]:gsub("%s+$", "")) end
  end
  if type(t.lane) == "table" then t.lane = t.lane[1] end
  t.scans = 0
  for _, c in ipairs(channels) do t.scans = math.max(t.scans, #c.data) end
  return t
end

--- "ABI 3730 (ABI-3730-XL-1404-021), run 2009-12-12 09:56:53" -- whatever the
--- file actually says, with the parts it does not say left out.
function M.run_description(t)
  local parts = {}
  if t.model then parts[#parts + 1] = "ABI " .. M.display(t.model) end
  if t.machine and t.machine ~= t.model then
    parts[#parts + 1] = (#parts > 0 and "(%s)" or "%s"):format(M.display(t.machine))
  end
  local when = t.run_date and (t.run_date .. (t.run_time and (" " .. t.run_time) or "")) or nil
  local head = #parts > 0 and table.concat(parts, " ") or "Sanger trace"
  if when then head = head .. ", run " .. when end
  return head
end

---------------------------------------------------------------------------
-- As a record
---------------------------------------------------------------------------

--- Parse .ab1 bytes into the plugin's record model.
---
--- A read is linear: it is one strand of one fragment that came off a
--- capillary, and nothing in the file could make it circular.
---
--- The record's name is the sample name the facility typed before the run
--- (SMPL1), because that is what the read is called on the plate and in the
--- alignment table; the file stem is used when the file has no sample name,
--- and is kept as the record's id either way so the two are never confused.
---
--- The residues are the basecaller's own call. The whole file is kept on
--- `rec.raw.bytes`, so nothing a trace carries is lost by opening it here.
function M.parse(text, path)
  local entries, err = M.entries(text)
  if not entries then return nil, err end
  local t, terr = M.trace(entries)
  if not t then return nil, terr end

  local stem = path and ((path:match("([^/\\]+)$") or path):gsub("%.[^.]*$", "")) or "trace"
  local sample = type(t.sample) == "string" and t.sample ~= "" and M.display(t.sample) or nil
  local name = sample or stem
  local desc = M.run_description(t)
  if t.comment and t.comment ~= "" then desc = desc .. " · " .. M.display(t.comment) end

  t.entries = entries
  t.path = path
  local rec = record.Record.new({
    name = name,
    id = stem,
    description = desc,
    molecule_type = "DNA",
    alphabet = "dna",
    topology = "linear",
    date = t.run_date,
    seq = t.bases,
    format = "abif",
    raw = { bytes = text, read_only = true },
  })
  rec.trace = t
  -- The phred scores are the trace's, but everything that reasons about
  -- quality -- trimming, whether a difference rests on a well-called base, a
  -- base's vote in a consensus -- asks the record for `rec.quality`, so that
  -- a read from a FASTA with a .qual sidecar and a read from a .ab1 are the
  -- same thing to it. The array is shared, not copied: it is read-only to
  -- every one of those callers.
  rec.quality = t.quality
  return { records = { rec }, file = {} }
end

--- ABIF is written by the instrument, not by us.
function M.format()
  return nil, "a trace is what the sequencer wrote; plasmid does not write ABIF. Save as .fasta or .gb instead."
end

---------------------------------------------------------------------------
-- Listing what a file contains (:DnaRaw)
---------------------------------------------------------------------------

local function preview(e)
  if e.value == nil then return ("<%d bytes of %s>"):format(e.size, e.type_name) end
  if type(e.value) == "string" then
    local s = M.display(e.value)
    if #s > 56 then s = s:sub(1, 55) .. "…" end
    return ("%q"):format(s)
  end
  if type(e.value) == "boolean" then return tostring(e.value) end
  if type(e.value) == "table" then
    local bits = {}
    for i = 1, math.min(#e.value, 8) do bits[i] = tostring(e.value[i]) end
    return table.concat(bits, " ") .. (#e.value > 8 and (" … (%d)"):format(#e.value) or "")
  end
  return tostring(e.value)
end

--- Human-readable dump: one line per directory entry, every entry the file
--- has, interpreted or not.
function M.describe(text)
  local entries, err = M.entries(text)
  if not entries then return "unreadable ABIF file: " .. tostring(err) end
  local h = M.header(text)
  local out = {
    ("# ABIF version %.2f: %d directory entries"):format(h.version / 100, #entries),
    "# tag      type      count     bytes  where       value",
  }
  for _, e in ipairs(entries) do
    out[#out + 1] = ("%-8s %-8s %8d %8d  %-10s %s"):format(
      M.display(e.key), e.type_name, e.count, e.size,
      e.inline and "in record" or tostring(e.offset), preview(e))
  end
  return table.concat(out, "\n")
end

return M
