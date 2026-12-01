-- Build the reference the trace screenshots align a read against.
--
--   nvim -l tests/tools/make_trace_ref.lua [DIR]     default DIR is tests/tmp
--
-- The point of the second screenshot is a read placed on the minus strand, so
-- the reference is the reverse complement of the 3730 read with one base
-- changed, between two short flanks. That is derived from a fixture rather
-- than committed: the file is rebuilt here whenever the shots are retaken.
local root = vim.fn.fnamemodify(debug.getinfo(1, "S").source:sub(2), ":p:h:h:h")
package.path = table.concat({ root .. "/lua/?.lua", root .. "/lua/?/init.lua", package.path }, ";")

local pio = require("plasmid.io")
local alphabet = require("plasmid.model.alphabet")
local C = require("plasmid.view.chromatogram")

local dir = arg[1] or (root .. "/tests/tmp")
vim.fn.mkdir(dir, "p")

local rec = assert(pio.read(root .. "/tests/fixtures/ab1/3730.ab1")).records[1]
local t = rec.trace

-- A base called cleanly: unambiguous, high quality, and the tallest dye at
-- its peak is the dye of the base that was called. A disagreement is only
-- worth drawing where the peak under it can be recognised.
local pos, called
for i = 300, 800 do
  local b = t.bases:sub(i, i)
  if b:match("[ACGT]") and t.quality[i] >= 40 then
    local heights, ratio = C.peak_heights(t, i)
    if heights[1].base == b and ratio < 0.15 then pos, called = i, b break end
  end
end
assert(pos, "no cleanly called base in the read")

local swap = ({ A = "C", C = "A", G = "T", T = "G" })[called]
local changed = t.bases:sub(1, pos - 1) .. swap .. t.bases:sub(pos + 1)
local flank = ("ACGTTGCATGCA"):rep(5)
local seq = flank .. alphabet.revcomp(changed) .. flank

local out = dir .. "/minus_ref.fasta"
local fh = assert(io.open(out, "wb"))
fh:write((">minus_ref read %s reverse-complemented, base %d changed %s to %s\n")
  :format(rec.name, pos, called, swap))
for i = 1, #seq, 70 do fh:write(seq:sub(i, i + 69), "\n") end
fh:close()

local at = #flank + (#t.bases - pos + 1)
io.stdout:write(("%s  %d bp  ·  read base %d is %s (q%d)  ·  reference position %d carries %s, "
  .. "where the read's reverse complement has %s\n")
  :format(out, #seq, pos, called, t.quality[pos], at, seq:sub(at, at), alphabet.revcomp(called)))
