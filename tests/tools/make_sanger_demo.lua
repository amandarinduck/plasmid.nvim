-- The run of reads the consensus screenshot is taken of.
--
--   nvim -l tests/tools/make_sanger_demo.lua
--
-- A clone check of pUC19 as a facility would send it back: six capillary
-- reads off two primers, three in each direction, with the quality profile a
-- capillary read has (ragged for the first twenty-odd bases, good for several
-- hundred, decaying at the end). The clone carries one real change, which
-- four of the reads cover and agree on, two from each direction, and one read
-- has a bad base call of its own somewhere else, which is the kind of thing a
-- reader has to adjudicate.
-- The bases between the two primer walks are not read at all, so the picture
-- has a hole in it, which is the other thing a run has to show.
--
-- Written to tests/fixtures/sanger_demo so the screenshot can be retaken.
local root = vim.fn.fnamemodify(debug.getinfo(1, "S").source:sub(2), ":p:h:h:h")
package.path = table.concat({
  root .. "/lua/?.lua", root .. "/lua/?/init.lua", root .. "/tests/tools/?.lua", package.path,
}, ";")
vim.opt.runtimepath:prepend(root)

local S = require("consensus_sim")
local pio = require("plasmid.io")
local alphabet = require("plasmid.model.alphabet")

local out = root .. "/tests/fixtures/sanger_demo"
vim.fn.mkdir(out, "p")

local rec = assert(pio.read(root .. "/tests/fixtures/ncbi/L09137.gb")).records[1]
local seq = rec.seq:tostring():upper()

-- the clone differs from pUC19 at one base
local VARIANT_AT, VARIANT_TO = 905, "T"
local clone = seq:sub(1, VARIANT_AT - 1) .. VARIANT_TO .. seq:sub(VARIANT_AT + 1)

-- name, first base read, length, strand, and the position of a bad call of
-- this read's own
local READS = {
  { "M13F_01", 640, 620, 1 },
  { "M13F_02", 655, 600, 1, 752 },
  { "M13R_01", 700, 600, -1 },
  { "M13R_02", 715, 580, -1 },
  { "pUC_seq1", 1700, 600, 1 },
  { "pUC_seq2", 1740, 560, -1 },
}

local rnd = S.rng(7)
local fa, qual = {}, {}
for _, r in ipairs(READS) do
  local name, at, len, strand, bad_at = r[1], r[2], r[3], r[4], r[5]
  local bases = {}
  for k = 1, len do bases[k] = clone:sub(at + k - 1, at + k - 1) end
  if bad_at then
    -- a miscall of this read's own, in the clean middle of the read, where
    -- it is a claim worth adjudicating rather than noise off the end
    local k = bad_at - at + 1
    bases[k] = ({ A = "G", G = "A", C = "T", T = "C" })[bases[k]] or "A"
  end
  local q = S.profile(len, 46, 25, 150)
  -- a little scatter, so the profile is not a drawn curve
  for k = 1, len do q[k] = math.max(2, math.min(62, q[k] + rnd(7) - 4)) end
  local residues = table.concat(bases)
  if strand == -1 then
    residues = alphabet.revcomp(residues)
    local rq = {}
    for k = #q, 1, -1 do rq[#rq + 1] = q[k] end
    q = rq
  end
  local lines = {}
  for i = 1, #residues, 60 do lines[#lines + 1] = residues:sub(i, i + 59) end
  fa[#fa + 1] = (">%s %s read, %d %s\n%s"):format(name, strand == -1 and "reverse" or "forward",
    #residues, rec:unit(), table.concat(lines, "\n"))
  local qlines = {}
  for i = 1, #q, 20 do
    local part = {}
    for k = i, math.min(i + 19, #q) do part[#part + 1] = q[k] end
    qlines[#qlines + 1] = table.concat(part, " ")
  end
  qual[#qual + 1] = (">%s\n%s"):format(name, table.concat(qlines, "\n"))
end

local function write(path, text)
  local fh = assert(io.open(path, "wb"))
  fh:write(text)
  fh:close()
end

write(out .. "/clone7.fa", table.concat(fa, "\n") .. "\n")
write(out .. "/clone7.fa.qual", table.concat(qual, "\n") .. "\n")
io.stdout:write(("%d reads off %s, one change at %d (%s>%s), one bad call at %d\n")
  :format(#READS, rec.name, VARIANT_AT, seq:sub(VARIANT_AT, VARIANT_AT), VARIANT_TO, 752))
io.stdout:write("wrote ", out, "/clone7.fa and clone7.fa.qual\n")
