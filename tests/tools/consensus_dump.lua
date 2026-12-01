-- Dump placed reads and the consensus built from them, for an independent
-- recalculation.
--
--   nvim -l tests/tools/consensus_dump.lua OUT.json
--
-- The file holds everything a second implementation needs and nothing it
-- could take on trust: the reference, and for each placed read its residues
-- in the orientation it was aligned in, its scores in that same orientation,
-- where it starts on the reference and the alignment's own operation list.
-- From those alone the per-position table can be rebuilt. The consensus this
-- implementation produced is in the same file, so tests/tools/consensus_check.py
-- can compare the two position by position.
local root = vim.fn.fnamemodify(debug.getinfo(1, "S").source:sub(2), ":p:h:h:h")
package.path = table.concat({
  root .. "/lua/?.lua", root .. "/lua/?/init.lua", root .. "/tests/tools/?.lua", package.path,
}, ";")
vim.opt.runtimepath:prepend(root)

local CO = require("plasmid.bio.consensus")
local D = require("consensus_data")

local out_path = arg[1] or (root .. "/consensus_dump.json")

local function dataset(set)
  local ref, placements, cons = D.build(root, set)
  local cols = {}
  for p, c in pairs(cons.columns) do
    local alleles = {}
    for b, a in pairs(c.alleles) do
      alleles[b] = { n = a.n, fwd = a.fwd, rev = a.rev, qsum = a.qsum }
    end
    cols[tostring(p)] = { cov = c.cov, fwd = c.fwd, rev = c.rev, base = c.base, score = c.score,
      support = c.support, confidence = c.confidence, disagree = c.disagree and true or false,
      one_strand = c.one_strand and true or false, alleles = alleles }
  end
  local digest = D.digest(cons)
  return {
    name = set.name, reference = ref, circular = set.circular, length = #ref,
    placements = placements,
    consensus = { columns = cols, variants = digest.variants, discordant = digest.discordant,
      insertions = digest.insertions, uncovered = digest.uncovered, sequence = digest.sequence,
      called_sequence = CO.sequence(cons), stats = digest.stats },
  }
end

local doc = { defaults = CO.defaults, datasets = {} }
for i, set in ipairs(D.SETS) do doc.datasets[i] = dataset(set) end

local fh = assert(io.open(out_path, "wb"))
fh:write(vim.json.encode(doc))
fh:close()
for _, d in ipairs(doc.datasets) do
  io.stdout:write(("%s\t%d %s\t%d reads\tcovered %d\tvariants %d\tdiscordant %d\tinsertions %d\n")
    :format(d.name, d.length, d.circular and "circular" or "linear", #d.placements,
      d.consensus.stats.covered, d.consensus.stats.variants, d.consensus.stats.discordant,
      d.consensus.stats.insertions))
end
io.stdout:write("wrote ", out_path, "\n")
