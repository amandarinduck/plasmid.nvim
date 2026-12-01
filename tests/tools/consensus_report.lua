-- The simulation behind docs/consensus_report.md.
--
--   nvim -l tests/tools/consensus_report.lua [seeds]
--
-- Reads are cut from a molecule that differs from the reference at known
-- positions, given a capillary quality profile, and miscalled at exactly the
-- rate their own scores declare. The consensus is then scored against the
-- truth: how often a real change is called, how often a change is called
-- where none happened, and how both move with depth and with quality.
-- Every row is averaged over several seeds, and the whole table is printed
-- twice, once with the reads trimmed and once without, because what trimming
-- buys is one of the numbers the report has to state.
local root = vim.fn.fnamemodify(debug.getinfo(1, "S").source:sub(2), ":p:h:h:h")
package.path = table.concat({
  root .. "/lua/?.lua", root .. "/lua/?/init.lua", root .. "/tests/tools/?.lua", package.path,
}, ";")
vim.opt.runtimepath:prepend(root)

local S = require("consensus_sim")
local pio = require("plasmid.io")

local SEEDS = tonumber(arg[1] or "") or 3
local DEPTHS = { 1, 2, 3, 5, 8 }
local TOPS = { 40, 30, 22 }
local LEN, SLICE = 400, 2000

local ref = assert(pio.read(root .. "/tests/fixtures/ncbi/L09137.gb"))
  .records[1].seq:tostring():upper():sub(1, SLICE)

local function experiment(trim)
  local acc = {}
  for s = 1, SEEDS do
    local res = S.run({ seq = ref, len = LEN, depths = DEPTHS, tops = TOPS,
      n_sub = 20, n_del = 2, seed = 1000 * s + 7, trim = trim })
    for _, r in ipairs(res.rows) do
      local key = ("%d/%d"):format(r.top, r.depth)
      local a = acc[key] or { top = r.top, depth = r.depth, covered = 0, var = 0, called = 0,
        confirmed = 0, false_calls = 0, false_confirmed = 0, disc = 0, reads = 0, placed = 0,
        sub_var = 0, sub_called = 0, del_var = 0, del_called = 0, ins = 0 }
      a.covered = a.covered + r.covered
      a.var = a.var + r.variants_covered
      a.called = a.called + r.variants_called
      a.confirmed = a.confirmed + r.variants_confirmed
      a.false_calls = a.false_calls + r.false_calls
      a.false_confirmed = a.false_confirmed + r.false_confirmed
      a.disc = a.disc + r.discordant
      a.reads = a.reads + r.reads
      a.placed = a.placed + r.placed
      a.sub_var = a.sub_var + (r.sub_covered or 0)
      a.sub_called = a.sub_called + (r.sub_called or 0)
      a.del_var = a.del_var + (r.del_covered or 0)
      a.del_called = a.del_called + (r.del_called or 0)
      a.ins = a.ins + r.insertions
      acc[key] = a
    end
  end
  local rows = {}
  for _, top in ipairs(TOPS) do
    for _, d in ipairs(DEPTHS) do rows[#rows + 1] = acc[("%d/%d"):format(top, d)] end
  end
  return rows
end

local function print_table(title, rows)
  io.stdout:write("\n", title, "\n")
  io.stdout:write("| middle Q | depth | reads placed | covered bp | real changes called | confirmed | wrong calls | per 10 kb | wrong and confirmed | disagreements |\n")
  io.stdout:write("| --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |\n")
  for _, a in ipairs(rows) do
    io.stdout:write(("| %d | %d | %d/%d | %d | %d/%d (%.0f%%) | %d | %d | %.1f | %d | %d |\n")
      :format(a.top, a.depth, a.placed, a.reads, a.covered, a.called, a.var,
        a.var > 0 and 100 * a.called / a.var or 0, a.confirmed, a.false_calls,
        a.covered > 0 and a.false_calls * 10000 / a.covered or 0, a.false_confirmed, a.disc))
  end
  local tv, tc, tf, tcov, tfc = 0, 0, 0, 0, 0
  local sv, sc, dv, dc = 0, 0, 0, 0
  for _, a in ipairs(rows) do
    tv, tc, tf, tcov, tfc = tv + a.var, tc + a.called, tf + a.false_calls, tcov + a.covered,
      tfc + a.false_confirmed
    sv, sc, dv, dc = sv + a.sub_var, sc + a.sub_called, dv + a.del_var, dc + a.del_called
  end
  io.stdout:write(("\ntotals: %d/%d real changes called (%.1f%%), %d wrong calls over %d bp (%.1f per 10 kb), %d of them confirmed\n")
    :format(tc, tv, 100 * tc / math.max(1, tv), tf, tcov, tf * 10000 / math.max(1, tcov), tfc))
  io.stdout:write(("by kind: substitutions %d/%d, deletions %d/%d\n"):format(sc, sv, dc, dv))
end

--- Where a called deletion lands. A single-base deletion inside a
--- homopolymer run has several equally good placements, and the aligner
--- picks one of them; the consensus reports where the alignment put the gap
--- and does not left-normalise it. This counts how often that matters.
local function deletion_placement()
  local Q = require("plasmid.bio.quality")
  local CO = require("plasmid.bio.consensus")
  local exact, near, missed, total = 0, 0, 0, 0
  for s = 1, SEEDS do
    local rnd = S.rng(1000 * s + 7)
    local truth, expect = S.truth(ref, 20, 2, rnd)
    for _, d in ipairs(DEPTHS) do
      for _, top in ipairs(TOPS) do
        local n = math.max(1, math.floor(d * #ref / LEN + 0.5))
        local reads = {}
        for i = 1, n do
          local st = rnd(math.max(1, #truth - LEN + 1))
          local seq, q = S.read(truth, st, LEN, top, rnd)
          local a, b = Q.mott(q)
          if a then
            local s2, q2 = seq:sub(a, b), {}
            for k = a, b do q2[#q2 + 1] = q[k] end
            seq, q = s2, q2
          end
          reads[i] = { seq = seq, qual = q }
        end
        local cons = CO.build({ length = #ref, reference = ref, circular = false,
          placements = S.place_all(ref, reads) })
        for p = 1, #ref do
          if expect[p] == "-" and cons.columns[p] then
            total = total + 1
            if cons.columns[p].base == "-" then
              exact = exact + 1
            else
              local found = false
              for k = -3, 3 do
                local c = cons.columns[p + k]
                if c and c.base == "-" then found = true end
              end
              if found then near = near + 1 else missed = missed + 1 end
            end
          end
        end
      end
    end
  end
  io.stdout:write(("\ndeleted bases covered %d: called at that base %d, called within 3 %s %d, not called %d\n")
    :format(total, exact, "bp", near, missed))
end

local t0 = vim.uv.hrtime()
print_table(("trimmed (Mott, cutoff 0.05), %d seeds, %d bp reference, %d bp reads")
  :format(SEEDS, SLICE, LEN), experiment(true))
print_table("untrimmed, the same reads", experiment(false))
deletion_placement()
io.stdout:write(("\n%.1f s\n"):format((vim.uv.hrtime() - t0) / 1e9))
