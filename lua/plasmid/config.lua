local M = {}

M.defaults = {
  -- Take over reading/writing of sequence files (BufReadCmd/BufWriteCmd).
  autocmds = true,
  patterns = {
    "*.gb", "*.gbk", "*.gbff", "*.genbank", "*.ape",
    "*.fa", "*.fasta", "*.fna", "*.ffn", "*.fas", "*.fsa",
    "*.faa", "*.pep", "*.gp", "*.gpff",   -- protein FASTA / GenPept
    "*.dna", "*.prot", "*.rna",           -- SnapGene
    "*.ab1",                              -- ABI Sanger trace (read-only)
  },
  -- Use feature colours stored in the file (SnapGene segments, ApE/Benchling
  -- /ApEinfo_*color) when they are legible; otherwise colour by feature type.
  use_file_colors = true,
  -- Open reading frames shown by `go` / :DnaOrfs
  orfs = {
    min_aa = 75,              -- SnapGene's default minimum
    starts = "atg",           -- "atg" or "alternative" (all start codons of the genetic code)
    table = nil,              -- genetic code; nil = record's /transl_table, else 11 (circular) / 1
    hide_annotated = true,    -- hide ORFs ending at the stop codon of an annotated CDS
  },
  -- Plain yanks (no register given) also go to the system clipboard:
  -- true = "+" register, "auto" = follow Neovim's 'clipboard' option, false = never.
  -- Without a clipboard provider the copy is sent to the terminal as OSC 52.
  yank_clipboard = true,
  -- Sequence editing
  -- restriction enzymes (:DnaEnzymes)
  enzymes = {
    default_set = "unique",   -- what gz / :DnaEnzymes shows: "unique" | "dual" | "all"
    min_site = 6,             -- sets skip enzymes with fewer specific (non-N) site letters
    lanes = 4,                -- label rows above each sequence line (more are summarised as +n)
    commercial_only = true,   -- with an imported REBASE set: sets skip enzymes without suppliers
  },
  -- primers (:DnaPrimerAdd, :DnaTm, :DnaPCR)
  primers = {
    polymerase = "q5",        -- Tm/Ta model (:DnaPolymerase lists them; NEB Tm Calculator rules)
    conc_nM = nil,            -- primer concentration override (default: the polymerase's)
    salt_mM = nil,            -- monovalent salt override (default: the polymerase buffer's)
    dmso = 0,                 -- % DMSO (lowers Ta by 0.6 °C per %)
    show = true,              -- draw primer_bind features as primer bases in the linear view
    lanes = 3,                -- primer rows above / below each sequence line
    binding = { anchor = 10, max_mismatches = 3, resume = 5, min_anneal = 10 },
    design = { len = { 18, 30 }, tm = { 57, 68 }, max_dtm = 3, gc = { 0.35, 0.65 }, max_run = 4, pairs = 8 },
  },
  -- NCBI access (:DnaFetch, :DnaSearch, :DnaGene, gF). Needs curl.
  ncbi = {
    api_key = nil,            -- NCBI API key (or $NCBI_API_KEY): 10 requests/s instead of 3
    email = nil,              -- sent to NCBI only if you set it (their usage policy asks for one)
    max_length = 5000000,     -- larger records need :DnaFetch!
    cache = true,             -- keep fetched records in stdpath("cache")/plasmid/ncbi
    cache_days = 30,
  },
  fetch = {
    dir = nil,                -- where fetched records are proposed to be saved (default: cwd)
    search_results = 20,      -- hits listed by :DnaSearch
    gene_flank = 0,           -- bases added on each side by :DnaGene (flank=N overrides)
    organism = nil,           -- default organism for :DnaGene, e.g. "human"
  },
  -- restriction digests (:DnaDigest, :DnaDigestPartial)
  digest = {
    -- An incomplete digestion can leave any span bounded by two cut sites, so
    -- the answer grows as the square of the site count: n sites on a circle
    -- give n² spans plus the intact circle. Above max_sites :DnaDigestPartial
    -- says how many there would be instead of listing them.
    partial = {
      max_sites = 12,         -- 12 sites on a circle = 145 fragments
      max_fragments = 500,    -- list at most this many (the rest are counted, not shown)
    },
  },
  -- simulated gels (:DnaDigest, :DnaGel)
  gel = {
    ladder = "auto",          -- "auto" | "1kb" | "100bp"
    height = 24,              -- rows from the wells to the bottom
  },
  -- cloning simulation (:DnaClone, :DnaLigate, :DnaGoldenGate, :DnaGibson)
  cloning = {
    min_homology = 20,        -- shortest terminal overlap Gibson/HiFi will join
    max_homology = 200,       -- longest overlap looked for (a longer match is reported at this length)
    enzyme = "BsaI",          -- default Type IIS enzyme for :DnaGoldenGate and for method inference
    annotate_parts = true,    -- mark each part in the product as a misc_feature
    annotate_junctions = true,-- mark each junction (overhang or overlap) in the product
    max_solutions = 50,       -- stop the search after this many assemblies (the rest are not offered)
    -- A ligation needs a 5' phosphate on at least one of a junction's two
    -- ends. Restriction digests leave both phosphorylated, so this only bites
    -- after :DnaCloneTreat dephos; false ligates regardless.
    require_phosphate = true,
    -- the bench plan (:DnaClonePlan)
    plan = {
      max_enzymes = 2,        -- largest enzyme set the diagnostic digest search will offer
      min_site = 6,           -- shortest recognition site considered (fewer bands on the gel)
      candidates = nil,       -- enzyme names to search; nil = every enzyme in the active set
      max_parts = 6,          -- above this many parts only the cheap by-product families are enumerated
      tandem = true,          -- also enumerate a part taken twice
      flank = 200,            -- colony-PCR primers this far either side of a junction
      read_offset = 150,      -- sequencing primer this far back from the junction
      slack = 8,              -- bases a plan primer may move from its nominal position
      slack_max = 60,         -- ... and how far when nothing was usable at `slack`
      min_gap = 2,            -- gel rows a distinguishing band must clear to count as resolved
      gel_lanes = 6,          -- by-product lanes drawn on the plan's gel
      max_sets = 2000,        -- cap on enzyme sets evaluated
      top_singles = 24,       -- single enzymes carried forward into the pair search
    },
  },
  -- Sanger traces (:DnaTrace, and the chromatogram key in the alignment view)
  trace = {
    bases = 30,               -- bases across the chromatogram window
    height = 12,              -- rows of trace drawn below the base calls
    quality_rows = 2,         -- rows of quality bar chart above them (0 = none)
    -- "window": the tallest sample in this window is full height, so a weak
    -- region stays legible and the four dye heights can be compared with each
    -- other. "trace": the tallest sample in the whole read is, so one window
    -- can be compared with another. s toggles it either way.
    scale = "window",
    keymaps = {
      next_base = "l", prev_base = "h",
      next_window = "}", prev_window = "{",
      first = "gg", last = "G",
      scale = "s",            -- window / whole-trace vertical scale
      wider = "+", narrower = "-",
      centre = "<CR>",        -- centre on the base under the cursor
      close = "q",
      from_alignment = "gt",  -- in the alignment view: the trace at this difference
    },
  },
  -- sequence alignment (:DnaAlign, :DnaAlignReads, :DnaCompare)
  align = {
    match = 2,                -- blastn's scores; more is better, so the rest are negative
    mismatch = -3,
    gap_open = -5,            -- charged once per gap, in addition to gap_extend
    gap_extend = -2,          -- ... per base in it
    mode = "semi",            -- "semi" (the query placed inside the record) | "global" | "local"
    min_identity = 0.9,       -- a read below this is reported as unplaced (:DnaAlignReads)
    min_coverage = 0.5,       -- ... and so is one that places less of itself than this
    width = 0,                -- residues per alignment block; 0 = fit the window
    full_limit = 20000,       -- longer alignments show only the regions around differences...
    context = 30,             -- ... with this many residues of context on each side
    annotate_type = "variation",  -- feature type :DnaAlignAnnotate writes (misc_difference, variation, ...)
    keymaps = {
      next_diff = "]d",       -- in the alignment view
      prev_diff = "[d",
      goto_base = "<CR>",     -- go to this difference in the record's buffer
      annotate = "ga",        -- write the differences onto the record (:DnaAlignAnnotate)
      close = "q",
    },
  },
  edit = {
    -- features cut by a deletion: "truncate" (just report), "flag" (also add
    -- a /note to the feature), "refuse" (cancel the edit; ! forces it)
    cut_policy = "truncate",
    -- rewrite /translation of CDS features whose bases changed (removed when
    -- the coding sequence now has an internal stop codon)
    update_translations = true,
  },
  -- Feature detection (:DnaDetect) against imported databases + your library
  detect = {
    min_identity = 0.95,
    min_coverage = 0.95,      -- of the reference, for a full-length hit
    fragments = true,         -- also propose partial matches...
    min_fragment_coverage = 0.5,
    min_fragment_length = 50,
    nested_same_type = false, -- hide hits inside a better hit of the same type
    -- :DnaDetect offers to accept everything it proposed. false never asks,
    -- and the proposals wait for ga, :DnaDetectAccept or :DnaDetectReview.
    prompt_accept = true,
  },
  featuredb_dir = nil,        -- nil = stdpath('data')/plasmid/featuredb
  -- Personal feature library (GenBank, one record per feature); nil = stdpath('data')/plasmid/library.gb
  library_path = nil,
  -- "linear" | "circular" | "auto" (auto = circular for circular records)
  default_view = "linear",
  -- Qualifiers consulted, in order, for a feature's display label.
  label_qualifiers = { "label", "gene", "product", "locus_tag", "standard_name", "allele", "note" },
  -- Feature types never drawn.
  hidden_types = { source = true },
  -- Which features win space in crowded regions. Score = type score
  -- (+ labelled bonus when the feature has a real name; + pinned bonus for
  -- features you added in this session). Ties: longer first.
  priority = {
    types = {
      CDS = 100, gene = 95, mRNA = 90, ncRNA = 85, tRNA = 85, rRNA = 85,
      rep_origin = 80, oriT = 80, promoter = 80, terminator = 75,
      RBS = 70, polyA_signal = 70, enhancer = 65, LTR = 65, regulatory = 60,
      protein_bind = 60, primer_bind = 55, sig_peptide = 55, mat_peptide = 55,
      exon = 50, misc_RNA = 50, ORF = 45, mobile_element = 45, intron = 40,
      misc_feature = 30, misc_binding = 25, repeat_region = 20, rep_element = 20,
      variation = 10, misc_difference = 5, old_sequence = 5, conflict = 5, unsure = 5,
    },
    default = 40,
    labelled_bonus = 10,
    pinned_bonus = 1000,
  },
  -- Hide a `gene` whose location is identical to a CDS/mRNA/tRNA/rRNA.
  dedupe_genes = true,
  -- Show the record's winbar (name, length, cursor bp, feature under cursor).
  winbar = true,
  -- Milliseconds to wait after a window resize before laying the record out
  -- again, so a border drag lays it out once at the size it stops at rather
  -- than at every column on the way. A resize that would not change the
  -- layout is dropped without waiting. 0 lays out on every resize event.
  resize_debounce = 80,
  linear = {
    line_width = "auto",     -- bases per line, or "auto" to fit the window (multiple of 10)
    show_complement = true,
    show_translation = true,  -- per-CDS translation, in the CDS's own frame and code
    color_bases = false,
    case = "auto",            -- "auto" (upper for GenBank, preserve for FASTA) | "upper" | "preserve"
    max_tracks = 4,           -- feature rows per line; the rest are summarised as "+N more"
    group = 10,               -- residues per group; 0 = continuous with a ruler row (codons never split by gaps)
    -- Above `threshold` residues the view lays out only the part of the record
    -- a window is showing, so a bacterial genome opens in about a second
    -- instead of minutes. `enabled = true`/`false` forces it either way.
    window = { enabled = "auto", threshold = 300000, margin = 2, cache_blocks = 512 },
  },
  circular = {
    -- Physical width/height of one braille dot. Braille cells are 2x4 dots and
    -- terminal cells are ~1:2, so dots are ~square. Raise this if circles look
    -- tall, lower it if they look wide (:DnaCalibrate helps).
    aspect = 1.0,
    max_tracks = 6,
    label_width = 22,
    show_ticks = true,
    -- additional types hidden on the map only (annotation history, not biology)
    hidden_types = { old_sequence = true, misc_difference = true, conflict = true, variation = true, unsure = true },
    -- Above `threshold` residues the map stops drawing one arc per feature --
    -- on a 120-column terminal a megabase is already several genes per
    -- braille dot -- and draws a genome atlas instead: feature density per
    -- strand, GC content and GC skew per angular bin, round coordinate ticks
    -- and a few landmarks. `enabled = true`/`false` forces it either way.
    atlas = { enabled = "auto", threshold = 500000, landmarks = 12 },
  },
  -- Whole-record overview (:DnaOverview): one row per span of the record.
  overview = {
    -- Bases per row. "auto" picks a round number (1, 2 or 5 times a power of
    -- ten) large enough for the record to fit in the window; a number forces
    -- that span, and the view scrolls if the record needs more rows.
    span = "auto",
    min_span = 10,            -- the finest span "auto" will pick
    strip = "auto",           -- columns of picture per row, or a number
    labels = true,            -- name the features in a row when there is room
    counts = true,            -- per-strand feature counts per row
    keymaps = {
      jump = "<CR>",          -- go to this region in the sequence view
      close = "q",            -- back to where the sequence view was
      click = "<LeftMouse>",  -- go to the region under the mouse
    },
  },
  -- Phred quality on a read: trimming its unreliable ends, saying which
  -- differences rest on a well-called base, and weighing a base's vote in a
  -- consensus. A read with no scores is not trimmed and nothing below
  -- changes how it behaves.
  quality = {
    method = "mott",          -- "mott" (phred's own, what abi-trim implements) | "window" | "none"
    cutoff = 0.05,            -- mott: the error probability to trim at (Q13), phred's default
    min_length = 20,          -- mott: reads this short or shorter are left alone
    window = 10,              -- window: bases per sliding window
    window_min_qual = 20,     -- window: mean phred a window has to reach
    good = 20,                -- at or above this a base is a strong claim (1 error in 100)
    assumed = 20,             -- what a base with no score votes in a consensus
  },
  -- Consensus across a run of reads (:DnaConsensus)
  consensus = {
    assumed_qual = 20,        -- a read with no scores votes this per base
    max_qual = 60,            -- cap on one base's vote, so one read cannot outvote a crowd
    min_qual = 3,             -- floor on one base's vote
    min_score = 20,           -- phred margin a call needs before it is called confident
    min_minor = 2,            -- reads a minority base needs before it counts as a disagreement...
    minor_qual = 30,          -- ... unless a single read calls it this well
    bins = 0,                 -- cells in the coverage profile; 0 = fit the window
    keymaps = {
      next_diff = "]d",       -- next position to adjudicate
      prev_diff = "[d",
      goto_base = "<CR>",     -- go to this position in the record's buffer
      close = "q",
    },
  },
  -- Mouse in a sequence buffer ('mouse' must be enabled in Neovim).
  mouse = {
    enabled = true,
    drag_select = true,          -- press and drag to select a region
    double_click_feature = true, -- double click selects the feature under the pointer
    primer_pair = true,          -- Ctrl-click two primers to select the product they make
  },
  keymaps = {
    toggle_view = "<Tab>",
    activate = "<CR>",
    info = "K",
    next_feature = "]f",
    prev_feature = "[f",
    features = "gO",
    feature_outer = "af",     -- text object: whole feature span (yaf, vaf)
    feature_inner = "if",     -- text object: feature's own residues, spliced, 5'->3' (yif, vif)
    yank_bases = "y",         -- visual: yank bases under the selection (top strand)
    yank_bases_rc = "Y",      -- visual: yank reverse complement (bottom strand 5'->3')
    yank_bases_pick = "gy",   -- visual: choose the strand and direction to yank
    yank_selection = "gy",    -- yank the current selection
    yank_selection_rc = "gY",
    clear_selection = "<Esc>",
    toggle_orfs = "go",       -- show/hide open reading frames
    add_feature = "ga",       -- add a feature over the selection (normal) or visual range
    edit_feature = "gE",      -- edit the feature under the cursor
    follow_link = "gF",       -- open a record linked from the feature (protein_id, GeneID, UniProt)
    delete_feature = "",      -- unmapped by default; :DnaFeatureDelete
    undo = "u",
    redo = "<C-r>",
    -- sequence editing (in the plasmid view)
    insert_before = "i",      -- insert residues before the cursor base (prompt)
    insert_after = "a",       -- ... after it
    delete_base = "x",        -- delete [count] bases; visual: delete the selection
    delete_visual = "d",      -- visual: delete the selection (daf/dif delete a feature)
    replace_base = "r",       -- [count]r{letter}: replace bases
    change_visual = "c",      -- visual: replace the selection (caf: a feature)
    paste_after = "p",        -- insert register contents after the cursor (visual: replace)
    paste_before = "P",
    revcomp_visual = "R",     -- visual: reverse-complement the selection in place
    -- motif search
    search_forward = "/",     -- prompt for a motif (IUPAC; "aa:" for amino acids; "MOTIF 1" = 1 mismatch)
    search_backward = "?",
    search_next = "n",
    search_prev = "N",
    select_hit = "gn",        -- select the current hit (then gy, ga, c, ...)
    add_primer = "gp",        -- visual: make a primer from the selection (forward or reverse)
    clone_add = "gA",         -- stage this record (or the selection) as a cloning part (:DnaCloneAdd)
    toggle_enzymes = "gz",    -- show/hide restriction sites (enzymes.default_set)
    pick_enzymes = "gZ",      -- choose enzymes from a list with site counts
    overview = "gm",          -- whole-record overview (a map of the record, zoomed out)
    expand_tracks = "+",      -- show every feature track
    collapse_tracks = "-",    -- back to the configured track limit
  },
  -- Foreground colours per feature type (hex). Missing types use `palette`.
  colors = {
    CDS = "#f2b134", gene = "#86c06c", mRNA = "#7fa7d9", exon = "#9ab8e0",
    promoter = "#4fbf75", terminator = "#e05d5d", rep_origin = "#e3d24a", oriT = "#e3d24a",
    primer_bind = "#4fb3d9", protein_bind = "#b07cd8", RBS = "#de8f4e", regulatory = "#5fbfa0",
    polyA_signal = "#d070a0", enhancer = "#8fd16a", LTR = "#c09060", misc_feature = "#a8a8a8",
    sig_peptide = "#e090c0", mat_peptide = "#e0b070", repeat_region = "#8c8c8c",
    mobile_element = "#c0a080", ORF = "#8fa3bf", tRNA = "#70c0c0", rRNA = "#50a0a0", ncRNA = "#80b0b0",
    misc_RNA = "#80b0b0",
  },
  palette = { "#e6a23c", "#67c23a", "#409eff", "#f56c6c", "#b37feb", "#36cfc9", "#ff9c6e", "#bae637" },
}

M.options = vim.deepcopy(M.defaults)

function M.setup(opts)
  M.options = vim.tbl_deep_extend("force", vim.deepcopy(M.defaults), opts or {})
  return M.options
end

return M
