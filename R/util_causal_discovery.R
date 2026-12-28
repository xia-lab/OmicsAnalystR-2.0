##################################################
## R scripts for OmicsAnalyst
## Description: Causal discovery via PC algorithm
## Uses bnlearn::pc.stable() for edge orientation
## Author: OmicsAnalyst Team
###################################################

# ============================================================================
# Central-dogma TIER PRIOR for PC orientation (Gap 1)
# ----------------------------------------------------------------------------
# Constraint-based causal discovery (PC) recovers only a Markov equivalence
# class, leaving many edges undirected, and its orientations are purely
# statistical. Supplying a biological variable ordering as *background
# knowledge* — forbidding edges that point from a later omics layer back to an
# earlier one — is the well-established "tiered PC" (tPC) approach (Bang &
# Didelez; bnlearn::tiers2blacklist). With a correct ordering it (a) orients
# edges PC would leave undirected, (b) improves finite-sample accuracy, and
# (c) shrinks the CI search. See util_causal_discovery.R notes / repo file
# causal_analysis_gap_validation.txt for the literature.
#
# IMPORTANT CAVEAT baked into the design: the central dogma orders *information
# flow* (DNA->RNA->protein->metabolite), but *regulatory causation* frequently
# runs "backward" — a transcription-factor PROTEIN causes its target GENE's
# mRNA; a metabolite allosterically regulates an enzyme PROTEIN. A naive full
# blacklist would forbid those real edges. We therefore expose three modes and
# default to OFF (opt-in), so the prior never silently changes results:
#   "off"  : no constraint (default; behaviour identical to before).
#   "safe" : only the low-controversy constraints — genetic layers pinned as
#            sources, clinical/phenotype pinned as sink, and miRNA upstream of
#            its mRNA targets. Protein/metabolite feedback pairs are left to the
#            data. (With the current 4 molecular layers this reduces to the
#            single miRNA->mRNA orientation; it gains power once genetic or
#            clinical layers enter the graph.)
#   "full" : strict tPC — forbid every later->earlier cross-tier arc across the
#            full central-dogma ordering. Maximal orientation, but assumes no
#            backward regulatory causation. Use when you want strict flow.
#
# Tiers (lower = earlier / more upstream). Genetic/methylation/clinical are
# future-proofed even though the app currently emits only mirna/rna_b/prot/
# met_t/met_u/mic_m; microbiome and unknown types are left UNCONSTRAINED.
#   1 genetic (SNP/CNV)  2 methylation  3 miRNA  4 mRNA/transcript
#   5 protein            6 metabolite   7 clinical/phenotype (sink)
# ============================================================================

# Map a dataset omics-type code to a central-dogma tier (NA = unconstrained).
# Order of tests matters: "mir" is checked before "rna" because "mirna"
# contains the substring "rna".
.omics.type.to.tier <- function(type) {
  if (is.null(type) || is.na(type) || !nzchar(type)) return(NA_integer_)
  t <- tolower(type)
  if (grepl("snp|cnv|genotyp|variant|gwas|dna_?seq", t)) return(1L)  # genetic
  if (grepl("methyl|cpg|epigen", t))                     return(2L)  # epigenetic
  if (grepl("mir", t))                                   return(3L)  # miRNA (regulatory RNA)
  if (grepl("rna|mrna|transcript|gene_?exp", t))         return(4L)  # transcriptome
  if (grepl("prot|phospho|pept", t))                     return(5L)  # proteome
  if (grepl("met_|metab|lipid|compound", t))             return(6L)  # metabolome
  if (grepl("clinic|pheno|^clin[0-9]*$", t))             return(7L)  # phenotype / clinical
  return(NA_integer_)                                                # microbiome, "Other", unknown
}

# Build a bnlearn-style blacklist (data.frame of forbidden from->to arcs, using
# the SAFE node names that label the pc.data columns) from a node->tier vector.
#   node.tier : named integer vector (names = pc.data safe column names)
#   mode      : "off" | "safe" | "full"
# Returns a two-column data.frame(from, to) or NULL when nothing is constrained.
.build.tier.blacklist <- function(node.tier, mode = "off") {
  if (is.null(mode) || mode == "off") return(NULL)
  nodes <- names(node.tier)
  known <- nodes[!is.na(node.tier)]
  if (length(known) < 2) return(NULL)

  if (mode == "full") {
    # Strict tPC: forbid all later->earlier cross-tier arcs. Reuse bnlearn's
    # tiers2blacklist when available (it also handles within-tier correctly),
    # else fall back to an explicit pairwise construction.
    tiers <- sort(unique(node.tier[known]))
    if (length(tiers) < 2) return(NULL)
    tier.groups <- lapply(tiers, function(tv) known[node.tier[known] == tv])
    bl <- tryCatch(
      if (requireNamespace("bnlearn", quietly = TRUE))
        as.data.frame(bnlearn::tiers2blacklist(tier.groups), stringsAsFactors = FALSE)
      else NULL,
      error = function(e) NULL)
    if (is.null(bl)) {
      # Manual: every arc from a node in a higher tier to one in a lower tier.
      from <- character(0); to <- character(0)
      for (a in known) for (b in known) {
        if (node.tier[a] > node.tier[b]) { from <- c(from, a); to <- c(to, b) }
      }
      if (length(from) == 0) return(NULL)
      bl <- data.frame(from = from, to = to, stringsAsFactors = FALSE)
    }
    colnames(bl) <- c("from", "to")
    return(unique(bl))
  }

  if (mode == "safe") {
    # Only low-controversy constraints:
    #   (i)   nothing causes a genetic (t1) or methylation (t2) node -> forbid
    #         any arc INTO tiers 1,2 from a strictly-later tier.
    #   (ii)  clinical/phenotype (t7) is a sink -> forbid any arc OUT of t7.
    #   (iii) miRNA (t3) is upstream of its mRNA (t4) targets -> forbid t4->t3.
    # Protein/metabolite feedback pairs are deliberately left unconstrained.
    from <- character(0); to <- character(0)
    add <- function(f, t) { from <<- c(from, f); to <<- c(to, t) }
    tr <- node.tier
    for (a in known) for (b in known) {
      if (a == b) next
      ta <- tr[a]; tb <- tr[b]
      # (i) into genetic/methylation from a later tier
      if (tb %in% c(1L, 2L) && ta > tb) add(a, b)
      # (ii) out of clinical sink
      else if (ta == 7L && tb != 7L) add(a, b)
      # (iii) mRNA -> miRNA forbidden (keep miRNA -> mRNA)
      else if (ta == 4L && tb == 3L) add(a, b)
    }
    if (length(from) == 0) return(NULL)
    return(unique(data.frame(from = from, to = to, stringsAsFactors = FALSE)))
  }

  return(NULL)
}

#' Apply PC-stable algorithm to orient edges in the correlation network
#'
#' Takes the same feature data matrix used for correlation computation
#' and applies the constraint-based PC-stable algorithm (order-independent)
#' to infer causal edge directions via conditional independence testing.
#'
#' @param alpha Significance level for conditional independence tests.
#'   Lower = fewer directed edges (conservative), higher = more directed edges (liberal).
#'   User-adjustable: 0.001 (strict), 0.01 (default), 0.05 (liberal).
#' @return 1 on success, 0 on failure
#'
#' KEY PARAMETER DECISIONS (hardcoded):
#'   test = "cor"  -- Fisher's z-test for partial correlations.
#'     Fastest CI test in bnlearn. Assumes approximately Gaussian data,
#'     which holds for log-normalized omics data. Alternatives: "mi-g"
#'     (mutual information, Gaussian) handles non-linear but is slower.
#'
#'   max.sx = 3  -- Maximum size of conditioning sets.
#'     Controls the depth of conditional independence search.
#'     Default in bnlearn is unlimited, which is O(p^max_degree) — impractical
#'     for >50 variables on a web server. Setting max.sx=3 means we test
#'     A⊥B | {C}, A⊥B | {C,D}, A⊥B | {C,D,E} at most.
#'     This captures most real biological regulatory structures (few regulators
#'     have >3 direct parents). Reduces runtime from hours to seconds for p~200.
#'
#'   Node limit: 200 -- Enforced in Java before calling this function.
#'     At 200 nodes with max.sx=3: ~3-5 min, ~100 MB.
#'     At 500 nodes: impractical for interactive web use.

PerformPCAlgorithm <- function(alpha = 0.01, network.nodes = NULL, tierPrior = "off") {

  # Defensive: ensure alpha is valid numeric
  if (is.null(alpha) || length(alpha) == 0 || is.na(alpha) || !is.numeric(alpha)) {
    alpha <- 0.01
    print("WARNING: Invalid alpha for PC algorithm, using default 0.01")
  }

  # Defensive: normalise the tier-prior mode
  if (is.null(tierPrior) || length(tierPrior) == 0 || is.na(tierPrior)) tierPrior <- "off"
  tierPrior <- tolower(as.character(tierPrior))
  if (!tierPrior %in% c("off", "safe", "full")) {
    print(sprintf("WARNING: unknown tierPrior '%s', using 'off'", tierPrior))
    tierPrior <- "off"
  }

  mem_start <- tryCatch(as.numeric(pryr::mem_used()), error = function(e) 0)
  print(sprintf(">>> PC ALGORITHM START: %.1f MB, alpha=%.3f", mem_start / (1024^2), alpha))

  reductionSet <- .get.rdt.set()
  sel.dats <- reductionSet$selDatsCorr

  if (is.null(sel.dats) || length(sel.dats) == 0) {
    msg.vec <<- "No datasets with selected features found for PC algorithm."
    return(0)
  }

  # Build the combined data matrix: features × samples → samples × features
  # bnlearn expects samples × features data.frame
  # Use common samples across all datasets to avoid dimension mismatches
  common.samples <- Reduce(intersect, lapply(sel.dats, colnames))
  # Diagnostic: show sample overlap per dataset
  for (nm in names(sel.dats)) {
    print(sprintf("  Dataset '%s': %d samples, %d features", nm, ncol(sel.dats[[nm]]), nrow(sel.dats[[nm]])))
  }
  print(sprintf("  Common samples across all datasets: %d", length(common.samples)))

  if (length(common.samples) < 8) {
    msg.vec <<- paste0("Only ", length(common.samples), " shared samples across datasets. ",
                       "PC algorithm requires at least 8 samples.")
    return(0)
  }

  transposed.list <- lapply(sel.dats, function(d) {
    t(d[, common.samples, drop = FALSE])
  })
  combined <- do.call(cbind, transposed.list)

  # Subset to only features present in the filtered correlation network
  if (!is.null(network.nodes)) {
    keep <- colnames(combined) %in% network.nodes
    n.total <- ncol(combined)
    combined <- combined[, keep, drop = FALSE]
    print(sprintf("PC subset: %d of %d features are in the correlation network",
                  sum(keep), n.total))
  }

  n.features <- ncol(combined)
  n.samples  <- nrow(combined)

  print(sprintf("PC input: %d features x %d samples", n.features, n.samples))

  # Guard: too many features
  if (n.features > 200) {
    msg.vec <<- paste0("PC algorithm is limited to 200 features for performance. ",
                       "Current network has ", n.features, " features. ",
                       "Please increase the correlation threshold to reduce the network size.")
    return(0)
  }

  # Guard: too few samples for reliable CI tests
  # Need at least max.sx + 3 samples for Fisher's z-test stability
  if (n.samples < 8) {
    msg.vec <<- paste0("PC algorithm requires at least 8 samples for reliable results. ",
                       "Current data has ", n.samples, " samples.")
    return(0)
  }

  # Convert to data.frame (bnlearn requirement)
  pc.data <- as.data.frame(combined)

  # Clean column names: bnlearn does not allow special chars in variable names
  # Store original names for mapping back
  orig.names <- colnames(pc.data)
  safe.names <- make.names(orig.names, unique = TRUE)
  colnames(pc.data) <- safe.names
  name.map <- setNames(orig.names, safe.names)

  # ---- Central-dogma tier prior: build a bnlearn blacklist over safe names ----
  # Derive each node's omics type reliably from the dataset objects (type codes
  # like "rna_b"/"met_t" contain underscores, so suffix-regex on the node name
  # is only a fallback), map type -> tier, then forbid backward cross-tier arcs.
  tier.blacklist <- NULL
  n.blacklist <- 0L
  if (tierPrior != "off") {
    known.codes <- c("rna_b", "prot", "mirna", "met_t", "met_u", "mic_m")
    # feat_id -> omics type, primary source = dataset $type
    feat.type.map <- character(0)
    for (dnm in names(sel.dats)) {
      ds.type <- tryCatch(readDataset(dnm)$type, error = function(e) NA_character_)
      fids <- rownames(sel.dats[[dnm]])
      if (!is.null(fids) && length(fids) > 0 && !is.na(ds.type)) {
        feat.type.map[fids] <- ds.type
      }
    }
    # Map each pc.data column (safe name -> original feat_id) to a tier
    type.pattern <- paste0("_(", paste(known.codes, collapse = "|"), ")$")
    node.tier <- vapply(safe.names, function(sn) {
      fid <- name.map[[sn]]
      tp <- if (!is.null(fid) && !is.na(feat.type.map[fid])) feat.type.map[[fid]] else NA_character_
      if (is.na(tp) && !is.null(fid)) {                 # fallback: suffix regex on known codes
        m <- regmatches(fid, regexpr(type.pattern, fid))
        if (length(m) == 1 && nzchar(m)) tp <- sub("^_", "", m)
      }
      .omics.type.to.tier(tp)
    }, integer(1))
    names(node.tier) <- safe.names

    tier.blacklist <- .build.tier.blacklist(node.tier, mode = tierPrior)
    n.blacklist <- if (is.null(tier.blacklist)) 0L else nrow(tier.blacklist)
    tier.tab <- table(factor(node.tier, levels = 1:7), useNA = "no")
    print(sprintf("Tier prior '%s': %d nodes tiered (tiers present: %s), %d forbidden arcs",
                  tierPrior, sum(!is.na(node.tier)),
                  paste(names(tier.tab)[tier.tab > 0], collapse = ","), n.blacklist))
    if (n.blacklist == 0) {
      print("  Tier prior active but produced no constraints (need >=2 constrained tiers); proceeding unconstrained.")
      tier.blacklist <- NULL
    }
  }

  # ---- HARDCODED PARAMETER: max.sx = 3 ----
  # Maximum conditioning set size. Limits search depth for conditional independence.
  # At max.sx=3, we test independence conditioning on up to 3 variables.
  # This captures most biological regulatory motifs (TF→gene, enzyme→metabolite
  # rarely have >3 direct causal parents). Higher values increase accuracy slightly
  # but runtime grows exponentially. For 200 features: max.sx=3 takes ~3 min,
  # max.sx=5 would take ~30+ min.
  max.sx <- 3

  # Ensure max.sx does not exceed reasonable fraction of samples
  # Fisher's z-test needs n > max.sx + 3 for stability
  max.sx <- min(max.sx, max(1, floor(n.samples / 4) - 1))

  # ---- HARDCODED PARAMETER: test = "cor" ----
  # Fisher's z-test for partial correlations (Gaussian CI test).
  # Fastest option in bnlearn. Assumes data is approximately normal
  # (reasonable for log-normalized omics data). Alternative "mi-g"
  # (mutual information, Gaussian) handles non-linear relationships
  # but is 5-10x slower with minimal accuracy gain on typical omics data.
  ci.test <- "cor"

  # Run PC-stable algorithm (order-independent variant)
  tryCatch({
    if (!CheckRPackages("bnlearn", "The PC algorithm")) {
      return(0)
    }
    print(sprintf("Running pc.stable: %d features, %d samples, alpha=%.4f, max.sx=%d, test=%s, tierPrior=%s (%d forbidden arcs)",
                  n.features, n.samples, alpha, max.sx, ci.test, tierPrior, n.blacklist))

    # Run with the tier blacklist when present; if bnlearn errors on the
    # blacklist (e.g. an older version's v-structure handling), degrade
    # gracefully to unconstrained PC rather than failing causal discovery.
    dag <- NULL
    if (!is.null(tier.blacklist) && nrow(tier.blacklist) > 0) {
      dag <- tryCatch(
        bnlearn::pc.stable(pc.data, test = ci.test, alpha = alpha,
                           max.sx = max.sx, blacklist = tier.blacklist,
                           undirected = FALSE),
        error = function(e) {
          print(sprintf("  pc.stable with tier prior failed (%s); retrying WITHOUT prior.", e$message))
          n.blacklist <<- 0L
          NULL
        })
    }
    if (is.null(dag)) {
      dag <- bnlearn::pc.stable(pc.data, test = ci.test, alpha = alpha,
                                max.sx = max.sx, undirected = FALSE)
    }

    print(sprintf("PC DAG: %d arcs (narcs=%d)", length(dag$arcs)/2, bnlearn::narcs(dag)))

    # Extract adjacency matrix: amat[i,j] = 1 means i → j
    adj <- bnlearn::amat(dag)

    # Build directed edge list
    # For each pair (i,j):
    #   adj[i,j]=1 & adj[j,i]=0 → directed: i → j
    #   adj[i,j]=1 & adj[j,i]=1 → undirected: i — j
    #   adj[i,j]=0 & adj[j,i]=0 → no edge
    directed.edges <- list()
    n.directed <- 0
    n.undirected <- 0

    for (i in 1:(ncol(adj) - 1)) {
      for (j in (i + 1):ncol(adj)) {
        if (adj[i, j] == 1 || adj[j, i] == 1) {
          from.safe <- rownames(adj)[i]
          to.safe   <- colnames(adj)[j]
          from.orig <- name.map[from.safe]
          to.orig   <- name.map[to.safe]

          if (adj[i, j] == 1 && adj[j, i] == 0) {
            # Directed: i → j
            directed.edges[[length(directed.edges) + 1]] <- list(
              from = from.orig, to = to.orig, directed = TRUE
            )
            n.directed <- n.directed + 1
          } else if (adj[i, j] == 0 && adj[j, i] == 1) {
            # Directed: j → i
            directed.edges[[length(directed.edges) + 1]] <- list(
              from = to.orig, to = from.orig, directed = TRUE
            )
            n.directed <- n.directed + 1
          } else {
            # Undirected: i — j
            directed.edges[[length(directed.edges) + 1]] <- list(
              from = from.orig, to = to.orig, directed = FALSE
            )
            n.undirected <- n.undirected + 1
          }
        }
      }
    }

    print(sprintf("PC result: %d directed edges, %d undirected edges out of %d total PC edges",
                  n.directed, n.undirected, n.directed + n.undirected))

    # Diagnostic: check cross-omics edges
    # Feat_ids have format "RAWID_TYPE", extract the type suffix to see if edges cross omics
    n.cross.dir <- 0; n.cross.undir <- 0
    for (e in directed.edges) {
      # Extract type suffix from feat_id (everything after the raw_id)
      from.type <- sub("^[^_]+_", "", e$from)  # e.g. "rna_b" from "4790_rna_b"
      to.type <- sub("^[^_]+_", "", e$to)
      if (from.type != to.type) {
        if (e$directed) { n.cross.dir <- n.cross.dir + 1 } else { n.cross.undir <- n.cross.undir + 1 }
      }
    }
    print(sprintf("PC cross-omics edges: %d directed, %d undirected (out of %d total)",
                  n.cross.dir, n.cross.undir, n.directed + n.undirected))

    # Save PC results for later use
    pc.result <- list(
      directed.edges = directed.edges,
      adj            = adj,
      name.map       = name.map,
      n.directed     = n.directed,
      n.undirected   = n.undirected,
      alpha          = alpha,
      max.sx         = max.sx,
      ci.test        = ci.test,
      n.features     = n.features,
      n.samples      = n.samples,
      tier.prior     = tierPrior,
      n.blacklist    = n.blacklist
    )

    qs::qsave(pc.result, "pc.result.qs")

    # Store in reductionSet for downstream use
    reductionSet$pc.result <- pc.result
    .set.rdt.set(reductionSet)

    mem_end <- tryCatch(as.numeric(pryr::mem_used()), error = function(e) 0)
    print(sprintf(">>> PC ALGORITHM END: %.1f MB (delta: %.1f MB)",
                  mem_end / (1024^2), (mem_end - mem_start) / (1024^2)))

    return(1)

  }, error = function(e) {
    msg.vec <<- paste0("PC algorithm failed: ", e$message)
    print(paste0("PC ERROR: ", e$message))
    return(0)
  })
}


#' Apply PC edge directions to an existing igraph correlation network
#'
#' After PerformPCAlgorithm() has run, this function maps the PC-inferred
#' edge directions onto the correlation igraph object.
#'
#' @param g An igraph graph (undirected correlation network)
#' @return The same igraph with added edge attributes: $pc_directed and $pc_from, $pc_to
ApplyPCDirections <- function(g) {

  reductionSet <- .get.rdt.set()
  pc.result <- reductionSet$pc.result

  if (is.null(pc.result)) {
    # No PC result available — mark all edges as undirected
    E(g)$pc_directed <- FALSE
    E(g)$pc_from <- ""
    E(g)$pc_to <- ""
    return(g)
  }

  # Build a lookup: "from|to" → direction info
  pc.lookup <- list()
  for (edge.info in pc.result$directed.edges) {
    key1 <- paste0(edge.info$from, "|", edge.info$to)
    key2 <- paste0(edge.info$to, "|", edge.info$from)
    pc.lookup[[key1]] <- edge.info
    pc.lookup[[key2]] <- list(
      from      = edge.info$from,
      to        = edge.info$to,
      directed  = edge.info$directed
    )
  }

  # Debug: show sample names from PC vs correlation network
  pc.keys <- names(pc.lookup)
  print(sprintf("PC lookup has %d keys (both directions). Sample PC edge names:", length(pc.keys)))
  print(head(pc.keys, 6))

  # Map PC directions to igraph edges
  edge.list <- as_edgelist(g)

  print(sprintf("Correlation network has %d edges. Sample edge names:", nrow(edge.list)))
  print(head(paste0(edge.list[,1], "|", edge.list[,2]), 6))

  pc_directed <- logical(nrow(edge.list))
  pc_from     <- character(nrow(edge.list))
  pc_to       <- character(nrow(edge.list))

  n.any.match <- 0
  for (idx in 1:nrow(edge.list)) {
    key <- paste0(edge.list[idx, 1], "|", edge.list[idx, 2])
    if (!is.null(pc.lookup[[key]])) {
      info <- pc.lookup[[key]]
      n.any.match <- n.any.match + 1
      pc_directed[idx] <- info$directed
      if (info$directed) {
        pc_from[idx] <- info$from
        pc_to[idx]   <- info$to
      }
    }
    # Edges not in PC result remain pc_directed = FALSE (no PC evidence)
  }

  E(g)$pc_directed <- pc_directed
  E(g)$pc_from     <- pc_from
  E(g)$pc_to       <- pc_to

  n.directed <- sum(pc_directed)
  print(sprintf("PC matching: %d correlation edges found in PC lookup, %d of those are directed",
                n.any.match, n.directed))

  return(g)
}


#' Query knowledge databases for edges between given feature IDs
#'
#' Shared helper used by both RunCausalOnNetwork() and RunCausalDiscoveryFromScatter().
#' Queries PPI (STRING/InnateDB/IntAct), TF (TRRUST/ENCODE), miRNA (miRTarBase/TarBase),
#' and metabolite (KEGG/Recon3D) databases.
#'
#' @param entrez.ids Character vector of Entrez gene IDs (numeric strings)
#' @param met.ids Character vector of KEGG compound IDs (e.g., "C00031")
#' @param mir.ids Character vector of miRNA IDs (e.g., "hsa-mir-21")
#' @param org Organism code (e.g., "hsa", "mmu")
#' @param knowledgeDBs Which databases to query: "auto", "all", "none", or specific ("ppi","tf","mir","met")
#' @return data.frame with columns: id1, id2, db, key (normalized edge key for overlap matching)
QueryKnowledgeDatabases <- function(entrez.ids, met.ids, mir.ids, org = "hsa", knowledgeDBs = "auto") {

  has.gene <- length(entrez.ids) > 0
  has.mir <- length(mir.ids) > 0
  has.met <- length(met.ids) > 0

  if (knowledgeDBs == "auto") {
    dbs.to.query <- c()
    if (has.gene) dbs.to.query <- c(dbs.to.query, "ppi", "tf")
    if (has.mir) dbs.to.query <- c(dbs.to.query, "mir")
    if (has.met) dbs.to.query <- c(dbs.to.query, "met")
    if (length(dbs.to.query) == 0 && has.gene) dbs.to.query <- c("ppi")
  } else if (knowledgeDBs == "all") {
    dbs.to.query <- c("ppi", "tf", "mir", "met")
  } else if (knowledgeDBs == "none") {
    dbs.to.query <- c()
  } else {
    dbs.to.query <- c(knowledgeDBs)
  }

  print(sprintf("QueryKnowledgeDatabases: querying %s", paste(dbs.to.query, collapse = ", ")))

  kb.edges <- data.frame(id1 = character(0), id2 = character(0),
                         db = character(0), stringsAsFactors = FALSE)
  srcs <- .kgdb.sources(org)$source;   # the knowledge graph (kg_<org>.sqlite, util_kg.R)
  for (db in dbs.to.query) {
    tryCatch({
      if (db == "ppi" && length(entrez.ids) >= 2) {   # STRING (score >= 400), InnateDB, IntAct
        for (sub.db in intersect(c("string", "innate", "intact"), srcs)) {
          r <- .kgdb.edges(org, sub.db, entrez.ids, "both", where = if (sub.db == "string") "e.score >= 400")
          if (nrow(r) > 0) kb.edges <- rbind(kb.edges, data.frame(id1 = r$sid, id2 = r$did, db = sub.db, stringsAsFactors = FALSE))
          print(sprintf("  PPI/%s: %d edges", sub.db, nrow(r)))
        }
      } else if (db == "tf" && length(entrez.ids) >= 2) {   # TRRUST, ENCODE
        for (sub.db in intersect(c("trrust", "encode"), srcs)) {
          r <- .kgdb.edges(org, sub.db, entrez.ids, "both")
          if (nrow(r) > 0) kb.edges <- rbind(kb.edges, data.frame(id1 = r$sid, id2 = r$did, db = sub.db, stringsAsFactors = FALSE))
          print(sprintf("  TF/%s: %d edges", sub.db, nrow(r)))
        }
      } else if (db == "mir" && (length(mir.ids) < 1 || length(entrez.ids) < 1)) {
        print(sprintf("  miRNA KB SKIPPED: %d mir IDs, %d entrez IDs", length(mir.ids), length(entrez.ids)))
      } else if (db == "mir" && "mir2gene" %in% srcs) {   # miRTarBase, TarBase (mir2gene's flag bits 1, 2)
        for (src in c("miRTarBase", "tarbase")) {
          r <- .kgdb.edges(org, "mir2gene", mir.ids, "src", "name", sprintf("(e.flag & %d) > 0", if (src == "tarbase") 2 else 1))
          r <- r[r$did %in% entrez.ids, , drop = FALSE]
          if (nrow(r) > 0) kb.edges <- rbind(kb.edges, data.frame(id1 = r$sname, id2 = r$did, db = src, stringsAsFactors = FALSE))
          print(sprintf("  miRNA/%s: %d edges", src, nrow(r)))
        }
      } else if (db == "met" && (length(met.ids) < 1 || length(entrez.ids) < 1)) {
        print(sprintf("  Met KB SKIPPED: %d KEGG met IDs, %d entrez IDs", length(met.ids), length(entrez.ids)))
      } else if (db == "met") {   # KEGG, Recon3D (human), the microbial KEGG (keggp)
        met.tables <- c(paste0(org, "_kegg"), if (org == "hsa") "hsa_recon3", if (org == "microbiome") "keggp")
        for (table.nm in met.tables) {
          t <- .kgdb.table(table.nm)
          if (!t$source %in% .kgdb.sources(t$org)$source) next
          r <- .kgdb.edges(t$org, t$source, met.ids, "dst")
          r <- r[r$sid %in% entrez.ids, , drop = FALSE]
          if (nrow(r) > 0) kb.edges <- rbind(kb.edges, data.frame(id1 = r$did, id2 = r$sid, db = table.nm, stringsAsFactors = FALSE))
          print(sprintf("  Met/%s: %d edges", table.nm, nrow(r)))
        }
      }
    }, error = function(e) {
      print(sprintf("KB query failed for %s: %s", db, e$message))
    })
  }

  # Deduplicate and normalize keys
  if (nrow(kb.edges) > 0) {
    kb.edges <- unique(kb.edges)
    kb.edges$key <- paste(pmin(kb.edges$id1, kb.edges$id2), pmax(kb.edges$id1, kb.edges$id2), sep = "|")   # = sort(): same collation
    kb.edges <- kb.edges[!duplicated(kb.edges$key), ]
  }

  print(sprintf("QueryKnowledgeDatabases: %d unique KB edges", nrow(kb.edges)))
  return(kb.edges)
}

# Hidden connections' lookups (RunCausalOnNetwork, RunCausalDiscoveryFromScatter), on the knowledge graph: each miRNA's
# (miRTarBase, TarBase) or metabolite's (KEGG; Recon3D for human, the microbial KEGG for microbiome) genes, as
# data.frame(feat_id, entrez); at most 50,000 rows a source
.kb.feature.genes <- function(feat.ids, db.type, org) {
  pairs <- data.frame(feat_id = character(0), entrez = character(0), stringsAsFactors = FALSE)
  if (length(feat.ids) == 0) return(pairs)
  if (db.type == "mir" && "mir2gene" %in% .kgdb.sources(org)$source) {
    for (b in c(1, 2)) {   # miRTarBase, TarBase
      r <- utils::head(.kgdb.edges(org, "mir2gene", feat.ids, "src", "name", sprintf("(e.flag & %d) > 0", b)), 50000)
      print(sprintf("  Hidden/mir/%s: %d pairs", c("miRTarBase", "tarbase")[b], nrow(r)))
      pairs <- rbind(pairs, data.frame(feat_id = r$sname, entrez = r$did, stringsAsFactors = FALSE))
    }
  } else if (db.type == "met") {
    for (table.nm in c(paste0(org, "_kegg"), if (org == "hsa") "hsa_recon3", if (org == "microbiome") "keggp")) {
      t <- .kgdb.table(table.nm)
      if (!t$source %in% .kgdb.sources(t$org)$source) next
      r <- utils::head(.kgdb.edges(t$org, t$source, feat.ids, "dst"), 50000)
      print(sprintf("  Hidden/met/%s: %d pairs", table.nm, nrow(r)))
      pairs <- rbind(pairs, data.frame(feat_id = r$did, entrez = r$sid, stringsAsFactors = FALSE))
    }
  }
  unique(pairs)
}

# ... and the observed genes' protein partners (STRING score >= 400, InnateDB, IntAct) and TF links (TRRUST, ENCODE)
# outside them: data.frame(feat_id = the observed gene, entrez = its partner)
.kb.gene.neighbors <- function(observed.entrez.ids, org) {
  pairs <- data.frame(feat_id = character(0), entrez = character(0), stringsAsFactors = FALSE)
  if (length(observed.entrez.ids) < 1) return(pairs)
  srcs <- .kgdb.sources(org)$source
  for (sub.db in intersect(c("string", "innate", "intact", "trrust", "encode"), srcs)) {
    r <- utils::head(.kgdb.edges(org, sub.db, observed.entrez.ids, "either", where = if (sub.db == "string") "e.score >= 400"), 50000)
    a <- r$sid %in% observed.entrez.ids; b <- r$did %in% observed.entrez.ids; k <- xor(a, b)
    pairs <- rbind(pairs, data.frame(feat_id = ifelse(a, r$sid, r$did)[k], entrez = ifelse(a, r$did, r$sid)[k], stringsAsFactors = FALSE))
  }
  unique(pairs)
}


#' Run PC algorithm on the current correlation network (called from Network Viewer via AJAX)
#'
#' Gets the existing correlation graph from ppi.comps, runs PerformPCAlgorithm
#' on its nodes, applies directions, updates the graph, and regenerates the JSON.
#'
#' @param alpha Significance level for conditional independence tests
#' @param jsonNm Output JSON filename
#' @return Pipe-delimited string: "nDirected||nUndirected||nPCTotal||nCorrEdges||nMatchedDirected"
RunPCOnNetwork <- function(alpha = 0.01, jsonNm = "pc_network.json", tierPrior = "off") {

  load_igraph()

  # Use the original correlation graph backup if available (in case a previous causal run added edges)
  backup.nm <- paste0(current.net.nm, "__corr_backup")
  if (!is.null(ppi.comps[[backup.nm]])) {
    g <- ppi.comps[[backup.nm]]
  } else {
    g <- ppi.comps[[current.net.nm]]
  }
  if (is.null(g)) {
    return("NA")
  }

  n.corr.edges <- length(E(g))
  network.nodes <- V(g)$name
  print(sprintf("RunPCOnNetwork: %d nodes, %d edges, alpha=%.3f",
                length(network.nodes), n.corr.edges, alpha))

  # Run PC algorithm on network nodes
  pc.res <- PerformPCAlgorithm(alpha = alpha, network.nodes = network.nodes, tierPrior = tierPrior)

  if (pc.res != 1) {
    print("PC algorithm did not complete")
    return("NA")
  }

  # Apply directions to the graph
  g <- ApplyPCDirections(g)

  # Update the global graph
  ppi.comps[[current.net.nm]] <<- g

  # Force reload util_graph.R so that PC/confidence attributes are included in JSON
  if (file.exists("../../rscripts/OmicsAnalystR/R/util_graph.R")) source("../../rscripts/OmicsAnalystR/R/util_graph.R")  # web server only

  # Regenerate JSON with PC directions
  if (!exists("GenerateNetworkJson")) {
    source("../../rscripts/OmicsAnalystR/R/correlation_utils.R")
  }
  json.res <- GenerateNetworkJson(jsonNm)

  if (json.res != 1) {
    return("NA")
  }

  # Build results string
  reductionSet <- .get.rdt.set()
  pc.result <- reductionSet$pc.result
  n.directed.matched <- sum(E(g)$pc_directed, na.rm = TRUE)

  result.str <- paste(pc.result$n.directed, pc.result$n.undirected,
                      pc.result$n.directed + pc.result$n.undirected,
                      n.corr.edges, n.directed.matched, sep = "||")

  print(sprintf("RunPCOnNetwork result: %s", result.str))
  return(result.str)
}


#' Run causal analysis (PC + Knowledge DB) on the existing correlation network
#'
#' Combines PC algorithm edge direction with knowledge database validation
#' on the existing correlation network. Results are overlaid in-place.
#'
#' @param alpha Significance level for PC algorithm (0.001, 0.01, 0.05)
#' @param knowledgeDBs KB sources: "auto", "all", "none", or specific ("ppi","tf","mir","met")
#' @param runPC Whether to run PC algorithm (TRUE/FALSE)
#' @param addKBOnly Whether to add KB-only edges not in correlation network (TRUE/FALSE)
#' @param jsonNm Output JSON filename
#' @return Pipe-delimited result string with 12 fields
RunCausalOnNetwork <- function(alpha = 0.01, knowledgeDBs = "auto", runPC = TRUE,
                                addKBOnly = FALSE, inferIndirect = FALSE,
                                jsonNm = "omicsanalyst_net_0.json", tierPrior = "off") {

  load_igraph()

  # Get the ORIGINAL correlation graph (not one modified by a previous causal run).
  # Save a backup on first call so we always start from the clean correlation network.
  backup.nm <- paste0(current.net.nm, "__corr_backup")
  if (is.null(ppi.comps[[backup.nm]])) {
    # First causal run: save the original correlation graph
    ppi.comps[[backup.nm]] <<- ppi.comps[[current.net.nm]]
  }
  g <- ppi.comps[[backup.nm]]  # Always start from the original
  if (is.null(g)) {
    return("NA")
  }

  n.corr.edges <- length(E(g))
  network.nodes <- V(g)$name
  print(sprintf("RunCausalOnNetwork: %d nodes, %d corr edges (from backup), alpha=%.3f, KB=%s, runPC=%s, addKBOnly=%s, inferIndirect=%s",
                length(network.nodes), n.corr.edges, alpha, knowledgeDBs, runPC, addKBOnly, inferIndirect))

  # ---- Step 1: PC Algorithm (optional) ----
  n.directed <- 0
  n.undirected <- 0
  n.directed.matched <- 0

  if (runPC) {
    pc.res <- PerformPCAlgorithm(alpha = alpha, network.nodes = network.nodes, tierPrior = tierPrior)
    if (pc.res != 1) {
      print("PC algorithm did not complete")
      # Continue without PC — still do KB if requested
    } else {
      g <- ApplyPCDirections(g)
      reductionSet <- .get.rdt.set()
      pc.result <- reductionSet$pc.result
      n.directed <- pc.result$n.directed
      n.undirected <- pc.result$n.undirected
      n.directed.matched <- sum(E(g)$pc_directed, na.rm = TRUE)
    }
  } else {
    # No PC: mark all edges as undirected
    E(g)$pc_directed <- FALSE
    E(g)$pc_from <- ""
    E(g)$pc_to <- ""
  }

  # ---- Step 2: Build node-to-raw-ID mapping ----
  # Network nodes are in format "{raw_id}_{type}" e.g. "7157_rna_b", "C00025_met_t", "hsa-miR-223_mirna"
  # We need raw IDs (entrez numbers, KEGG IDs, miRNA IDs) for KB queries
  sel.nms <- names(mdata.all)[mdata.all == 1]
  dataSetList <- lapply(sel.nms, readDataset)

  # Build reverse mapping: node_name → raw_id
  node.to.raw <- setNames(rep(NA_character_, length(network.nodes)), network.nodes)
  node.to.type <- setNames(rep(NA_character_, length(network.nodes)), network.nodes)

  # Primary method: construct expected node names from enrich_ids + type
  # Correlation network nodes are built as: paste0(enrich_ids_value, "_", type)
  for (ds in dataSetList) {
    enrich <- ds$enrich_ids  # named vector: names=display_name, values=raw_id
    ds.type <- ds$type       # e.g., "rna_b", "prot", "met_t"
    for (j in seq_along(enrich)) {
      raw.id <- unname(enrich[j])
      # Node name in correlation network = raw_id + "_" + type
      node.nm <- paste0(raw.id, "_", ds.type)
      if (node.nm %in% network.nodes && is.na(node.to.raw[node.nm])) {
        node.to.raw[node.nm] <- raw.id
        node.to.type[node.nm] <- ds.type
      }
    }
  }

  # Fallback: strip type suffix from node name using V(g)$type
  if (!is.null(V(g)$type)) {
    unmapped <- which(is.na(node.to.raw))
    for (idx in unmapped) {
      nm <- network.nodes[idx]
      tp <- V(g)$type[idx]
      if (!is.na(tp) && nchar(tp) > 0) {
        # Node name format is "{raw_id}_{type}", strip "_{type}" suffix
        actual.raw <- sub(paste0("_", tp, "$"), "", nm)
        node.to.raw[nm] <- actual.raw
        node.to.type[nm] <- tp
      }
    }
  }

  # Second fallback: try to detect type from known suffixes in node name
  known.types <- unique(unlist(lapply(dataSetList, function(ds) ds$type)))
  still.na <- which(is.na(node.to.raw))
  if (length(still.na) > 0 && length(known.types) > 0) {
    type.pattern <- paste0("_(", paste(known.types, collapse = "|"), ")$")
    for (idx in still.na) {
      nm <- network.nodes[idx]
      if (grepl(type.pattern, nm)) {
        actual.raw <- sub(type.pattern, "", nm)
        matched.type <- sub(paste0("^.*_(", paste(known.types, collapse = "|"), ")$"), "\\1", nm)
        node.to.raw[nm] <- actual.raw
        node.to.type[nm] <- matched.type
      }
    }
  }

  # Final fallback: use the node name as-is
  still.na <- is.na(node.to.raw)
  node.to.raw[still.na] <- network.nodes[still.na]

  raw.ids <- unname(node.to.raw)
  print(sprintf("Node mapping: %d nodes, %d mapped to raw IDs", length(network.nodes), sum(!still.na)))
  print(sprintf("  Sample mappings: %s", paste(head(paste0(network.nodes, " -> ", raw.ids), 5), collapse = ", ")))

  # Detect ID types for KB queries
  entrez.ids <- unique(raw.ids[grepl("^[0-9]+$", raw.ids)])
  met.ids <- unique(raw.ids[grepl("^C[0-9]+$", raw.ids)])
  mir.ids <- unique(raw.ids[grepl("^(hsa|mmu|rno)-", raw.ids, ignore.case = TRUE)])
  print(sprintf("ID detection: %d entrez, %d KEGG met, %d miRNA", length(entrez.ids), length(met.ids), length(mir.ids)))

  # ---- Step 3: Knowledge Database queries ----
  n.kb.edges <- 0
  n.high <- 0
  n.med.pc <- 0
  n.med.kb <- 0
  n.low.pc <- 0
  n.kb.only <- 0
  n.inferred <- 0
  dbs.queried <- "none"
  org <- if (exists("data.org") && !is.null(data.org)) data.org else "hsa"

  if (knowledgeDBs != "none") {
    kb.edges <- QueryKnowledgeDatabases(entrez.ids, met.ids, mir.ids, org, knowledgeDBs)
    n.kb.edges <- nrow(kb.edges)
    dbs.queried <- if (n.kb.edges > 0) paste(unique(kb.edges$db), collapse = ",") else "none"

    if (n.kb.edges > 0) {
      # Build raw-ID key lookup for correlation network edges
      edge.list <- as_edgelist(g)
      corr.raw.keys <- character(nrow(edge.list))
      for (idx in seq_len(nrow(edge.list))) {
        r1 <- node.to.raw[edge.list[idx, 1]]
        r2 <- node.to.raw[edge.list[idx, 2]]
        if (is.na(r1)) r1 <- edge.list[idx, 1]
        if (is.na(r2)) r2 <- edge.list[idx, 2]
        corr.raw.keys[idx] <- paste(sort(c(r1, r2)), collapse = "|")
      }

      # Match KB edges against correlation edges
      kb.matched <- corr.raw.keys %in% kb.edges$key

      # Assign confidence levels
      confidence <- character(nrow(edge.list))
      evidence_kb <- logical(nrow(edge.list))
      kb_type <- character(nrow(edge.list))

      pc_dir <- if (!is.null(E(g)$pc_directed)) E(g)$pc_directed else rep(FALSE, nrow(edge.list))

      for (idx in seq_len(nrow(edge.list))) {
        has.kb <- kb.matched[idx]
        is.directed <- pc_dir[idx]
        evidence_kb[idx] <- has.kb

        if (has.kb) {
          kb.match.idx <- which(kb.edges$key == corr.raw.keys[idx])
          kb_type[idx] <- if (length(kb.match.idx) > 0) kb.edges$db[kb.match.idx[1]] else ""
        }

        if (is.directed && has.kb) {
          confidence[idx] <- "high"
          n.high <- n.high + 1
        } else if (is.directed) {
          confidence[idx] <- "medium-pc"
          n.med.pc <- n.med.pc + 1
        } else if (has.kb) {
          confidence[idx] <- "medium-kb"
          n.med.kb <- n.med.kb + 1
        } else {
          confidence[idx] <- "low-pc"
          n.low.pc <- n.low.pc + 1
        }
      }

      E(g)$confidence <- confidence
      E(g)$evidence_kb <- evidence_kb
      E(g)$kb_type <- kb_type

      # ---- Step 4: Add KB-only edges (optional) ----
      if (addKBOnly) {
        # Find KB edges not matching any correlation edge
        all.corr.keys <- unique(corr.raw.keys)
        kb.only.rows <- which(!(kb.edges$key %in% all.corr.keys))

        if (length(kb.only.rows) > 0) {
          # Build reverse mapping: raw_id → node_name
          raw.to.node <- setNames(network.nodes, node.to.raw)

          for (ki in kb.only.rows) {
            r1 <- kb.edges$id1[ki]
            r2 <- kb.edges$id2[ki]
            # Only add if both endpoints exist as nodes in the network
            n1 <- raw.to.node[r1]
            n2 <- raw.to.node[r2]
            if (!is.na(n1) && !is.na(n2) && n1 != n2) {
              # Check edge doesn't already exist
              if (!are_adjacent(g, n1, n2)) {
                g <- add_edges(g, c(n1, n2))
                eidx <- length(E(g))
                E(g)$pc_directed[eidx] <- FALSE
                E(g)$pc_from[eidx] <- ""
                E(g)$pc_to[eidx] <- ""
                E(g)$confidence[eidx] <- "kb-only"
                E(g)$evidence_kb[eidx] <- TRUE
                E(g)$kb_type[eidx] <- kb.edges$db[ki]
                if (!is.null(E(g)$correlation)) E(g)$correlation[eidx] <- NA
                if (!is.null(E(g)$weight)) E(g)$weight[eidx] <- 0.5
                n.kb.only <- n.kb.only + 1
              }
            }
          }
          print(sprintf("Added %d KB-only edges to network", n.kb.only))
        }
      }
    }
  } else {
    # No KB: assign default confidence based on PC only
    if (runPC) {
      pc_dir <- if (!is.null(E(g)$pc_directed)) E(g)$pc_directed else rep(FALSE, length(E(g)))
      confidence <- ifelse(pc_dir, "medium-pc", "low-pc")
      E(g)$confidence <- confidence
      E(g)$evidence_kb <- rep(FALSE, length(E(g)))
      E(g)$kb_type <- rep("", length(E(g)))
      n.med.pc <- sum(pc_dir)
      n.low.pc <- sum(!pc_dir)
    }
  }

  # ---- Step 4b: Hidden connections — infer indirect edges through intermediate genes ----
  if (inferIndirect && knowledgeDBs != "none") {
    print(">>> Hidden connections inference: ENABLED")

    # Ensure sqlite path is available
    if (!exists("sqlite.path") || is.null(sqlite.path)) {
      .init.sqlite.path()
    }

    # Helper: find bridge edges between two feature-gene pair sets
    find.bridge.edges.hc <- function(left.pairs, right.pairs, label) {
      edges <- data.frame(id1 = character(0), id2 = character(0), db = character(0),
                          stringsAsFactors = FALSE)
      if (nrow(left.pairs) == 0 || nrow(right.pairs) == 0) return(edges)
      shared <- intersect(unique(left.pairs$entrez), unique(right.pairs$entrez))
      if (length(shared) == 0) return(edges)
      left.f <- left.pairs[left.pairs$entrez %in% shared, ]
      right.f <- right.pairs[right.pairs$entrez %in% shared, ]
      bridge.df <- merge(left.f, right.f, by = "entrez", suffixes = c("_L", "_R"))
      if (label %in% c("mir-gene-mir", "met-gene-met")) {
        bridge.df <- bridge.df[bridge.df$feat_id_L != bridge.df$feat_id_R, ]
        swap <- bridge.df$feat_id_L > bridge.df$feat_id_R
        if (any(swap)) {
          tmp <- bridge.df$feat_id_L[swap]
          bridge.df$feat_id_L[swap] <- bridge.df$feat_id_R[swap]
          bridge.df$feat_id_R[swap] <- tmp
        }
      }
      if (nrow(bridge.df) == 0) return(edges)
      # Deduplicate feature pairs
      bridge.df$pair_key <- paste(bridge.df$feat_id_L, bridge.df$feat_id_R, sep = "|")
      bridge.df <- bridge.df[!duplicated(bridge.df$pair_key), ]
      for (i in seq_len(nrow(bridge.df))) {
        edges <- rbind(edges, data.frame(id1 = bridge.df$feat_id_L[i],
          id2 = bridge.df$feat_id_R[i], db = paste0("hidden:", label), stringsAsFactors = FALSE))
      }
      print(sprintf("  %s: %d inferred edges", label, nrow(edges)))
      return(edges)
    }

    # Build gene-neighbor lookups
    has.mir <- length(mir.ids) > 0
    has.met <- length(met.ids) > 0
    has.gene <- length(entrez.ids) > 0
    mir.gene.pairs <- .kb.feature.genes(mir.ids, "mir", org)
    met.gene.pairs <- .kb.feature.genes(met.ids, "met", org)
    gene.ppi.tf.pairs <- .kb.gene.neighbors(entrez.ids, org)
    print(sprintf("  HC lookups: miRNA->gene=%d, met->gene=%d, gene->PPI/TF=%d",
                  nrow(mir.gene.pairs), nrow(met.gene.pairs), nrow(gene.ppi.tf.pairs)))

    inferred.edges <- data.frame(id1 = character(0), id2 = character(0),
                                  db = character(0), stringsAsFactors = FALSE)
    # 5 indirect paths
    if (nrow(mir.gene.pairs) > 0 && nrow(met.gene.pairs) > 0)
      inferred.edges <- rbind(inferred.edges, find.bridge.edges.hc(mir.gene.pairs, met.gene.pairs, "mir-gene-met"))
    if (nrow(mir.gene.pairs) > 0 && length(mir.ids) >= 2)
      inferred.edges <- rbind(inferred.edges, find.bridge.edges.hc(mir.gene.pairs, mir.gene.pairs, "mir-gene-mir"))
    if (nrow(met.gene.pairs) > 0 && length(met.ids) >= 2)
      inferred.edges <- rbind(inferred.edges, find.bridge.edges.hc(met.gene.pairs, met.gene.pairs, "met-gene-met"))
    if (nrow(mir.gene.pairs) > 0 && nrow(gene.ppi.tf.pairs) > 0)
      inferred.edges <- rbind(inferred.edges, find.bridge.edges.hc(mir.gene.pairs, gene.ppi.tf.pairs, "mir-ppi-gene"))
    if (nrow(met.gene.pairs) > 0 && nrow(gene.ppi.tf.pairs) > 0)
      inferred.edges <- rbind(inferred.edges, find.bridge.edges.hc(met.gene.pairs, gene.ppi.tf.pairs, "met-ppi-gene"))

    # Cap at 500
    if (nrow(inferred.edges) > 500) {
      inferred.edges <- inferred.edges[1:500, ]
    }

    # Add inferred edges to graph
    if (nrow(inferred.edges) > 0) {
      raw.to.node <- setNames(network.nodes, node.to.raw)
      # Normalize keys for dedup
      inferred.edges$key <- apply(inferred.edges[, c("id1", "id2")], 1, function(x) paste(sort(x), collapse = "|"))
      inferred.edges <- inferred.edges[!duplicated(inferred.edges$key), ]
      # Also build existing edge keys to avoid duplicates
      edge.list.now <- as_edgelist(g)
      existing.keys <- character(nrow(edge.list.now))
      for (idx in seq_len(nrow(edge.list.now))) {
        r1 <- node.to.raw[edge.list.now[idx, 1]]; r2 <- node.to.raw[edge.list.now[idx, 2]]
        if (is.na(r1)) r1 <- edge.list.now[idx, 1]; if (is.na(r2)) r2 <- edge.list.now[idx, 2]
        existing.keys[idx] <- paste(sort(c(r1, r2)), collapse = "|")
      }
      for (ki in seq_len(nrow(inferred.edges))) {
        r1 <- inferred.edges$id1[ki]; r2 <- inferred.edges$id2[ki]
        n1 <- raw.to.node[r1]; n2 <- raw.to.node[r2]
        edge.key <- inferred.edges$key[ki]
        if (!is.na(n1) && !is.na(n2) && n1 != n2 && !(edge.key %in% existing.keys)) {
          g <- add_edges(g, c(n1, n2))
          eidx <- length(E(g))
          E(g)$pc_directed[eidx] <- FALSE
          E(g)$pc_from[eidx] <- ""
          E(g)$pc_to[eidx] <- ""
          E(g)$confidence[eidx] <- "inferred"
          E(g)$evidence_kb[eidx] <- TRUE
          E(g)$kb_type[eidx] <- inferred.edges$db[ki]
          if (!is.null(E(g)$correlation)) E(g)$correlation[eidx] <- NA
          if (!is.null(E(g)$weight)) E(g)$weight[eidx] <- 0.5
          n.inferred <- n.inferred + 1
          existing.keys <- c(existing.keys, edge.key)
        }
      }
      print(sprintf("Added %d hidden connection edges to network", n.inferred))
    }
  }

  # ---- Step 5: Update global graph and regenerate JSON ----
  ppi.comps[[current.net.nm]] <<- g

  # Force reload util_graph.R so that confidence/KB attributes are included in JSON
  if (file.exists("../../rscripts/OmicsAnalystR/R/util_graph.R")) source("../../rscripts/OmicsAnalystR/R/util_graph.R")  # web server only

  if (!exists("GenerateNetworkJson")) {
    source("../../rscripts/OmicsAnalystR/R/correlation_utils.R")
  }
  json.res <- GenerateNetworkJson(jsonNm)

  if (json.res != 1) {
    return("NA")
  }

  # Build extended result string (13 fields)
  result.str <- paste(n.directed, n.undirected,
                      n.directed + n.undirected,
                      n.corr.edges, n.directed.matched,
                      n.kb.edges, n.high, n.med.pc, n.med.kb, n.low.pc, n.kb.only,
                      dbs.queried, n.inferred, sep = "||")

  print(sprintf("RunCausalOnNetwork result: %s", result.str))
  return(result.str)
}


#' Run causal discovery from Scatter3D viewer
#'
#' Extracts top features from integration results, runs PC algorithm,
#' queries knowledge databases, and generates a sigma.js-compatible JSON
#' for visualization in the Causal Network Viewer.
#'
#' @param featSelType Feature-selection mode passed to DoFeatSelectionForCorr:
#'   "default" (significant/Limma features, needs no integration), "var", "custom",
#'   or a reduction method ("mcia","mofa","consensus_pca","fast_nmf","semi_nmf","diablo")
#' @param topNum Number of top features per component for loadings-based selection (default 20)
#' @param compSpec Components to include, comma-separated (default "1,2,3")
#' @param alpha Significance level for PC algorithm (default 0.01)
#' @param knowledgeDBs Which knowledge databases to query ("auto","ppi","tf","mir","met","all","none")
#' @param jsonNm Output JSON filename
#' @return JSON filename on success, "NA" on failure
RunCausalDiscoveryFromScatter <- function(featSelType = "default", topNum = 20, compSpec = "1,2,3",
                                          alpha = 0.01, knowledgeDBs = "auto",
                                          jsonNm = "causal_network.json",
                                          inferIndirect = FALSE, tierPrior = "off") {

  print(sprintf(">>> CAUSAL DISCOVERY START: featSel=%s, topNum=%d, compSpec=%s, alpha=%.4f (class=%s), KB=%s",
                featSelType, topNum, compSpec, alpha, class(alpha), knowledgeDBs))

  # ---- Step 1: Feature selection (shared selector with the Correlation / MGM networks) ----
  # featSelType drives DoFeatSelectionForCorr():
  #   "default" -> each omics layer's significant features (differential/Limma) — needs NO integration
  #   "var"     -> top features by variance partition
  #   "custom"  -> custom significant-feature list
  #   a reduction method ("mcia","mofa","consensus_pca","fast_nmf","semi_nmf","diablo")
  #             -> top-`topNum` features per component from that integration's loadings
  # All paths write reductionSet$selDatsCorr (features x samples, rownames "id_type"),
  # which is exactly what PerformPCAlgorithm and the downstream KB/JSON steps consume.
  fs <- tryCatch(DoFeatSelectionForCorr(type = featSelType, retainedNumber = topNum, retainedComp = compSpec),
                 error = function(e) { print(sprintf("Feature selection error: %s", e$message)); 0 })

  reductionSet <- .get.rdt.set()
  sel.dats <- reductionSet$selDatsCorr

  if (is.null(sel.dats) || length(sel.dats) == 0) {
    msg.vec <<- "No features were selected for causal discovery. For 'Significant features' run a differential analysis first; for an integration-based method run that integration first."
    return("NA")
  }

  # `type` labels the network's method in the output JSON. When an integration
  # drove feature selection use that method name; otherwise fall back to the
  # feature-selection mode (e.g. "default" for significant/Limma features).
  type <- reductionSet$reductionOpt
  if (is.null(type) || !nzchar(type)) type <- featSelType

  # ---- Cap to the PC feature budget (highest-variance features kept) ----
  # bnlearn::pc.stable is limited to <=200 features. Significant-feature selection
  # can return far more, so rather than refuse, keep the most variable features
  # (same strategy the MGM network uses for its node budget).
  CAUSAL.MAX <- 200L
  total.features <- sum(sapply(sel.dats, nrow))
  print(sprintf("Selected %d features from %d dataset(s) via '%s'", total.features, length(sel.dats), featSelType))

  if (total.features > CAUSAL.MAX) {
    feat.var <- do.call(c, unname(lapply(sel.dats, function(d) {
      v <- apply(d, 1, function(x) stats::var(x, na.rm = TRUE))
      names(v) <- rownames(d); v
    })))
    keep.feats <- names(sort(feat.var, decreasing = TRUE))[seq_len(CAUSAL.MAX)]
    sel.dats <- lapply(sel.dats, function(d) d[rownames(d) %in% keep.feats, , drop = FALSE])
    sel.dats <- sel.dats[sapply(sel.dats, nrow) > 0]
    reductionSet$selDatsCorr <- sel.dats
    .set.rdt.set(reductionSet)
    print(sprintf("Capped to top %d features by variance for PC (had %d)", CAUSAL.MAX, total.features))
  }

  # ---- Step 2: Run PC algorithm ----
  pc.res <- PerformPCAlgorithm(alpha = alpha, tierPrior = tierPrior)
  if (pc.res != 1) {
    # msg.vec already set by PerformPCAlgorithm
    return("NA")
  }

  reductionSet <- .get.rdt.set()
  pc.result <- reductionSet$pc.result

  print(sprintf("PC result: %d directed, %d undirected edges",
                pc.result$n.directed, pc.result$n.undirected))

  # ---- Step 3: Extract feature IDs and omics types ----
  # Use names(sel.dats) (the kept dataset names) so dataSetList aligns with sel.dats
  dataSetList <- lapply(names(sel.dats), readDataset)

  # Build feature info: raw ID, display name, omics type
  all.feat.ids <- c()
  all.feat.labels <- c()
  all.feat.types <- c()
  all.feat.raw <- c()
  all.feat.readable <- c()

  for (k in seq_along(sel.dats)) {
    feat.ids <- rownames(sel.dats[[k]])
    all.feat.ids <- c(all.feat.ids, feat.ids)

    # Get omics type directly from the dataset object (not regex extraction)
    # Types like "rna_b" contain underscores, so sub("^.*_", ...) would incorrectly yield "b"
    if (k <= length(dataSetList)) {
      ds.type <- dataSetList[[k]]$type  # e.g., "rna_b", "prot", "met_t"
      ds.readable <- dataSetList[[k]]$readableType  # e.g., "Transcriptomics", "Proteomics"
      if (is.null(ds.readable) || is.na(ds.readable)) ds.readable <- tools::toTitleCase(ds.type)
    } else {
      ds.type <- sub("^.*_", "", feat.ids[1])  # fallback for safety
      ds.readable <- tools::toTitleCase(ds.type)
    }
    feat.types <- rep(ds.type, length(feat.ids))
    all.feat.types <- c(all.feat.types, feat.types)
    all.feat.readable <- c(all.feat.readable, rep(ds.readable, length(feat.ids)))

    # Strip the known type suffix to get raw IDs (e.g., "10312_rna_b" -> "10312")
    raw.ids <- sub(paste0("_", ds.type, "$"), "", feat.ids)
    all.feat.raw <- c(all.feat.raw, raw.ids)

    # Map to display names via enrich_ids
    if (k <= length(dataSetList)) {
      enrich <- dataSetList[[k]]$enrich_ids
      labels <- names(enrich)[match(raw.ids, unname(enrich))]
      labels[is.na(labels)] <- raw.ids[is.na(labels)]
      all.feat.labels <- c(all.feat.labels, labels)
    } else {
      all.feat.labels <- c(all.feat.labels, raw.ids)
    }
  }

  # Create feature lookup: feat_id -> (raw_id, label, type, readableType)
  feat.info <- data.frame(
    feat_id = all.feat.ids,
    raw_id = all.feat.raw,
    label = all.feat.labels,
    omics_type = all.feat.types,
    readable_type = all.feat.readable,
    stringsAsFactors = FALSE
  )
  feat.info <- feat.info[!duplicated(feat.info$feat_id), ]

  print(sprintf("Feature info: %d unique features, omics types: %s",
                nrow(feat.info), paste(unique(feat.info$readable_type), collapse = ", ")))

  # ---- Step 4: Knowledge database queries (using shared helper) ----
  entrez.ids <- unique(feat.info$raw_id[grepl("^[0-9]+$", feat.info$raw_id)])
  met.ids <- unique(feat.info$raw_id[grepl("^C[0-9]+$", feat.info$raw_id)])
  mir.ids <- unique(feat.info$raw_id[grepl("^(hsa|mmu|rno)-", feat.info$raw_id, ignore.case = TRUE)])

  print(sprintf("ID detection: %d entrez, %d KEGG met, %d miRNA", length(entrez.ids), length(met.ids), length(mir.ids)))
  if (length(met.ids) > 0) print(sprintf("  Metabolite IDs: %s", paste(head(met.ids, 10), collapse = ", ")))
  if (length(mir.ids) > 0) print(sprintf("  miRNA IDs: %s", paste(head(mir.ids, 10), collapse = ", ")))

  org <- if (exists("data.org") && !is.null(data.org)) data.org else "hsa"
  kb.edges <- QueryKnowledgeDatabases(entrez.ids, met.ids, mir.ids, org, knowledgeDBs)

  # ---- Step 4b: Hidden connections — infer edges through intermediate gene nodes ----
  inferred.edges <- data.frame(id1 = character(0), id2 = character(0),
                                db = character(0), bridge_genes = character(0),
                                bridge_count = integer(0),
                                stringsAsFactors = FALSE)

  if (inferIndirect) {
    print(">>> Hidden connections inference: ENABLED")

    # Helper: find hidden connections between two feature-gene pair sets
    # Returns inferred edges with bridge gene info
    find.bridge.edges <- function(left.pairs, right.pairs, label) {
      edges <- data.frame(id1 = character(0), id2 = character(0), db = character(0),
                          bridge_genes = character(0), bridge_count = integer(0),
                          stringsAsFactors = FALSE)
      if (nrow(left.pairs) == 0 || nrow(right.pairs) == 0) return(edges)

      shared <- intersect(unique(left.pairs$entrez), unique(right.pairs$entrez))
      print(sprintf("  %s: %d shared bridge genes", label, length(shared)))
      if (length(shared) == 0) return(edges)

      left.f <- left.pairs[left.pairs$entrez %in% shared, ]
      right.f <- right.pairs[right.pairs$entrez %in% shared, ]
      bridge.df <- merge(left.f, right.f, by = "entrez", suffixes = c("_L", "_R"))

      # For same-type bridges (mir-mir, met-met), remove self-pairs and normalize order
      if (label %in% c("mir-gene-mir", "met-gene-met")) {
        bridge.df <- bridge.df[bridge.df$feat_id_L != bridge.df$feat_id_R, ]
        # Normalize: always smaller ID first to avoid duplicates
        swap <- bridge.df$feat_id_L > bridge.df$feat_id_R
        tmp <- bridge.df$feat_id_L[swap]
        bridge.df$feat_id_L[swap] <- bridge.df$feat_id_R[swap]
        bridge.df$feat_id_R[swap] <- tmp
      }

      if (nrow(bridge.df) == 0) return(edges)

      agg <- aggregate(entrez ~ feat_id_L + feat_id_R, data = bridge.df,
                       FUN = function(x) paste(unique(x), collapse = ";"))

      # Convert entrez IDs to gene symbols for display
      all.bridge.entrez <- unique(unlist(strsplit(agg$entrez, ";")))
      bridge.symbols <- doEntrez2SymbolMapping(all.bridge.entrez)
      names(bridge.symbols) <- all.bridge.entrez

      for (i in seq_len(nrow(agg))) {
        entrez.list <- strsplit(agg$entrez[i], ";")[[1]]
        symbol.list <- unname(bridge.symbols[entrez.list])
        bg <- paste(symbol.list, collapse = ";")
        bc <- length(entrez.list)
        edges <- rbind(edges, data.frame(
          id1 = agg$feat_id_L[i], id2 = agg$feat_id_R[i],
          db = paste0("hidden:", label), bridge_genes = bg, bridge_count = bc,
          stringsAsFactors = FALSE))
      }
      print(sprintf("  %s: %d inferred edges", label, nrow(edges)))
      return(edges)
    }

    # Detect omics types and report potential hidden connection paths
    print(sprintf("  Omics types detected: has.gene=%s (%d entrez), has.mir=%s (%d mir), has.met=%s (%d met)",
                  has.gene, length(entrez.ids), has.mir, length(mir.ids), has.met, length(met.ids)))

    # Build gene-neighbor lookups (queries ALL relevant databases regardless of KB dropdown)
    mir.gene.pairs <- .kb.feature.genes(mir.ids, "mir", org)
    met.gene.pairs <- .kb.feature.genes(met.ids, "met", org)
    gene.ppi.tf.pairs <- .kb.gene.neighbors(entrez.ids, org)

    print(sprintf("  Gene-neighbor lookups: miRNA->gene=%d, met->gene=%d, gene->PPI/TF=%d",
                  nrow(mir.gene.pairs), nrow(met.gene.pairs), nrow(gene.ppi.tf.pairs)))

    # Path 1: miRNA <-> Metabolite (via shared gene)
    if (nrow(mir.gene.pairs) > 0 && nrow(met.gene.pairs) > 0) {
      print("  Path: miRNA <-> [Gene] <-> Metabolite")
      inferred.edges <- rbind(inferred.edges,
        find.bridge.edges(mir.gene.pairs, met.gene.pairs, "mir-gene-met"))
    }

    # Path 2: miRNA <-> miRNA (via shared gene target)
    if (nrow(mir.gene.pairs) > 0 && length(mir.ids) >= 2) {
      print("  Path: miRNA <-> [Gene] <-> miRNA (shared target)")
      inferred.edges <- rbind(inferred.edges,
        find.bridge.edges(mir.gene.pairs, mir.gene.pairs, "mir-gene-mir"))
    }

    # Path 3: Metabolite <-> Metabolite (via shared enzyme gene)
    if (nrow(met.gene.pairs) > 0 && length(met.ids) >= 2) {
      print("  Path: Metabolite <-> [Gene] <-> Metabolite (shared enzyme)")
      inferred.edges <- rbind(inferred.edges,
        find.bridge.edges(met.gene.pairs, met.gene.pairs, "met-gene-met"))
    }

    # Path 4: miRNA <-> Gene/Protein (via PPI/TF bridge)
    if (nrow(mir.gene.pairs) > 0 && nrow(gene.ppi.tf.pairs) > 0) {
      print("  Path: miRNA <-> [Gene] <-> Gene/Protein (PPI/TF bridge)")
      inferred.edges <- rbind(inferred.edges,
        find.bridge.edges(mir.gene.pairs, gene.ppi.tf.pairs, "mir-ppi-gene"))
    }

    # Path 5: Metabolite <-> Gene/Protein (via PPI/TF bridge)
    if (nrow(met.gene.pairs) > 0 && nrow(gene.ppi.tf.pairs) > 0) {
      print("  Path: Metabolite <-> [Gene] <-> Gene/Protein (PPI/TF bridge)")
      inferred.edges <- rbind(inferred.edges,
        find.bridge.edges(met.gene.pairs, gene.ppi.tf.pairs, "met-ppi-gene"))
    }

    # Safety cap: keep top 500 by bridge gene count
    if (nrow(inferred.edges) > 500) {
      inferred.edges <- inferred.edges[order(-inferred.edges$bridge_count), ]
      inferred.edges <- inferred.edges[1:500, ]
      print("  WARNING: Hidden connection edges capped at 500 (sorted by bridge gene count)")
    }

    # Summarize which path types produced edges
    if (nrow(inferred.edges) > 0) {
      path.counts <- table(inferred.edges$db)
      for (pn in names(path.counts)) {
        print(sprintf("  Path type %s: %d edges", pn, path.counts[pn]))
      }
    }

    print(sprintf(">>> Hidden connections complete: %d inferred edges", nrow(inferred.edges)))
  }

  # ---- Step 5: Build combined edge list with evidence ----
  # PC edges — keep BOTH feat_id and raw_id so cross-omics edges are preserved
  # (Using raw_id collapses same-gene multi-omics nodes into one, losing cross-omics edges)
  pc.edges <- data.frame(from_feat = character(0), to_feat = character(0),
                         from_raw = character(0), to_raw = character(0),
                         pc_directed = logical(0), stringsAsFactors = FALSE)

  if (length(pc.result$directed.edges) > 0) {
    for (e in pc.result$directed.edges) {
      from.raw <- feat.info$raw_id[match(e$from, feat.info$feat_id)]
      to.raw <- feat.info$raw_id[match(e$to, feat.info$feat_id)]
      if (is.na(from.raw)) from.raw <- sub("_[^_]+$", "", e$from)
      if (is.na(to.raw)) to.raw <- sub("_[^_]+$", "", e$to)
      pc.edges <- rbind(pc.edges, data.frame(
        from_feat = e$from, to_feat = e$to,
        from_raw = from.raw, to_raw = to.raw,
        pc_directed = e$directed, stringsAsFactors = FALSE
      ))
    }
    # Raw-id key for KB overlap matching
    pc.edges$raw_key <- apply(pc.edges[, c("from_raw", "to_raw")], 1, function(x) {
      paste(sort(x), collapse = "|")
    })
  }

  # Diagnostic: show overlap matching
  if (nrow(pc.edges) > 0 && nrow(kb.edges) > 0) {
    overlap.count <- sum(pc.edges$raw_key %in% kb.edges$key)
    print(sprintf("PC-KB overlap: %d of %d PC edges have KB support", overlap.count, nrow(pc.edges)))
    if (overlap.count == 0) {
      print(sprintf("  PC raw_key samples: %s", paste(head(pc.edges$raw_key, 3), collapse = ", ")))
      print(sprintf("  KB key samples: %s", paste(head(kb.edges$key, 3), collapse = ", ")))
      print(sprintf("  PC from_raw class: %s, KB id1 class: %s", class(pc.edges$from_raw[1]), class(kb.edges$id1[1])))
    }
  }

  # Combine: build master edge list in feat_id space
  # Each edge is a unique (from_feat, to_feat) pair
  combined.edges <- data.frame(
    from_feat = character(0), to_feat = character(0),
    from_raw = character(0), to_raw = character(0),
    evidence_pc = logical(0), evidence_kb = logical(0),
    pc_directed = logical(0), kb_type = character(0),
    confidence = character(0), stringsAsFactors = FALSE
  )

  # First: add all PC edges with their original feat_ids
  if (nrow(pc.edges) > 0) {
    for (i in seq_len(nrow(pc.edges))) {
      raw.key <- pc.edges$raw_key[i]
      kb.match <- which(kb.edges$key == raw.key)
      has.kb <- length(kb.match) > 0
      kb.t <- if (has.kb) kb.edges$db[kb.match[1]] else ""

      if (pc.edges$pc_directed[i] && has.kb) conf <- "high"
      else if (pc.edges$pc_directed[i]) conf <- "medium-pc"
      else if (has.kb) conf <- "medium-kb"
      else conf <- "low-pc"

      combined.edges <- rbind(combined.edges, data.frame(
        from_feat = pc.edges$from_feat[i], to_feat = pc.edges$to_feat[i],
        from_raw = pc.edges$from_raw[i], to_raw = pc.edges$to_raw[i],
        evidence_pc = TRUE, evidence_kb = has.kb,
        pc_directed = pc.edges$pc_directed[i], kb_type = kb.t,
        confidence = conf, stringsAsFactors = FALSE
      ))
    }
  }

  # Second: add KB-only edges (not matching any PC edge by raw key)
  pc.keys <- if (nrow(pc.edges) > 0) unique(pc.edges$raw_key) else character(0)
  kb.only <- kb.edges[!(kb.edges$key %in% pc.keys), ]
  if (nrow(kb.only) > 0) {
    for (i in seq_len(nrow(kb.only))) {
      r1 <- kb.only$id1[i]
      r2 <- kb.only$id2[i]
      # Map raw_ids to feat_ids — pick first feat_id match for each
      f1s <- feat.info$feat_id[feat.info$raw_id == r1]
      f2s <- feat.info$feat_id[feat.info$raw_id == r2]
      if (length(f1s) == 0 || length(f2s) == 0) next
      combined.edges <- rbind(combined.edges, data.frame(
        from_feat = f1s[1], to_feat = f2s[1],
        from_raw = r1, to_raw = r2,
        evidence_pc = FALSE, evidence_kb = TRUE,
        pc_directed = FALSE, kb_type = kb.only$db[i],
        confidence = "kb-only", stringsAsFactors = FALSE
      ))
    }
  }

  # Third: add inferred (indirect) edges — only if they don't already exist
  if (nrow(inferred.edges) > 0) {
    existing.raw.keys <- c()
    if (nrow(kb.edges) > 0) existing.raw.keys <- c(existing.raw.keys, kb.edges$key)
    if (nrow(pc.edges) > 0) existing.raw.keys <- c(existing.raw.keys, pc.edges$raw_key)

    for (i in seq_len(nrow(inferred.edges))) {
      r1 <- inferred.edges$id1[i]
      r2 <- inferred.edges$id2[i]
      check.key <- paste(sort(c(r1, r2)), collapse = "|")
      if (check.key %in% existing.raw.keys) next  # skip: already a direct edge

      # Map raw_ids to feat_ids
      f1s <- feat.info$feat_id[feat.info$raw_id == r1]
      f2s <- feat.info$feat_id[feat.info$raw_id == r2]
      if (length(f1s) == 0 || length(f2s) == 0) next

      combined.edges <- rbind(combined.edges, data.frame(
        from_feat = f1s[1], to_feat = f2s[1],
        from_raw = r1, to_raw = r2,
        evidence_pc = FALSE, evidence_kb = TRUE,
        pc_directed = FALSE, kb_type = inferred.edges$db[i],
        confidence = "inferred", stringsAsFactors = FALSE
      ))
    }
    print(sprintf("Added inferred edges to combined list: %d", sum(combined.edges$confidence == "inferred")))
  }

  # Deduplicate by feat_id pair (keep highest confidence)
  combined.edges$feat_key <- apply(combined.edges[, c("from_feat", "to_feat")], 1, function(x) {
    paste(sort(x), collapse = "|")
  })
  conf.order <- c("high" = 1, "medium-pc" = 2, "medium-kb" = 3, "low-pc" = 4, "kb-only" = 5, "inferred" = 6)
  combined.edges <- combined.edges[order(conf.order[combined.edges$confidence]), ]
  combined.edges <- combined.edges[!duplicated(combined.edges$feat_key), ]

  n.high <- sum(combined.edges$confidence == "high")
  n.med.pc <- sum(combined.edges$confidence == "medium-pc")
  n.med.kb <- sum(combined.edges$confidence == "medium-kb")
  n.low <- sum(combined.edges$confidence == "low-pc")
  n.kb.only <- sum(combined.edges$confidence == "kb-only")
  n.inferred <- sum(combined.edges$confidence == "inferred")

  print(sprintf("Combined edges: %d total (high=%d, med-pc=%d, med-kb=%d, low=%d, kb-only=%d, inferred=%d)",
                nrow(combined.edges), n.high, n.med.pc, n.med.kb, n.low, n.kb.only, n.inferred))

  # Cross-omics diagnostic: check edges between different omics types
  if (nrow(combined.edges) > 0) {
    from.types <- feat.info$omics_type[match(combined.edges$from_feat, feat.info$feat_id)]
    to.types <- feat.info$omics_type[match(combined.edges$to_feat, feat.info$feat_id)]
    cross.mask <- !is.na(from.types) & !is.na(to.types) & from.types != to.types
    n.cross.total <- sum(cross.mask)
    n.cross.high <- sum(cross.mask & combined.edges$confidence == "high")
    n.cross.pc <- sum(cross.mask & combined.edges$evidence_pc)
    n.cross.kb <- sum(cross.mask & combined.edges$evidence_kb)
    print(sprintf("Cross-omics edges: %d total, %d high, %d with PC, %d with KB",
                  n.cross.total, n.cross.high, n.cross.pc, n.cross.kb))
    # Show unique cross-omics type pairs
    if (n.cross.total > 0) {
      cross.pairs <- paste(from.types[cross.mask], to.types[cross.mask], sep = " <-> ")
      print(sprintf("  Cross-omics type pairs: %s", paste(unique(cross.pairs), collapse = ", ")))
    }
    # Show omics types in the feature set
    print(sprintf("Feature set omics types: %s", paste(unique(feat.info$omics_type), collapse = ", ")))
    # Show how many features per omics type
    for (ot in unique(feat.info$omics_type)) {
      n.feat <- sum(feat.info$omics_type == ot)
      print(sprintf("  %s: %d features", ot, n.feat))
    }
  }

  # ---- Step 6: Build igraph and generate sigma.js JSON ----
  load_igraph()

  # Collect all unique node IDs (feat_ids — preserves cross-omics distinction)
  node.ids <- unique(c(combined.edges$from_feat, combined.edges$to_feat))
  node.ids <- node.ids[node.ids %in% feat.info$feat_id]

  if (length(node.ids) < 2) {
    msg.vec <<- "Not enough connected features found. Try increasing features per component or using a more liberal alpha."
    return("NA")
  }

  # Build igraph using feat_ids as vertex names
  edge.df <- combined.edges[combined.edges$from_feat %in% node.ids &
                              combined.edges$to_feat %in% node.ids, ]

  g <- graph_from_data_frame(edge.df[, c("from_feat", "to_feat")], directed = FALSE, vertices = node.ids)

  # Edge attributes
  E(g)$evidence_pc <- edge.df$evidence_pc
  E(g)$evidence_kb <- edge.df$evidence_kb
  E(g)$pc_directed <- edge.df$pc_directed
  E(g)$kb_type <- edge.df$kb_type
  E(g)$confidence <- edge.df$confidence
  E(g)$from_feat <- edge.df$from_feat
  E(g)$to_feat <- edge.df$to_feat

  # Edge colors by confidence
  edge.colors <- rep("#999999", length(E(g)))
  edge.colors[E(g)$confidence == "high"] <- "#d9534f"
  edge.colors[E(g)$confidence == "medium-pc"] <- "#f0ad4e"
  edge.colors[E(g)$confidence == "medium-kb"] <- "#2ca02c"
  edge.colors[E(g)$confidence == "kb-only"] <- "#337ab7"
  edge.colors[E(g)$confidence == "inferred"] <- "#8B5CF6"
  E(g)$color <- edge.colors

  # Edge sizes
  edge.sizes <- rep(1.0, length(E(g)))
  edge.sizes[E(g)$confidence == "high"] <- 3.0
  edge.sizes[E(g)$confidence %in% c("medium-pc", "medium-kb")] <- 2.0
  edge.sizes[E(g)$confidence == "inferred"] <- 1.5
  E(g)$size <- edge.sizes

  # Node attributes — match by feat_id (V(g)$name is now feat_id, e.g. "4790_rna_b")
  node.labels <- feat.info$label[match(V(g)$name, feat.info$feat_id)]
  node.labels[is.na(node.labels)] <- V(g)$name[is.na(node.labels)]
  V(g)$label <- node.labels

  # Use the project's stable readableType from dataSet (e.g., "Transcriptomics", "Proteomics")
  node.types <- feat.info$readable_type[match(V(g)$name, feat.info$feat_id)]
  node.types[is.na(node.types)] <- "Unknown"
  V(g)$moltype <- node.types

  # Node colors by omics type
  unique.types <- unique(node.types)
  type.colors <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#0072B2")
  if (length(unique.types) > length(type.colors)) {
    type.colors <- rep(type.colors, ceiling(length(unique.types) / length(type.colors)))
  }
  names(type.colors) <- unique.types[seq_along(unique.types)]
  node.colors <- unname(type.colors[node.types])
  V(g)$color <- node.colors

  # Node sizes based on degree
  node.dgr <- igraph::degree(g)
  node.sizes <- as.numeric(rescale2NewRange(log(node.dgr + 1), 4, 14))
  V(g)$size <- node.sizes

  # Node shapes
  V(g)$type <- ifelse(node.types == unique.types[1], "circle", "square")

  # Layout
  if (vcount(g) > 100) {
    pos.xy <- layout_with_fr(g)
  } else {
    pos.xy <- layout_with_fr(g, niter = 500)
  }

  # ---- Step 7: Generate sigma.js JSON ----
  require(rjson)

  # Build expression lookup: mean value per feature from sel.dats
  # feat_id (e.g., "10312_rna_b") -> mean expression across samples
  expr.lookup <- c()
  for (k in seq_along(sel.dats)) {
    dat.k <- sel.dats[[k]]
    means.k <- rowMeans(dat.k, na.rm = TRUE)
    expr.lookup <- c(expr.lookup, means.k)
  }

  nodes <- vector(mode = "list")
  for (i in seq_len(vcount(g))) {
    # V(g)$name is now feat_id (e.g., "4790_rna_b") — used as graph node ID
    # nid = same feat_id for display in tables
    feat.id <- V(g)$name[i]
    nid <- feat.id

    # raw_id = original feature ID without type suffix (e.g., "4790") — needed for enrichment
    raw.id <- feat.info$raw_id[match(feat.id, feat.info$feat_id)]
    if (is.na(raw.id)) raw.id <- feat.id

    # Get expression value using feat_id (rowname in sel.dats)
    expr.val <- if (feat.id %in% names(expr.lookup)) round(expr.lookup[feat.id], 4) else 0
    expr.val <- unname(expr.val)

    nodes[[i]] <- list(
      id = feat.id,
      nid = nid,
      featureId = raw.id,
      label = V(g)$label[i],
      x = pos.xy[i, 1],
      y = pos.xy[i, 2],
      size = V(g)$size[i],
      color = V(g)$color[i],
      molType = V(g)$moltype[i],
      type = ifelse(V(g)$type[i] == "circle", "circle", "square"),
      attributes = list(
        degree = unname(node.dgr[i]),
        expr = expr.val
      )
    )
  }

  edges.list <- vector(mode = "list")
  el <- as_edgelist(g)
  for (i in seq_len(ecount(g))) {
    # Determine edge type for sigma.js rendering
    edge.type <- "line"
    source.id <- el[i, 1]
    target.id <- el[i, 2]

    if (E(g)$pc_directed[i]) {
      edge.type <- "curvedArrow"
      source.id <- E(g)$from_feat[i]
      target.id <- E(g)$to_feat[i]
    }

    evidence.str <- ""
    if (E(g)$confidence[i] == "inferred") {
      evidence.str <- "Hidden connection"
    } else if (E(g)$evidence_pc[i] && E(g)$evidence_kb[i]) {
      evidence.str <- "PC+KB"
    } else if (E(g)$evidence_pc[i]) {
      evidence.str <- "PC"
    } else {
      evidence.str <- "KB"
    }

    # Look up bridge gene info for inferred edges
    bridge.info <- ""
    bridge.cnt <- 0
    if (E(g)$confidence[i] == "inferred" && nrow(inferred.edges) > 0) {
      from.raw <- edge.df$from_raw[i]
      to.raw <- edge.df$to_raw[i]
      match.idx <- which((inferred.edges$id1 == from.raw & inferred.edges$id2 == to.raw) |
                         (inferred.edges$id2 == from.raw & inferred.edges$id1 == to.raw))
      if (length(match.idx) > 0) {
        bridge.info <- inferred.edges$bridge_genes[match.idx[1]]
        bridge.cnt <- inferred.edges$bridge_count[match.idx[1]]
      }
    }

    edges.list[[i]] <- list(
      id = as.character(i),
      source = source.id,
      target = target.id,
      size = E(g)$size[i],
      color = E(g)$color[i],
      type = edge.type,
      evidence = evidence.str,
      confidence = E(g)$confidence[i],
      kb_type = E(g)$kb_type[i],
      pc_directed = E(g)$pc_directed[i],
      bridge_genes = bridge.info,
      bridge_count = bridge.cnt
    )
  }

  # Compute excluded (isolated) features per omics type
  # feat.info has ALL selected features; node.ids has only those with >= 1 edge
  excluded.mask <- !(feat.info$feat_id %in% node.ids)
  n.excluded <- sum(excluded.mask)
  excluded.by.type <- list()
  if (n.excluded > 0) {
    exc.types <- feat.info$readable_type[excluded.mask]
    exc.table <- table(exc.types)
    for (tn in names(exc.table)) {
      n.sel <- sum(feat.info$readable_type == tn)
      excluded.by.type[[tn]] <- list(excluded = as.integer(exc.table[tn]), selected = n.sel)
    }
    print(sprintf("Excluded (isolated) features: %d total", n.excluded))
    for (tn in names(excluded.by.type)) {
      print(sprintf("  %s: %d/%d excluded (no edges found)",
                    tn, excluded.by.type[[tn]]$excluded, excluded.by.type[[tn]]$selected))
    }
  }

  # Summary stats
  summary.stats <- list(
    totalFeatures = nrow(feat.info),
    totalNodes = vcount(g),
    totalEdges = ecount(g),
    highEdges = n.high,
    medPcEdges = n.med.pc,
    medKbEdges = n.med.kb,
    lowEdges = n.low,
    kbOnlyEdges = n.kb.only,
    pcEdgesDirected = pc.result$n.directed,
    pcEdgesUndirected = pc.result$n.undirected,
    knowledgeEdges = nrow(kb.edges),
    alpha = alpha,
    topNum = topNum,
    components = compSpec,
    method = type,
    dbsQueried = if (nrow(kb.edges) > 0) paste(unique(kb.edges$db), collapse = ",") else "none",
    inferredEdges = n.inferred,
    inferIndirectEnabled = inferIndirect,
    hiddenPaths = if (nrow(inferred.edges) > 0) as.list(names(table(inferred.edges$db))) else list(),
    nodeTypes = as.list(unique.types),
    nodeColors = as.list(unname(type.colors[unique.types])),
    excludedFeatures = n.excluded,
    excludedByType = excluded.by.type
  )

  # Build final JSON
  netData <- list(
    nodes = nodes,
    edges = edges.list,
    summary = summary.stats,
    naviString = "causal",
    org = org
  )

  # Edge table for the results panel
  edge.table <- data.frame(
    from = feat.info$label[match(combined.edges$from_feat, feat.info$feat_id)],
    to = feat.info$label[match(combined.edges$to_feat, feat.info$feat_id)],
    evidence = ifelse(combined.edges$confidence == "inferred", "Hidden connection",
                      ifelse(combined.edges$evidence_pc & combined.edges$evidence_kb, "PC+KB",
                             ifelse(combined.edges$evidence_pc, "PC", "KB"))),
    confidence = combined.edges$confidence,
    kb_type = combined.edges$kb_type,
    directed = combined.edges$pc_directed,
    stringsAsFactors = FALSE
  )
  # Remove rows with NA labels
  edge.table <- edge.table[!is.na(edge.table$from) & !is.na(edge.table$to), ]

  # Write edge table as CSV file for download
  csvNm <- sub("\\.json$", "_edges.csv", jsonNm)
  write.csv(edge.table, file = csvNm, row.names = FALSE)
  print(sprintf(">>> Wrote causal edge table CSV: %s (%d edges)", csvNm, nrow(edge.table)))

  # Convert data.frame to list of rows for proper JSON array serialization
  # rjson::toJSON serializes data.frames as column-oriented objects,
  # but the JS frontend expects a row-oriented array of objects
  netData$edgeTable <- lapply(seq_len(nrow(edge.table)), function(i) as.list(edge.table[i, ]))

  sink(jsonNm)
  cat(rjson::toJSON(netData))
  sink()

  print(sprintf(">>> CAUSAL DISCOVERY END: wrote %s (%d nodes, %d edges, %d high-confidence)",
                jsonNm, vcount(g), ecount(g), n.high))

  return(jsonNm)
}
