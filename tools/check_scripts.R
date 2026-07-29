#!/usr/bin/env Rscript

# Static integrity checks for the analysis scripts in R/.
#
# Runs without installing any package: everything here works on the parsed
# source and on vendored phiper NAMESPACEs (the 0.2.6 tarball in the repository
# root, and the 0.4.2 snapshot under tools/). Intended for CI, but useful
# locally too:
#
#   Rscript tools/check_scripts.R
#
# Exits non-zero if any check fails.

# Run from the repository root; also tolerate being run from tools/.
if (!dir.exists("R") && dir.exists(file.path("..", "R"))) {
  setwd("..")
}
if (!dir.exists("R")) {
  stop("Run this from the repository root (no R/ directory found)")
}

failures <- character(0)
note <- function(...) cat(...,  "\n", sep = "")
fail <- function(msg) failures <<- c(failures, msg)

script_paths <- sort(Sys.glob(file.path("R", "*.R")))
if (length(script_paths) == 0) {
  stop("No scripts found under R/")
}

# --- 1. every script parses ---------------------------------------------------

note("== 1. parse check (", length(script_paths), " scripts)")
parsed <- list()
for (p in script_paths) {
  res <- tryCatch(parse(p), error = function(e) e)
  if (inherits(res, "error")) {
    fail(sprintf("%s does not parse: %s", p, conditionMessage(res)))
  } else {
    parsed[[p]] <- res
  }
}
note("   parsed: ", length(parsed), " / ", length(script_paths))

# --- 2. every literal source() target exists ----------------------------------
#
# Only literal string arguments are checked; source(some_variable) is skipped
# because the target cannot be known statically.

note("== 2. source() target resolution")
source_calls <- 0L
walk_calls <- function(expr, file) {
  if (is.call(expr)) {
    fn <- expr[[1]]
    if (is.name(fn) && as.character(fn) == "source" && length(expr) >= 2) {
      arg <- expr[[2]]
      if (is.character(arg) && length(arg) == 1) {
        source_calls <<- source_calls + 1L
        if (!file.exists(arg)) {
          fail(sprintf("%s: source(\"%s\") -> file does not exist", file, arg))
        }
      }
    }
    for (i in seq_along(expr)) {
      if (!is.null(expr[[i]])) {
        try(walk_calls(expr[[i]], file), silent = TRUE)
      }
    }
  }
}
for (p in names(parsed)) {
  for (e in parsed[[p]]) walk_calls(e, p)
}
note("   literal source() calls checked: ", source_calls)

# --- 3. FDR deduplication must not be keyed on (T_obs, m_eff) -----------------
#
# T_obs is a deterministic function of the multiset of per-peptide presence
# patterns, so it collides across unrelated annotations and is not an identifier
# for an annotation-level hypothesis. Deduplication and q-value joins must use
# the peptide-set key (test_id) instead. See the header of R/10-fdr.R.

note("== 3. FDR dedup key")
bad_key <- 0L
for (p in script_paths) {
  lines <- readLines(p, warn = FALSE)

  # R/10-fdr.R deliberately reconstructs the superseded behaviour in order to
  # report what changed. That block is fenced with explicit markers; anything
  # outside a fence is a defect.
  fence_open <- grep("# LEGACY-KEY-BEGIN", lines, fixed = TRUE)
  fence_close <- grep("# LEGACY-KEY-END", lines, fixed = TRUE)
  fenced <- integer(0)
  if (length(fence_open) == length(fence_close) && length(fence_open) > 0) {
    fenced <- unlist(Map(seq, fence_open, fence_close))
  } else if (length(fence_open) != length(fence_close)) {
    fail(sprintf("%s: unbalanced LEGACY-KEY fence markers", p))
  }

  idx <- setdiff(grep("^\\s*#", lines, invert = TRUE), fenced)
  hits <- idx[grepl("distinct\\s*\\(\\s*T_obs\\s*,\\s*m_eff", lines[idx]) |
                grepl("by\\s*=\\s*c\\(\\s*[\"']T_obs[\"']\\s*,\\s*[\"']m_eff[\"']",
                      lines[idx])]
  for (h in hits) {
    bad_key <- bad_key + 1L
    fail(sprintf("%s:%d keys on (T_obs, m_eff): %s", p, h, trimws(lines[h])))
  }
}
note("   offending sites: ", bad_key)

# --- 4. phiper API drift, per script generation -------------------------------
#
# The pipeline spans two phiper releases and that is deliberate: R/01-32 were
# written against 0.2.6, and the review and validation work from R/33 onwards
# against 0.4.2. The two are not interchangeable -- 0.4.2 dropped 21 exports the
# main pipeline calls (ph_prevalence_compare(), get_peptide_library(),
# compute_alpha_diversity(), get_peptide_meta(), phip_use_montserrat()), and
# added the compute_alpha()/compute_pop() pair that R/33 needs. No script in one
# generation calls the other generation's API, so each is checked against its own
# NAMESPACE rather than being forced onto a single version.

phiper_env <- list(
  "0.2.6" = "^R/(0[0-9]|1[0-9]|2[0-9]|3[0-2])-",
  "0.4.2" = "^R/(3[3-9]|[4-9][0-9])-"
)

# Exports for a version, preferring a real source tarball in the repository root
# and falling back to a vendored NAMESPACE snapshot under tools/.
phiper_exports <- function(ver) {
  tarball <- sprintf("phiper_%s.tar.gz", ver)
  snapshot <- file.path("tools", sprintf("phiper_%s_NAMESPACE", ver))

  if (file.exists(tarball)) {
    ns_lines <- tryCatch(
      system2("tar", c("xzOf", shQuote(tarball), "phiper/NAMESPACE"),
              stdout = TRUE, stderr = FALSE),
      error = function(e) character(0)
    )
    src <- tarball
  } else if (file.exists(snapshot)) {
    ns_lines <- readLines(snapshot, warn = FALSE)
    src <- snapshot
  } else {
    return(list(source = NA_character_, exports = character(0)))
  }

  exports <- sub("^export\\(([^)]+)\\).*$", "\\1",
                 grep("^export\\(", ns_lines, value = TRUE))
  list(source = src, exports = gsub("[\"'`]", "", exports))
}

# phiper:: calls in one file, as name -> line numbers.
phiper_calls <- function(p) {
  lines <- readLines(p, warn = FALSE)
  code <- grep("^\\s*#", lines, invert = TRUE)
  m <- regmatches(lines[code], gregexpr("phiper::[A-Za-z._][A-Za-z0-9._]*", lines[code]))
  names(m) <- code
  out <- list()
  for (i in seq_along(m)) {
    for (nm in sub("^phiper::", "", m[[i]])) {
      out[[nm]] <- c(out[[nm]], code[[i]])
    }
  }
  out
}

note("== 4. phiper API (", length(phiper_env), " versions)")
assigned <- character(0)
for (ver in names(phiper_env)) {
  scripts <- grep(phiper_env[[ver]], script_paths, value = TRUE)
  assigned <- c(assigned, scripts)

  res <- phiper_exports(ver)
  if (length(res$exports) == 0) {
    fail(sprintf(paste0("No exports for phiper %s: expected phiper_%s.tar.gz in ",
                        "the repository root or tools/phiper_%s_NAMESPACE"),
                 ver, ver, ver))
    next
  }

  calls <- lapply(scripts, phiper_calls)
  names(calls) <- scripts
  used <- unique(unlist(lapply(calls, names)))
  missing <- setdiff(used, res$exports)

  note("   ", ver, " <- ", basename(res$source), " (", length(res$exports),
       " exports) | ", length(scripts), " scripts, ", length(used),
       " qualified calls, ", length(missing), " unresolved")

  for (f in sort(missing)) {
    where <- unlist(lapply(scripts, function(p) {
      i <- calls[[p]][[f]]
      if (length(i)) sprintf("%s:%s", p, paste(i, collapse = ",")) else NULL
    }))
    # Point at the other generation when that is where the call actually lives:
    # a genuine defect looks different from a script filed under the wrong version.
    elsewhere <- names(phiper_env)[vapply(
      names(phiper_env),
      function(v) f %in% phiper_exports(v)$exports,
      logical(1)
    )]
    hint <- if (length(elsewhere)) {
      sprintf(" (exported by %s)", paste(elsewhere, collapse = ", "))
    } else {
      " (not exported by any known version)"
    }
    fail(sprintf("phiper::%s() is not exported by phiper %s%s [%s]",
                 f, ver, hint, paste(where, collapse = ", ")))
  }
}

# A script outside every range would be silently unchecked.
unassigned <- setdiff(script_paths, assigned)
for (p in unassigned) {
  if (length(phiper_calls(p)) > 0) {
    fail(sprintf("%s calls phiper:: but matches no phiper_env range", p))
  }
}

# --- 5. README documents every phiper version the checks rely on --------------

note("== 5. documented phiper versions")
if (file.exists("README.md")) {
  readme <- paste(readLines("README.md", warn = FALSE), collapse = "\n")
  for (ver in names(phiper_env)) {
    if (!grepl(ver, readme, fixed = TRUE)) {
      fail(sprintf("README.md does not mention phiper %s", ver))
    }
  }
  note("   README references: ",
       paste(names(phiper_env)[vapply(names(phiper_env),
                                      function(v) grepl(v, readme, fixed = TRUE),
                                      logical(1))], collapse = ", "))
}

# --- summary ------------------------------------------------------------------

cat("\n")
if (length(failures) == 0) {
  cat("All checks passed.\n")
  quit(status = 0)
}
cat("FAILED (", length(failures), " problem(s)):\n", sep = "")
for (f in failures) cat("  - ", f, "\n", sep = "")
quit(status = 1)
