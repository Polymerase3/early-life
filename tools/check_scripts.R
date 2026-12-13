#!/usr/bin/env Rscript

# Integrity checks for the analysis scripts in R/.
#
# The point of these checks is that a script which passes them will actually
# run: it parses, everything it source()s exists, every function it calls
# resolves to something it defines, sources or attaches, and the environment
# documented in the Dockerfile provides the packages it needs.
#
# Two suites, because they need different environments:
#
#   Rscript tools/check_scripts.R static
#       Parsing, source() resolution, the FDR dedup key, the phiper API split,
#       the Dockerfile inventory and the README. Works on parsed source and on
#       vendored phiper NAMESPACEs (0.2.6 from the tarball in the repository
#       root, 0.4.2 from tools/phiper_0.4.2_NAMESPACE), so nothing has to be
#       installed.
#
#   Rscript tools/check_scripts.R resolve
#       Symbol resolution and evaluation of the shared helper scripts. Needs
#       every package the scripts declare to be installed; `deps` prints that
#       list. phiper itself is never installed -- it is resolved from the
#       NAMESPACEs, because the pipeline spans two incompatible releases.
#
#   Rscript tools/check_scripts.R deps
#       Print the packages the scripts declare, one per line, for CI to install.
#
# With no argument both suites run. Exits non-zero if any check fails.

# Run from the repository root; also tolerate being run from tools/.
if (!dir.exists("R") && dir.exists(file.path("..", "R"))) {
  setwd("..")
}
if (!dir.exists("R")) {
  stop("Run this from the repository root (no R/ directory found)")
}

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) == 0) "all" else args[[1]]
if (!mode %in% c("all", "static", "resolve", "deps")) {
  stop("Unknown mode '", mode, "': expected one of static, resolve, deps")
}

failures <- character(0)
note <- function(...) cat(...,  "\n", sep = "")
fail <- function(msg) failures <<- c(failures, msg)

script_paths <- sort(Sys.glob(file.path("R", "*.R")))
if (length(script_paths) == 0) {
  stop("No scripts found under R/")
}

# =============================================================================
# Parsing and shared static analysis
# =============================================================================

parsed <- list()
parse_all <- function() {
  for (p in script_paths) {
    res <- tryCatch(parse(p), error = function(e) e)
    if (inherits(res, "error")) {
      fail(sprintf("%s does not parse: %s", p, conditionMessage(res)))
    } else {
      parsed[[p]] <<- res
    }
  }
}

# Recurse over a call tree. `f` is called on every call encountered; returning
# FALSE from it stops the descent into that call's arguments.
walk <- function(expr, f) {
  if (!is.call(expr)) return(invisible(NULL))
  if (isFALSE(f(expr))) return(invisible(NULL))
  # An empty argument (`x[, 1]`) is the missing symbol: binding it to a variable
  # makes every later use an error, so it is tested and passed on in place.
  for (i in seq_along(expr)) {
    if (!identical(expr[[i]], quote(expr = ))) walk(expr[[i]], f)
  }
  invisible(NULL)
}

is_call_to <- function(expr, names) {
  head <- expr[[1]]
  (is.name(head) && as.character(head) %in% names) ||
    (is.call(head) && length(head) == 3 && is.name(head[[1]]) &&
       as.character(head[[1]]) %in% c("::", ":::") &&
       as.character(head[[3]]) %in% names)
}

# Names bound by assignment, `for` and function formals. `enter_functions`
# controls whether bindings made inside function bodies count: at file level
# they do not, inside a body they do.
bound_names <- function(expr, enter_functions = FALSE) {
  out <- character(0)
  walk(expr, function(e) {
    head <- e[[1]]
    if (!is.name(head)) return(TRUE)
    hn <- as.character(head)
    if (hn == "function") return(enter_functions)
    if (hn %in% c("<-", "=", "<<-") && length(e) == 3) {
      lhs <- e[[2]]
      if (is.name(lhs)) {
        out <<- c(out, as.character(lhs))
      } else if (is.character(lhs) && length(lhs) == 1) {
        out <<- c(out, lhs)
      }
    } else if (hn == "for" && length(e) == 4 && is.name(e[[2]])) {
      out <<- c(out, as.character(e[[2]]))
    }
    TRUE
  })
  unique(out)
}

file_bindings <- function(p) {
  unique(unlist(lapply(parsed[[p]], bound_names, enter_functions = FALSE)))
}

# Literal source() targets in one file.
source_targets <- function(p) {
  out <- character(0)
  for (e in parsed[[p]]) {
    walk(e, function(x) {
      if (is_call_to(x, "source") && length(x) >= 2 &&
          is.character(x[[2]]) && length(x[[2]]) == 1) {
        out <<- c(out, x[[2]])
      }
      TRUE
    })
  }
  unique(out)
}

# Files a script pulls in, transitively, restricted to scripts under R/.
source_closure <- function(p, seen = character(0)) {
  if (p %in% seen) return(seen)
  seen <- c(seen, p)
  for (t in source_targets(p)) {
    if (t %in% script_paths) seen <- source_closure(t, seen)
  }
  seen
}

# Packages a script attaches. Understands library(x) and require(x) with a bare
# name or a string, requireNamespace("x"), and the vector idiom R/01 uses:
# `packages <- c("a", "b"); invisible(lapply(packages, library, ...))`.
attached_packages <- function(p, direct_only = FALSE) {
  pkgs <- character(0)
  vectors <- list()
  applied <- character(0)

  for (e in parsed[[p]]) {
    walk(e, function(x) {
      head <- x[[1]]
      if (is.name(head) && as.character(head) %in% c("<-", "=") &&
          length(x) == 3 && is.name(x[[2]]) && is.call(x[[3]]) &&
          is.name(x[[3]][[1]]) && as.character(x[[3]][[1]]) == "c") {
        vals <- as.list(x[[3]])[-1]
        if (length(vals) > 0 && all(vapply(vals, is.character, logical(1)))) {
          vectors[[as.character(x[[2]])]] <<- unlist(vals)
        }
      }
      if (is_call_to(x, c("library", "require", "requireNamespace")) &&
          length(x) >= 2) {
        arg <- x[[2]]
        if (is.character(arg) && length(arg) == 1) {
          pkgs <<- c(pkgs, arg)
        } else if (is.name(arg)) {
          nm <- as.character(arg)
          # library(pkg) attaches `pkg`; library(v, character.only = TRUE)
          # attaches whatever `v` holds, which the vector pass resolves below.
          if (isTRUE(any(vapply(as.list(x), function(a) {
            is.name(a) && as.character(a) == "character.only"
          }, logical(1))))) {
            applied <<- c(applied, nm)
          } else {
            pkgs <<- c(pkgs, nm)
          }
        }
      }
      # lapply(packages, library, character.only = TRUE) and friends.
      if (is_call_to(x, c("lapply", "sapply", "vapply", "map", "walk",
                          "for")) && length(x) >= 3) {
        uses_library <- any(vapply(as.list(x)[-1], function(a) {
          is.name(a) && as.character(a) %in% c("library", "require")
        }, logical(1)))
        for (a in as.list(x)[-1]) {
          if (uses_library && is.name(a)) applied <<- c(applied, as.character(a))
        }
      }
      TRUE
    })
  }

  # `for (p in packages) library(p, character.only = TRUE)`
  for (e in parsed[[p]]) {
    walk(e, function(x) {
      if (is.name(x[[1]]) && as.character(x[[1]]) == "for" && length(x) == 4 &&
          is.name(x[[3]])) {
        body_uses_library <- FALSE
        walk(x[[4]], function(y) {
          if (is_call_to(y, c("library", "require"))) body_uses_library <<- TRUE
          TRUE
        })
        if (body_uses_library) applied <<- c(applied, as.character(x[[3]]))
      }
      TRUE
    })
  }

  if (!direct_only) {
    for (v in unique(applied)) {
      if (!is.null(vectors[[v]])) pkgs <- c(pkgs, vectors[[v]])
    }
  }
  unique(pkgs)
}

# Packages a script names with `::` or `:::`.
qualified_packages <- function(p) {
  unique(c(names(qualified_calls(p, ":::")), names(qualified_calls(p, "::"))))
}

# Qualified calls in one file, as package -> object names. `op` selects `::`
# (exported objects) or `:::` (anything in the namespace); the two are checked
# against different things, so they are never mixed.
qualified_calls <- function(p, op = "::") {
  out <- list()
  for (e in parsed[[p]]) {
    walk(e, function(x) {
      if (is.name(x[[1]]) && identical(as.character(x[[1]]), op) &&
          length(x) == 3 && is.name(x[[2]])) {
        pkg <- as.character(x[[2]])
        out[[pkg]] <<- unique(c(out[[pkg]], as.character(x[[3]])))
      }
      TRUE
    })
  }
  out
}

# Packages a script genuinely depends on being present: everything it names with
# `::`, plus everything it attaches with a literal library()/require() call.
# R/01's bulk `packages <- c(...); lapply(packages, library, ...)` list is left
# out on purpose -- that script installs those itself with pak::pkg_install()
# before attaching them, so they are its own runtime concern, not the
# environment's.
used_packages <- function(paths) {
  sort(unique(unlist(lapply(paths, function(p) {
    c(attached_packages(p, direct_only = TRUE), qualified_packages(p))
  }))))
}

# Report a plausible line for a symbol, so failures point somewhere.
where_used <- function(p, name) {
  lines <- readLines(p, warn = FALSE)
  hits <- grep(name, lines, fixed = TRUE)
  if (length(hits) == 0) return(p)
  sprintf("%s:%s", p, paste(head(hits, 3), collapse = ","))
}

# --- the phiper version split -------------------------------------------------
#
# The pipeline spans two phiper releases and that is deliberate: R/01-32 were
# written against 0.2.6, and the review and validation work from R/33 onwards
# against 0.4.2. The two are not interchangeable -- 0.4.2 dropped 21 exports the
# main pipeline calls (ph_prevalence_compare(), get_peptide_library(),
# compute_alpha_diversity(), get_peptide_meta(), phip_use_montserrat()), and
# added the compute_alpha()/compute_pop() pair that R/33 needs. No script in one
# generation calls the other generation's API, so each is checked against its own
# NAMESPACE rather than being forced onto a single version. Symbol resolution
# never reads phiper from an installation either; CI installs 0.2.6 only so the
# shared helper scripts and the demo can be evaluated.

phiper_env <- list(
  "0.2.6" = "^R/(0[0-9]|1[0-9]|2[0-9]|3[0-2])-",
  "0.4.2" = "^R/(3[3-9]|[4-9][0-9])-"
)

# Two places where the filename ranges are not the whole story, both verified
# against the two NAMESPACEs rather than against the README:
#
#   R/37, R/39, R/40 -- the validation has to test the implementation behind the
#     reported results, so since round 2 it runs on 0.2.6. R/41 still sources R/37
#     on 0.4.x; the only phiper export R/37 calls is compute_delta(), in both.
#
#   R/42, R/43 -- the breast-milk pooling re-run answers a reviewer question
#     about Figure 3 and so has to reproduce the main pipeline exactly, against a
#     private phiper 0.2.6 library rather than the 0.4.2 the surrounding review
#     scripts use. ph_prevalence_compare(), which R/43 calls, is 0.2.6-only.
#
#   R/05 -- the Figure 1 section calls compute_alpha(), which is 0.4.2-only, so
#     the script is filed with 0.4.2. The STABPLOT section used to call
#     phip_convert() as well and was reported by check 7; it now builds its
#     object with phiperio's convert_standard(), so the whole file is on one
#     generation.
phiper_overrides <- c(
  "R/05-richness-figure1.R"          = "0.4.2",
  "R/37-delta-validation-common.R"   = "0.2.6",
  "R/39-delta-validation-type1.R"    = "0.2.6",
  "R/40-delta-validation-power.R"    = "0.2.6",
  "R/42-breast-milk-pooling-check.R" = "0.2.6",
  "R/43-breast-milk-pooling-delta.R" = "0.2.6"
)

phiper_version_of <- function(p) {
  if (p %in% names(phiper_overrides)) return(unname(phiper_overrides[[p]]))
  for (ver in names(phiper_env)) {
    if (grepl(phiper_env[[ver]], p)) return(ver)
  }
  NA_character_
}

scripts_for_phiper <- function(ver) {
  script_paths[vapply(script_paths,
                      function(p) identical(phiper_version_of(p), ver),
                      logical(1))]
}

# Exports for a version, preferring a real source tarball in the repository root
# and falling back to a vendored NAMESPACE snapshot under tools/.
phiper_exports <- local({
  cache <- list()
  function(ver) {
    if (!is.null(cache[[ver]])) return(cache[[ver]])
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
    res <- list(source = src, exports = gsub("[\"'`]", "", exports))
    cache[[ver]] <<- res
    res
  }
})

# =============================================================================
# deps: the package list CI installs
# =============================================================================
#
# phiper is excluded on purpose (see the version split above) and phiperio is
# not on CRAN -- the workflow installs it from GitHub.

VENDORED_PACKAGES <- c("phiper", "phiperio")

declared_packages <- function(paths) {
  sort(unique(unlist(lapply(paths, attached_packages))))
}

if (mode == "deps") {
  parse_all()
  if (length(failures) > 0) {
    for (f in failures) cat("ERROR: ", f, "\n", sep = "")
    quit(status = 1)
  }
  demo <- Sys.glob(file.path("demo", "*.R"))
  for (p in demo) parsed[[p]] <- parse(p)
  pkgs <- setdiff(used_packages(c(script_paths, demo)),
                  c(VENDORED_PACKAGES, rownames(installed.packages(
                    priority = c("base", "recommended")))))
  cat(pkgs, sep = "\n")
  cat("\n")
  quit(status = 0)
}

# =============================================================================
# static suite
# =============================================================================

run_static <- function() {

# --- 1. every script parses ---------------------------------------------------

note("== 1. parse check (", length(script_paths), " scripts)")
note("   parsed: ", length(parsed), " / ", length(script_paths))

# --- 2. every literal source() target exists ----------------------------------
#
# Targets must exist, parse, and live inside the repository. source() of a
# computed path cannot be checked statically, so those are counted and shown
# rather than passed over silently.

note("== 2. source() target resolution")
literal <- 0L
dynamic <- 0L
for (p in names(parsed)) {
  for (e in parsed[[p]]) {
    walk(e, function(x) {
      if (is_call_to(x, "source") && length(x) >= 2) {
        arg <- x[[2]]
        if (is.character(arg) && length(arg) == 1) {
          literal <<- literal + 1L
          if (!file.exists(arg)) {
            fail(sprintf("%s: source(\"%s\") -> file does not exist", p, arg))
          } else if (inherits(tryCatch(parse(arg), error = function(e) e),
                              "error")) {
            fail(sprintf("%s: source(\"%s\") -> target does not parse", p, arg))
          } else if (substr(normalizePath(arg), 1, nchar(getwd())) != getwd()) {
            fail(sprintf("%s: source(\"%s\") -> target is outside the repository",
                         p, arg))
          }
        } else {
          dynamic <<- dynamic + 1L
        }
      }
      TRUE
    })
  }
}
note("   literal source() calls checked: ", literal,
     " | computed paths (not checkable): ", dynamic)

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

note("== 4. phiper API (", length(phiper_env), " versions)")
internal <- 0L
for (ver in names(phiper_env)) {
  scripts <- scripts_for_phiper(ver)

  res <- phiper_exports(ver)
  if (length(res$exports) == 0) {
    fail(sprintf(paste0("No exports for phiper %s: expected phiper_%s.tar.gz in ",
                        "the repository root or tools/phiper_%s_NAMESPACE"),
                 ver, ver, ver))
    next
  }

  calls <- lapply(scripts, function(p) qualified_calls(p, "::")[["phiper"]])
  names(calls) <- scripts
  used <- unique(unlist(calls))
  missing <- setdiff(used, res$exports)

  # phiper::: reaches objects that are deliberately not exported, so a NAMESPACE
  # cannot say whether they exist. They are counted so the reliance is visible.
  internal <- internal + length(unique(unlist(lapply(
    scripts, function(p) qualified_calls(p, ":::")[["phiper"]]))))

  note("   ", ver, " <- ", basename(res$source), " (", length(res$exports),
       " exports) | ", length(scripts), " scripts, ", length(used),
       " qualified calls, ", length(missing), " unresolved")

  for (f in sort(missing)) {
    where <- unlist(lapply(scripts, function(p) {
      if (f %in% calls[[p]]) where_used(p, paste0("phiper::", f)) else NULL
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

note("   phiper::: internal objects relied on (not verifiable): ", internal)

# A script outside every range would be silently unchecked.
for (p in script_paths) {
  if (is.na(phiper_version_of(p)) &&
      (length(qualified_packages(p)) > 0 || "phiper" %in% attached_packages(p))) {
    fail(sprintf("%s uses phiper but matches no phiper_env range", p))
  }
}

# --- 5. the documented container provides what the main pipeline needs --------
#
# The Dockerfile builds the environment README.md tells readers to use for
# R/01-32. A package the scripts load but the image never installs makes that
# environment a dead end, so the image's install list is checked against what
# the scripts actually declare.

note("== 5. Dockerfile inventory")
if (file.exists("Dockerfile")) {
  docker <- paste(readLines("Dockerfile", warn = FALSE), collapse = " ")
  # Package names reach the image as quoted strings: bare ("dplyr"), a GitHub
  # reference ("Polymerase3/phiperio"), or a source tarball path, so all three
  # spellings count.
  quoted <- unlist(regmatches(
    docker, gregexpr("(?<=['\"])[^'\"]+(?=['\"])", docker, perl = TRUE)))
  provided <- unique(c(quoted, basename(quoted),
                       sub("_[0-9.]+\\.tar\\.gz$", "", basename(quoted)),
                       rownames(installed.packages(
                         priority = c("base", "recommended")))))
  main <- scripts_for_phiper("0.2.6")
  needed <- used_packages(main)
  missing <- setdiff(needed, provided)
  note("   the main pipeline needs ", length(needed),
       " packages; the image is missing ", length(missing))
  for (m in sort(missing)) {
    users <- main[vapply(main, function(p) m %in% used_packages(p), logical(1))]
    fail(sprintf("Dockerfile does not install '%s', needed by %s", m,
                 paste(basename(users), collapse = ", ")))
  }
} else {
  fail("Dockerfile not found: cannot check the documented environment")
}

# --- 6. README documents every phiper version the checks rely on --------------

note("== 6. documented phiper versions")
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

}

# =============================================================================
# resolve suite
# =============================================================================

run_resolve <- function() {

# --- 7. every symbol a script calls resolves ----------------------------------
#
# This is the check that says a script will run rather than merely parse. For
# every function call, the name has to come from somewhere the script itself
# arranges: a definition in the file, a definition in a file it source()s
# (transitively), base R, or a package it attaches. Names bound as function
# formals or as locals inside a body count within that body only, which is what
# keeps argument names like `stat_fun` out of the report. Qualified pkg::fun()
# calls are checked against that package's exports, with phiper resolved from
# the NAMESPACE for the script's generation rather than from an installation.

base_pkgs <- c("base", "stats", "utils", "graphics", "grDevices", "methods",
               "tools", "parallel", "grid", "splines", "compiler", "datasets",
               "stats4")
base_names <- unique(c(ls(baseenv(), all.names = TRUE),
                       unlist(lapply(base_pkgs, function(p) {
                         tryCatch(getNamespaceExports(p),
                                  error = function(e) character(0))
                       }))))

exports_of <- local({
  cache <- list()
  function(pkg, ver = NA_character_) {
    if (pkg == "phiper" && !is.na(ver)) return(phiper_exports(ver)$exports)
    if (!is.null(cache[[pkg]])) return(cache[[pkg]])
    e <- tryCatch(getNamespaceExports(pkg), error = function(err) NULL)
    cache[[pkg]] <<- if (is.null(e)) character(0) else e
    cache[[pkg]]
  }
})

note("== 7. symbol resolution (", length(script_paths), " scripts)")

# Resolution reads exports out of installed packages, so anything a script says
# it needs has to be there or its functions would be reported as unresolved.
needed <- setdiff(used_packages(script_paths), "phiper")
absent <- needed[!vapply(needed, function(p) {
  isTRUE(requireNamespace(p, quietly = TRUE))
}, logical(1))]
if (length(absent) > 0) {
  fail(sprintf(paste0("symbol resolution needs every package the scripts use ",
                      "to be installed; missing: %s (install the output of: ",
                      "Rscript tools/check_scripts.R deps)"),
               paste(sort(absent), collapse = ", ")))
  return(invisible(NULL))
}

unresolved <- 0L
for (p in script_paths) {
  ver <- phiper_version_of(p)
  closure <- source_closure(p)
  from_files <- unique(unlist(lapply(closure, file_bindings)))
  pkgs <- unique(unlist(lapply(closure, attached_packages)))
  from_pkgs <- unique(unlist(lapply(pkgs, exports_of, ver = ver)))
  top <- unique(c(from_files, from_pkgs, base_names))

  seen <- character(0)
  visit <- function(expr, avail) {
    if (!is.call(expr)) return(invisible(NULL))
    head <- expr[[1]]
    hn <- if (is.name(head)) as.character(head) else ""

    if (hn == "function" && length(expr) >= 3) {
      formals_list <- as.list(expr[[2]])
      inner <- unique(c(avail, names(formals_list),
                        bound_names(expr[[3]], enter_functions = FALSE)))
      for (j in seq_along(formals_list)) {
        if (!identical(formals_list[[j]], quote(expr = ))) {
          visit(formals_list[[j]], inner)
        }
      }
      visit(expr[[3]], inner)
      return(invisible(NULL))
    }
    if (hn %in% c("::", ":::")) return(invisible(NULL))
    if (hn %in% c("$", "@")) {
      visit(expr[[2]], avail)
      return(invisible(NULL))
    }
    if (hn != "" && !(hn %in% avail)) seen <<- c(seen, hn)

    for (i in seq_along(expr)) {
      if (!identical(expr[[i]], quote(expr = ))) visit(expr[[i]], avail)
    }
    invisible(NULL)
  }
  for (e in parsed[[p]]) visit(e, top)

  for (nm in sort(unique(seen))) {
    unresolved <- unresolved + 1L
    owner <- script_paths[vapply(script_paths, function(q) {
      nm %in% file_bindings(q)
    }, logical(1))]
    hint <- if (length(owner)) {
      sprintf(" -- defined in %s, which %s does not source()",
              paste(owner, collapse = ", "), basename(p))
    } else {
      " -- no definition, source() or attached package provides it"
    }
    fail(sprintf("%s calls %s()%s [%s]", p, nm, hint, where_used(p, nm)))
  }

  # Qualified calls have to exist in the named package: `::` among its exports,
  # `:::` anywhere in its namespace. phiper is reported by check 4 instead,
  # which has the version context.
  for (op in c("::", ":::")) {
    calls <- qualified_calls(p, op)
    for (pkg in names(calls)) {
      if (pkg == "phiper") next
      objects <- if (op == "::") {
        exports_of(pkg, ver = ver)
      } else {
        tryCatch(ls(getNamespace(pkg), all.names = TRUE),
                 error = function(e) character(0))
      }
      if (length(objects) == 0) next
      for (fn in setdiff(calls[[pkg]], objects)) {
        unresolved <- unresolved + 1L
        fail(sprintf("%s: %s%s%s() does not exist in %s [%s]", p, pkg, op, fn,
                     pkg, where_used(p, paste0(pkg, op, fn))))
      }
    }
  }
}
note("   unresolved symbols: ", unresolved)

# --- 8. the shared helper scripts evaluate ------------------------------------
#
# These are the files other scripts source(), so a top-level error in one takes
# the whole pipeline down. They are the only scripts that can be run without the
# dataset, which is not in the repository.

note("== 8. helper scripts evaluate")
helpers <- unique(unlist(lapply(script_paths, source_targets)))
helpers <- sort(helpers[helpers %in% script_paths])
for (h in helpers) {
  res <- tryCatch({
    env <- new.env(parent = globalenv())
    suppressWarnings(suppressMessages(sys.source(h, envir = env)))
    NULL
  }, error = function(e) e)
  if (!is.null(res)) {
    fail(sprintf("%s does not evaluate: %s", h, conditionMessage(res)))
  }
}
note("   evaluated: ", length(helpers), " helper scripts")

}

# =============================================================================

parse_all()
if (mode %in% c("all", "static")) run_static()
if (mode %in% c("all", "resolve") && length(parsed) == length(script_paths)) {
  run_resolve()
}

cat("\n")
if (length(failures) == 0) {
  cat("All checks passed.\n")
  quit(status = 0)
}
cat("FAILED (", length(failures), " problem(s)):\n", sep = "")
for (f in failures) cat("  - ", f, "\n", sep = "")
quit(status = 1)
