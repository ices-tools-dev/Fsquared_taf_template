# utilities_software.R - Load and check the pinned FLR packages
# Fsquared_taf_template/utilities_software.R

# Distributed under the terms of the EUPL-1.2

# read_software_bib {{{

# Parse boot/SOFTWARE.bib into package, version and GitHub sha
read_software_bib <- function(bib = file.path("boot", "SOFTWARE.bib")) {

  if (!file.exists(bib))
    stop("Cannot find ", bib, ". Run scripts from the template root folder.")

  txt <- readLines(bib, warn = FALSE)
  txt <- txt[!grepl("^\\s*%", txt)]

  keys <- sub("^\\s*@\\w+\\{([^,]+),.*$", "\\1",
    grep("^\\s*@\\w+\\{", txt, value = TRUE))
  field <- function(name) {
    x <- grep(paste0("^\\s*", name, "\\s*="), txt, value = TRUE)
    sub(paste0("^\\s*", name, "\\s*=\\s*\\{([^}]*)\\}.*$"), "\\1", x)
  }
  version <- field("version")
  source <- field("source")

  if (length(unique(c(length(keys), length(version), length(source)))) != 1)
    stop("Every entry in ", bib, " needs both 'version' and 'source' fields")

  data.frame(package = keys, version = version,
    repo = sub("@.*$", "", source),
    sha = ifelse(grepl("@", source), sub("^.*@", "", source), NA_character_),
    stringsAsFactors = FALSE)
}
# }}}

# check_fsquared_software {{{

#' Compare installed FLR packages against the pins in boot/SOFTWARE.bib
#'
#' Status per package:
#'   pinned   installed from the pinned commit (exact)
#'   same     same version number, different or unknown commit
#'   newer    newer version than pinned: usually fine, but not validated
#'   older    older than pinned: ERROR, update the package
#'   missing  not installed: ERROR
#'
#' @param bib path to SOFTWARE.bib
#' @param stop_on_error stop() if any package is older or missing
#' @return invisibly, a data.frame with one row per package
check_fsquared_software <- function(bib = file.path("boot", "SOFTWARE.bib"),
  stop_on_error = TRUE, quiet = FALSE) {

  pins <- read_software_bib(bib)
  bootlib <- file.path("boot", "library")

  res <- do.call(rbind, lapply(seq_len(nrow(pins)), function(i) {
    p <- pins[i, ]
    lib <- if (dir.exists(file.path(bootlib, p$package))) bootlib else NULL
    desc <- suppressWarnings(packageDescription(p$package, lib.loc = lib))
    if (!is.list(desc)) {
      inst <- NA_character_; sha <- NA_character_; status <- "missing"
    } else {
      inst <- desc$Version
      sha <- if (is.null(desc$RemoteSha)) NA_character_ else desc$RemoteSha
      cmp <- utils::compareVersion(inst, p$version)
      status <- if (!is.na(sha) && !is.na(p$sha) &&
        startsWith(sha, p$sha)) "pinned" else if (cmp == 0) "same" else
        if (cmp > 0) "newer" else "older"
    }
    data.frame(package = p$package, pinned_version = p$version,
      pinned_sha = p$sha, installed_version = inst,
      installed_sha = substr(sha, 1, 7),
      library = if (is.null(lib)) "user" else "boot/library",
      status = status, stringsAsFactors = FALSE)
  }))

  if (!quiet) {
    message("Fsquared software check (boot/SOFTWARE.bib):")
    print(res[, c("package", "pinned_version", "installed_version",
      "library", "status")], row.names = FALSE)
  }

  bad <- res$status %in% c("older", "missing")
  if (any(bad) && stop_on_error)
    stop("Packages missing or older than validated: ",
      paste(res$package[bad], collapse = ", "),
      ". See 'Installation' in README.md.", call. = FALSE)
  if (any(res$status == "newer") && !quiet)
    warning("Packages newer than the validated versions: ",
      paste(res$package[res$status == "newer"], collapse = ", "),
      ". Results may differ from the validated template.", call. = FALSE)

  invisible(res)
}
# }}}

# load_fsquared_packages {{{

#' Attach packages, preferring the pinned copies in boot/library
#'
#' If taf.boot(software=TRUE) has been run, packages are loaded from
#' boot/library, with the exact pinned versions; otherwise from the user library.
load_fsquared_packages <- function(pkgs) {
  bootlib <- file.path("boot", "library")
  if (dir.exists(bootlib) && !(normalizePath(bootlib) %in%
    normalizePath(.libPaths())))
    .libPaths(c(bootlib, .libPaths()))
  for (p in pkgs)
    tryCatch(suppressPackageStartupMessages(do.call(library,
      list(p, character.only = TRUE))), error = .stop_version_clash)
  invisible(pkgs)
}

#' Packages loaded in this session in a version other than the one first
#' found in .libPaths() (e.g. an older copy loaded before boot/library was
#' put first, with two copies installed in different libraries)
version_clashes <- function() {
  ns <- loadedNamespaces()
  out <- lapply(ns, function(p) {
    # lib.loc given, so the libraries are searched, not the loaded namespace
    path <- find.package(p, lib.loc = .libPaths(), quiet = TRUE)
    if (!length(path)) return(NULL)
    disk <- packageDescription(p, lib.loc = dirname(path[1]))$Version
    loaded <- getNamespaceVersion(p)[[1]]
    if (identical(disk, loaded)) return(NULL)
    data.frame(package = p, loaded = loaded,
      loaded_from = getNamespaceInfo(p, "path"), needed = disk,
      needed_from = path[1])
  })
  do.call(rbind, out)
}

# Error handler for library(): replace R's "cannot be unloaded" error by a
# plain message when the cause is a version clash; other errors pass through
.stop_version_clash <- function(e) {
  clash <- version_clashes()
  if (is.null(clash) || !grepl("unload", conditionMessage(e)))
    stop(e)
  stop("These packages are already loaded in this R session in a version ",
    "other than the one the template needs", ":", "\n",
    paste0("  ", clash$package, " ", clash$loaded, " (", clash$loaded_from,
      "), needs ", clash$needed, " (", clash$needed_from, ")",
      collapse = "\n"),
    "\nR cannot replace a loaded package that other packages use. Restart R ",
    "(RStudio: Session > Restart R, with 'Restore .RData' off), load no FLR ",
    "packages by hand, and run again. To stop it happening, keep one copy ",
    "of each package: remove the older one with remove.packages(pkg, lib = ",
    "<its library>). See docs/troubleshooting.md.", call. = FALSE)
}
# }}}
