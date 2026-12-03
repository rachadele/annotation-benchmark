# Path defaults for this repo. Values come from config/paths.env; an environment variable with the
# same name overrides the file. Source with: source(file.path(<repo root>, "lib", "repo_paths.R"))
repo_paths_file <- normalizePath(file.path(dirname(sys.frame(1)$ofile), "..", "config", "paths.env"))
repo_path <- function(key) {
  value <- Sys.getenv(key, unset = "")
  if (nzchar(value)) return(value)
  lines <- trimws(readLines(repo_paths_file, warn = FALSE))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#") & grepl("=", lines, fixed = TRUE)]
  keys <- trimws(sub("=.*$", "", lines))
  vals <- trimws(sub("^[^=]*=", "", lines))
  if (!key %in% keys) stop(key, " is not set in the environment or in ", repo_paths_file)
  vals[match(key, keys)]
}
