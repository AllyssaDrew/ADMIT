# Renders the two vignettes to GitHub-flavored Markdown in docs/, with their output and figures, so that
# they can be read on GitHub without installing the package. Run from the package root after a change
# to a vignette:  Rscript dev/render_docs.R
P <- normalizePath(".")
lib <- tempfile("admitlib"); dir.create(lib)
install.packages(P, repos = NULL, type = "source", lib = lib, quiet = TRUE)
.libPaths(c(lib, .libPaths()))
dir.create(file.path(P, "docs"), showWarnings = FALSE)
for (v in c("admit", "calibrated-adm")) {
  src <- file.path(P, "docs", paste0(v, ".Rmd"))
  file.copy(file.path(P, "vignettes", paste0(v, ".Rmd")), src, overwrite = TRUE)
  rmarkdown::render(src, output_format = rmarkdown::github_document(html_preview = FALSE), quiet = TRUE)
  file.remove(src)
}
print(list.files(file.path(P, "docs"), recursive = TRUE))
