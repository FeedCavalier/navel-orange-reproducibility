args <- commandArgs(trailingOnly = TRUE)
targets <- c("king", "chr7", "all")
target <- if (length(args)) args[1] else "king"
if (length(args) > 1 || !target %in% targets)
    stop("Usage: Rscript --vanilla run.R [king|chr7|all]")
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1]), fixed = TRUE)
root <- dirname(normalizePath(script_path, mustWork = TRUE))
script <- function(name) file.path(root, "scripts", name)
out <- file.path(root, "results")
run <- function(name, working_dir, args = character()) {
    dir.create(working_dir, recursive = TRUE, showWarnings = FALSE)
    previous <- setwd(working_dir)
    on.exit(setwd(previous))
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      shQuote(c("--vanilla", script(name), args)))
    if (status != 0L) stop(name, " failed (exit ", status, ")")
}
if (target %in% c("chr7", "all")) {
    input <- file.path(root, "inputs", "chr7")
    required <- read.delim(file.path(root, "data", "chr7_required_files.tsv"))
    missing <- required$filename[!file.exists(file.path(input, required$filename))]
    if (length(missing))
        stop("Missing ", length(missing), " Chr7 SNP files in inputs/chr7/. ",
             "See data/chr7_required_files.tsv. First missing files: ",
             paste(head(missing), collapse = ", "))
}
if (target %in% c("king", "all")) {
    king <- file.path(out, "king")
    run("KING7947_AE.R", king)
    run("export_king_inputs.R", king, script("KING7947_AE.R"))
    run("Boxplots.R", king)
}
if (target %in% c("chr7", "all")) {
    chr7 <- file.path(out, "chr7")
    dir.create(file.path(chr7, "data"), recursive = TRUE, showWarnings = FALSE)
    map <- file.path(root, "data", "provided", "Sample_map.tsv")
    stopifnot(file.copy(map, chr7, overwrite = TRUE))
    stopifnot(all(file.copy(file.path(input, required$filename),
                           file.path(chr7, "data"), overwrite = TRUE)))
    run("Fig4e_analysis.R", chr7, chr7)
    run("Fig4e_plots.R", chr7, chr7)
    run("plot_chr7_53.R", chr7, c(chr7, file.path(chr7, "figures")))
}
