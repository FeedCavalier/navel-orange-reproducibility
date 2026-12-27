args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
expressions <- parse(args[1])
mapping <- c(pair_data = "Pairs7947.tsv", test_data = "Tests.tsv")
for (variable in names(mapping)) {
    match <- Filter(function(x) {
        is.call(x) && identical(x[[1]], as.name("=")) &&
            identical(x[[2]], as.name(variable))
    }, as.list(expressions))
    stopifnot(length(match) == 1L, is.character(match[[1]][[3]]))
    data <- match[[1]][[3]]
    stopifnot(nrow(read.delim(text = data)) ==
              if (variable == "pair_data") 5151L else 35L)
    cat(data, file = mapping[[variable]])
}
