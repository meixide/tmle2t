library(testthat)
## testthat loads waldo lazily; with some library versions (e.g. R 4.3.2) waldo
## only loads if glue is already loaded, which made R CMD check fail. Load both first.
for (ns in c("glue", "waldo")) invisible(loadNamespace(ns))
library(tmle2t)
test_check("tmle2t")
