# Secondary check only. Use the same bootstrap draws as 04.
local({
  old <- options(mgip.sparse.check=TRUE)
  on.exit(options(old),add=TRUE)
  source("R/04_gformula_raowu_bootstrap.R",local=TRUE)
})
