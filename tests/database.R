library(scLRcomm)

# Repeated evidence for one directed pair should leave a single row. A gene
# shared across pairs, self-binding, and the reverse direction remain valid.
records <- data.frame(Gene_secreted = c(" L1 ", "L1", "L1", "A", "B", "A", NA, " "),
                      Gene_receptor = c("R1", "R1", "R2 ", "B", "A", "A", "X", "X"))
expected <- data.frame(ligand = c("L1", "L1", "A", "B", "A"),
                       receptor = c("R1", "R2", "B", "A", "A"),
                       stringsAsFactors = FALSE)
stopifnot(identical(scLRcomm:::flyphone_pairs(records), expected))
