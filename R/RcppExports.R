LocAvg <- function(NonZeroCell, NonZeroGene, pc, b, Th) {
    .Call(`_bIbW_LocAvg`, NonZeroCell, NonZeroGene, pc, b, Th)
}
