## Multi mode reads each replicate's fire sizes either from the CSV files `outputsDF` lists (as LandWeb runs it)
## or from the parquet partition in each replicate directory. Both routes, and the order the replicates are
## given in, must give the same tables; and a replicate's fire sizes count for the replicate whose directory
## they are in.

## The fire regime and fire per block tables multi mode wrote under `out`, in a fixed row order.
multiTables <- function(out) {
  lapply(c(regime = "fireRegime", blocks = "fireBlocks"), function(x) {
    d <- as.data.frame(data.table::fread(file.path(out, paste0("burnSummaries_", x, ".csv"))))
    d <- d[do.call(order, unname(d[intersect(c("source", "rep", "block"), names(d))])), , drop = FALSE]
    rownames(d) <- NULL
    d
  })
}

test_that("the CSV and parquet routes, and the order of the replicates, give the same tables", {
  mods <- writeLandMineStandIn(withr::local_tempdir())
  out <- file.path(testPaths$outputPath, "multi-routes")
  runSingleRep(file.path(out, "rep01"), rep = 1L, fires = TRUE, mods = mods)
  runSingleRep(file.path(out, "rep02"), rep = 2L, fires = FALSE, mods = mods)

  ## the stand-in's fire sizes and burn maps describe the same fires
  expect_no_warning(runMulti(out, reps = 1:2, plots = NA_character_), class = "burnSummariesBurnTotals")
  parquet <- multiTables(out)
  csvSim <- runMulti(out, reps = 1:2, outputsDF = repOutputs(out, 1:2), plots = NA_character_)
  csv <- multiTables(out)
  reversedSim <- runMulti(out, reps = c(2L, 1L), plots = NA_character_)
  reversed <- multiTables(out)

  expect_identical(csv, parquet)
  expect_identical(reversed, parquet)
  sim <- parquet$regime[parquet$regime$source == "simulated", ]
  expect_identical(sim$nFires, c(4L, 0L)) ## one fire a year in replicate 1, none in 2

  ## both routes name the replicate directories by replicate id, which the fire sizes are tagged with:
  ## dirnamesFromSet() (outputsDF) in id order, the directory route in the order of `reps`
  repDirsOf <- function(s) s@.xData$.modObjs$burnSummaries$repDirs
  expect_identical(names(repDirsOf(csvSim)), c("1", "2"))
  expect_identical(basename(unname(repDirsOf(csvSim))), c("rep01", "rep02"))
  expect_identical(names(repDirsOf(reversedSim)), c("2", "1"))
})

## The all-replicates CSV as multi mode wrote it through 2.0.1.9004: every replicate's table, read the way the route
## reads it and tagged with its replicate, bound by rbindlist(fill = TRUE) and written by fwrite() at once.
allRepsBound <- function(parts) {
  f <- tempfile(fileext = ".csv")
  on.exit(unlink(f))
  data.table::fwrite(data.table::rbindlist(Filter(Negate(is.null), parts), use.names = TRUE, fill = TRUE), f)
  readLines(f)
}

test_that("both routes write the all-replicates CSV that binding every replicate's table wrote", {
  mods <- writeLandMineStandIn(withr::local_tempdir())
  out <- file.path(testPaths$outputPath, "multi-allReps")
  runSingleRep(file.path(out, "rep01"), rep = 1L, fires = TRUE, mods = mods)
  runSingleRep(file.path(out, "rep02"), rep = 2L, fires = FALSE, mods = mods) ## no parquet; a CSV with no rows
  runSingleRep(file.path(out, "rep03"), rep = 3L, fires = TRUE, mods = mods)
  reps <- 1:3
  dirs <- stats::setNames(file.path(out, sprintf("rep%02d", reps)), reps)
  allReps <- file.path(out, "burnSummaries_fireSizes_allReps.csv")

  ## the parquet route
  parquet <- lapply(reps, function(r) {
    ds <- fireregimetools::open_burn_dataset(file.path(dirs[[r]], "burnSummaries_fireSizes"))
    if (!is.null(ds)) SpaDES.core::tagReplicate(data.table::as.data.table(dplyr::collect(ds)), r, col = "rep")
  })
  expect_null(parquet[[2]])
  runMulti(out, reps = reps, plots = NA_character_)
  expect_identical(readLines(allReps), allRepsBound(parquet))
  read <- repFireSizesReader(dirs, reps, FALSE, NULL)
  expect_identical(lapply(seq_along(reps), read), parquet)
  new <- withr::local_tempfile(fileext = ".csv")
  writeAllReps(read, reps, summariseReplicates(read, reps, c(0, 4), c(0, 4), 1L, 1, "test")$columns, new)
  expect_identical(readLines(new), allRepsBound(parquet))

  ## the CSV route (`outputsDF`)
  csv <- lapply(reps, function(r) {
    SpaDES.core::tagReplicate(data.table::fread(file.path(dirs[[r]], "burnSummaries_fireSizes.csv")), r, col = "rep")
  })
  expect_identical(nrow(csv[[2]]), 0L)
  runMulti(out, reps = reps, outputsDF = repOutputs(out, reps), plots = NA_character_)
  expect_identical(readLines(allReps), allRepsBound(csv))
  ## the replicate directories as multi mode names them from `outputsDF`
  files <- repOutputs(out, reps)$file
  read <- repFireSizesReader(stats::setNames(dirname(files[basename(files) == "burnSummaries_fireSizes.csv"]), reps),
                             reps, TRUE, files)
  expect_identical(lapply(seq_along(reps), read), csv)
  writeAllReps(read, reps, summariseReplicates(read, reps, c(0, 4), c(0, 4), 1L, 1, "test")$columns, new)
  expect_identical(readLines(new), allRepsBound(csv))
})

test_that("fire sizes tagged with another replicate's number stop multi mode", {
  mods <- writeLandMineStandIn(withr::local_tempdir())
  out <- file.path(testPaths$outputPath, "multi-wrongRep")
  ## a single-mode run in rep01 that was told it was replicate 2
  runSingleRep(file.path(out, "rep01"), rep = 2L, fires = TRUE, mods = mods)
  expect_error(runMulti(out, reps = 1L, plots = NA_character_), "rows for replicate 2 in the outputs of replicate 1")
})

test_that("a burn map that does not match the fire sizes warns, naming the replicate", {
  mods <- writeLandMineStandIn(withr::local_tempdir())
  out <- file.path(testPaths$outputPath, "multi-burnTotals")
  runSingleRep(file.path(out, "rep01"), rep = 1L, fires = TRUE, mods = mods)
  f <- file.path(out, "rep01", "burnMap_year4.tif")
  b <- terra::rast(f)
  v <- terra::values(b, mat = FALSE)
  v[2] <- 3 ## burns the fire sizes do not have
  terra::writeRaster(terra::rast(b, vals = v), f, overwrite = TRUE)
  expect_warning(
    runMulti(out, reps = 1L, plots = NA_character_),
    "1 \\(4 from fire sizes, 7 on the burn map\\)",
    class = "burnSummariesBurnTotals"
  )
})
