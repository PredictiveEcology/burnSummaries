## Multi mode reads, checks and summarises one replicate's fire sizes at a time, sums the burn maps as it reads
## them, and draws the fire-size figures from counts of fires by size. Through 2.0.1.9004 it bound every
## replicate's fire sizes into one table, held several copies of it and a stack of every burn map, and drew the
## figures from one row per fire, so its memory grew with the number of fires. The outputs must not change: the
## functions below are the implementations through 2.0.1.9004, kept as the references the new code must reproduce.

simulatedFireRegimeOld <- function(fireSizes, reps, simTimes, pixelHa, period = simTimes) {
  nYears <- period[2] - period[1]
  inPeriod <- as.numeric(fireSizes$year) > period[1] & as.numeric(fireSizes$year) <= period[2]
  do.call(rbind, lapply(reps, function(r) {
    s <- as.numeric(fireSizes$simSize[fireSizes$rep == r & inPeriod])
    s <- s[s > 0]
    data.frame(source = "simulated", rep = r, firstYear = period[1], lastYear = period[2],
               nFires = length(s), areaBurnedHaPerYear = sum(s) * pixelHa / nYears,
               largestFireHa = if (length(s)) max(s) * pixelHa else 0)
  }))
}

checkBurnTotalsOld <- function(fireSizes, burnMapTotals) {
  reps <- as.integer(names(burnMapTotals))
  fromFires <- vapply(reps, function(r) {
    sum(as.numeric(fireSizes$simSize[fireSizes$rep %in% r]), na.rm = TRUE)
  }, numeric(1))
  out <- data.frame(rep = reps, fireSizes = fromFires, burnMap = unname(as.numeric(burnMapTotals)))
  bad <- out[out$fireSizes != out$burnMap, ]
  if (nrow(bad)) {
    warning(warningCondition(paste0(
      "burnSummaries: the fire sizes and the burn map count different burns for replicate(s) ",
      paste(sprintf("%d (%g from fire sizes, %g on the burn map)", bad$rep, bad$fireSizes, bad$burnMap),
            collapse = "; "),
      ". The fire-regime tables use the fire sizes; the burn maps use the burn map."
    ), class = "burnSummariesBurnTotals"))
  }
  invisible(out)
}

firesFromPiecesOld <- function(fireSizes) {
  dt <- data.table::copy(data.table::as.data.table(fireSizes)) ## the columns are converted below, by reference
  for (col in c("fireID", "targetSize", "expSize")) {
    if (!col %in% names(dt)) data.table::set(dt, j = col, value = NA_real_)
  }
  dt[, `:=`(simSize = as.numeric(simSize), expSize = as.numeric(expSize), targetSize = as.numeric(targetSize))]
  keys <- c(intersect(c("simArea", "rep"), names(dt)), "year", "fireID")
  pieces <- dt[!is.na(fireID), list(simSize = sum(simSize), expSize = sum(expSize),
                                    targetSize = targetSize[1], nPieces = .N), by = keys]
  whole <- dt[is.na(fireID), c(keys, "simSize", "expSize", "targetSize"), with = FALSE]
  whole[, nPieces := 1L]
  data.table::rbindlist(list(pieces, whole), use.names = TRUE)
}

## FireSummaries() through 2.0.1.9004, from the replicates' tables (`parts`, NULL for a replicate with none) to the
## all-replicates CSV, the burn totals check and the simulated fire regime and fire per block tables.
fireSummariesOld <- function(parts, reps, simTimes, period, blockYears, pixelHa, burnMapTotals, file) {
  parts <- Filter(Negate(is.null), unname(parts))
  fireSizes <- if (length(parts) == 0L) {
    data.table::data.table(
      simArea = character(0), rep = integer(0), year = character(0), simSize = integer(0),
      expSize = integer(0), fireID = integer(0), attempt = integer(0), targetSize = numeric(0),
      replicate = integer(0)
    )
  } else {
    data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
  }
  checkFireYears(fireSizes$year)
  totals <- checkBurnTotalsOld(fireSizes, stats::setNames(burnMapTotals, reps))
  data.table::fwrite(fireSizes, file)
  fires <- firesFromPiecesOld(fireSizes)
  list(
    totals = totals,
    regime = simulatedFireRegimeOld(fires, reps, simTimes, pixelHa, period),
    blocks = fireBlockTable(fires, reps, simTimes, blockYears, pixelHa),
    fires = fires
  )
}

## The burn maps of InitMulti() through 2.0.1.9004: every replicate's mean annual burn map held, stacked and summed.
meanBurnMapOld <- function(files, reps, flammableMap, nYears) {
  burnReps <- Map(rep = reps, fbm = files, function(rep, fbm) {
    cumulBurnMap <- terra::rast(fbm)
    terra::compareGeom(cumulBurnMap, flammableMap, res = TRUE)
    list(rate = cumulBurnMap / nYears,
         total = sum(terra::values(cumulBurnMap, mat = FALSE), na.rm = TRUE))
  })
  burnMaps <- lapply(burnReps, `[[`, "rate") |>
    terra::rast() |>
    terra::app(sum, na.rm = TRUE)
  list(map = burnMaps / length(reps), burnTotals = vapply(burnReps, `[[`, numeric(1), "total"))
}

## The fire-size figures of plotFun() through 2.0.1.9004, from one row per fire (`fires`, firesFromPieces()).
fireSizePlotsOld <- function(fires, pixelSizeHa, studyAreaName) {
  out <- list(histSim = NULL, histExp = NULL, expVsSim = NULL, expVsSimHex = NULL)
  subsetDT <- fires[simArea == studyAreaName & (simSize > 0 | targetSize > 0), ]
  fireModelUsesTargetSize <- isFALSE(all(is.na(subsetDT$targetSize)))
  if (isTRUE(fireModelUsesTargetSize)) {
    subsetDT[, expSizeHa := targetSize * pixelSizeHa]
  } else if (isFALSE(all(is.na(subsetDT$expSize)))) {
    message("no target fire sizes (`targetSize`, LandMine >= 1.0.13); skipping the expected fire-size plots")
  }
  subsetDT[, simSizeHa := simSize * pixelSizeHa]
  out$histSim <- fireregimetools::fire_size_histogram(
    subsetDT, size_col = "simSizeHa", size_unit = "ha",
    title = paste("Total simulated number and size of fires in", studyAreaName)
  )
  if (isTRUE(fireModelUsesTargetSize)) {
    out$histExp <- fireregimetools::fire_size_histogram(
      subsetDT, size_col = "expSizeHa", size_unit = "ha",
      title = paste("Total expected number and size of fires in", studyAreaName)
    )
    out$expVsSim <- ggplot2::ggplot(subsetDT, ggplot2::aes(x = expSizeHa, y = simSizeHa)) +
      ggplot2::geom_smooth(method = lm) +
      ggplot2::scale_x_continuous(limits = c(0, NA)) +
      ggplot2::scale_y_continuous(limits = c(0, NA)) +
      ggplot2::xlab("Expected fire size (ha)") +
      ggplot2::ylab("Simulated fire size (ha)") +
      ggplot2::ggtitle(paste("Expected vs. simulated fire sizes in", studyAreaName)) +
      ggplot2::theme_bw() +
      ggplot2::geom_abline(slope = 1, lty = "dotted")
    out$expVsSimHex <- ggplot2::ggplot(subsetDT, ggplot2::aes(x = expSizeHa, y = simSizeHa)) +
      ggplot2::geom_hex(bins = 50) +
      ggplot2::xlab("Expected fire size (ha)") +
      ggplot2::ylab("Simulated fire size (ha)") +
      ggplot2::ggtitle(paste("Expected vs. simulated fire sizes in", studyAreaName)) +
      ggplot2::theme_bw() +
      ggplot2::geom_abline(slope = 1, lty = "dotted")
  }
  out
}

## Replicates as multi mode reads them (a fresh table on each read, as from disk), in `reps` order:
## - 1: LandMine rows: a fire in three pieces, fires of size 0 (one with a target size), years on the block edges
##   (0, 10, 20, 30 with 10-year blocks), years outside the run (0, 31, -5), a large round size (100000, which
##   prints as 1e+05 once the column is double), `year` as text;
## - 2: no partition (no fires);
## - 3: no rows (a fire-free replicate's CSV, read with no types);
## - 4: `simSize` and `expSize` stored as double, and a column the others lack;
## - 5: scfm rows: no fireID, no target size.
repTables <- function() {
  list(
    data.table::data.table(
      simArea = "test", rep = 1L,
      year = c("0", "1", "1", "1", "1", "10", "11", "20", "30", "31", "-5", "15"),
      simSize = c(4L, 6L, 3L, 1L, 0L, 2L, 100000L, 7L, 5L, 9L, 9L, 0L),
      expSize = c(4L, 6L, 3L, 1L, 0L, 2L, 100000L, 7L, 5L, 9L, 9L, 0L),
      fireID = c(1L, 1L, 1L, 1L, 2L, 1L, 1L, 1L, 1L, 1L, 1L, 3L),
      attempt = c(1L, 1L, 2L, 2L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L),
      targetSize = c(4, 10, 10, 10, 2, 2, 100000, 8, 5, 9, 9, 6),
      replicate = 1L
    ),
    NULL,
    data.table::data.table(simArea = logical(0), rep = logical(0), year = logical(0), simSize = logical(0)),
    data.table::data.table(
      simArea = "test", rep = 4L, year = c("2", "12", "29"),
      simSize = c(3, 0, 11), expSize = c(3, 0, 11),
      fireID = 1:3, attempt = 1L, targetSize = c(3, 1, 12), replicate = 4L, extra = "x"
    ),
    data.table::data.table(
      simArea = "test", rep = 5L, year = c("3", "3", "25"),
      simSize = c(2L, 5L, 1L), expSize = NA_integer_
    )
  )
}

readerOf <- function(tables) function(i) data.table::copy(tables[[i]])

test_that("one replicate at a time gives the tables, the CSV and the burn check that binding them all gave", {
  tables <- repTables()
  reps <- seq_along(tables)
  burnMapTotals <- c(39 + 100000, 0, 0, 14, 8) ## replicate 1 is off by 7 (100046 burned), to raise the warning
  for (period in list(c(0, 30), c(10, 30))) {
    for (blockYears in c(10, 5)) {
      old <- withr::local_tempfile(fileext = ".csv")
      new <- withr::local_tempfile(fileext = ".csv")
      expect_warning(
        ref <- fireSummariesOld(tables, reps, c(0, 30), period, blockYears, 6.25, burnMapTotals, old),
        class = "burnSummariesBurnTotals"
      )
      got <- summariseReplicates(readerOf(tables), reps, c(0, 30), period, blockYears, 6.25, "test")
      writeAllReps(readerOf(tables), reps, got$columns, new)
      expect_identical(got$regime, ref$regime)
      expect_identical(got$blocks, ref$blocks)
      expect_identical(readLines(new), readLines(old))
      ## replicate 4's double `simSize` makes the column double, and replicate 1's 100000 prints as 1e+05
      expect_true("1e+05" %in% read.csv(new, colClasses = "character")$simSize)
      expect_identical(
        conditionMessage(tryCatch(checkBurnTotals(got$fireTotals, stats::setNames(burnMapTotals, reps)),
                                  warning = identity)),
        conditionMessage(tryCatch(checkBurnTotalsOld(ref$fires, stats::setNames(burnMapTotals, reps)),
                                  warning = identity))
      )
      expect_identical(
        suppressWarnings(checkBurnTotals(got$fireTotals, stats::setNames(burnMapTotals, reps))),
        ref$totals
      )
    }
  }
})

test_that("the replicates' order, and replicates with one column type, give the same results", {
  tables <- repTables()[c(5, 1, 2)]
  tables[[1]]$expSize <- NULL ## a column only some replicates have
  reps <- c(5L, 1L, 2L)
  old <- withr::local_tempfile(fileext = ".csv")
  new <- withr::local_tempfile(fileext = ".csv")
  ref <- suppressWarnings(fireSummariesOld(tables, reps, c(0, 30), c(0, 30), 10, 1, c(8, 100039, 0), old))
  got <- summariseReplicates(readerOf(tables), reps, c(0, 30), c(0, 30), 10, 1, "test")
  writeAllReps(readerOf(tables), reps, got$columns, new)
  expect_identical(got$regime, ref$regime)
  expect_identical(got$blocks, ref$blocks)
  expect_identical(readLines(new), readLines(old))
  expect_true("100000" %in% read.csv(new, colClasses = "character")$simSize) ## integer throughout
})

test_that("with no replicate to read, the CSV has the columns of a replicate with fires", {
  tables <- list(NULL, NULL)
  old <- withr::local_tempfile(fileext = ".csv")
  new <- withr::local_tempfile(fileext = ".csv")
  ref <- fireSummariesOld(tables, 1:2, c(0, 30), c(0, 30), 10, 1, c(0, 0), old)
  got <- summariseReplicates(readerOf(tables), 1:2, c(0, 30), c(0, 30), 10, 1, "test")
  writeAllReps(readerOf(tables), 1:2, got$columns, new)
  expect_identical(readLines(new), readLines(old))
  expect_identical(got$regime, ref$regime)
  expect_identical(got$blocks, ref$blocks)
  expect_identical(nrow(got$sizeCounts), 0L)
  expect_no_warning(checkBurnTotals(got$fireTotals, c(`1` = 0, `2` = 0)))
})

test_that("a year that is not a number stops the first pass", {
  tables <- repTables()
  tables[[4]]$year[2] <- "year12"
  expect_error(
    summariseReplicates(readerOf(tables), seq_along(tables), c(0, 30), c(0, 30), 10, 1, "test"),
    "year12"
  )
})

test_that("a reader that returns the table the first pass converted stops the CSV", {
  ## the first pass converts each table in place; a reader that hands the same object back changes its types
  ## (LandMine rows) or adds columns no replicate had (scfm rows: fireID and targetSize)
  for (tables in list(repTables()[1], repTables()[5])) {
    cached <- function(i) tables[[i]]
    got <- summariseReplicates(cached, 1L, c(0, 30), c(0, 30), 10, 1, "test")
    expect_error(
      writeAllReps(cached, 1L, got$columns, withr::local_tempfile(fileext = ".csv")),
      "differ from the table the first pass read.*new table on each call"
    )
  }
  expect_error(
    writeAllReps(cached, 1L, got$columns, withr::local_tempfile(fileext = ".csv")),
    "columns the others lack: fireID, targetSize"
  )
})

test_that("simulatedFireRegime() and checkBurnTotals() in one pass give what a pass per replicate gave", {
  fires <- firesFromPiecesOld(data.table::rbindlist(repTables(), use.names = TRUE, fill = TRUE))
  for (reps in list(1:5, c(4L, 1L, 6L), 1L, integer(0))) {
    for (period in list(c(0, 30), c(1, 20))) {
      expect_identical(
        simulatedFireRegime(fires, reps, c(0, 30), 2.5, period),
        simulatedFireRegimeOld(fires, reps, c(0, 30), 2.5, period)
      )
    }
    ## year as text, as the bound table has it
    expect_identical(
      simulatedFireRegime(data.table::rbindlist(repTables(), fill = TRUE), reps, c(0, 30), 1),
      simulatedFireRegimeOld(data.table::rbindlist(repTables(), fill = TRUE), reps, c(0, 30), 1)
    )
    if (length(reps)) {
      totals <- stats::setNames(as.numeric(seq_along(reps)), reps)
      expect_identical(
        suppressWarnings(checkBurnTotals(fires, totals)),
        suppressWarnings(checkBurnTotalsOld(fires, totals))
      )
    }
  }
})

test_that("firesFromPieces() without the copy gives the same fires, converting its input in place", {
  for (fs in list(data.table::rbindlist(repTables(), use.names = TRUE, fill = TRUE), repTables()[[1]], repTables()[[5]])) {
    ref <- firesFromPiecesOld(fs)
    expect_identical(firesFromPieces(fs), ref)
    expect_identical(firesFromPieces(data.table::copy(fs), copy = FALSE), ref)
  }
  inPlace <- repTables()[[1]]
  invisible(firesFromPieces(inPlace, copy = FALSE))
  expect_type(inPlace$simSize, "double")
  ## a data.frame is copied by as.data.table() either way
  df <- as.data.frame(repTables()[[1]])
  invisible(firesFromPieces(df, copy = FALSE))
  expect_type(df$simSize, "integer")
})

test_that("the burn maps summed as they are read are the stacked sum, and save to the same file", {
  dir <- withr::local_tempdir()
  grid <- terra::rast(nrows = 3, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 300, crs = "EPSG:3400")
  flammable <- terra::rast(grid, vals = 1L)
  ## burns per cell over 7 years; NA where a replicate's map has none, and cell 12 NA in every replicate
  vals <- list(
    c(0, 1, 3, NA, 5, 0, 2, 9, NA, 1, 4, NA),
    c(2, NA, 1, NA, 0, 0, 7, 1, 3, NA, 4, NA),
    c(1, 1, NA, NA, 6, 2, 0, 3, 3, 2, NA, NA)
  )
  files <- vapply(seq_along(vals), function(i) {
    f <- file.path(dir, sprintf("burnMap_rep%d.tif", i))
    terra::writeRaster(terra::rast(grid, vals = vals[[i]]), f, datatype = "INT2U")
    f
  }, character(1))
  reps <- sprintf("rep%02d", seq_along(files))
  ref <- meanBurnMapOld(files, reps, flammable, 7)
  got <- suppressMessages(meanBurnMap(files, reps, flammable, 7))
  ## the same values; a cell with no burn data in any replicate is NaN in the stacked sum and NA here, no data in
  ## the saved map either way
  old <- terra::values(ref$map)
  new <- terra::values(got$map)
  expect_identical(is.na(new), is.na(old))
  expect_identical(new[!is.na(new)], old[!is.na(old)])
  expect_identical(names(got$map), names(ref$map))
  expect_identical(got$burnTotals, ref$burnTotals)
  saved <- file.path(dir, c("old.tif", "new.tif"))
  terra::writeRaster(ref$map, saved[1])
  terra::writeRaster(got$map, saved[2])
  expect_identical(unname(tools::md5sum(saved[2])), unname(tools::md5sum(saved[1])))
})

test_that("layerSum() adds layers as terra's sum(na.rm = TRUE) does", {
  withr::local_seed(11)
  grid <- terra::rast(nrows = 20, ncols = 20)
  layers <- lapply(1:7, function(i) {
    v <- stats::runif(400) / 3
    v[sample(400, 150)] <- NA
    v[1:5] <- NA ## NA in every layer
    v
  })
  stacked <- terra::app(terra::rast(lapply(layers, function(v) terra::rast(grid, vals = v))), sum, na.rm = TRUE)
  expect_identical(Reduce(layerSum, layers, NULL), terra::values(stacked, mat = FALSE))
})

## The data each layer of a figure draws, as ggplot2 computes it.
drawn <- function(p) lapply(seq_along(p$layers), function(i) ggplot2::layer_data(p, i))

test_that("the fire-size figures drawn from counts of fires by size are those drawn from every fire", {
  withr::local_seed(12)
  n <- 5000
  ## whole cell counts, mostly small, a simulated size at or below the target, some fires of size 0
  target <- round(exp(stats::rexp(n, 0.5)))
  sim <- pmin(target, round(target * stats::runif(n, 0.5, 1.2)))
  tables <- lapply(1:3, function(r) {
    i <- which((seq_len(n) %% 3) + 1 == r)
    data.table::data.table(simArea = c("test", "other")[1 + (seq_along(i) %% 50 == 0)], rep = r,
                           year = as.character(i %% 30 + 1), simSize = as.integer(sim[i]),
                           expSize = as.integer(sim[i]), fireID = seq_along(i), attempt = 1L,
                           targetSize = target[i], replicate = r)
  })
  fires <- firesFromPiecesOld(data.table::rbindlist(tables))
  counts <- summariseReplicates(readerOf(tables), 1:3, c(0, 30), c(0, 30), 10, 1, "test")$sizeCounts
  ref <- suppressMessages(fireSizePlotsOld(fires, 6.25, "test"))
  got <- fireSizePlots(counts, 6.25, "test")

  for (h in c("histSim", "histExp")) {
    expect_identical(drawn(got[[h]]), drawn(ref[[h]]))
    expect_identical(got[[h]]$labels$title, ref[[h]]$labels$title)
  }
  hexCols <- c("x", "y", "count", "density", "ndensity", "ncount", "width", "height", "PANEL", "group")
  expect_identical(drawn(got$expVsSimHex)[[1]][hexCols], drawn(ref$expVsSimHex)[[1]][hexCols])
  expect_identical(drawn(got$expVsSimHex)[[2]], drawn(ref$expVsSimHex)[[2]])
  smoothCols <- c("x", "y", "ymin", "ymax") ## lmLine()'s `se` is checked against predict.lm() below
  refLine <- suppressMessages(drawn(ref$expVsSim))
  expect_equal(drawn(got$expVsSim)[[1]][smoothCols], refLine[[1]][smoothCols], tolerance = 1e-10)
  expect_identical(drawn(got$expVsSim)[[2]], refLine[[2]])
  for (p in c("expVsSim", "expVsSimHex")) {
    expect_identical(got[[p]]$labels[c("x", "y", "title")], ref[[p]]$labels[c("x", "y", "title")])
  }
})

test_that("without target sizes only the simulated histogram is drawn, as from every fire", {
  tables <- repTables()[5]
  fires <- firesFromPiecesOld(tables[[1]])
  counts <- summariseReplicates(readerOf(tables), 5L, c(0, 30), c(0, 30), 10, 1, "test")$sizeCounts
  ref <- fireSizePlotsOld(fires, 6.25, "test")
  got <- fireSizePlots(counts, 6.25, "test")
  expect_identical(drawn(got$histSim), drawn(ref$histSim))
  expect_null(got$histExp)
  expect_null(got$expVsSim)
  expect_null(got$expVsSimHex)
  ## LandMine's expSize without its targetSize: the expected-size plots are skipped, with a message
  noTarget <- data.table::copy(repTables()[[1]])[, targetSize := NA_real_]
  counts <- summariseReplicates(readerOf(list(noTarget)), 1L, c(0, 30), c(0, 30), 10, 1, "test")$sizeCounts
  expect_message(fireSizePlots(counts, 6.25, "test"), "no target fire sizes")
  ## no fires at all
  none <- summariseReplicates(readerOf(list(NULL)), 1L, c(0, 30), c(0, 30), 10, 1, "test")$sizeCounts
  expect_null(fireSizePlots(none, 6.25, "test")$histSim)
})

test_that("the regression line from counts is lm()'s through every fire", {
  withr::local_seed(13)
  x <- round(stats::rlnorm(300, 2, 1))
  y <- round(x * stats::runif(300, 0.6, 1.1))
  pairs <- data.table::data.table(x = x, y = y)[, list(n = .N), by = c("x", "y")]
  line <- lmLine(pairs$x, pairs$y, pairs$n)
  xs <- seq(min(x), max(x), length.out = 80)
  ref <- stats::predict(stats::lm(y ~ x), newdata = data.frame(x = xs), se.fit = TRUE, interval = "confidence")
  expect_equal(line$y, unname(ref$fit[, "fit"]), tolerance = 1e-10)
  expect_equal(line$ymin, unname(ref$fit[, "lwr"]), tolerance = 1e-10)
  expect_equal(line$ymax, unname(ref$fit[, "upr"]), tolerance = 1e-10)
  expect_equal(line$se, unname(ref$se.fit), tolerance = 1e-10)
  ## a single expected size: no line, as geom_smooth() draws none
  expect_identical(nrow(lmLine(c(5, 5), c(1, 2), c(3, 1))), 0L)
})
