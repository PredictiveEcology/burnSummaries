## Checks that turn a silent loss into an error or a warning: a single-mode run that cannot tell its
## replicate, a fire whose year is not a number, areas on a grid that is not in metres, fire sizes that
## do not add up to the burns on the burn map, an observed-record window or boundary it cannot use, and a
## summary or regime period with one year set, reversed, or outside the run.

test_that("the replicate comes from `.rep`, else `reps` when it names one, else the last repNN in the path", {
  expect_identical(repIDFromRun(5L, 3L, "/out/rep07"), 5L)
  expect_identical(repIDFromRun(NA_integer_, 3L, "/out/rep07"), 3L)
  expect_identical(repIDFromRun(NA_integer_, 1:10, "/out/sa/mainSim/rep07"), 7L)
  expect_identical(repIDFromRun(NA_integer_, 1:10, "/out/rep07/sub"), 7L) ## NA through 1.1.0.9010
  expect_identical(repIDFromRun(NA_integer_, 1:10, "/out/rep2023/rep07"), 7L)
  expect_identical(repIDFromRun(NA_integer_, 1:10, "C:\\out\\rep12"), 12L)
  expect_identical(repIDFromRun(NA_integer_, 1:10, "/out/representative"), NA_integer_)
})

test_that("a fire-size year that is missing or not a number stops", {
  expect_true(checkFireYears(c("1", "25", "1000")))
  expect_true(checkFireYears(c(1, 2)))
  expect_true(checkFireYears(character(0)))
  expect_error(checkFireYears(c("1", "year2")), "year2")
  expect_error(checkFireYears(c(1, NA)), "missing or not a number")
})

test_that("areas need a projected grid in metres", {
  inM <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 200, ymin = 0, ymax = 200, crs = "EPSG:3400")
  expect_silent(checkMetreGrid(inM))
  expect_error(checkMetreGrid(terra::rast(nrows = 2, ncols = 2, crs = "EPSG:4326")), "lon/lat")
  expect_error(checkMetreGrid(terra::rast(nrows = 2, ncols = 2, crs = "EPSG:2263")), "units of 0.3048")
  expect_error(
    checkMetreGrid(terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 200, ymin = 0, ymax = 200, crs = "")),
    "is missing"
  )
})

test_that("each replicate's fire sizes must add up to the burns on its burn map", {
  fs <- data.frame(rep = c(1L, 1L, 2L), simSize = c(3, 2, 4))
  expect_no_warning(checkBurnTotals(fs, c(`1` = 5, `2` = 4)))
  expect_warning(out <- checkBurnTotals(fs, c(`1` = 5, `2` = 6)), class = "burnSummariesBurnTotals")
  expect_equal(out$fireSizes, c(5, 4))
  expect_equal(out$burnMap, c(5, 6))
  ## burns on a replicate's map, and no fire sizes for it
  expect_warning(checkBurnTotals(fs, c(`1` = 5, `2` = 4, `3` = 2)), "3 \\(0 from fire sizes, 2 on the burn map\\)")
})

test_that("historicYears is both years or neither, the first not after the last", {
  unset <- c(NA_integer_, NA_integer_)
  expect_identical(checkHistoricYears(unset), unset)
  expect_identical(checkHistoricYears(c(NA, NA)), unset)
  expect_identical(checkHistoricYears(NA), unset)
  expect_identical(checkHistoricYears(c(1985, 2024)), c(1985L, 2024L))
  expect_identical(checkHistoricYears(c(1990L, 1990L)), c(1990L, 1990L))
  expect_error(checkHistoricYears(c(1985L, NA)), "one year set \\(1985, NA\\)")
  expect_error(checkHistoricYears(c(NA, 2024L)), "one year set")
  expect_error(checkHistoricYears(c(2024L, 1985L)), "runs from 2024 to 1985: the first year comes after the last")
  expect_error(checkHistoricYears(1985L), "must be two years")
  expect_error(checkHistoricYears(c(1985L, 1990L, 2000L)), "must be two years")
  expect_error(checkHistoricYears(c("1985", "2024")), "must be whole years")
  expect_error(checkHistoricYears(c(1985.5, 2024)), "must be whole years")
  ## as.integer() would make these NA, and so the window unset again
  expect_error(checkHistoricYears(c(1985, Inf)), "must be whole years")
  expect_error(checkHistoricYears(c(1985, 3e9)), "must be whole years")
})

test_that("nbacStartYear is one whole year", {
  expect_identical(checkNbacStartYear(1972), 1972L)
  expect_identical(checkNbacStartYear(1980L), 1980L)
  expect_error(checkNbacStartYear(NA_integer_), "must be one whole year.*it is NA")
  expect_error(checkNbacStartYear(c(1972L, 1980L)), "must be one whole year")
  expect_error(checkNbacStartYear(integer(0)), "it is empty")
  expect_error(checkNbacStartYear("1972"), "must be one whole year")
  expect_error(checkNbacStartYear(Inf), "must be one whole year")
  expect_error(checkNbacStartYear(1972.5), "must be one whole year")
})

test_that("summaryPeriod and regimePeriod are both years or neither", {
  ## each was read as unset through 2.0.1.9006, so the default period was used
  expect_error(resolveSummaryPeriod(c(700L, NA), start = 0, end = 1000), "`summaryPeriod` has one year set")
  expect_error(resolveSummaryPeriod(c(NA, 1000L), start = 0, end = 1000), "`summaryPeriod` has one year set")
  expect_error(resolveSummaryPeriod(c(700, Inf), start = 0, end = 1000), "`summaryPeriod` must be whole years")
  expect_error(resolveRegimePeriod(c(700L, NA), c(0L, 1000L)), "`regimePeriod` has one year set")
  expect_error(resolveRegimePeriod(1L:3L, c(0L, 1000L)), "`regimePeriod` must be two years")
  ## an empty value, or three NAs, is not "unset"
  expect_error(resolveSummaryPeriod(integer(0), start = 0, end = 1000), "`summaryPeriod` must be two years, the first and last; it is empty")
  expect_error(resolveRegimePeriod(c(NA, NA, NA), c(0L, 1000L)), "`regimePeriod` must be two years")
  ## the message says what leaving each unset does
  expect_error(resolveSummaryPeriod(c(700L, NA), start = 0, end = 1000), "neither for the last 30% of the run")
  expect_error(resolveRegimePeriod(c(700L, NA), c(0L, 1000L)), "neither for the whole run")
  expect_error(checkHistoricYears(c(1985L, NA)), "neither to use every year of the record")
  ## unset, and set, as before
  expect_identical(resolveRegimePeriod(c(NA_integer_, NA_integer_), c(0L, 1000L)), c(0L, 1000L))
  expect_identical(resolveRegimePeriod(NA, c(0L, 1000L)), c(0L, 1000L))
  expect_identical(resolveRegimePeriod(c(700, 1000), c(0L, 1000L)), c(700L, 1000L))
  expect_identical(resolveSummaryPeriod(c(NA_integer_, NA_integer_), start = 0, end = 1000), c(700L, 1000L))
})

test_that("a reversed summaryPeriod or regimePeriod stops with a message that says so", {
  ## through 2.0.1.9006 a reversed summaryPeriod failed later in seq() ("wrong sign in 'by' argument"), and a
  ## reversed regimePeriod was reported as outside the simulation times
  expect_error(resolveSummaryPeriod(c(1000L, 700L), start = 0, end = 1000),
               "burnSummaries: `summaryPeriod` runs from 1000 to 700: the first year comes after the last")
  expect_error(resolveRegimePeriod(c(1000L, 700L), c(0L, 1000L)),
               "burnSummaries: `regimePeriod` runs from 1000 to 700: the first year must come before the last")
  ## the regime counts fires in the years after the first, so equal years hold none; one summary time is fine
  expect_error(resolveRegimePeriod(c(700L, 700L), c(0L, 1000L)), "must come before the last")
  expect_identical(resolveSummaryPeriod(c(700L, 700L), start = 0, end = 1000), c(700L, 700L))
  ## a period outside the run says so, with the module's prefix
  expect_error(resolveSummaryPeriod(c(700L, 1100L), start = 0, end = 1000),
               "burnSummaries: `summaryPeriod` \\(700 to 1100\\) is outside the simulation times 0 to 1000")
  expect_error(resolveRegimePeriod(c(700L, 1100L), c(0L, 1000L)),
               "burnSummaries: `regimePeriod` \\(700 to 1100\\) is not within the simulation times 0 to 1000")
})
