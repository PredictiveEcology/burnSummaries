defineModule(sim, list(
  name = "burnSummaries",
  description = "Extract simulated fire sizes to generate fire regime statistics",
  keywords = "",
  authors = c(
    person("Alex M", "Chubaty", email = "achubaty@for-cast.ca", role = c("aut", "cre"),
           comment = c(ORCID = "0000-0001-7146-8135"))
  ),
  childModules = character(0),
  version = list(burnSummaries = "2.0.1.9007"),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("NEWS.md", "README.md", "burnSummaries.Rmd"),
  loadOrder = list(after = c("fireSense_burn", "LandMine", "scfmSpread")),
  ## fireregimetools >= 0.1.0.9003: fetch_nbac_polys()/fetch_nfdb_polys() acquire the national fire
  ## archives with a raised download timeout and verify each extraction against the archive
  ## manifest's sizes instead of merely checking existence (a truncated extraction used to be
  ## silently reused forever). Earlier versions lack the fetchers. >= 0.1.0.9008: they read only
  ## the study area's extent of each national file (FOR-CAST/fireregimetools#2), with that extent
  ## built from the study area's outline so records near a curved or reprojected edge are kept. `archive` is not called here, but
  ## fireregimetools uses libarchive for extraction when it is installed, which handles the zip64
  ## archives R's internal unzip cannot -- so keep it available.
  reqdPkgs = list("archive", "data.table", "dplyr", "httr2", "PredictiveEcology/LandR@development",
                  ## prepInputsStandAgeMap(), which LandR re-exports, lives here: named so that a change
                  ## to it alone re-runs this module where a pipeline fingerprints modules by reqdPkgs
                  "PredictiveEcology/forestInputs@development (>= 0.0.1.9005)",
                  ## filter_fire_records(): the observed fires of `fireCauses`, without prescribed burns (9012);
                  ## 0.1.2: documents that load_nbac_polys() keeps NFIREID, which groups split NBAC fires;
                  ## 0.1.2.9002: fire_size_histogram(count_col =) draws the histograms from counts of fires by size;
                  ## 0.1.2.9003: fetch_nfdb_polys(pre1972_dest =) caches the pre-1972 polygons under inputPath;
                  ## 0.1.2.9004: and stops rather than add them to a release that already holds them
                  "FOR-CAST/fireregimetools@main (>= 0.1.2.9004)",
                  ## hexbin: ggplot2::geom_hex() needs it (a ggplot2 Suggests, so not installed with it)
                  "ggplot2", "ggspatial", "googledrive", "hexbin", "patchwork",
                  "ragg", "reproducible", "sf",
                  ## dirnamesFromSet() (bare-number replicate folders), resolveSimYears(), padYears();
                  ## 3.2.1.9077: dirnamesFromSet() named by replicate id, repFiles(), tagReplicate()
                  "PredictiveEcology/SpaDES.core@development (>= 3.2.1.9077)",
                  ## repair_geoms(): supplied fire polygons are repaired as fireregimetools repairs the download
                  "FOR-CAST/spatialutils@main",
                  "terra", "tidyterra"),
  parameters = bindrows(
    defineParameter("dataYear", "numeric", 2020, NA, NA,
                    "data year for the SCANFI stand-age inputs used to seed rstTimeSinceFire (single mode)"),
    defineParameter("fireCauses", "character", NULL, NA, NA,
                    paste("(multi mode) cause groups of the observed fires the historic burn map and the observed row of the",
                          "fire regime table count, any of 'natural', 'unknown', 'human' and 'other'",
                          "(`fireregimetools::fire_cause_group()` says which NBAC `FIRECAUS` and NFDB `CAUSE` values are which).",
                          "`NULL` (default) keeps every cause; set it to the causes the fire model is fitted to,",
                          "e.g. `c('natural', 'unknown')` for fireSense. Prescribed burns are always left out.")),
    defineParameter("fireTimestep", "integer", 1L, NA, NA,
                    "simulation time interval between burn events"),
    defineParameter("historicYears", "integer", c(NA_integer_, NA_integer_), NA, NA,
                    paste("(multi mode) first and last year of the observed fire record used for the historic",
                          "mean annual burn map and the observed row of the fire regime table, e.g.",
                          "`c(1985L, 2024L)`. `NA` (the default) uses every year the record holds; a downloaded",
                          "record with the current split NFDB release then starts in 1972, as the NFDB polygons",
                          "before 1972 are downloaded only for a window that starts before then. Such a window needs",
                          "the current split release in the input folder: beside a release not split by year, such",
                          "as `NFDB_poly_20210707`, the run stops. Set both years or neither: one year alone, or a",
                          "first year after the last, is an error.")),
    defineParameter("mode", "character", "single", NA, NA,
                    paste("use 'single' to run part of a simulation;",
                          "use 'multi' to run as part of postprocessing multiple runs.")),
    defineParameter("minCellHa", "numeric", 100, 0, NA,
                    paste("(multi mode) smallest cell (ha) of the two mean annual burn maps. Fire perimeters are only",
                          "meaningful at about 100 ha, so both maps are aggregated from the grid of `flammableMap` by the",
                          "smallest whole factor whose cell is at least this large (240 m cells: factor 5, 1.2 km, 144 ha).",
                          "Values are the mean annual share of the cell's burnable area burned.")),
    defineParameter("nbacStartYear", "integer", 1972L, NA, NA,
                    paste("first year of the historic fire record (multi mode) taken from NBAC",
                          "perimeters; earlier years come from NFDB polygons. NBAC begins in 1972. `NA` is an error",
                          "unless `firePolys` are supplied, which do not use it.")),
    defineParameter("regimePeriod", "integer", c(NA_integer_, NA_integer_), NA, NA,
                    paste("(multi mode) first and last simulation year the simulated rows of",
                          "`burnSummaries_fireRegime.csv` cover: fires in the years after the first up to and",
                          "including the last, e.g. `c(700L, 1000L)` to leave out a run's transient.",
                          "`NA` (the default) covers the whole run, `simTimes`. Set both years or neither: one",
                          "alone is an error, and so is a first year that is not before the last.")),
    defineParameter("reps", "integer", 1L:10L, 1L, NA_integer_,
                    paste("in single mode, should be length 1 indicating the replicate id;",
                          "in multi mode, a vector of replicate IDs.")),
    defineParameter("simOutputPath", "character", outputPath(sim), NA, NA,
                    "Directory specifying the location of the simulation outputs.",
                    cacheKey = FALSE), ## no code reads it; a path differs between machines
    defineParameter("simTimes", "numeric", c(NA, NA), NA, NA,
                    "Simulation start and end times when running in 'multi' mode."),
    defineParameter("summaryInterval", "integer", 100L, NA, NA,
                    "simulation time interval at which to take 'snapshots' used for summary analyses"),
    defineParameter("summaryPeriod", "integer", c(NA_integer_, NA_integer_), NA, NA,
                    paste("lower and upper end of the range of simulation times used for summary analyses.",
                          "`NA` (the default) means the last 30% of the run, which is years 700 to 1000 of a",
                          "1000-year run; a run shorter than 1000 years gets a message with the period chosen.",
                          "Set both or neither: one alone is an error, and so is a first year after the last.")),
    defineParameter(".plots", "character", "png", NA, NA,
                    "Used by `Plots` function, which can be optionally used here."),
    defineParameter(".plotInitialTime", "numeric", start(sim), NA, NA,
                    "Describes the simulation time at which the first plot event should occur."),
    defineParameter(".plotInterval", "numeric", NA, NA, NA,
                    "Describes the simulation time interval between plot events."),
    defineParameter(".saveInitialTime", "numeric", NA, NA, NA,
                    "Describes the simulation time at which the first save event should occur."),
    defineParameter(".saveInterval", "numeric", NA, NA, NA,
                    "This describes the simulation time interval between save events."),
    defineParameter(".studyAreaName", "character", NA, NA, NA,
                    "Human-readable name for the study area used - e.g., a hash of the study",
                    "area obtained using `reproducible::studyAreaName()`"),
    ## .seed is optional: `list('init' = 123)` will `set.seed(123)` for the `init` event only.
    defineParameter(".rep", "integer", NA_integer_, NA, NA,
                    paste("(single mode) the replicate this run is; `setupProject()` sets it from",
                          "`.globals$.rep`. `NA` (the default): `reps` when it names one replicate, else",
                          "the last `repNN` folder of `outputPath`.")),
    defineParameter(".seed", "list", list(), NA, NA,
                    "Named list of seeds to use for each event (names)."),
    defineParameter(".useCache", "logical", FALSE, NA, NA,
                    "Should caching of events or module be used?")
  ),
  inputObjects = bindrows(
    expectsInput("burnMap", "SpatRaster",
                 desc = paste("Cumulative burn map.", "Required in single mode.")),
    expectsInput("burnSummary", "data.table",
                 desc = paste("Fire summary table from `fireSense_burn` or `scfm`.",
                              "One of `burnSummary` or `fireSizes` is required in single mode.")),
    expectsInput("firePolys", "list", sourceURL = NA,
                 desc = paste("Optional, multi mode. List of `SpatVector` polygons of observed fires,",
                              "each with a `YEAR` column. Polygons that share an `NFIREID` (NBAC's fire ID)",
                              "in a year are one fire; without that column each polygon is one fire.",
                              "If not supplied, NBAC perimeters (with NFDB backfill) are downloaded.")),
    expectsInput("fireReturnInterval", "SpatRaster",
                 desc = paste("Fire return interval (years), on the grid of the saved `flammableMap`;",
                              "LandMine's input of that name. Multi mode, optional: both burn maps are",
                              "restricted to cells with an interval (not NA, above 0), the cells where",
                              "LandMine ignites fires.")),
    expectsInput("fireSizes", "list",
                 desc = paste("Fire sizes summary tables from LandMine.",
                              "One of `burnSummary` or `fireSizes` is required in single mode.")),
    expectsInput("flammableMap", "SpatRaster",
                 desc = paste("Binary flammability map.",
                              "Required in single mode.")),
    expectsInput("outputsDF",  "data.table",
                 desc = paste("Optional, multi mode. The rbindlisted `outputs(sim)` of all the sims",
                              "being summarised, i.e., all the files that may exist.",
                              "If not supplied, files are read from `outputPath(sim)/rep<NN>`.")),
    expectsInput("nonForest_timeSinceDisturbance",  "SpatRaster",
                 desc = paste("map of time since last burn, with non-flammable pixels receiving `NA`.",
                              "One of `rstTimeSinceFire` or `nonForest_timeSinceDisturbance` is required in single mode.")),
    expectsInput("rstCurrentBurn", "SpatRaster",
                 desc = "Binary raster of fires, 1 meaning 'burned', 0 or NA is non-burned"),
    expectsInput("rstTimeSinceFire", "SpatRaster",
                 desc = paste("map of time since last burn, with non-flammable pixels receiving `NA`.",
                              "One of `rstTimeSinceFire` or `nonForest_timeSinceDisturbance` is required in single mode.")),
    expectsInput("studyArea", "SpatVector",
                 desc = paste("Polygon of the area the fire model burns; LandMine's input of that name.",
                              "Multi mode, optional: both burn maps are restricted to cells whose centre",
                              "is inside it. An `sf` object is also accepted.")),
  ),
  ## Through 2.0.1.9004 multi mode also put the fire sizes of every replicate in one table, `fireSizes`. It now
  ## reads one replicate at a time; that table is `burnSummaries_fireSizes_allReps.csv`.
  outputObjects = bindrows(
    createsOutput("rstTimeSinceFire", "SpatRaster",
                  desc = "map of time since last burn, with non-flammable pixels receiving `NA`.")
  )
))

## event types
#   - type `init` is required for initialization

doEvent.burnSummaries <- function(sim, eventTime, eventType) {
  switch(
    eventType,
    init = {
      params(sim)$burnSummaries$summaryPeriod <- resolveSummaryPeriod(P(sim)$summaryPeriod, start(sim), end(sim))

      ## summary output times = seq over the summary period (inlined so this generic
      ## module does not depend on LandWebUtils::analysesOutputsTimes -- which is only
      ## loaded when a LandWeb module like NRV_summary is co-run, not in standalone
      ## mode="multi").
      mod$analysesOutputsTimes <- summaryTimes(P(sim)$summaryPeriod, P(sim)$summaryInterval)

      if (P(sim)$mode == "single") {
        sim <- InitSingle(sim)

        ## update_tsf comes after the fire model's burn each year (LandMine's Burn 2.5, fireSense_burn's
        ## burn 5.13, scfmSpread's burn 7.5), so a cell reads 0 in the year it burns, as the fire
        ## model's own count does; at the default priority (5) it reset a cell a year late after the
        ## last two. Saves at .last() see the updated map.
        sim <- scheduleEvent(sim, start(sim), "burnSummaries", "update_tsf", 8)
        sim <- scheduleEvent(sim, end(sim), "burnSummaries", "create_fireSizes", .last())

        ## Year 0 is the map the run starts from, so it is saved before update_tsf (priority 8) adds
        ## fireTimestep to it, and after every module's init (SpaDES.core schedules those at
        ## .first()). At .last(), the saved year 0 was the starting map + fireTimestep.
        sim <- scheduleEvent(sim, start(sim), "burnSummaries", "save_single", .first() + 1)

        ## The other saves come at the end of their year. A time equal to start(sim) is left out: a
        ## second year-0 save would overwrite the one above; the summary period start and the end
        ## are each scheduled once, even when they coincide. When the summary period starts at
        ## start(sim), the save above schedules the next snapshot.
        later <- c(P(sim)$summaryPeriod[1], end(sim))
        for (saveTime in unique(later[later != start(sim)])) {
          sim <- scheduleEvent(sim, saveTime, "burnSummaries", "save_single", .last())
        }
      } else if (P(sim)$mode == "multi") {
        sim <- InitMulti(sim)

        ## schedule future event(s)
        sim <- scheduleEvent(sim, start(sim), "burnSummaries", "summary")
        sim <- scheduleEvent(sim, start(sim), "burnSummaries", "plot")
      }
    },
    update_tsf = {
      sim$rstTimeSinceFire[] <- updateTimeSinceFire(sim$rstTimeSinceFire[], sim$rstCurrentBurn[], P(sim)$fireTimestep)

      ## schedule next event, after the fire model's burn (see init)
      sim <- scheduleEvent(sim, time(sim) + P(sim)$fireTimestep, "burnSummaries", "update_tsf", 8)
    },
    create_fireSizes = {
      repID <- repIDFromRun(P(sim)$.rep, P(sim)$reps, outputPath(sim))
      if (!is.null(sim[["burnSummary"]])) {
        fs <- copy(sim[["burnSummary"]])
        fs[, `:=`(
          simArea = P(sim)$.studyAreaName,
          size = N, ## use number of pixels (N) instead of areaBurned
          maxSize = NA_integer_, ## NOTE: no "target" or "expected" fire size w/ scfm nor fS
          rep = repID,
          ## LandMine emits these; scfm and fireSense have no notion of a retried fire. Declared
          ## NA rather than omitted so every fire model writes the SAME schema -- arrow unifies
          ## schemas across the per-replicate parquet files, and a mixed set would fail to open.
          fireID = NA_integer_,
          attempt = NA_integer_,
          targetSize = NA_real_
        )]
        set(fs, NULL, c("areaBurned", "igLoc", "grp", "PolyID"), NULL)
        setcolorder(fs, c("simArea", "rep", "year", "size", "maxSize"))
        setnames(fs, old = c("size", "maxSize"), new = c("simSize", "expSize"))
      } else if (!is.null(sim[["fireSizes"]])) {
        fs <- rbindlist(sim[["fireSizes"]], idcol = "year")
        fs[, `:=`(simArea = P(sim)$.studyAreaName, rep = repID)]
        setcolorder(fs, c("simArea", "rep", "year", "size", "maxSize"))
        setnames(fs, old = c("size", "maxSize"), new = c("simSize", "expSize"))
      } else {
        stop("cumulative fire summary object not found")
      }

      ffs <- file.path(outputPath(sim), "burnSummaries_fireSizes.csv")
      data.table::fwrite(fs, file = ffs)

      sim <- registerOutputs(ffs, sim)

      ## also publish as a parquet partition so multi mode reads all reps as one lazy Arrow dataset
      ## (fireregimetools::open_burn_dataset) instead of rbind-ing per-rep CSVs into memory.
      fireregimetools::write_burn_parquet(
        as.data.frame(fs),
        file.path(outputPath(sim), "burnSummaries_fireSizes"),
        replicate = repID
      )
    },
    summary = {
      sim <- FireSummaries(sim)
    },
    plot = {
      plotFun(sim)
    },
    save_single = {
      padYear <- paddedFloatToChar(time(sim), padL = ceiling(log10(end(sim) + 1)))

      ## objects to save during simulation --------------------------------------------------------
      times_during <- c(start(sim), end(sim), mod$analysesOutputsTimes) |> unique() |> sort()

      ## fmt: skip
      if (time(sim) %in% times_during) {
        f_rstTimeSinceFire <- file.path(outputPath(sim), paste0("rstTimeSinceFire_year", padYear, ".tif"))
        terra::writeRaster(sim$rstTimeSinceFire, f_rstTimeSinceFire, datatype = "INT2U", overwrite = TRUE)
        sim <- registerOutputs(f_rstTimeSinceFire, sim)

        ## the end is scheduled by init: do not schedule it a second time here
        nextSave <- time(sim) + P(sim)$summaryInterval
        if (time(sim) >= P(sim)$summaryPeriod[1] && time(sim) < P(sim)$summaryPeriod[2] && nextSave != end(sim)) {
          sim <- scheduleEvent(sim, nextSave, "burnSummaries", "save_single", .last())
        }
      }

      ## objects to save at end of simulation -----------------------------------------------------
      if (time(sim) == end(sim)) {
        f_burnMap <- file.path(outputPath(sim), paste0("burnMap_year", padYear, ".tif"))
        terra::writeRaster(sim$burnMap, f_burnMap, datatype = "INT2U", overwrite = TRUE)
        sim <- registerOutputs(f_burnMap, sim)

        f_flammableMap <- file.path(outputPath(sim), paste0("flammableMap_year", padYear, ".tif"))
        terra::writeRaster(sim$flammableMap, f_flammableMap, datatype = "INT2U", overwrite = TRUE)
        sim <- registerOutputs(f_flammableMap, sim)
      }
    },
    noEventWarning(sim)
  )
  return(invisible(sim))
}

## event functions ------------------------------------------------------------------

#' The replicate a single-mode run writes
#'
#' The `.rep` parameter, which `setupProject()` sets; else `reps` when it names one replicate; else the
#' number in the last component of `path` named `rep` and digits (`.../rep07/` and `.../rep07/out` give
#' 7). Through 1.1.0.9010 the pattern ran from the first `rep` and a digit to the end of the path, so
#' `.../rep07/out` gave `NA`.
#'
#' @param rep The `.rep` parameter.
#' @param reps The `reps` parameter.
#' @param path The run's `outputPath`.
#'
#' @return An integer; `NA` when none names a replicate.
repIDFromRun <- function(rep, reps, path) {
  if (length(rep) == 1L && !is.na(rep)) return(as.integer(rep))
  if (length(reps) == 1L) return(as.integer(reps))
  parts <- strsplit(gsub("\\\\", "/", path), "/", fixed = TRUE)[[1]]
  hit <- grep("^rep[0-9]+$", parts, value = TRUE)
  if (length(hit)) as.integer(sub("^rep", "", hit[length(hit)])) else NA_integer_
}

#' Time since fire one fire timestep later
#'
#' Every cell ages by `step` years, and the cells burned this timestep (`burned` 1) read 0. `NA` cells
#' (not flammable) stay `NA`.
#'
#' @param tsf Time since fire, one value per cell.
#' @param burned The timestep's burn, one value per cell: 1 burned, 0 or `NA` not.
#' @param step The `fireTimestep` parameter, in years.
#'
#' @return An integer vector of time since fire.
updateTimeSinceFire <- function(tsf, burned, step) {
  tsf <- as.integer(tsf) + as.integer(step)
  tsf[which(burned == 1)] <- 0L
  tsf
}

#' Times at which to summarise: `summaryPeriod` is in simulation times, so these are too
#'
#' @param period The resolved `summaryPeriod`.
#' @param interval The `summaryInterval` parameter.
#'
#' @return A numeric vector of simulation times.
summaryTimes <- function(period, interval) seq(period[1], period[2], by = interval)

#' Resolve `summaryPeriod` against the run's times
#'
#' `NA` means the last 30% of the run: years 700 to 1000 of a 1000-year run, and the last 30% of a
#' shorter one (a run longer than 1000 years still uses 700 to 1000). A period outside the run is
#' an error, and so is one with one year set, or that is not two whole years (checkYearPair()), or
#' whose first year comes after its last (checkYearOrder()).
#'
#' @param period The `summaryPeriod` parameter, length 2, `NA` for the default.
#' @param start,end Start and end times of the simulation.
#'
#' @return An integer vector of length 2.
resolveSummaryPeriod <- function(period, start, end) {
  period <- checkYearOrder(checkYearPair(period, "summaryPeriod", "for the last 30% of the run"), "summaryPeriod")
  if (anyNA(period)) {
    runLength <- end - start
    period <- if (runLength >= 1000) start + c(700L, 1000L) else c(start + round(0.7 * runLength), end)
    if (runLength < 1000) {
      message("burnSummaries: `summaryPeriod` was not set and the run (", start, " to ", end,
              ") is shorter than 1000 years, so summaries use the last 30% of the run: ",
              period[1], " to ", period[2], ". Set `summaryPeriod` to choose another period.")
    }
  }
  if (min(period) < start || max(period) > end) {
    stop("burnSummaries: `summaryPeriod` (", period[1], " to ", period[2], ") is outside the simulation times ",
         start, " to ", end, ". Set summaryPeriod within the run's times.")
  }
  as.integer(period)
}

InitSingle <- function(sim) {
  if (is.null(sim[["flammableMap"]])) {
    ## fireSense uses `flammableRTM`
    stopifnot(suppliedElsewhere("flammableRTM", sim))

    sim <- objectSynonyms(sim, list(c("flammableRTM", "flammableMap")))
  }

  if (is.null(sim$rstTimeSinceFire)) {
    ## fireSense uses `nonForest_timeSinceDisturbance`
    if (!is.null(sim$nonForest_timeSinceDisturbance)) {
      sim$rstTimeSinceFire <- reproducible::postProcess(
        sim$nonForest_timeSinceDisturbance,
        to = sim$flammableMap
      )
    } else {
      sim$rstTimeSinceFire <- LandR::prepInputsStandAgeMap(
        dataSource = "SCANFI",
        dataYear = P(sim)$dataYear,
        ageFun = "terra::rast",
        cropTo = sim$flammableMap,
        maskTo = sim$flammableMap,
        destinationPath = inputPath(sim)
      )

      ## non-flammable areas are permanent
      sim$rstTimeSinceFire[sim$flammableMap[] == 0L] <- NA
      sim$rstTimeSinceFire[] <- as.integer(sim$rstTimeSinceFire[])
    }
  }

  ## sanity check
  terra::compareGeom(
    sim$rstCurrentBurn,
    sim$flammableMap,
    sim$rstTimeSinceFire,
    crs = TRUE,
    ext = TRUE,
    rowcol = TRUE,
    res = TRUE
  )

  return(invisible(sim))
}

InitMulti <- function(sim) {
  ## the observed record's window, the simulated regime's period, and the boundary between the observed
  ## record's sources when it is downloaded (supplied `firePolys` do not use it), checked before any file is read
  hy <- checkHistoricYears(P(sim)$historicYears)
  ## the regime period's form and order here, and its range once `simTimes` is resolved, below
  checkRegimePeriod(P(sim)$regimePeriod)
  if (!exists("firePolys", envir(sim))) nbacStartYear <- checkNbacStartYear(P(sim)$nbacStartYear)

  ## check for necessary output files -----------------------------------------------
  mod$useOutputs <- NROW(sim$outputsDF) > 0
  mod$outputFiles <- if (mod$useOutputs) unique(sim$outputsDF$file)
  ## the replicate directories, named by replicate id: as they are named on disk (e.g. rep1 or rep01) from
  ## `outputsDF`, else rep01, rep02, ... under outputPath(sim)
  mod$repDirs <- if (mod$useOutputs) {
    dirnamesFromSet(mod$outputFiles, P(sim)$reps, leafOnly = FALSE)
  } else {
    stats::setNames(file.path(outputPath(sim), sprintf("rep%02d", P(sim)$reps)), P(sim)$reps)
  }
  mod$allReps <- basename(mod$repDirs)

  ## assigned back: P(sim)$simTimes is read downstream, not just for padding
  P(sim)$simTimes <- resolveSimYears(P(sim)$simTimes, sim)
  ## a regime period outside the run stops here, before the burn maps are read, not at the summaries
  resolveRegimePeriod(P(sim)$regimePeriod, P(sim)$simTimes)
  pad <- padYears(P(sim)$simTimes)

  ## all reps have same flammable map
  flm <- repFiles(mod$repDirs, paste0("flammableMap_year", pad$end, ".tif"), mod$outputFiles)[1]

  stopifnot(file.exists(flm))

  flammableMap <- terra::rast(flm)
  checkMetreGrid(flammableMap) ## areas below are cell counts times the cell size in m
  pixelSize <- terra::res(flammableMap) ## keep both x and y dimensions

  fbms <- repFiles(mod$repDirs, paste0("burnMap_year", pad$end, ".tif"), mod$outputFiles)
  burnMaps <- meanBurnMap(fbms, mod$allReps, flammableMap, P(sim)$simTimes[2] - P(sim)$simTimes[1])
  mod$burnMapTotals <- burnMaps$burnTotals
  meanAnnualCumulBurnMap <- burnMaps$map
  rm(burnMaps)

  ## The cells both maps cover, so that the historic and simulated rates are means over the same
  ## cells: flammable, inside `studyArea`, with a fire return interval (see burnableCells()).
  burnable <- burnableCells(flammableMap, sim$studyArea, sim$fireReturnInterval)

  firePolys <- if (exists("firePolys", envir(sim))) {
    ## polygons supplied on the simList: use them rather than re-fetching, repaired, projected and
    ## cropped to the grid as the download is. rasterize() counts no cell of a polygon in another CRS,
    ## silently. An invalid polygon of no area rasterizes to no cell but extract() gives it cells, so
    ## unrepaired it was in no map yet counted as a fire; repair_geoms() drops it.
    sim$firePolys |>
      tidyterra::bind_spat_rows() |>
      spatialutils::repair_geoms() |>
      tidyterra::mutate(YEAR = suppressWarnings(as.integer(YEAR))) |> ## a YEAR that is no number is undated
      terra::project(terra::crs(flammableMap)) |>
      terra::crop(terra::ext(flammableMap)) |>
      fireregimetools::filter_fire_records(P(sim)$fireCauses, "nbac")
  } else {
    ## Observed fire perimeters: NBAC (National Burned Area Composite -- satellite-derived,
    ## 1972-present, the preferred source) supplemented with NFDB polygons ONLY for the years
    ## before NBAC begins (historicFirePolys()). Older NFDB perimeters are aerial sketches that
    ## overestimate burned area, so NBAC is authoritative wherever it exists. Both are national CWFIS
    ## downloads, harmonised (tolerant YEAR/SIZE_HA columns) + clipped to the sim grid via
    ## fireregimetools::fetch_nbac_polys() / fetch_nfdb_polys().
    message("preparing historical cumulative burn map using NBAC perimeters (+ NFDB backfill)...")
    dst <- inputPath(sim)

    ## fireregimetools fetches + harmonises both archives: each is downloaded once per `dest`
    ## (with R's 60 s timeout raised -- it silently truncates a 1.2 GB transfer -- and staged
    ## through a `.part` file), and an extraction is verified file-by-file against the archive
    ## manifest before it is reused. That guard is not optional here: an interrupted extraction
    ## left the 1.88 GB NBAC .shp at 567 MB, GDAL logged 74,178 read errors, and sf::st_read()
    ## still returned the full feature count (the .shx index was intact), so these historic
    ## summaries were once built from ~30% of the record with nothing failing.
    ## fire_years is left at its default (NULL): keep every year the records contain.
    ## The NFDB polygons before 1972 are a separate archive, of perimeters mapped mostly from the air,
    ## which overestimate area burned; fireregimetools fetches it only when asked. It is asked for
    ## only when `historicYears` is set and reaches a year the backfill takes from it, so a run that
    ## leaves the window unset keeps an observed record that starts in 1972. It is cached under the
    ## input folder, beside the 1972-onward archive.
    pre1972 <- !anyNA(hy) && hy[1] < min(nbacStartYear, 1972L)
    nbac <- fireregimetools::fetch_nbac_polys(flammableMap, dest = dst)
    nfdb <- fireregimetools::fetch_nfdb_polys(
      flammableMap,
      dest = dst,
      include_pre1972 = pre1972,
      pre1972_dest = file.path(dst, "NFDB_poly_pre1972")
    )

    historicFirePolys(nbac, nfdb, nbacStartYear = nbacStartYear, fireCauses = P(sim)$fireCauses)
  }

  ## the `historicYears` window, and no undated fire (`YEAR` 0, -9999 or missing; historicFirePolys()
  ## already drops these from the downloaded record, but supplied polygons may hold them)
  undated <- sum(!(firePolys$YEAR > 0), na.rm = TRUE) + sum(is.na(firePolys$YEAR))
  if (undated > 0L) message(sprintf("  %d fire polygon(s) with no year left out of the observed record", undated))
  firePolys <- firePolys[which(firePolys$YEAR > 0 & (anyNA(hy) | (firePolys$YEAR >= hy[1] & firePolys$YEAR <= hy[2]))), ]
  recordYears <- historicRecordYears(firePolys, hy)
  ## both maps at a cell of at least `minCellHa`; a burnable cell that no replicate burned has a rate of 0
  fact <- cellFactor(pixelSize, P(sim)$minCellHa)
  message(sprintf("  burn maps at %d x the %s m grid: cells of %s ha", fact, format(pixelSize[1]),
                  format(prod(pixelSize) * fact^2 / 1e4)))
  meanAnnualCumulBurnMapHistoric <- historicBurnMap(firePolys, flammableMap, burnable, recordYears, fact)
  meanAnnualCumulBurnMap <- coarseShare(meanAnnualCumulBurnMap, burnable, fact)

  ## Both maps are written, so the two can be compared cell by cell outside the module.
  maps <- list(
    meanAnnualCumulBurnMapHistoric = meanAnnualCumulBurnMapHistoric,
    meanAnnualCumulBurnMap = meanAnnualCumulBurnMap
  )
  for (nm in names(maps)) {
    f <- file.path(outputPath(sim), paste0(nm, ".tif"))
    terra::writeRaster(maps[[nm]], f, overwrite = TRUE)
    sim <- registerOutputs(f, sim)
  }
  message(sprintf(
    "  mean annual burn rate in the %d burnable cells (share burned per year): historic %s, simulated %s",
    sum(burnable),
    format(burnableMean(meanAnnualCumulBurnMapHistoric, flammableMap, burnable, fact), digits = 4),
    format(burnableMean(meanAnnualCumulBurnMap, flammableMap, burnable, fact), digits = 4)
  ))
  message("...done")

  ## 1 on the burnable cells, NA elsewhere: the land of the observed fire regime, as of both maps
  mod$burnableMap <- terra::rast(flammableMap, vals = ifelse(burnable, 1L, NA_integer_))
  mod$firePolys <- firePolys
  mod$recordYears <- recordYears
  mod$meanAnnualCumulBurnMap <- meanAnnualCumulBurnMap
  mod$meanAnnualCumulBurnMapHistoric <- meanAnnualCumulBurnMapHistoric
  mod$pixelSize <- pixelSize

  # ! ----- STOP EDITING ----- ! #

  return(invisible(sim))
}

## The historic fire record, with columns `YEAR` and `NFIREID`: NBAC perimeters from `nbacStartYear` on,
## and NFDB polygons for the years before it. The boundary is a fixed year, not the years NBAC has inside
## the study area: a year from 1972 on with no NBAC fire here is a year in which NBAC mapped none, and
## filling it from the NFDB would mix the two products. NFDB polygons with no year (`YEAR` -9999, 0
## or missing) are dropped. Prescribed burns are dropped from both, and with `fireCauses`, fires of
## other causes (fireregimetools::filter_fire_records()). `NFIREID` is NBAC's fire ID, which the
## pieces of a fire split at a jurisdiction boundary share in a year (observedFireCells()); it is NA
## for the NFDB polygons, which have no such ID, and for an NBAC record without the column.
historicFirePolys <- function(nbac, nfdb, nbacStartYear, fireCauses = NULL) {
  nbac <- fireregimetools::filter_fire_records(nbac[which(nbac$YEAR >= nbacStartYear), ], fireCauses, "nbac") |>
    yearAndFireID()
  nDated <- sum(nfdb$YEAR > 0, na.rm = TRUE)
  before <- nfdb[which(nfdb$YEAR > 0 & nfdb$YEAR < nbacStartYear), ]
  backfill <- fireregimetools::filter_fire_records(before, fireCauses, "nfdb") |>
    yearAndFireID(nfireid = FALSE)

  years <- sort(unique(backfill$YEAR))
  message(sprintf(
    "  NBAC from %d: %d polygon(s); backfilling %d NFDB-only year(s): %s",
    nbacStartYear, nrow(nbac), length(years), paste(years, collapse = ", ")
  ))
  if (nrow(backfill) < nrow(nfdb)) {
    message(sprintf(
      "  NFDB polygons not used: %d with no year, %d from %d on, %d prescribed or of another cause",
      nrow(nfdb) - nDated, nDated - nrow(before), nbacStartYear, nrow(before) - nrow(backfill)
    ))
  }

  if (nrow(backfill) == 0L) {
    nbac
  } else if (nrow(nbac) == 0L) {
    backfill
  } else {
    tidyterra::bind_spat_rows(nbac, backfill)
  }
}

## `x` with only its `YEAR` and `NFIREID` columns; `NFIREID` NA when `nfireid` is FALSE or `x` has none.
yearAndFireID <- function(x, nfireid = TRUE) {
  out <- x[, "YEAR"]
  out$NFIREID <- if (isTRUE(nfireid) && "NFIREID" %in% names(x)) as.numeric(x$NFIREID) else rep(NA_real_, nrow(x))
  out
}

## The cells both burn maps cover (multi mode), as a logical vector over the cells of `flammableMap`:
## flammable (not NA, not 0), with the centre inside `studyArea`, and with a fire return interval
## (not NA, above 0). For LandMine these are the cells where it ignites fires: it masks its spread
## and rate-of-spread maps to `studyArea` and draws ignitions only where there is an interval. Its own
## FRI diagnostics use the same cells. Its fires can also spread into flammable cells of the study
## area that have no interval; those cells are left out here, as they are in the diagnostics.
##
## Through 1.1.0.9002 the historic map covered every flammable cell of the grid, which is the study
## area's bounding box, so it took in fires LandMine could not simulate. 14-33% of the grid's
## flammable cells in LandWeb lay outside the study area.
##
## `studyArea` or `fireReturnInterval` may be NULL: a fire model other than LandMine may have
## neither. Each one missing restricts nothing, and a message says so. The maps then cover cells the
## fire model may not burn, but they are still the same cells for both maps.
burnableCells <- function(flammableMap, studyArea = NULL, fireReturnInterval = NULL) {
  fv <- terra::values(flammableMap, mat = FALSE)
  burnable <- !is.na(fv) & fv != 0
  nFlammable <- sum(burnable)
  kept <- "flammable"

  if (is.null(studyArea)) {
    message("  no `studyArea`: the burn maps include any flammable cells outside the area the fire model burns")
  } else {
    sa <- if (inherits(studyArea, "SpatVector")) studyArea else terra::vect(studyArea)
    ## a polygon in another CRS would rasterize to no cell at all
    if (!terra::same.crs(sa, flammableMap)) {
      sa <- terra::project(sa, terra::crs(flammableMap))
    }
    inside <- !is.na(terra::values(terra::rasterize(sa, flammableMap, field = 1L), mat = FALSE))
    burnable <- burnable & inside
    kept <- c(kept, "inside `studyArea`")
  }

  if (is.null(fireReturnInterval)) {
    message("  no `fireReturnInterval`: the burn maps include any flammable cells without a fire return interval")
  } else {
    terra::compareGeom(fireReturnInterval, flammableMap)
    friv <- terra::values(fireReturnInterval, mat = FALSE)
    burnable <- burnable & !is.na(friv) & friv > 0
    kept <- c(kept, "with a fire return interval")
  }

  if (!any(burnable)) {
    stop(
      "No burnable cell: no cell of the grid is ", paste(kept, collapse = ", "), ". ",
      "Check that `studyArea` and `fireReturnInterval` cover the simulated area."
    )
  }
  message(sprintf(
    "  burn maps cover %d burnable cells (%s) of %d flammable cells",
    sum(burnable), paste(kept, collapse = ", "), nFlammable
  ))
  burnable
}

## The years of the observed record (multi mode): `historicYears` when it is set, else the first to the
## last year of the record itself, inclusive: every dated fire of `firePolys` (the record on the grid's
## extent, NBAC and the NFDB years before it), not only those in the burnable cells. A year in that span
## with no fire is a year in which nothing burned, so the historic map is a rate per year of record, as
## the fire cycle is the area burned over the length of the record (Li 2002, eq. 7).
## Through 1.1.0.9002 the divisor was the number of distinct years with a fire anywhere in the grid's
## bounding box, which left fire-free years out. Through 1.1.0.9009 the default span ran from the first
## to the last fire in the burnable cells, which left out fire-free years at either end and so overstated
## the rate, the more so the smaller the study area. `integer(0)` when `historicYears` is unset and the
## record holds no dated fire.
historicRecordYears <- function(firePolys, historicYears = c(NA, NA)) {
  if (!anyNA(historicYears)) {
    years <- seq(as.integer(historicYears[1]), as.integer(historicYears[2]))
  } else {
    dated <- firePolys$YEAR[which(firePolys$YEAR > 0)]
    years <- if (length(dated)) seq(as.integer(min(dated)), as.integer(max(dated))) else integer(0)
  }
  if (length(years)) {
    message(sprintf("  historic record %d-%d (%d years)", min(years), max(years), length(years)))
  } else {
    message("  historic record: no dated fire; the historic burn map is 0")
  }
  years
}

## The smallest whole factor by which a grid of cell size `res` (m) is aggregated to cells of at least `minCellHa`.
cellFactor <- function(res, minCellHa) {
  max(1L, as.integer(ceiling(sqrt(minCellHa * 1e4 / prod(res)) - 1e-9)))
}

## `x` (a rate or 0/1 per fine cell) as the mean over the burnable fine cells in each cell of the grid aggregated
## by `fact`: the share of the cell's burnable area. A coarse cell with no burnable fine cell is NA.
coarseShare <- function(x, burnable, fact) {
  x <- onCells(x, burnable)
  if (fact > 1L) {
    x <- terra::aggregate(x, fact, "mean", na.rm = TRUE)
    v <- terra::values(x, mat = FALSE)
    x <- terra::setValues(x, replace(v, is.nan(v), NA))
  }
  x
}

## The mean of `x`, a share per cell of the grid aggregated by `fact` (coarseShare()), over the burnable fine
## cells: each cell is weighted by the burnable fine cells it holds, so a cell at the edge of the land with one
## burnable fine cell counts as that one fine cell, not as a whole cell.
burnableMean <- function(x, flammableMap, burnable, fact) {
  n <- onCells(terra::rast(flammableMap, vals = 1), burnable)
  if (fact > 1L) n <- terra::aggregate(n, fact, "sum", na.rm = TRUE)
  stats::weighted.mean(terra::values(x, mat = FALSE), terra::values(n, mat = FALSE), na.rm = TRUE)
}

## The historic burn map (multi mode): the mean annual share of each cell's burnable area burned, on the
## grid of `flammableMap` aggregated by `fact` (see coarseShare()), NA where a cell has no burnable cell.
## Each year counts once per cell however many fires there were: the year's perimeters are overlaid
## (a fire counts where its polygon covers a fine cell's centre) and aggregated, and the years are summed
## and divided by the years of record (`recordYears`, historicRecordYears()).
historicBurnMap <- function(firePolys, flammableMap, burnable, recordYears, fact = 1L) {
  out <- coarseShare(terra::rast(flammableMap, vals = 0), burnable, fact) ## 0 on burnable coarse cells, NA elsewhere
  share <- terra::values(out, mat = FALSE)
  for (yr in if (nrow(firePolys) > 0L) unique(firePolys$YEAR) else NULL) {
    burned <- terra::rasterize(firePolys[which(firePolys$YEAR == yr), ], flammableMap, field = 1, background = 0)
    share <- share + terra::values(coarseShare(burned, burnable, fact), mat = FALSE)
  }
  out <- terra::setValues(out, share)
  if (length(recordYears)) out / length(recordYears) else out
}

## The mean annual cumulative burn map of the replicates, from their cumulative burn maps `files` (burns over
## `nYears` years), on their grid; and the burns each map counts (`burnTotals`, named by `reps`), to check against
## the fire sizes. Each map is added to a running sum as it is read (layerSum()), so one replicate's map is in
## memory at a time; through 2.0.1.9004 every replicate's map was held, stacked, and summed by terra::app(sum).
meanBurnMap <- function(files, reps, flammableMap, nYears) {
  total <- NULL
  burnTotals <- stats::setNames(numeric(length(files)), reps)
  for (i in seq_along(files)) {
    message(paste("Loading burn maps for rep", reps[i], "..."))

    stopifnot(file.exists(files[i]))

    cumulBurnMap <- terra::rast(files[i])

    ## sanity check
    terra::compareGeom(cumulBurnMap, flammableMap, res = TRUE)

    burns <- terra::values(cumulBurnMap, mat = FALSE)
    burnTotals[i] <- sum(burns, na.rm = TRUE)
    total <- layerSum(total, burns / nYears)
    if (i == 1L) grid <- cumulBurnMap
  }
  ## named as the stacked sum was, so the saved map is unchanged
  list(map = terra::rast(grid, vals = total / length(files), names = "sum"), burnTotals = burnTotals)
}

## The running form of terra::app(<layers>, sum, na.rm = TRUE): `x` added to `total`, the sum of the layers
## before it (NULL before the first), cell by cell. A cell takes `x` where `total` is NA, keeps `total` where `x`
## is NA, and adds the two elsewhere, in layer order, as terra's sum does; NA where every layer is. One running
## sum holds one map, where the stack of replicates held one per replicate.
layerSum <- function(total, x) {
  if (is.null(total)) return(x)
  none <- is.na(total)
  total[none] <- x[none]
  both <- !none & !is.na(x)
  total[both] <- total[both] + x[both]
  total
}

## `x` on the cells in `burnable` only: NA elsewhere, and 0 where `x` is NA inside them (no burn
## recorded is a burn rate of 0).
onCells <- function(x, burnable) {
  v <- terra::values(x, mat = FALSE)
  v[is.na(v)] <- 0
  v[!burnable] <- NA
  terra::setValues(x, v)
}

FireSummaries <- function(sim) {
  studyAreaName <- P(sim)$.studyAreaName

  ## the replicate of each directory (InitMulti() names `repDirs` by it); each replicate's fire sizes are
  ## read from its own directory and take its replicate from there (SpaDES.core::tagReplicate()), not
  ## from what the single-mode run guessed
  repIDs <- as.integer(names(mod$repDirs))
  readRep <- repFireSizesReader(mod$repDirs, repIDs, mod$useOutputs, mod$outputFiles)

  ## One replicate's fire sizes in memory at a time, so memory does not grow with the number of fires. The
  ## first pass reads, checks and summarises each replicate: its fire regime row, its fires per block, the sum
  ## of its fire sizes and the counts of its fires by size the figures are drawn from. The second writes them
  ## to one CSV. The fire regime and the fires per block are counted in fires, not in the rows of the fire
  ## sizes: LandMine records some fires as several rows (firesFromPieces()).
  pixelHa <- prod(mod$pixelSize) / 10^4
  byRep <- summariseReplicates(readRep, repIDs, P(sim)$simTimes,
                               resolveRegimePeriod(P(sim)$regimePeriod, P(sim)$simTimes),
                               P(sim)$summaryInterval, pixelHa, studyAreaName)
  ## each replicate's fire sizes against its burn map; the tables use the one, the maps the other
  checkBurnTotals(byRep$fireTotals, stats::setNames(mod$burnMapTotals, repIDs))

  f_out <- file.path(outputPath(sim), paste0("burnSummaries_fireSizes_allReps.csv"))
  writeAllReps(readRep, repIDs, byRep$columns, f_out)

  ## TODO: add this file to list of outputs
  sim <- registerOutputs(f_out, sim)

  mod$fireSizeCounts <- byRep$sizeCounts
  mod$fireRegime <- rbind(
    byRep$regime,
    observedFireRegime(mod$firePolys, mod$meanAnnualCumulBurnMapHistoric, mod$burnableMap, mod$recordYears)
  )
  mod$fireBlocks <- byRep$blocks
  for (x in c("fireRegime", "fireBlocks")) {
    f <- file.path(outputPath(sim), paste0("burnSummaries_", x, ".csv"))
    data.table::fwrite(mod[[x]], f)
    sim <- registerOutputs(f, sim)
  }

  return(invisible(sim))
}

## A function of `i` that reads the fire sizes of replicate `reps[i]` from its directory, `repDirs[i]`, tagged with
## that replicate (SpaDES.core::tagReplicate()), as a data.table: the CSV `outputFiles` lists when `useOutputs`, else
## the parquet partition. NULL for a replicate with no partition: one with no fires (write_burn_parquet() skips an
## empty table) or no output.
repFireSizesReader <- function(repDirs, reps, useOutputs, outputFiles) {
  if (useOutputs) {
    ## registerOutputs() records the CSV; the parquet partition is not registered, so
    ## outputs(sim) is what drives this arm.
    files <- repFiles(repDirs, "burnSummaries_fireSizes.csv", outputFiles)
    stopifnot(all(file.exists(files)))
    function(i) tagReplicate(data.table::fread(files[i]), reps[i], col = "rep", source = files[i])
  } else {
    roots <- file.path(repDirs, "burnSummaries_fireSizes")
    function(i) {
      ds <- fireregimetools::open_burn_dataset(roots[i])
      if (!is.null(ds)) {
        tagReplicate(data.table::as.data.table(dplyr::collect(ds)), reps[i], col = "rep", source = roots[i])
      }
    }
  }
}

## The fire sizes of multi mode when no replicate had a fire: none wrote a parquet, so there is no schema to read. A
## table with no columns wrote an empty CSV and stopped plotFun() at `simArea`, so this has the columns and types a
## replicate with LandMine fires reads back: create_fireSizes' columns, plus the parquet's `replicate`.
emptyFireSizes <- function() {
  data.table::data.table(
    simArea = character(0),
    rep = integer(0),
    year = character(0),
    simSize = integer(0),
    expSize = integer(0),
    fireID = integer(0),
    attempt = integer(0),
    targetSize = numeric(0),
    replicate = integer(0)
  )
}

## The first pass of FireSummaries(): the fire sizes of each replicate, `readRep(i)` for replicate `reps[i]`, are
## read, checked (checkFireYears()) and summarised, then dropped, so one replicate's fires are in memory at a time.
## Returns, over all replicates:
## - `regime`: the simulated fire regime, one row per replicate (simulatedFireRegime());
## - `blocks`: the fire per block of `blockYears` years (fireBlockTable()); each replicate's table has 0 in the
##   other replicates' rows, so the tables are summed;
## - `fireTotals`: the sum of each replicate's fire sizes (`rep`, `simSize`), for checkBurnTotals();
## - `sizeCounts`: the fires the figures draw, counted by size (fireSizeCounts());
## - `columns`: each replicate's table with no rows (NULL for a replicate with none), for writeAllReps().
## `year` is made a number once per replicate, after firesFromPieces() has grouped by it.
## `readRep()` must return a new table on each call, as reading the file does: this pass converts the table it gets
## in place (firesFromPieces(copy = FALSE)), and writeAllReps() reads each replicate again and needs it unchanged.
summariseReplicates <- function(readRep, reps, simTimes, period, blockYears, pixelHa, studyAreaName) {
  noFires <- data.frame(rep = integer(0), year = numeric(0), simSize = numeric(0))
  regime <- vector("list", length(reps))
  blocks <- fireBlockTable(noFires, reps, simTimes, blockYears, pixelHa)
  fireTotals <- list(data.frame(rep = integer(0), simSize = numeric(0)))
  columns <- vector("list", length(reps))
  sizeCounts <- fireSizeCounts(firesFromPieces(emptyFireSizes()), studyAreaName)
  for (i in seq_along(reps)) {
    part <- readRep(i)
    if (is.null(part)) {
      regime[[i]] <- simulatedFireRegime(noFires, reps[i], simTimes, pixelHa, period)
      next
    }
    checkFireYears(part$year)
    columns[[i]] <- part[0L]
    fireTotals[[length(fireTotals) + 1L]] <- data.frame(rep = reps[i],
                                                        simSize = sum(as.numeric(part$simSize), na.rm = TRUE))
    fires <- firesFromPieces(part, copy = FALSE) ## converts the columns of `part`, which is not used again
    rm(part)
    data.table::set(fires, j = "year", value = as.numeric(fires$year))
    regime[[i]] <- simulatedFireRegime(fires, reps[i], simTimes, pixelHa, period)
    b <- fireBlockTable(fires, reps, simTimes, blockYears, pixelHa)
    blocks$nFires <- blocks$nFires + b$nFires
    blocks$areaBurnedHa <- blocks$areaBurnedHa + b$areaBurnedHa
    sizeCounts <- fireSizeCounts(fires, studyAreaName, sizeCounts)
    rm(fires)
  }
  list(regime = do.call(rbind, regime), blocks = blocks, fireTotals = do.call(rbind, fireTotals),
       sizeCounts = sizeCounts, columns = columns)
}

## The second pass of FireSummaries(): the fire sizes of every replicate, `readRep(i)` for replicate `reps[i]`, in one
## CSV, `file`, appended a replicate at a time. `columns[[i]]` is replicate `i`'s table with no rows, as the first
## pass read it (summariseReplicates()). Bound together, they have the columns, in order and type, of the
## replicates' tables bound by data.table::rbindlist(fill = TRUE), as multi mode bound them through 2.0.1.9004; a
## replicate whose columns differ is bound to them before it is written. So the file is the one data.table::fwrite()
## wrote of the bound table. With no replicate, the columns of emptyFireSizes(). A replicate whose table is not the
## one the first pass read -- other columns or types, as from a reader that returned the table the first pass
## converted in place -- stops: its rows would not line up with the header.
writeAllReps <- function(readRep, reps, columns, file) {
  read <- Filter(Negate(is.null), columns)
  header <- if (length(read)) data.table::rbindlist(read, use.names = TRUE, fill = TRUE) else emptyFireSizes()
  data.table::fwrite(header, file)
  for (i in seq_along(reps)) {
    part <- readRep(i)
    if (is.null(part) && is.null(columns[[i]])) next
    if (is.null(part) || !identical(lapply(part, class), lapply(columns[[i]], class))) {
      extra <- setdiff(names(part), names(header))
      stop("burnSummaries: the fire sizes of replicate ", reps[i], " differ from the table the first pass read",
           if (length(extra)) paste0(" (columns the others lack: ", paste(extra, collapse = ", "), ")"),
           "; `readRep()` must return a new table on each call")
    }
    if (nrow(part) == 0L) next
    if (!identical(lapply(part, class), lapply(header, class))) {
      part <- data.table::rbindlist(list(header, part), use.names = TRUE, fill = TRUE)
    }
    data.table::fwrite(part, file, append = TRUE, col.names = FALSE)
  }
  invisible(file)
}

## The fires plotFun() draws -- those of the study area with a simulated or a target size above 0 -- counted by
## (`targetSize`, `simSize`), with how many of them have an `expSize` (`nExpSize`); added to `counts` when given.
## Sizes are whole cell counts, so a few tens of thousands of pairs stand for tens of millions of fires, and the
## histograms (their bins and medians), the hex bins and the regression line drawn from the counts are those of the
## fires. A fire model whose target sizes are not whole cell counts would give about one pair per fire: the figures
## would still be right, but the counts no smaller than the fires.
fireSizeCounts <- function(fires, studyAreaName, counts = NULL) {
  new <- fires[simArea == studyAreaName & (simSize > 0 | targetSize > 0),
               list(N = .N, nExpSize = sum(!is.na(expSize))), by = c("targetSize", "simSize")]
  if (is.null(counts)) return(new)
  data.table::rbindlist(list(counts, new), use.names = TRUE)[
    , list(N = sum(N), nExpSize = sum(nExpSize)), by = c("targetSize", "simSize")]
}

## Stops when a fire-size year is not a number: as.numeric() would make it NA, and the fire would drop out of
## every table silently.
checkFireYears <- function(year) {
  bad <- !is.na(year) & is.na(suppressWarnings(as.numeric(year)))
  if (any(is.na(year)) || any(bad)) {
    stop("burnSummaries: fire sizes with a year that is missing or not a number: ",
         paste(utils::head(unique(as.character(year[is.na(year) | bad])), 5), collapse = ", "),
         ". The fire model's `fireSizes` list must be named by simulation year.")
  }
  invisible(TRUE)
}

## Each replicate's burns counted two ways: the sum of its fire sizes, and the sum of its cumulative burn map
## (`burnMapTotals`, named by replicate), which adds 1 to a cell each time it burns. They agree when the fire
## model's fire table and burn map describe the same fires. Where they differ, a warning of class
## `burnSummariesBurnTotals` names the replicates: the tables use the fire sizes and the maps the burn map, so
## the two would describe different fires. Returns both totals per replicate. One pass over `fireSizes`, which
## multi mode gives as one row per replicate, the sum of its fire sizes (summariseReplicates()).
checkBurnTotals <- function(fireSizes, burnMapTotals) {
  reps <- as.integer(names(burnMapTotals))
  fromFires <- repGroups(as.numeric(fireSizes$simSize), fireSizes$rep, reps) |>
    vapply(sum, numeric(1), na.rm = TRUE, USE.NAMES = FALSE)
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

## Stops unless `r` is on a projected grid in metres: areas are cell counts times the cell size, taken as m.
## On a lon/lat grid the cell size is in degrees, and in a CRS in feet it is in feet.
checkMetreGrid <- function(r) {
  u <- suppressWarnings(terra::linearUnits(r))
  if (!isTRUE(all.equal(u, 1))) {
    stop("burnSummaries: the flammable map must be on a projected grid in metres; its CRS ",
         if (isTRUE(u == 0)) "is lon/lat" else if (is.na(u)) "is missing" else paste("has units of", u, "m"),
         ".")
  }
  invisible(r)
}

## `historicYears` as two whole years, first to last, or `c(NA, NA)` when it is unset (all `NA`, the
## default). Through 2.0.1.9006 a window with one year set was read as unset, and one whose first year came
## after its last was a record with no fire, both without a word; now each stops.
checkHistoricYears <- function(historicYears) {
  checkYearOrder(checkYearPair(historicYears, "historicYears", "to use every year of the record"), "historicYears")
}

## `regimePeriod` as two whole years, the first before the last, or `c(NA, NA)` when it is unset. The regime
## counts the fires in the years after the first up to the last, so a period whose years are equal holds none.
## Through 2.0.1.9006 a reversed period was reported as outside the simulation times.
checkRegimePeriod <- function(regimePeriod) {
  checkYearOrder(checkYearPair(regimePeriod, "regimePeriod", "for the whole run"), "regimePeriod", strict = TRUE)
}

## The pair of years `x` from checkYearPair(), unchanged; stops when its first year comes after its last, or,
## with `strict`, is not before it. An unset pair passes.
checkYearOrder <- function(x, name, strict = FALSE) {
  if (anyNA(x)) return(x)
  if (x[1] > x[2] || (strict && x[1] == x[2])) {
    stop("burnSummaries: `", name, "` runs from ", x[1], " to ", x[2], ": the first year ",
         if (strict) "must come before the last." else "comes after the last.")
  }
  x
}

## `nbacStartYear` as one whole year. Through 2.0.1.9006 an `NA` left the observed record empty: no NBAC
## fire is on or after it, and no NFDB fire before it.
checkNbacStartYear <- function(nbacStartYear) {
  if (length(nbacStartYear) != 1L || !isWholeYear(nbacStartYear)) {
    stop("burnSummaries: `nbacStartYear` must be one whole year, e.g. 1972, when NBAC begins; it is ",
         if (length(nbacStartYear)) paste(nbacStartYear, collapse = ", ") else "empty", ".")
  }
  as.integer(nbacStartYear)
}

## The parameter `name`, a pair of years, as two integers, or `c(NA, NA)` when it is unset (`NA` or
## `c(NA, NA)`, the default of `historicYears`, `summaryPeriod` and `regimePeriod`). One year set alone stops:
## each was read as unset through 2.0.1.9006, so the default was used without a word. So does a value that is
## not two whole years, an empty one included. `unset` says what leaving it unset does, for the message.
checkYearPair <- function(x, name, unset) {
  if (length(x) %in% 1:2 && all(is.na(x))) return(c(NA_integer_, NA_integer_))
  shown <- if (length(x)) paste(x, collapse = ", ") else "empty"
  if (length(x) != 2L) {
    stop("burnSummaries: `", name, "` must be two years, the first and last; it is ", shown, ".")
  }
  if (anyNA(x)) {
    stop("burnSummaries: `", name, "` has one year set (", shown, "). Set both, or neither ", unset, ".")
  }
  if (!all(isWholeYear(x))) {
    stop("burnSummaries: `", name, "` must be whole years; it is ", shown, ".")
  }
  as.integer(x)
}

## Which of `x` are whole numbers that as.integer() keeps: not `NA`, infinite, fractional or out of the integer
## range, any of which it would turn into `NA` (or truncate) and so back into an unset window or an empty record.
isWholeYear <- function(x) {
  if (!is.numeric(x)) return(rep(FALSE, length(x)))
  !is.na(x) & is.finite(x) & x == round(x) & abs(x) <= .Machine$integer.max
}

## One row per fire from the rows of `fireSizes`. LandMine (>= 1.0.13) records a fire that stalls in the
## second phase of its reburns as several rows: what burned, then the shortfall ignited again from new
## start cells, all sharing the fire's `fireID` and original `targetSize`. `fireID` is issued per burn
## year, so (rep, year, fireID) identifies one fire, and its pieces need not be contiguous. Those rows
## are summed into one fire (`simSize`, `expSize`), keeping `targetSize`, with `nPieces` rows. A row
## with no `fireID` (scfm, fireSense, LandMine before 1.0.13) is one fire. Fires of size 0 are kept;
## the tables leave them out. With `copy = FALSE` a data.table `fireSizes` is not copied first: its columns are
## converted and any missing one added, in place, for a caller that does not use it again.
firesFromPieces <- function(fireSizes, copy = TRUE) {
  ## the columns are converted below, by reference: on a copy unless `copy` is FALSE (as.data.table() copies a
  ## data.frame, and a data.table too)
  dt <- if (!data.table::is.data.table(fireSizes)) {
    data.table::as.data.table(fireSizes)
  } else if (isTRUE(copy)) {
    data.table::copy(fireSizes)
  } else {
    fireSizes
  }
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

## The years the simulated fire regime covers: `regimePeriod` when set, else the whole run, `simTimes`.
resolveRegimePeriod <- function(regimePeriod, simTimes) {
  regimePeriod <- checkRegimePeriod(regimePeriod)
  if (anyNA(regimePeriod)) return(simTimes)
  if (regimePeriod[1] < simTimes[1] || regimePeriod[2] > simTimes[2]) {
    stop("burnSummaries: `regimePeriod` (", regimePeriod[1], " to ", regimePeriod[2], ") is not within the ",
         "simulation times ", simTimes[1], " to ", simTimes[2], ". Set regimePeriod within the run's times.")
  }
  regimePeriod
}

## The simulated fire regime, one row per replicate in `reps` (a replicate with no fire has 0 fires):
## the number of fires, the area burned per year (the cells of the fires in the years after `period[1]`
## up to `period[2]`, over those years) and the largest fire, in ha. `period` is the whole run,
## `simTimes`, unless given (resolveRegimePeriod()); the simulated mean annual burn map is always the
## whole run. `fireSizes` has columns rep, year and simSize (cells). A fire's size is all the cells it
## burned: the table has no cell locations, so it cannot be cut to the burnable cells as the maps and the
## observed row are. One pass over `fireSizes`; a fire with no replicate or no year counts for none.
simulatedFireRegime <- function(fireSizes, reps, simTimes, pixelHa, period = simTimes) {
  if (!length(reps)) return(NULL)
  nYears <- period[2] - period[1]
  yr <- as.numeric(fireSizes$year)
  inPeriod <- which(yr > period[1] & yr <= period[2])
  s <- repGroups(as.numeric(fireSizes$simSize[inPeriod]), fireSizes$rep[inPeriod], reps) |>
    lapply(function(x) x[x > 0])
  data.frame(source = "simulated", rep = reps, firstYear = period[1], lastYear = period[2],
             nFires = vapply(s, length, integer(1)),
             areaBurnedHaPerYear = vapply(s, sum, numeric(1)) * pixelHa / nYears,
             largestFireHa = vapply(s, function(x) if (length(x)) max(x) * pixelHa else 0, numeric(1)))
}

## `x` split by replicate: element `i` holds the values of `x` whose `rep` is `reps[i]`, in their order, and is empty
## for a replicate with none. One pass, where a subset per replicate scanned every row once per replicate.
repGroups <- function(x, rep, reps) {
  u <- unique(reps)
  unname(split(x, factor(match(rep, u), levels = seq_along(u)))[match(reps, u)])
}

## The observed fire regime over the same land as the simulated one: area burned per year from the historic
## mean annual burn map (`historic`, NA off the burnable cells), and the number of fires and the largest fire
## from the burnable land inside each fire (observedFireCells(); a fire with no burnable cell is not counted).
## `burnableMap` is 1 on the burnable cells (burnableCells()), NA elsewhere. `recordYears` is
## historicRecordYears(); with no record, the first and last years are NA.
observedFireRegime <- function(firePolys, historic, burnableMap, recordYears) {
  pixelHa <- prod(terra::res(burnableMap)) / 10^4
  ## `historic` is a share of each (coarse) cell's burnable area; the burnable cells it holds turn it into ha
  fact <- round(terra::res(historic)[1] / terra::res(burnableMap)[1])
  burnableIn <- if (fact > 1) terra::aggregate(burnableMap, fact, "sum", na.rm = TRUE) else burnableMap
  burnableCellsIn <- observedFireCells(firePolys, burnableMap)
  span <- if (length(recordYears)) range(recordYears) else c(NA_integer_, NA_integer_)
  data.frame(source = "observed", rep = NA_integer_, firstYear = span[1], lastYear = span[2],
             nFires = sum(burnableCellsIn > 0),
             areaBurnedHaPerYear = sum(terra::values(historic, mat = FALSE) * terra::values(burnableIn, mat = FALSE),
                                       na.rm = TRUE) * pixelHa,
             largestFireHa = if (length(burnableCellsIn)) max(burnableCellsIn) * pixelHa else 0)
}

## The burnable cells of each observed fire (0 for a fire with none), one value per fire. NBAC cuts a fire
## that crosses a provincial, territorial, national park or DND boundary into one polygon per side, and the
## polygons share the fire's `NFIREID`, an ID NBAC assigns per year; their cells are summed into one fire,
## as firesFromPieces() sums LandMine's pieces. A polygon with no `NFIREID` (an NFDB fire, or supplied
## polygons without the column) is one fire. Through 2.0.0 each polygon was a fire.
observedFireCells <- function(firePolys, burnableMap) {
  if (nrow(firePolys) == 0L) return(numeric(0))
  cells <- terra::extract(burnableMap, firePolys, fun = sum, na.rm = TRUE, ID = FALSE)[[1]]
  cells[is.na(cells)] <- 0
  id <- if ("NFIREID" %in% names(firePolys)) firePolys$NFIREID else rep(NA, nrow(firePolys))
  fire <- ifelse(is.na(id), paste("polygon", seq_along(cells)), paste(firePolys$YEAR, id))
  fire <- factor(fire, levels = unique(fire))
  if (nlevels(fire) < length(fire)) {
    message(sprintf("  observed fires: %d polygons are %d fires (pieces of a fire share its NFIREID in a year)",
                    length(fire), nlevels(fire)))
  }
  as.numeric(tapply(cells, fire, sum))
}

## Fire per block of `blockYears` years per replicate: number of fires and area burned (ha). A block with
## no fire is 0, not missing. `block` = the year before the block's first: a block covers the fires of the
## years after `block` up to `block + blockYears`, as `regimePeriod` does (fires are stamped years
## `simTimes[1] + 1` to `simTimes[2]`). Blocks start at `simTimes[1]`, and a last block shorter than
## `blockYears` is left out.
fireBlockTable <- function(fireSizes, reps, simTimes, blockYears, pixelHa) {
  starts <- seq(simTimes[1], simTimes[2] - blockYears, by = blockYears)
  yr <- as.numeric(fireSizes$year)
  sz <- as.numeric(fireSizes$simSize)
  out <- expand.grid(rep = reps, block = starts)
  ## One pass over the fires. A fire is in block number `k = ceiling((year - simTimes[1]) / blockYears) - 1`
  ## (counting from 0), and `out` holds `rep` fastest, so its row is `rep + nReps * k`. A logical vector as
  ## long as the fire table for each (rep, block) pair took 4 kB per fire for 50 replicates of 20 blocks.
  ri <- match(fireSizes$rep, reps)
  k <- ceiling((yr - starts[1]) / blockYears) - 1
  keep <- !is.na(ri) & !is.na(k) & k >= 0 & k < length(starts) & sz > 0
  row <- ri[keep] + length(reps) * k[keep]
  area <- rowsum(sz[keep], row)
  out$nFires <- as.numeric(tabulate(row, nbins = nrow(out)))
  out$areaBurnedHa <- numeric(nrow(out))
  out$areaBurnedHa[as.integer(rownames(area))] <- area[, 1] * pixelHa
  out
}

## Area burned and number of fires per block, one line per replicate, with the observed burn rate scaled
## to a block (dashed) on the area panel. `data` = list(blocks = fireBlockTable(), observed = one row of
## observedFireRegime(), blockYears =, title =).
fireBlockPlot <- function(data) {
  b <- data$blocks
  long <- rbind(
    data.frame(rep = b$rep, block = b$block, value = b$areaBurnedHa / 1000,
               panel = sprintf("Area burned per %d years (thousand ha)", data$blockYears)),
    data.frame(rep = b$rep, block = b$block, value = b$nFires,
               panel = sprintf("Number of fires per %d years", data$blockYears))
  )
  obs <- data.frame(panel = sprintf("Area burned per %d years (thousand ha)", data$blockYears),
                    y = data$observed$areaBurnedHaPerYear * data$blockYears / 1000)
  ggplot2::ggplot(long, ggplot2::aes(block + data$blockYears / 2, value, colour = factor(rep))) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::geom_hline(data = obs, ggplot2::aes(yintercept = y), linetype = "dashed", colour = "black") +
    ggplot2::facet_wrap(~panel, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = "Simulation year (middle of the block)", y = NULL, colour = "Replicate",
                  title = data$title,
                  caption = sprintf("dashed: observed %d-%d burn rate, scaled to %d years (same land, burnable cells)",
                                    data$observed$firstYear, data$observed$lastYear, data$blockYears)) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")
}

## Side-by-side historic and simulated mean annual burn maps on one fill scale.
cumulBurnMapPlots <- function(historic, simulated, studyAreaName, use_palette = "muted") {
  limits <- range(c(terra::values(historic), terra::values(simulated)), finite = TRUE)
  legendTitle <- "Mean annual burn\n(share of burnable area per year)"

  mapPlot <- function(r, title) {
    ggplot2::ggplot() +
      tidyterra::geom_spatraster(data = r) +
      tidyterra::scale_fill_whitebox_c(palette = use_palette, limits = limits, name = legendTitle) +
      ggplot2::theme_bw() +
      ggspatial::annotation_north_arrow(
        location = "bl",
        which_north = "true",
        pad_x = ggplot2::unit(0.25, "in"),
        pad_y = ggplot2::unit(0.25, "in"),
        style = north_arrow_fancy_orienteering
      ) +
      ggplot2::xlab("Longitude") +
      ggplot2::ylab("Latitude") +
      ggplot2::ggtitle(paste(title, "mean annual cumulative burn map for", studyAreaName))
  }

  (mapPlot(historic, "Historic") | mapPlot(simulated, "Simulated")) +
    patchwork::plot_layout(guides = "collect")
}

## The fire-size figures of multi mode, from `counts`, the fires counted by size (fireSizeCounts()); sizes in ha at
## `pixelSizeHa` per cell. `histSim` and `histExp`: the number and median size of fires per log-size bin, of simulated
## and of expected (target) sizes; `expVsSim` and `expVsSimHex`: target against simulated size, as a regression line
## (lmLine()) and as hex bins. Each is NULL when not drawn. Drawn from the counts, they are the figures of the fires:
## a histogram from counts of each size (fire_size_histogram(count_col =)), hex bins weighted by those counts, and the
## least-squares line of the fires.
fireSizePlots <- function(counts, pixelSizeHa, studyAreaName) {
  out <- list(histSim = NULL, histExp = NULL, expVsSim = NULL, expVsSimHex = NULL)

  ## LandMine draws a target size for each fire (`targetSize`, LandMine >= 1.0.13); scfm and fireSense set
  ## none. LandMine's `expSize` (its `maxSize`) is not used as the expected size: its reburns rewrite it to
  ## what burned, so it equals `simSize` by construction and the plots could show no shortfall.
  fireModelUsesTargetSize <- isFALSE(all(is.na(counts$targetSize)))

  if (!isTRUE(fireModelUsesTargetSize) && any(counts$nExpSize > 0)) {
    message("no target fire sizes (`targetSize`, LandMine >= 1.0.13); skipping the expected fire-size plots")
  }

  ## fire-size distribution (per Dave's email / Eliot): number of fires per log-size bin, with the
  ## median log fire size per bin overlaid on a secondary axis. fireregimetools::fire_size_histogram()
  ## takes raw sizes (ha) and logs internally, replacing the bespoke hist() + stat_summary_bin() code.
  simSizes <- counts[, list(n = sum(N)), by = "simSize"][, simSizeHa := simSize * pixelSizeHa]
  out$histSim <- fireregimetools::fire_size_histogram(
    simSizes,
    size_col = "simSizeHa",
    size_unit = "ha",
    title = paste("Total simulated number and size of fires in", studyAreaName),
    count_col = "n"
  )

  if (isTRUE(fireModelUsesTargetSize)) {
    expSizes <- counts[, list(n = sum(N)), by = "targetSize"][, expSizeHa := targetSize * pixelSizeHa]
    out$histExp <- fireregimetools::fire_size_histogram(
      expSizes,
      size_col = "expSizeHa",
      size_unit = "ha",
      title = paste("Total expected number and size of fires in", studyAreaName),
      count_col = "n"
    )

    ## exp vs sim fire sizes
    sizes <- counts[, list(expSizeHa = targetSize * pixelSizeHa, simSizeHa = simSize * pixelSizeHa, n = N)]
    out$expVsSim <- ggplot2::ggplot(lmLine(sizes$expSizeHa, sizes$simSizeHa, sizes$n),
                                    ggplot2::aes(x = x, y = y, ymin = ymin, ymax = ymax)) +
      ggplot2::geom_smooth(stat = "identity") +
      ggplot2::scale_x_continuous(limits = c(0, NA)) +
      ggplot2::scale_y_continuous(limits = c(0, NA)) +
      ggplot2::xlab("Expected fire size (ha)") +
      ggplot2::ylab("Simulated fire size (ha)") +
      ggplot2::ggtitle(paste("Expected vs. simulated fire sizes in", studyAreaName)) +
      ggplot2::theme_bw() +
      ggplot2::geom_abline(slope = 1, lty = "dotted")

    out$expVsSimHex <- ggplot2::ggplot(sizes, ggplot2::aes(x = expSizeHa, y = simSizeHa, weight = n)) +
      ggplot2::geom_hex(bins = 50) +
      ggplot2::xlab("Expected fire size (ha)") +
      ggplot2::ylab("Simulated fire size (ha)") +
      ggplot2::ggtitle(paste("Expected vs. simulated fire sizes in", studyAreaName)) +
      ggplot2::theme_bw() +
      ggplot2::geom_abline(slope = 1, lty = "dotted")
  }
  out
}

## The least-squares line of `y` on `x`, with its 95% confidence band, as ggplot2::geom_smooth(method = lm) draws it
## through one point per fire, from points (`x`, `y`) that stand for `n` fires each: predict.lm()'s fit, standard
## error and confidence interval at the `npoints` evenly spaced values from the smallest to the largest `x` at which
## geom_smooth() predicts. The fit is from the fires' means and the sums of squares about them, so it is lm()'s to
## rounding. Points whose `x` or `y` is not finite are left out, as geom_smooth() leaves them out, and with fewer than
## two values of `x` there is no line (no rows), as geom_smooth() draws none.
lmLine <- function(x, y, n, npoints = 80, level = 0.95) {
  ok <- is.finite(x) & is.finite(y) & n > 0
  x <- x[ok]
  y <- y[ok]
  n <- as.numeric(n[ok])
  if (length(unique(x)) < 2L) {
    return(data.frame(x = numeric(0), y = numeric(0), ymin = numeric(0), ymax = numeric(0), se = numeric(0)))
  }
  nFires <- sum(n)
  mx <- sum(n * x) / nFires
  my <- sum(n * y) / nFires
  sxx <- sum(n * (x - mx)^2)
  slope <- sum(n * (x - mx) * (y - my)) / sxx
  intercept <- my - slope * mx
  df <- nFires - 2
  s2 <- sum(n * (y - intercept - slope * x)^2) / df ## residual variance
  xs <- seq(min(x), max(x), length.out = npoints)
  fit <- intercept + slope * xs
  se <- sqrt(s2 * (1 / nFires + (xs - mx)^2 / sxx))
  half <- stats::qt((1 + level) / 2, df) * se
  data.frame(x = xs, y = fit, ymin = fit - half, ymax = fit + half, se = se)
}

### template for plot events
plotFun <- function(sim) {
  # ! ----- EDIT BELOW ----- ! #
  studyAreaName <- P(sim)$.studyAreaName

  ## cumulative burn maps
  use_palette = "muted" # "bl_yl_rd"

  ggCumulBurnMap <- cumulBurnMapPlots(
    mod$meanAnnualCumulBurnMapHistoric,
    mod$meanAnnualCumulBurnMap,
    studyAreaName,
    use_palette
  )

  if ("png" %in% P(sim)$.plots) {
    fggCumulBurnMap <- file.path(figurePath(sim), "cumulative_burn_maps.png")
    ggplot2::ggsave(fggCumulBurnMap, ggCumulBurnMap, height = 10, width = 20, device = ragg::agg_png)
    sim <- registerOutputs(fggCumulBurnMap, sim)
  }

  ## fire per block of summaryInterval years, by replicate, against the observed rate
  Plots(
    data = list(blocks = mod$fireBlocks, observed = mod$fireRegime[mod$fireRegime$source == "observed", ],
                blockYears = P(sim)$summaryInterval, title = paste("Fire per", P(sim)$summaryInterval, "years in", studyAreaName)),
    fn = fireBlockPlot, filename = "fire_per_block", path = figurePath(sim),
    types = P(sim)$.plots, ggsaveArgs = list(width = 8, height = 6, units = "in")
  )

  ## fire size histograms w/ median fire sizes, and expected against simulated fire sizes, drawn from the counts
  ## of fires by size (fireSizeCounts())
  gg <- fireSizePlots(mod$fireSizeCounts, prod(mod$pixelSize) / 10^4, studyAreaName)

  ## fire_size_histogram() returns NULL when no fire has a positive size (e.g. every replicate
  ## was fire-free), so there is no histogram to save; skip it, as the expected-size plots are
  ## skipped for a fire model without target sizes.
  if ("png" %in% P(sim)$.plots) {
    if (!is.null(gg$histExp)) {
      fggHistExp <- file.path(figurePath(sim), "expected_number_size_fires.png")
      ggplot2::ggsave(fggHistExp, gg$histExp, height = 10, width = 10, device = ragg::agg_png)
      sim <- registerOutputs(fggHistExp, sim)
    }

    if (is.null(gg$histSim)) {
      message("no simulated fires in ", studyAreaName, "; skipping the fire-size histogram")
    } else {
      fggHistSim <- file.path(figurePath(sim), "simulated_number_size_fires.png")
      ggplot2::ggsave(fggHistSim, gg$histSim, height = 10, width = 10, device = ragg::agg_png)
      sim <- registerOutputs(fggHistSim, sim)
    }
  }

  if (!is.null(gg$expVsSim)) {
    if ("png" %in% P(sim)$.plots) {
      ## NOTE: keep 1:1 aspect ratio on these plots
      fggExpVsSim <- file.path(figurePath(sim), "exp_vs_sim_fire_sizes.png")
      ggplot2::ggsave(
        filename = fggExpVsSim,
        plot = gg$expVsSim,
        height = 10,
        width = 10,
        device = ragg::agg_png
      )
      sim <- registerOutputs(fggExpVsSim, sim)

      fggExpVsSimHex <- file.path(figurePath(sim), "exp_vs_sim_fire_sizes_hex.png")
      ggplot2::ggsave(
        filename = fggExpVsSimHex,
        plot = gg$expVsSimHex,
        height = 10,
        width = 10,
        device = ragg::agg_png
      )
      sim <- registerOutputs(fggExpVsSimHex, sim)
    }
  }

  ## TODO: is it worth testing fire size distributions? (very slow, and plots show they're bang-on)
  # kSamples::ad.test(subsetDT$simSize, subsetDT$expSize) ## TODO: output this somewhere...

  ## TODO: registerOutputs
  # registerOutputs(c(fggCumulBurnMap, fggHistExp, fggHistSim, fggExpVsSim, fggExpVsSimHex), sim)

  # ! ----- STOP EDITING ----- ! #
  return(invisible(sim))
}

.inputObjects <- function(sim) {
  ## the same data year as the vegetation modules (Biomass_core, Biomass_borealDataPrep, ...)
  paramCheckOtherMods(sim, "dataYear", ifSetButDifferent = "error")
  ## NOTE: fireSize table can be derived from 'burnSummary' or 'fireSize' objects,
  ## so don't implement a hard requirement for either here.
  if (P(sim)$mode == "single") {
    stopifnot(suppliedElsewhere("burnMap", sim))

    ## Create the initial rstTimeSinceFire HERE (in addition to InitSingle) when
    ## flammableMap is supplied directly, so modules that init BEFORE burnSummaries --
    ## e.g. LandMine's Init compareGeom() -- see a non-NULL rstTimeSinceFire (this module
    ## supersedes timeSinceFire, whose .inputObjects used to create it). fireSense supplies
    ## flammableMap via the flammableRTM synonym in InitSingle, so this block is skipped
    ## there (flammableMap not yet present) and InitSingle creates it as before.
    if (is.null(sim$rstTimeSinceFire) && !is.null(sim[["flammableMap"]])) {
      if (!is.null(sim$nonForest_timeSinceDisturbance)) {
        sim$rstTimeSinceFire <- reproducible::postProcess(
          sim$nonForest_timeSinceDisturbance,
          to = sim$flammableMap
        )
      } else {
        sim$rstTimeSinceFire <- LandR::prepInputsStandAgeMap(
          rasterToMatch = sim$flammableMap, ## resample SCANFI (30 m) to the flammableMap grid
          dataSource = "SCANFI",
          dataYear = P(sim)$dataYear,
          ageFun = "terra::rast",
          maskWithRTM = TRUE,
          destinationPath = inputPath(sim)
        )

        ## non-flammable areas are permanent
        sim$rstTimeSinceFire[sim$flammableMap[] == 0L] <- NA
        sim$rstTimeSinceFire[] <- as.integer(sim$rstTimeSinceFire[])
      }
    }
  }

  return(invisible(sim))
}
