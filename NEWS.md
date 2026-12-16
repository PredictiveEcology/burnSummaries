# burnSummaries (development version)

* `summaryPeriod` and `regimePeriod` with one year set stop too (2.0.1.9007), as do values that are not two whole
  years. Each was read as unset, so the default period was used: the last 30% of the run for `summaryPeriod`
  (on a run shorter than 1000 years with a message that it was not set), the whole run for `regimePeriod`.
  `regimePeriod` is checked at the start of multi mode, with `historicYears`, and so is a `regimePeriod` outside
  the simulation times, before the burn maps are read: it used to stop only when the summaries were made.
  A period whose first year comes after its last now stops with a message that says so: a reversed
  `summaryPeriod` failed later with R's "wrong sign in 'by' argument", and a reversed `regimePeriod`, or one
  whose years are equal, was reported as outside the simulation times. The errors for a period outside the
  simulation times now begin with "burnSummaries:", as the module's other parameter checks do.
* Multi mode stops on an observed-record window it cannot use (2.0.1.9007), before it reads any file: a
  `historicYears` with one year set, which was read as unset so the record took every year; one whose first year
  comes after its last, which gave a record with no fire; and an `nbacStartYear` of `NA`, which left the record
  empty. The error says which. A window left unset, all `NA`, is unchanged, and supplied `firePolys`, which do not
  use `nbacStartYear`, are not checked for it.
* `reqdPkgs` needs fireregimetools 0.1.2.9004 (2.0.1.9007), which stops rather than count the fires before 1972
  twice when the input folder holds an NFDB release that is not split by year, such as `NFDB_poly_20210707`: a
  `historicYears` window from before 1972 fetches the pre-1972 polygons beside it.
* Multi mode can include the NFDB polygons before 1972 in the observed fire record again (2.0.1.9006): they are
  downloaded when `historicYears` is set and starts before 1972 (and before `nbacStartYear`). They are a separate
  archive, which `fireregimetools::fetch_nfdb_polys()` fetches only with `include_pre1972 = TRUE`; since 1.0.2 the
  module has read only the 1972-onward archive, so the NFDB backfill of the years before `nbacStartYear` (1972 by
  default) was empty whatever the window. The archive goes to `NFDB_poly_pre1972` in the input folder
  (`pre1972_dest`, so `reqdPkgs` needs fireregimetools 0.1.2.9003 or later). A run that leaves `historicYears` unset
  is unchanged: its observed record starts in 1972, because those perimeters, mapped mostly from the air,
  overestimate area burned. Supplied `firePolys` are unchanged too.
* Breaking: multi mode no longer creates `sim$fireSizes`, the fire sizes of every replicate in one table, and
  `fireSizes` is removed from the module's outputs (2.0.1.9005), so the next release is 3.0.0. The table is still written
  in full, as `burnSummaries_fireSizes_allReps.csv`.
* Multi mode holds one replicate's fire sizes at a time (2.0.1.9005), so its memory no longer grows with the number
  of fires. Its tables and maps are unchanged, and so are the data its figures draw, except that the line of expected
  against simulated fire size differs by floating-point rounding (under 1e-8 ha). It used to bind every replicate's
  fire sizes into one table, hold several copies of it, stack every replicate's burn map, and draw the fire-size
  figures from one row per fire. Now a first pass reads, checks and summarises each replicate in turn (its fire
  regime row, its fires per block, the sum of its fire sizes, and its fires counted by target and simulated size),
  and a second appends each replicate to `burnSummaries_fireSizes_allReps.csv`, in the columns and types the bound
  table had. The burn maps are added to a running sum as they are read. The figures are drawn from the counts of
  fires by size, which are whole cell counts, so a few tens of thousands of pairs stand for tens of millions of
  fires: the histograms with `fireregimetools::fire_size_histogram(count_col =)` (so `reqdPkgs` needs fireregimetools
  0.1.2.9002 or later), the hex bins weighted by the counts, and the regression line from the fires' sums of squares.
  50 replicates of 1000 years, the module run alone: 14.8 million fires peaked at 4.8-4.9 GiB in 119-136 s, against
  10.6 GiB in 164-172 s with 2.0.1.9004 (two runs each); 78 million fires at 20.9-22.6 GiB in 440-480 s (three runs),
  against 373 GiB and 72 minutes with 2.0.1. What remains is mostly the observed fire record read in `init`, which
  does not grow with the simulated fires.
* `reqdPkgs` names hexbin (2.0.1.9005). The expected-against-simulated fire-size figure uses `ggplot2::geom_hex()`,
  which needs hexbin, and ggplot2 only suggests it, so a library without hexbin failed to draw that figure.
* `simulatedFireRegime()` and `checkBurnTotals()` make one pass over the fires instead of one per replicate, and
  `firesFromPieces()` takes `copy = FALSE` to convert a table it is given in place.
* The block table (`burnSummaries_fireBlocks.csv`) is built in one grouped pass over the fires (2.0.1.9004). The table is
  unchanged. It used to hold a logical vector as long as the fire table for each replicate and block (1000 of them for 50
  replicates of 20 blocks), which took 4 kB per fire: 78 million fires peaked at 373 GiB. It now takes no memory beyond the fire table.
* `reqdPkgs` names forestInputs 0.0.1.9005 or later (2.0.1.9003). The stand age map used when no
  `nonForest_timeSinceDisturbance` is supplied comes from `prepInputsStandAgeMap()`, which moved from LandR
  to forestInputs (LandR re-exports it), so a pipeline that fingerprints modules by their `reqdPkgs` now
  re-runs this module when only forestInputs changes.
* `reqdPkgs` needs fireregimetools 0.1.2.9001 or later (2.0.1.9002). From that version a fire of natural cause is a
  wildfire whatever its prescribed flag, so the observed burn rates keep fires such as the 2017 Kenow Fire, which
  NBAC flags as prescribed. The tests of the prescribed-burn rule now use burns of human or unknown cause.
* The inputs, parameters and outputs tables of `burnSummaries.Rmd` are drawn with `SpaDES.docs::moduleTable()` (SpaDES.docs 0.6.5.9000 or later). In a PDF they continue across pages with their header repeated, in place of a single float that was cut off at the bottom of the page or, when long enough, stopped LaTeX.
* The figures are saved with `device = ragg::agg_png`, and `ragg` is in `reqdPkgs`. The `type = "cairo"` they
  passed was already ignored: ggplot2 uses ragg for PNG files whenever it is installed. Naming the device means a
  run without ragg fails instead of quietly drawing them with the slower `grDevices::png()`.

# burnSummaries 2.0.1

* Requires fireregimetools 0.1.2 or later.
* The observed fire regime counts a fire that NBAC split at a provincial, territorial or national park
  boundary once: NBAC polygons that share an `NFIREID` in a year are one fire, and their burnable cells are
  summed, as LandMine's pieces are. Each NFDB polygon is still one fire, and the burn maps are unchanged.
  Through 2.0.0 each polygon was a fire, so the observed `nFires` was higher and `largestFireHa` could be
  lower where a fire crossed a boundary inside the study area. Supplied `firePolys` are grouped the same way
  when they carry `NFIREID`.
* The README says which unburned land the observed burn rate includes: NBAC's Landsat-mapped fires leave out
  unburned islands and water as holes, which the burn map respects, so only perimeters drawn without holes
  and patches smaller than a cell add unburned land.

# burnSummaries 2.0.0

## Documentation

* The README shows the module's events, the objects each reads and writes, and a figure per event,
  generated from the code (needs SpaDES.core 3.2.1.9068 or later; older versions leave them out).
* The README defines each fire-regime metric the module reports, with references.

## Replicates from SpaDES.core; `.rep` (`1.1.0.9012`)

* New parameter `.rep` (single mode): the replicate this run is, as `setupProject()` sets it in
  `.globals$.rep`. When it is `NA` (the default), the replicate is `reps` if it names one, else the last
  `repNN` folder of `outputPath`, as before.
* Multi mode uses SpaDES.core's replicate helpers (SpaDES.core >= 3.2.1.9077, PredictiveEcology/SpaDES.core#543): the replicate numbers are the
  names of `dirnamesFromSet()`'s result, each replicate's files come from `repFiles()`, and each replicate's
  fire sizes are tagged with `tagReplicate()`. The module's own copies are gone; the behaviour is the same,
  except that a replicate directory whose name does not end in its number no longer stops multi mode.

## Errors and warnings instead of silent losses (`1.1.0.9011`)

* Multi mode tags each replicate's fire sizes with the replicate of the directory they were read from. Rows
  with no replicate take it; rows naming another replicate stop, as a single-mode run given the wrong `reps`
  would otherwise have its fires counted for that replicate and its own look fire-free.
* Single mode finds its replicate in the last `repNN` component of `outputPath` when `reps` does not name one.
  The old pattern ran from the first `rep` and a digit to the end of the path, so `.../rep07/out` gave `NA`.
* A fire-size year that is missing or not a number stops multi mode; it used to drop the fire from every table.
* Multi mode stops when the flammable map is not on a projected grid in metres (lon/lat, feet, or no CRS):
  areas are cell counts times the cell size, taken as metres.
* Multi mode warns (class `burnSummariesBurnTotals`) when a replicate's fire sizes do not add up to the burns on
  its burn map: the tables use the one and the maps the other.
* Supplied `firePolys` are repaired with `spatialutils::repair_geoms()`, as fireregimetools repairs the
  downloaded record. An invalid polygon of no area was in no map but counted as a fire. A `YEAR` given as text
  is read as a number, and the log counts the polygons left out for having no year.
* `stringr` is no longer a dependency; `spatialutils` is.

## Fires counted whole; the observed record's full span (`1.1.0.9010`)

* The fire regime and fire per block tables, and the fire-size figures, count fires, not rows of
  `fireSizes`. LandMine (>= 1.0.13) records a fire that stalls in the second phase of its reburns as
  several rows sharing (rep, year, `fireID`); each counted as a fire, so the number of fires was too
  high and the largest fire was the largest piece. A row with no `fireID` (scfm, fireSense) is one fire.
  Area burned is unchanged.
* The expected fire sizes in `expected_number_size_fires.png` and the expected-against-simulated plots
  are LandMine's `targetSize`, compared with each fire's summed size. `expSize` (LandMine's `maxSize`)
  equals the burned size by construction, so those plots could not show a fire that fell short. Without
  `targetSize` (LandMine before 1.0.13) the expected-size plots are skipped, with a message.
* With `historicYears` unset, the observed record's years are the first to the last year of the record
  itself (NBAC, and the NFDB years before it, on the grid's extent), not the first to the last year with a
  fire in the burnable cells. Fire-free years at either end of the record count, as the fire cycle is the
  area burned over the length of the record; leaving them out overstated the observed rate, more so in a
  small study area. Runs that set `historicYears` are unchanged.

## Burn maps at cells of at least 100 ha; observed fires by cause (`1.1.0.9007` to `1.1.0.9009`)

* The two mean annual burn maps (`meanAnnualCumulBurnMap.tif`, `meanAnnualCumulBurnMapHistoric.tif`) are now on a
  coarser grid: the flammable grid aggregated by the smallest whole factor whose cell is at least the new parameter
  `minCellHa` (default 100 ha; 240 m cells become 1.2 km, 144 ha), as fire perimeters are only meaningful at about
  100 ha. Values are the mean annual share of the cell's burnable area burned (was: burns per 240 m cell per year).
  A coarse cell with no burnable cell is `NA`. The observed map counts each year once per cell, however many
  polygons overlap there. The observed row of `burnSummaries_fireRegime.csv` takes its area from that map.
* The observed record drops prescribed burns, which no simulation models, and with the new parameter `fireCauses`
  keeps only the fires of those cause groups (`natural`, `unknown`, `human`, `other`). The default, `NULL`, keeps
  every cause; fireSense runs set it to the causes their fits model, `c("natural", "unknown")`. The selection is
  `fireregimetools::filter_fire_records()` (fireregimetools >= 0.1.0.9012), which reads NBAC `FIRECAUS` / NFDB
  `CAUSE` and finds prescribed burns by `PRESCRIBED`, `FIRE_TYPE`, `CAUSE` and `CAUSE2`. Selecting by cause in a
  record with no cause column stops. This also changes the fire count and largest fire of the observed regime row.
* The mean annual burn rates in the log weight each coarse cell by the burnable cells it holds, so they are the
  share of the burnable area burned per year (was: every coarse cell counted alike, so an edge cell with one
  burnable cell counted as much as a full one). The maps are unchanged.

## `simOutputPath` is not part of the event cache keys (`1.1.0.9006`)

* `simOutputPath` is no longer part of the module's event cache keys (`defineParameter(cacheKey = FALSE)`;
  SpaDES.core >= 3.2.1.9057). No code reads it; its default, `outputPath(sim)`, differs between machines. The
  event cache keys of this module change once.

## Time since fire is reset in the year a cell burns (`1.1.0.9005`)

* `update_tsf` (single mode) now runs after the fire model's burn each year (priority 8), so a cell reads 0 in
  the year it burns, as the fire model's own count does (e.g. scfmSpread's `timeSinceFire`). At the default
  priority (5) it ran before fireSense_burn's burn (5.13) and scfmSpread's (7.5), and reset a burned cell a
  year late; with LandMine (Burn at 2.5) nothing changes.

## Fire regime window, observed fire count, no `reportingPolygons`

* New parameter `regimePeriod` (multi mode, default `c(NA, NA)`): the first and last simulation year the simulated
  rows of `burnSummaries_fireRegime.csv` cover, e.g. `c(700L, 1000L)` to leave out a run's transient. The default
  is the whole run, as before. The burn maps and `burnSummaries_fireBlocks.csv` still cover the whole run.
* The observed row counts fires (`nFires`) on the burnable cells only, as its area and largest fire already did
  (was: every fire in the grid's extent).
* The simulated rows still count every cell a fire burned: `fireSizes` has no cell locations, so they cannot be
  cut to the burnable cells.
* `burnSummaries_fireBlocks.csv` blocks now cover the years after `block` up to `block + summaryInterval`, like
  `regimePeriod`; fires are stamped years 1 to the end, so the last year's fires fell outside every block.
  The `fire_per_block.png` caption says burnable cells (was: flammable).
* Multi mode no longer requires `reportingPolygons`, which the module never used.

## Supplied fire polygons and `historicYears` with the burnable cells

* The observed record is the supplied `firePolys` when given, else the downloaded NBAC record with
  NFDB before `nbacStartYear`. Either way, undated fires (`YEAR` 0, -9999 or missing) are dropped and
  `historicYears` limits it to those years. The historic map counts it on the burnable cells only.
* Supplied `firePolys` are projected to the grid's CRS and cropped to its extent, as the downloaded
  record is. In another CRS, `rasterize()` counted no cell of them, without an error, so the
  historic map was 0 and the log said there was no fire in the burnable cells.
* The historic map divides by `historicYears`' span when it is set (fire-free years in it count), and
  otherwise by the first to the last year with a fire in the burnable cells.
* The observed row of `burnSummaries_fireRegime.csv` has the same land: its area burned per year is
  the historic map's, and its largest fire is the burnable land inside the polygon (was: the flammable
  land). Without `studyArea` and `fireReturnInterval` these are the flammable cells, as before. Its
  first and last years are NA when there is no record.

* Multi mode finds replicate folders named by the bare number (`.../370/16/`, as `SpaDES.project::pathBuild()` writes them), not only `rep16`: SpaDES.core >= 3.2.1.9057 (PredictiveEcology/SpaDES.core#515).

* `dataYear` is numeric (`2020`, was the integer `2020L`), as in the vegetation modules, and `.inputObjects` stops when another module has a different `dataYear` (`paramCheckOtherMods()` compares with `identical()`, so `2020L` would not match `2020`).

## Fire regime tables in multi mode

* Multi mode writes `burnSummaries_fireRegime.csv`: per replicate, the number of fires, the area burned
  per year and the largest fire (ha), plus one row for the observed record over the same flammable land.
  It also writes `burnSummaries_fireBlocks.csv` (fires and area burned per `summaryInterval` years, per
  replicate) and draws them in `fire_per_block.png`, with the observed burn rate for comparison.
* New parameter `historicYears` (multi mode) limits the observed record to those years, for the
  historic burn map and the observed fire regime. The default, `NA`, keeps every year, as before.
* Single mode, and so what each replicate writes, is unchanged.

## Multi mode reads replicate files from `outputsDF`

* `InitMulti()` and `FireSummaries()` can take each replicate's burn map, flammable map and fire-size CSV from `outputsDF` (the combined `outputs(sim)` of the runs being summarised), matching each replicate directory and file name exactly. Without `outputsDF`, they read `outputPath(sim)/rep<NN>` as before.
* Observed fire perimeters can be supplied as `firePolys`, a list of `SpatVector`s with a `YEAR` column, instead of being downloaded.
* Needs SpaDES.core >= 3.2.1.9057 (`dirnamesFromSet()`, `resolveSimYears()`, `padYears()`; from 3.2.1.9038 `dirnamesFromSet(leafOnly = FALSE)` returns the replicate folder, not a subfolder).

## `summaryPeriod` is a simulation time

* `summaryPeriod` is now absolute simulation times everywhere. `init` added `start(sim)` to it again, both when scheduling the first `save_single` snapshot and when listing the snapshot times, so `summaryPeriod = c(2020, 3020)` in a run starting at 2020 summarised 4040 to 5040, and no `rstTimeSinceFire` was saved during the summary period. Runs starting at 0 are unchanged.
* `summaryPeriod` now defaults to `NA`, meaning the last 30% of the run: still years 700 to 1000 of a 1000-year run, but a shorter run summarises its own last 30% (with a message) instead of finding no summary years. A supplied `summaryPeriod` outside the run's times stops with an error naming both ranges.

## Historic and simulated burn maps cover the same cells; the historic map is a rate per year (`1.1.0.9003`)

* Multi mode restricts both mean annual burn maps, historic and simulated, to the same cells:
  flammable, with the centre inside `studyArea`, and with a fire return interval
  (`fireReturnInterval` not NA and above 0). For LandMine these are the cells where it ignites
  fires, and the cells its FRI diagnostics use. The historic map covered every cell of the grid,
  which is the study area's bounding box, so it took in fires LandMine could not simulate: in
  LandWeb, 14-33% of the grid's flammable cells lie outside the study area.
* `studyArea` and `fireReturnInterval` are new, optional inputs. A fire model without them (scfm,
  fireSense) can leave either out: that restriction is then skipped, with a message, and both maps
  cover every flammable cell, as before.
* The historic map divides each cell's recorded fires by the span of the record: the years from the
  first to the last year with a fire in those cells, inclusive. It divided by the number of distinct
  years with a fire anywhere in the grid, which left fire-free years out and overstated the rate per
  year. The log states the span, e.g. "historic record 1963-2025 (63 years)". The record is
  unchanged: NBAC from `nbacStartYear`, NFDB before it.
* **This changes `meanAnnualCumulBurnMapHistoric.tif`** in every cell: it is NA outside the
  burnable cells (it held values in non-flammable cells and outside the study area), 0 in a burnable
  cell with no recorded fire (was NA), and has the new divisor. The simulated map is now written too,
  as `meanAnnualCumulBurnMap.tif`, on the same cells, and `cumulative_burn_maps.png` shows both on
  these cells only, on one fill scale with one legend, in burns per cell per year. The log also gives both maps' mean rate over these cells. The fire-size CSVs and
  figures are unchanged.

## NFDB polygons fill only the years before NBAC begins (`1.1.0.9002`)

* The historic burn map (multi mode) took NFDB polygons for any year with no NBAC fire inside the
  study area, so a year from 1972 on with no NBAC fire there got NFDB perimeters, mixing the two
  products. NFDB polygons now fill only the years before NBAC begins, set by the new parameter
  `nbacStartYear` (default 1972), and NBAC supplies every year from then on.
* NFDB polygons with no year (`YEAR = -9999`; 107 in the 2021-07-07 release) are dropped. They
  passed the old year test, so they were counted in the historic burn map, though not in the number
  of fire years that divides it.
* **This changes `meanAnnualCumulBurnMapHistoric.tif`** wherever either case occurred: both the fire
  counts and the number of fire years change. The log line "backfilling N NFDB-only year(s)" now
  lists only years before `nbacStartYear`, and a second line counts the NFDB polygons not used.

## Multi mode runs when every replicate is fire-free (`1.1.0.9001`)

* When no replicate had a fire, multi mode built a fire-size table with no columns, wrote an empty
  `burnSummaries_fireSizes_allReps.csv`, and stopped in `plotFun()` with "Object 'simArea' not
  found". The empty table now has the columns and types a replicate with LandMine fires reads back,
  so the CSV gets a header, and the simulated fire-size histogram, with nothing to show, is skipped.

## Year-0 time since fire is the starting map (`1.1.0.9000`)

* In single mode, the year-0 time-since-fire map (`rstTimeSinceFire_year<start>.tif`) is now the map
  the run started from. It was saved at `.last()`, after `update_tsf` had added `fireTimestep` at
  `start(sim)`, so each saved value was the starting value + `fireTimestep` (1 by default). It is now
  saved at `.first() + 1`: after every module's init, before `update_tsf`.
* Only the saved file changes. `update_tsf` still runs at `start(sim)`, so the time since fire a fire
  model reads in year 1 is the same as before.
* A `summaryPeriod` that starts at `start(sim)` no longer schedules a second year-0 save, which would
  now overwrite the starting map with the aged one.
* **This changes the year-0 time-since-fire file of every replicate**, and so any current-condition
  summary read from it (e.g. NRV_summary's time-since-fire age classes). The later snapshots,
  `burnMap` and `flammableMap` are unchanged.
* In single mode `save_single` is also scheduled once when the summary period starts at the end of the simulation, instead of twice at the same time, which wasted work and broke cache reuse on reruns.

# burnSummaries 1.1.0

burnSummaries can now compare simulated fires with observed ones. It downloads the national fire perimeter records (NBAC, with NFDB filling earlier years) for just the study area, and builds fire-size summaries with the fireregimetools package. It works with a single simulation or with many saved replicates, and it accepts the fire outputs of scfm and fireSense as well as LandMine.

Downloads of the national fire records are more reliable, and an interrupted download no longer leaves a broken file behind. The stand-age map is reused across replicates instead of rebuilt each time. A summary period outside the simulation's start and end now stops with a clear message. The module also lists every package it needs, runs after the renamed fire modules, and has automatic tests.

## Missing packages in `reqdPkgs` (`1.0.2.9013`)

* `reqdPkgs` now lists `PredictiveEcology/LandR@development`: `LandR::prepInputsStandAgeMap()` needs
  LandR installed, and LandR is not on CRAN, so it must be listed with its remote.
* `reqdPkgs` no longer lists `purrr` (unused since the NBAC/NFDB fetch moved to fireregimetools) or
  `kSamples` (only in a commented-out call); neither is used by fireregimetools either.

## Order after `fireSense_burn` (`1.0.2.9012`)

* `loadOrder` now names `fireSense_burn` (the burn module renamed from `fireSense`); with the old name the ordering was silently ignored.

* **Replaced the never-run test stub with metadata tests, and added testthat CI.** `tests/testthat/test-template.R` was the SpaDES boilerplate, unedited: paths from another machine, calls to `Event1`/`Event2` functions this module does not define, and assertions against placeholder strings. It had never been run and would have failed instantly, while making the module look tested. In its place, characterization tests over the module's public contract -- the input and output object names and classes, and the parameter names -- which is what a project binds to and what nothing checked until now. The expectations are GENERATED from the module's live metadata rather than transcribed, and were verified to fail when the contract changes.

## Read only the study area's fire records (`1.0.2.9011`)

* Needs `fireregimetools >= 0.1.0.9008` (was `>= 0.1.0.9003`), from FOR-CAST's `main`. From 0.1.0.9007
  `fetch_nbac_polys()` and `fetch_nfdb_polys()` read only the study area's extent of each national file
  instead of all of it (FOR-CAST/fireregimetools#2); 0.1.0.9008 builds that extent from the study area's
  outline, so records just inside a curved or reprojected edge are kept.

## Declare the fire-identity columns for scfm/fireSense too (`1.0.2.9010`)

* LandMine 1.0.13 adds `fireID`, `attempt` and `targetSize` to its per-fire output, which flow
  through to `burnSummaries_fireSizes.csv` and the per-replicate parquet untouched -- `setcolorder()`
  with a subset keeps the remaining columns, and `setnames()` only renames `size`/`maxSize`.
* The `burnSummary` branch (scfm, fireSense) now sets those three columns to `NA` rather than
  omitting them, so every fire model writes the SAME schema. `fireregimetools::open_burn_dataset()`
  hands a flat file list to `arrow::open_dataset()`, which unifies schemas across the per-replicate
  parquet files, and a mixed set would fail to open as one dataset.
* No change to how `simSize`/`expSize` are derived or plotted; `fireModelUsesTargetSize` still keys
  off `expSize` being all-`NA`.
* NOTE for anyone reading those outputs: `simSize == expSize` holds for essentially every LandMine
  fire *by construction*, so it is not evidence fires reach their targets. Group the rows back into
  whole fires with `LandWebUtils::landmine_fire_attainment()` instead.

## Fetch the NBAC/NFDB archives via fireregimetools (`1.0.2.9009`)

* The hand-rolled download + extract block for the national fire archives is replaced by
  `fireregimetools::fetch_nbac_polys()` / `fetch_nfdb_polys()` (>= 0.1.0.9003), which carry the same
  protections this module had to grow on its own -- raised download timeout, `.part` staging, and
  extraction verified against the archive manifest rather than a bare existence check -- plus two the
  module lacked: a truncated cached archive is re-downloaded instead of re-extracted, and concurrent
  workers sharing an inputs directory coordinate via a lock rather than each pulling their own copy.
* `FOR-CAST/workflowtools` drops out of `reqdPkgs` (its `archive_extract_once()` is no longer called
  here). `archive` stays: fireregimetools uses libarchive for extraction when it is installed.

## Reuse the cached stand-age input across replicates (`1.0.2.9007`)

* `.inputObjects` now downloads/reads the SCANFI stand-age source used to seed `rstTimeSinceFire`
  into `inputPath(sim)` (the shared inputs cache) instead of the per-replicate `outputPath(sim)`.
  Previously every replicate re-downloaded the ~5.2 GB SCANFI age file to its own output directory,
  so a multi-replicate mainSim launched many simultaneous large downloads; one dropped its
  connection and, with the headless no-retry guard, failed the whole run. Pointing at the shared
  inputs path reuses the already-cached file (no re-download).

## Robust downloads for the large NBAC/NFDB archives (`1.0.2.9006`)

* Downloading the ~1.2 GB NBAC composite exceeded R's default 60 s `download.file` timeout, silently
  truncating the zip (extraction then failed with `ZIP decompression failed`). Raise the timeout and
  download to a `.part` file that is renamed only on success, so a truncated/interrupted download is
  not mistaken for a complete one on a later run.

## Self-contained summary-output times (`1.0.2.9005`)

* Inline the summary-output-times calculation (`seq()` over the summary period) instead of calling
  `LandWebUtils::analysesOutputsTimes()`. burnSummaries is a generic module and does not declare
  LandWebUtils; the bare call only resolved when a LandWeb module (e.g. NRV_summary) was co-run and
  loaded it, so a standalone `mode = "multi"` run errored with `could not find function`.

## Observed fire perimeters from NBAC + NFDB backfill (`1.0.2.9004`)

* The historical (observed) cumulative burn map now uses **National Burned Area Composite (NBAC)**
  perimeters (satellite-derived, 1972-present) as the authoritative source, supplemented with
  **National Fire DataBase (NFDB)** polygons ONLY for years NBAC does not cover. Older NFDB
  perimeters are aerial sketches that overestimate burned area, so NBAC is preferred wherever it
  exists. Loading + harmonising (tolerant `YEAR`/`SIZE_HA` columns, clipped to the sim grid) is done
  via `fireregimetools::load_nbac_polys()` / `load_nfdb_polys()` (>= 0.1.0), replacing the former
  NFDB-only historical burn map.

## Fire-regime summaries via fireregimetools (`1.0.2.9003`)

* Adopt the shared, arrow-native `FOR-CAST/fireregimetools` package for the fire-size summaries.
  `create_fireSizes` now also publishes each replicate's fire-size table as a parquet partition
  (`fireregimetools::write_burn_parquet`); `multi`-mode `FireSummaries` reads all replicates as one
  lazy Arrow dataset (`fireregimetools::open_burn_dataset`) instead of `rbind`-ing the per-replicate
  CSVs into memory; and the fire-size distribution plots (`ggHistSim` / `ggHistExp`) are drawn by
  `fireregimetools::fire_size_histogram()` (count histogram with a median-log-size-per-bin overlay),
  replacing the bespoke `hist()` + `stat_summary_bin()` dual-axis code. The per-replicate and
  all-reps CSVs are still written. Adds `FOR-CAST/fireregimetools` to `reqdPkgs`.

*NEWS was not maintained between the initial `0.0.1` module and the current development
version (`1.0.2.9001`); this entry catches up the substantive changes over that window.*

## Module architecture and modes

* Extracted the burn post-processing code out of the main LandWeb repository into a
  self-contained module (2023-09); reached `1.0.0` alongside an scfm update and adoption of
  `terra` (2024-06).
* Added a two-phase single/multi mode. `single` mode saves the inputs that `multi` mode needs
  as its own outputs (avoiding unreliable whole-`simList` loads), incorporates the former
  `timeSinceFire` module, calls `registerOutputs()`, and switches serialization to `qs2`;
  `multi` mode loads from the saved files. Plotting moved from `rasterVis` to `ggplot2` +
  `tidyterra`, and spatial objects to `terra` vectors.
* Added custom per-object saving in `single` mode; expected/simulated expected-value
  calculation and plotting are skipped when target fire sizes are absent.

## Simulation-time alignment

* `analysesOutputsTimes` and the scheduled `save_single` events are now offset by `start(sim)`
  so summary times are simulation-start-relative.
* Added an `Init`-time guard that `summaryPeriod` falls within `start(sim)`/`end(sim)`.

## fireSense interoperability

* Accept differently-named fireSense objects: `flammableRTM` as an alternative to
  `flammableMap`, and `nonForest_timeSinceDisturbance` as an alternative to `rstTimeSinceFire`,
  with matching fallback logic.
* Declare `loadOrder = list(after = c("fireSense", "LandMine", "scfmSpread"))` so the module
  runs after any of the fire modules; moved input-object resolution from `.inputObjects` into
  `Init`.

## Fire-history retrieval and outputs

* Introduced a historical cumulative (mean-annual) burn map derived from NFDB fire polygons.
* Replaced the failing `prepInputs()` NFDB fetch with a manual `download.file()` +
  `archive::archive_extract()`, dropping invalid geometries via `terra::is.valid` (avoiding
  slow `makeValid`) and combining with `tidyterra::bind_spat_rows`; added `archive` and
  `purrr` to `reqdPkgs`.

## Housekeeping

* Added explicit `ggplot2::` and `data.table::` package prefixes throughout.
* Replaced the hand-rolled "undefined event type" warning with `noEventWarning(sim)`.
* Added LandMine, scfm, and fireSense citations.

# burnSummaries 0.0.1 (2023-09-04)

* initial module version
