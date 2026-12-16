---
title: "burnSummaries Manual"
subtitle: "v.2.0.1.9007"
date: "Last updated: 2026-12-16"
output:
  bookdown::html_document2:
    toc: true
    toc_float: true
    toc_depth: 4
    theme: sandstone
    number_sections: false
    df_print: paged
    keep_md: yes
editor_options:
  chunk_output_type: console
  markdown: 
    wrap: 80
bibliography: citations/references_burnSummaries.bib
citation-style: citations/ecology-letters.csl
link-citations: true
always_allow_html: true
---

# burnSummaries Module

<!-- the following are text references used in captions for LaTeX compatibility -->

(ref:percent) %

[![module-version-Badge](figures/moduleVersionBadge.png)](https://github.com/PredictiveEcology/burnSummaries/commit/0ea75518ff1b1d14bcccbf95a81b3f4a63ed2463)

[![Issues-badge](figures/issuesBadge.png)](https://github.com/PredictiveEcology/burnSummaries/issues)

#### Authors:

Alex M Chubaty <achubaty@for-cast.ca> \[aut, cre\] (ORCID: <https://orcid.org/0000-0001-7146-8135>)
<!-- ideally separate authors with new lines, '\n' not working -->

<div class="rmdwarning">

This documentation is work in progress.
Please report any discrepancies or omissions at <https://github.com/PredictiveEcology/burnSummaries/issues>.

</div>

## Module Overview

### Module summary

burnSummaries records the fires a fire model simulates and summarizes the fire regime they make, beside the observed fire record.
It reads the burn outputs of three fire models:

- LandMine ([Andison 1996](#ref-Andison:1996)), based on ([Clarke *et al.* 1994](#ref-Clarke:1994));
- scfm ([Cumming *et al.* 1998](#ref-Cumming:1998); [Armstrong & Cumming 2003](#ref-Armstrong:2003));
- fireSense ([Marchal *et al.* 2017b](#ref-Marchal:2017a), [a](#ref-Marchal:2017b); [2019](#ref-Marchal:2019)).

It runs in one of two modes (parameter `mode`):

- **single**, in each replicate, alongside the fire model.
  It keeps the map of time since fire, which is reset to 0 in the year a cell burns, and saves it at the start of the run, in each summary year and at the end.
  At the end of the run it writes the size of every fire, the cumulative burn map and the flammability map.
- **multi**, once, after the replicates have run.
  It reads every replicate's saved outputs and maps the mean annual area burned, across the replicates and from the observed fire record, on the same burnable cells.
  It then tabulates the fire regime of each replicate and of the observed record (number of fires, area burned per year and largest fire), and the fire in each block of `summaryInterval` years.

The observed record is the National Burned Area Composite (NBAC) perimeters from `nbacStartYear` (1972) on, and the National Fire Database (NFDB) polygons for earlier years.
The NFDB polygons before 1972 are a separate archive, of perimeters mapped mostly from the air, which overestimate area burned.
They are downloaded, into `NFDB_poly_pre1972` in the input folder, only when `historicYears` is set and starts before 1972 (and before `nbacStartYear`); with `historicYears` unset, the observed record starts in 1972.
That holds for the current NFDB release, which is split by year: a release that is not, such as `NFDB_poly_20210707`, holds the years before 1972 itself, and a window that starts before 1972 stops beside it rather than count those fires twice.

### Fire-regime metrics

The simulated and observed fire regimes are summarized over the same land: the burnable cells, which are flammable, inside the study area and have a fire return interval.

#### Mean annual burn rate and fire cycle

The mean annual burn rate is the share of the burnable area that burns per year: over the replicates and years of the run for the simulated rate, and over the years of record for the observed one.
Johnson & Van Wagner ([1985](#ref-Johnson:1985)) call it the annual percent burned.
Its reciprocal is the fire cycle, the time needed to burn an area equal to the study area ([Van Wagner 1978](#ref-VanWagner:1978); [Johnson & Gutsell 1994](#ref-Johnson:1994)), which Li ([2002](#ref-Li:2002)) treats as the same quantity as the fire rotation, the return period and the fire return interval (the name of LandMine's input).
Each part of the study area need not burn once in a fire cycle, only an area equal to it, so area that burns again counts again ([Johnson & Gutsell 1994](#ref-Johnson:1994); [Li 2002](#ref-Li:2002)).

The two burn maps give the rate for cells of at least 100 ha (by default), as the mean annual share of each cell's burnable area that burned.
A year counts once in a cell, however many perimeters overlap there.
In the fire-regime table, the observed area burned per year is this share times each cell's burnable area, summed over the cells.
The simulated area burned per year is the sum of the replicate's fire sizes over its years, which can include land outside the burnable cells, as fire sizes carry no locations.

The observed rate is the area burned divided by the length of the record, years without fire included ([Li 2002](#ref-Li:2002)).
The record is the years set by `historicYears`, or else the first to the last year of the record itself.
`historicYears` takes both years or neither: a window with one year set, or with its first year after its last, stops the run, as does an `nbacStartYear` of `NA` when the record is downloaded.
Leaving out fire-free years at either end of a record would overstate the rate.

Area burned varies greatly from year to year.
For the boreal mixedwood of northeastern Alberta, Armstrong ([1999](#ref-Armstrong:1999)) characterized annual area burned as independent draws from a lognormal distribution, and found by simulation that mean annual burn rates estimated from it were highly imprecise, even from long records.
In a simulated landscape, Li ([2002](#ref-Li:2002)) needed 35 to 40 years of annual fire maps for a stable estimate of the fire cycle, and noted that fire records usually cover much less time than a fire cycle, so that a reliable estimate is unlikely.
Li suggested that fire cycles remain useful for comparing regions or vegetation types when the same method is applied to each over the same period.
The fire-per-block figure shows how much the simulated area burned varies between blocks of years and between replicates, beside the single observed rate.

#### Time since fire

Time since fire is the number of years since a cell last burned, and is 0 in the year it burns.
When every cell has the same chance of burning each year, whatever its age, time since fire follows a negative exponential distribution, with a mean equal to the fire cycle ([Van Wagner 1978](#ref-VanWagner:1978); [Johnson & Van Wagner 1985](#ref-Johnson:1985); [Johnson & Gutsell 1994](#ref-Johnson:1994)).
One landscape at one time comes close to that distribution only when it is large compared with its fires and the burn rate does not vary between years ([Boychuk *et al.* 1997](#ref-Boychuk:1997)).
When the burn rate varies between years, the age distribution of one landscape varies widely around the negative exponential, even at very large scales, and only its average over time is exponential ([Boychuk *et al.* 1997](#ref-Boychuk:1997)); Armstrong ([1999](#ref-Armstrong:1999)) found no equilibrium age distribution under a highly variable annual burn rate.
A simulated map of time since fire therefore need not look like the negative exponential to be correct.

#### Number of fires and largest fire

Each replicate's number of fires and largest fire cover the years of the run, or the years set by `regimePeriod`.
LandMine records a fire that runs short of its target size and is re-ignited as several pieces, which together are one fire; the pieces need not be contiguous, so a mapped record could show such a fire as several perimeters.
NBAC splits a fire that crosses the boundary of a province, territory or national park into one polygon per jurisdiction, and gives the polygons the fire's ID for that year, `NFIREID` ([Hall *et al.* 2020](#ref-Hall:2020)).
burnSummaries counts those polygons as one fire, as it does LandMine's pieces; each NFDB polygon is one fire.
An observed fire is counted when it covers burnable land, and its size is the burnable land inside it.

Most fires are small, but a few large ones burn most of the area: in Canada in 1959 to 1997, fires larger than 200 ha were 3.1% of all fires and accounted for about 97% of the area burned ([Stocks *et al.* 2002](#ref-Stocks:2002)).
Several national analyses of fire regimes count only fires of 200 ha or more ([Stocks *et al.* 2002](#ref-Stocks:2002); [Parisien *et al.* 2006](#ref-Parisien:2006); [Hanes *et al.* 2019](#ref-Hanes:2019)).
burnSummaries counts fires of every size, down to one cell for the simulated fires and to the smallest fire mapped in the observed record.
Fires that go undetected are usually small, so they change the number of fires much more than the area burned or the fire cycle, and the number of fires recorded can change over time with the ability to detect fires in remote areas ([Li 2002](#ref-Li:2002)).
Area burned is the more reliable comparison.

#### Fire sizes

Fire sizes span several orders of magnitude, so the fire-size figures count fires in bins of the logarithm of size.
burnSummaries fits no distribution to them.
Distributions fitted to fire sizes include a power law ([Malamud *et al.* 1998](#ref-Malamud:1998)), other parametric models where a single power law does not fit the full range of sizes ([Reed & McKelvey 2002](#ref-Reed:2002)), and an exponential distribution of the logarithm of size with an upper bound on size ([Cumming 2001](#ref-Cumming:2001)).
For LandMine, the expected sizes are the target size drawn for each fire, compared with the area the fire burned in all its pieces.

#### The observed record

NBAC combines fire polygons mapped from 30 m Landsat imagery with high-quality agency polygons, and maps the remaining fires from coarser satellite data ([Hall *et al.* 2020](#ref-Hall:2020)).
A fire perimeter can enclose land that did not burn.
For the fires of 1984 to 2009 in Yosemite and Glacier national parks and the Yukon-Charley Rivers National Preserve in Alaska, 35%, 14% and 13% of the area inside fire perimeters was unburned ([Kolden *et al.* 2012](#ref-Kolden:2012)).
For 24 fires in the Alberta foothills, all six burn-pattern metrics measured were sensitive to how a fire's boundary was drawn ([Andison 2012](#ref-Andison:2012)).
NBAC's Landsat burn mapping leaves unburned forest islands and water out of a fire's polygon, as holes in it ([Hall *et al.* 2020](#ref-Hall:2020)), while fire management agencies remove them from their perimeters inconsistently ([Hall *et al.* 2020](#ref-Hall:2020)).
In 2004 to 2016, unburned forest, water or both had been removed from the polygons that held about 90% of NBAC's burned area ([Hall *et al.* 2020](#ref-Hall:2020)).
burnSummaries counts a cell as burned when a fire polygon covers the cell's centre, so a cell whose centre lies in a hole is not counted.
The observed burn rate therefore leaves out the unburned islands and water that were mapped, but includes the unburned land inside perimeters drawn without holes, as many agency perimeters are, and unburned patches smaller than a cell.
The simulated rate counts only the cells a fire burned.

The observed record is also not a constant baseline.
Nationally, area burned and the number of fires of 200 ha or more increased in Canada from 1959 to 2015 ([Hanes *et al.* 2019](#ref-Hanes:2019)).
Fire cycles in the boreal forest have also changed over past centuries ([Bergeron *et al.* 2004](#ref-Bergeron:2004)), with climate and with land use around a study area ([Weir *et al.* 2000](#ref-Weir:2000)).
Comparing the simulated regime with the observed one treats the record as one sample of the range of variation of the fire regime ([Landres *et al.* 1999](#ref-Landres:1999); [Keane *et al.* 2009](#ref-Keane:2009)), and no single period or extent defines that range ([Landres *et al.* 1999](#ref-Landres:1999)).

#### Where the metrics are

- Mean annual burn rate: `meanAnnualCumulBurnMap.tif` (simulated) and `meanAnnualCumulBurnMapHistoric.tif` (observed); cell size from `minCellHa`.
- Area burned per year, number of fires and largest fire: `burnSummaries_fireRegime.csv`, one row per replicate and one for the observed record; years from `regimePeriod` and `historicYears`.
- Fire per block of `summaryInterval` years: `burnSummaries_fireBlocks.csv` and the `fire_per_block` figure.
- Time since fire: `rstTimeSinceFire_year<year>.tif`.
- Fire sizes: `burnSummaries_fireSizes_allReps.csv` (one row per LandMine piece) and the fire-size figures (one per fire).

### Module inputs and parameters

Table <a href="#tab:moduleInputs-burnSummaries">1</a> shows the full list of module inputs.

In single mode the module needs the fire model's flammability map (`flammableMap`, or fireSense's `flammableRTM`), its map of the year's burn (`rstCurrentBurn`) and cumulative burn map (`burnMap`), and its fire sizes: `burnSummary` from scfm or fireSense, or `fireSizes` from LandMine.
The starting time since fire is `rstTimeSinceFire` when supplied; otherwise fireSense's `nonForest_timeSinceDisturbance`, or else the SCANFI stand age of `dataYear`, with non-flammable cells set to `NA`.
In multi mode it reads the replicates' saved files, listed in `outputsDF` or found under `outputPath(sim)/rep<NN>`.
`studyArea` and `fireReturnInterval`, when supplied, limit both burn maps to the cells inside the study area that have a fire return interval; `firePolys` replaces the download of the observed fire record.

<table class="table" style="margin-left: auto; margin-right: auto;">
<caption><span id="tab:moduleInputs-burnSummaries"></span>Table 1: List of <em>burnSummaries</em> input objects and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> objectName </th>
   <th style="text-align:left;"> objectClass </th>
   <th style="text-align:left;"> desc </th>
   <th style="text-align:left;"> sourceURL </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> burnMap </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Cumulative burn map. Required in single mode. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> burnSummary </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Fire summary table from `fireSense_burn` or `scfm`. One of `burnSummary` or `fireSizes` is required in single mode. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> firePolys </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> Optional, multi mode. List of `SpatVector` polygons of observed fires, each with a `YEAR` column. Polygons that share an `NFIREID` (NBAC's fire ID) in a year are one fire; without that column each polygon is one fire. If not supplied, NBAC perimeters (with NFDB backfill) are downloaded. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireReturnInterval </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Fire return interval (years), on the grid of the saved `flammableMap`; LandMine's input of that name. Multi mode, optional: both burn maps are restricted to cells with an interval (not NA, above 0), the cells where LandMine ignites fires. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireSizes </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> Fire sizes summary tables from LandMine. One of `burnSummary` or `fireSizes` is required in single mode. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> flammableMap </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Binary flammability map. Required in single mode. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> outputsDF </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Optional, multi mode. The rbindlisted `outputs(sim)` of all the sims being summarised, i.e., all the files that may exist. If not supplied, files are read from `outputPath(sim)/rep&lt;NN&gt;`. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> nonForest_timeSinceDisturbance </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> map of time since last burn, with non-flammable pixels receiving `NA`. One of `rstTimeSinceFire` or `nonForest_timeSinceDisturbance` is required in single mode. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rstCurrentBurn </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Binary raster of fires, 1 meaning 'burned', 0 or NA is non-burned </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rstTimeSinceFire </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> map of time since last burn, with non-flammable pixels receiving `NA`. One of `rstTimeSinceFire` or `nonForest_timeSinceDisturbance` is required in single mode. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> studyArea </td>
   <td style="text-align:left;"> SpatVector </td>
   <td style="text-align:left;"> Polygon of the area the fire model burns; LandMine's input of that name. Multi mode, optional: both burn maps are restricted to cells whose centre is inside it. An `sf` object is also accepted. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
</tbody>
</table>

Table <a href="#tab:moduleParams-burnSummaries">2</a> lists the parameters.
`summaryPeriod` and `summaryInterval` set the years in which time since fire is saved and the length of the blocks in the fire tables; with `summaryPeriod` unset, the summaries cover the last 30% of the run (years 700 to 1000 of a run of 1000 years or more).
In multi mode, `reps` lists the replicates, `simTimes` gives the start and end of their runs, `regimePeriod` limits the years of the simulated fire regime, and `historicYears` limits the years of the observed record.
`summaryPeriod`, `regimePeriod` and `historicYears` each take both years or neither: one year set alone stops the run.
So does a first year after the last, and for `regimePeriod` a first year equal to the last, since the regime counts the fires in the years after the first.

<table class="table" style="margin-left: auto; margin-right: auto;">
<caption><span id="tab:moduleParams-burnSummaries"></span>Table 2: List of <em>burnSummaries</em> parameters and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> paramName </th>
   <th style="text-align:left;"> paramClass </th>
   <th style="text-align:left;"> default </th>
   <th style="text-align:left;"> min </th>
   <th style="text-align:left;"> max </th>
   <th style="text-align:left;"> paramDesc </th>
   <th style="text-align:left;"> cacheKey </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> dataYear </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 2020 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> data year for the SCANFI stand-age inputs used to seed rstTimeSinceFire (single mode) </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireCauses </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> (multi mode) cause groups of the observed fires the historic burn map and the observed row of the fire regime table count, any of 'natural', 'unknown', 'human' and 'other' (`fireregimetools::fire_cause_group()` says which NBAC `FIRECAUS` and NFDB `CAUSE` values are which). `NULL` (default) keeps every cause; set it to the causes the fire model is fitted to, e.g. `c('natural', 'unknown')` for fireSense. Prescribed burns are always left out. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireTimestep </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> simulation time interval between burn events </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> historicYears </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> NA, NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> (multi mode) first and last year of the observed fire record used for the historic mean annual burn map and the observed row of the fire regime table, e.g. `c(1985L, 2024L)`. `NA` (the default) uses every year the record holds; a downloaded record with the current split NFDB release then starts in 1972, as the NFDB polygons before 1972 are downloaded only for a window that starts before then. Such a window needs the current split release in the input folder: beside a release not split by year, such as `NFDB_poly_20210707`, the run stops. Set both years or neither: one year alone, or a first year after the last, is an error. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> mode </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> single </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> use 'single' to run part of a simulation; use 'multi' to run as part of postprocessing multiple runs. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> minCellHa </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 100 </td>
   <td style="text-align:left;"> 0 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> (multi mode) smallest cell (ha) of the two mean annual burn maps. Fire perimeters are only meaningful at about 100 ha, so both maps are aggregated from the grid of `flammableMap` by the smallest whole factor whose cell is at least this large (240 m cells: factor 5, 1.2 km, 144 ha). Values are the mean annual share of the cell's burnable area burned. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> nbacStartYear </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 1972 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> first year of the historic fire record (multi mode) taken from NBAC perimeters; earlier years come from NFDB polygons. NBAC begins in 1972. `NA` is an error unless `firePolys` are supplied, which do not use it. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> regimePeriod </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> NA, NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> (multi mode) first and last simulation year the simulated rows of `burnSummaries_fireRegime.csv` cover: fires in the years after the first up to and including the last, e.g. `c(700L, 1000L)` to leave out a run's transient. `NA` (the default) covers the whole run, `simTimes`. Set both years or neither: one alone is an error, and so is a first year that is not before the last. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> reps </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 1, 2, 3,.... </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> in single mode, should be length 1 indicating the replicate id; in multi mode, a vector of replicate IDs. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> simOutputPath </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> /tmp/Rtm.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Directory specifying the location of the simulation outputs. </td>
   <td style="text-align:left;"> FALSE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> simTimes </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> NA, NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Simulation start and end times when running in 'multi' mode. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> summaryInterval </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 100 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> simulation time interval at which to take 'snapshots' used for summary analyses </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> summaryPeriod </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> NA, NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> lower and upper end of the range of simulation times used for summary analyses. `NA` (the default) means the last 30% of the run, which is years 700 to 1000 of a 1000-year run; a run shorter than 1000 years gets a message with the period chosen. Set both or neither: one alone is an error, and so is a first year after the last. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .plots </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> png </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Used by `Plots` function, which can be optionally used here. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .plotInitialTime </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 0 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Describes the simulation time at which the first plot event should occur. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .plotInterval </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Describes the simulation time interval between plot events. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .saveInitialTime </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Describes the simulation time at which the first save event should occur. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .saveInterval </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> This describes the simulation time interval between save events. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .studyAreaName </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Human-readable name for the study area used - e.g., a hash of the studyarea obtained using `reproducible::studyAreaName()` </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .rep </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> (single mode) the replicate this run is; `setupProject()` sets it from `.globals$.rep`. `NA` (the default): `reps` when it names one replicate, else the last `repNN` folder of `outputPath`. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .seed </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Named list of seeds to use for each event (names). </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .useCache </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> FALSE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Should caching of events or module be used? </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
</tbody>
</table>

### Events

In single mode:

- `init` resolves the summary period, sets the starting time since fire if none was supplied, and checks that the maps share one grid.
- `update_tsf`, every `fireTimestep` years after the fire model's burn, adds `fireTimestep` to time since fire and sets the cells burned that year to 0.
- `save_single` saves time since fire at the start of the run, in each summary year and at the end, and at the end also the cumulative burn map and the flammability map.
- `create_fireSizes`, at the end of the run, writes the replicate's fire sizes.

In multi mode:

- `init` reads the replicates' burn and flammability maps, fetches the observed fire record unless `firePolys` is supplied, and makes and saves the simulated and observed mean annual burn maps.
- `summary` reads the fire sizes of one replicate at a time, so its memory does not grow with the number of fires; it writes them as one table, and writes the fire-regime and fire-per-block tables.
- `plot` draws the figures; the fire-size figures are drawn from counts of fires by size.

<div class="figure">

<img src="figures/burnSummaries_eventFlow.png" alt="burnSummaries events, as read from the module code with its default parameters." width="100%" />
<p class="caption"><span id="fig:eventFlow-burnSummaries"></span>Figure 1: <em>burnSummaries</em> events, as read from the module code with its default parameters.</p>

</div>

Table <a href="#tab:eventObjects-burnSummaries">3</a> lists, for each object, the code that writes it and the code that only reads it.

<table class="table" style="width: auto !important; border-bottom: 0;">
<caption><span id="tab:eventObjects-burnSummaries"></span>Table 3: Where each object of <em>burnSummaries</em> is written and read, in run order.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> Object </th>
   <th style="text-align:left;"> Written by </th>
   <th style="text-align:left;"> Read by </th>
  </tr>
 </thead>
<tbody>
  <tr grouplength="10"><td colspan="3" style="border-bottom: 1px solid;"><strong>Inputs</strong></td></tr>
<tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> flammableMap </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> init: InitSingle() (single), save_single (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> nonForest_timeSinceDisturbance </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> init: InitSingle() (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> rstCurrentBurn </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> init: InitSingle() (single), update_tsf (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> firePolys </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> init: InitMulti() (multi) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> fireReturnInterval </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> init: InitMulti() (multi) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> outputsDF </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> init: InitMulti() (multi) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> studyArea </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> init: InitMulti() (multi) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> burnMap </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> save_single (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> burnSummary </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> create_fireSizes (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> fireSizes </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> create_fireSizes (single) </td>
  </tr>
  <tr grouplength="1"><td colspan="3" style="border-bottom: 1px solid;"><strong>Inputs the module also updates</strong></td></tr>
<tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> rstTimeSinceFire </td>
   <td style="text-align:left;"> .inputObjects (default), init: InitSingle() (single), update_tsf (single) </td>
   <td style="text-align:left;"> save_single (single) </td>
  </tr>
</tbody>
<tfoot><tr><td style="padding: 0; " colspan="100%">
<sup></sup> Not shown, touching no object in the metadata: init: resolveSummaryPeriod(), init: summaryTimes(), plot, summary.</td></tr></tfoot>
</table>

#### .inputObjects

during simInit: defaults for inputs not supplied

<img src="figures/burnSummaries_io_.inputObjects.png" style="width:100.0%" />

#### InitSingle()

mode = "single": init event, step 3 of 3

<img src="figures/burnSummaries_io_init_InitSingle.png" style="width:100.0%" />

#### InitMulti()

mode = "multi": init event, step 3 of 3

<img src="figures/burnSummaries_io_init_InitMulti.png" style="width:100.0%" />

#### update_tsf

mode = "single": every year (fireTimestep); first at start

<img src="figures/burnSummaries_io_update_tsf.png" style="width:100.0%" />

#### save_single

mode = "single": once, at start and at times set by summaryPeriod

<img src="figures/burnSummaries_io_save_single.png" style="width:100.0%" />

#### create_fireSizes

mode = "single": once, at end

<img src="figures/burnSummaries_io_create_fireSizes.png" style="width:100.0%" />

### Plotting

In multi mode, into `figurePath(sim)`:

- `cumulative_burn_maps.png`: the observed and simulated mean annual burn maps, side by side;
- `fire_per_block`: the area burned and the number of fires in each block of `summaryInterval` years, one line per replicate, with the observed burn rate scaled to a block;
- `simulated_number_size_fires.png`: the number of simulated fires by size;
- for a fire model that sets a target size for each fire (LandMine): the number of fires by target size (`expected_number_size_fires.png`), and target against simulated fire sizes (`exp_vs_sim_fire_sizes.png`, `exp_vs_sim_fire_sizes_hex.png`).

### Saving

In single mode, into `outputPath(sim)`:

- `rstTimeSinceFire_year<year>.tif`: time since fire at the start, in each summary year and at the end;
- `burnMap_year<end>.tif` and `flammableMap_year<end>.tif`: the cumulative burn map and the flammability map at the end of the run;
- `burnSummaries_fireSizes.csv`, and the same table as a parquet partition in `burnSummaries_fireSizes/`: the size of every fire, in cells.

In multi mode, into `outputPath(sim)`:

- `meanAnnualCumulBurnMap.tif` and `meanAnnualCumulBurnMapHistoric.tif`: the simulated and observed mean annual share of each cell's burnable area burned, on the grid of `flammableMap` aggregated by the smallest whole factor whose cell is at least `minCellHa` (default 100 ha; 240 m cells give factor 5, 1.2 km, 144 ha). A cell with no burnable fine cell is `NA`. The observed map counts each year once per cell (a year's perimeters are overlaid), without prescribed burns, and, when `fireCauses` is set, only the fires of those causes (default: every cause);
- `burnSummaries_fireSizes_allReps.csv`: the fire sizes of all replicates;
- `burnSummaries_fireRegime.csv`: the number of fires, area burned per year and largest fire, for each replicate and the observed record;
- `burnSummaries_fireBlocks.csv`: the number of fires and area burned in each block of `summaryInterval` years, for each replicate.

### Module outputs

Description of the module outputs (Table <a href="#tab:moduleOutputs-burnSummaries">4</a>).

<table class="table" style="margin-left: auto; margin-right: auto;">
<caption><span id="tab:moduleOutputs-burnSummaries"></span>Table 4: List of <em>burnSummaries</em> outputs and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> objectName </th>
   <th style="text-align:left;"> objectClass </th>
   <th style="text-align:left;"> desc </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> rstTimeSinceFire </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> map of time since last burn, with non-flammable pixels receiving `NA`. </td>
  </tr>
</tbody>
</table>

### Links to other modules

In single mode it runs after the fire model (`loadOrder`: after `fireSense_burn`, `LandMine` and `scfmSpread`) and reads that model's burn outputs.
The time since fire it keeps (`rstTimeSinceFire`) is available to other modules in the same simulation.
In multi mode it runs as a simulation of its own, over the files the single-mode replicates saved.

### Getting help

- <https://github.com/PredictiveEcology/burnSummaries/issues>

### References

<!-- autogenerated -->

<div id="refs" class="references csl-bib-body hanging-indent" entry-spacing="0">

<div id="ref-Andison:1996" class="csl-entry">

Andison, D.W. (1996). [Managing for landscape patterns in the sub-boreal forests of British Columbia](https://open.library.ubc.ca/cIRcle/collections/ubctheses/831/items/1.0075275). {PhD} {Thesis}. University of British Columbia, Vancouver, BC.

</div>

<div id="ref-Andison:2012" class="csl-entry">

Andison, D.W. (2012). [The influence of wildfire boundary delineation on our understanding of burning patterns in the Alberta foothills](https://doi.org/10.1139/x2012-074). *Canadian Journal of Forest Research*, 42, 1253–1263.

</div>

<div id="ref-Armstrong:1999" class="csl-entry">

Armstrong, G.W. (1999). [A stochastic characterisation of the natural disturbance regime of the boreal mixedwood forest with implications for sustainable forest management](https://doi.org/10.1139/x99-010). *Canadian Journal of Forest Research*, 29, 424–433.

</div>

<div id="ref-Armstrong:2003" class="csl-entry">

Armstrong, G.W. & Cumming, S.G. (2003). [Estimating the Cost of Land Base Changes Due to Wildfire Using Shadow Prices](https://doi.org/10.1093/forestscience/49.5.719). *Forest Science*, 49, 719–730.

</div>

<div id="ref-Bergeron:2004" class="csl-entry">

Bergeron, Y., Flannigan, M., Gauthier, S., Leduc, A. & Lefort, P. (2004). [Past, current and future fire frequency in the Canadian boreal forest: Implications for sustainable forest management](https://doi.org/10.1579/0044-7447-33.6.356). *AMBIO: A Journal of the Human Environment*, 33, 356–360.

</div>

<div id="ref-Boychuk:1997" class="csl-entry">

Boychuk, D., Perera, A.H., Ter-Mikaelian, M.T., Martell, D.L. & Li, C. (1997). [Modelling the effect of spatial scale and correlated fire disturbances on forest age distribution](https://doi.org/10.1016/S0304-3800(96)00042-7). *Ecological Modelling*, 95, 145–164.

</div>

<div id="ref-Clarke:1994" class="csl-entry">

Clarke, K.C., Brass, J.A. & Riggan, P.J. (1994). [A Cellular-Automaton Model of Wildfire Propagation and Extinction](https://www.ncbi.nlm.nih.gov/pubmed/563). *Photogrammetric Engineering and Remote Sensing*, 60, 1355–1367.

</div>

<div id="ref-Cumming:2001" class="csl-entry">

Cumming, S.G. (2001). [A parametric model of the fire-size distribution](https://doi.org/10.1139/x01-032). *Canadian Journal of Forest Research*, 31, 1297–1303.

</div>

<div id="ref-Cumming:1998" class="csl-entry">

Cumming, S.G., Demarchi, D. & Walters, C. (1998). *[A Grid-Based Spatial Model of Forest Dynamics Applied to the Boreal Mixedwood Region](https://doi.org/10.7939/R35N33)* (Working {Paper} No. 1998-8). Sustainable Forest Management Network.

</div>

<div id="ref-Hall:2020" class="csl-entry">

Hall, R.J., Skakun, R.S., Metsaranta, J.M., Landry, R., Fraser, R.H., Raymond, D., *et al.* (2020). [Generating annual estimates of forest fire disturbance in Canada: The National Burned Area Composite](https://doi.org/10.1071/WF19201). *International Journal of Wildland Fire*, 29, 878–891.

</div>

<div id="ref-Hanes:2019" class="csl-entry">

Hanes, C.C., Wang, X., Jain, P., Parisien, M.-A., Little, J.M. & Flannigan, M.D. (2019). [Fire-regime changes in Canada over the last half century](https://doi.org/10.1139/cjfr-2018-0293). *Canadian Journal of Forest Research*, 49, 256–269.

</div>

<div id="ref-Johnson:1994" class="csl-entry">

Johnson, E.A. & Gutsell, S.L. (1994). [Fire frequency models, methods and interpretations](https://doi.org/10.1016/S0065-2504(08)60216-0). *Advances in Ecological Research*, 25, 239–287.

</div>

<div id="ref-Johnson:1985" class="csl-entry">

Johnson, E.A. & Van Wagner, C.E. (1985). [The theory and use of two fire history models](https://doi.org/10.1139/x85-039). *Canadian Journal of Forest Research*, 15, 214–220.

</div>

<div id="ref-Keane:2009" class="csl-entry">

Keane, R.E., Hessburg, P.F., Landres, P.B. & Swanson, F.J. (2009). [The use of historical range and variability (HRV) in landscape management](https://doi.org/10.1016/j.foreco.2009.05.035). *Forest Ecology and Management*, 258, 1025–1037.

</div>

<div id="ref-Kolden:2012" class="csl-entry">

Kolden, C.A., Lutz, J.A., Key, C.H., Kane, J.T. & Wagtendonk, J.W. van. (2012). [Mapped versus actual burned area within wildfire perimeters: Characterizing the unburned](https://doi.org/10.1016/j.foreco.2012.08.020). *Forest Ecology and Management*, 286, 38–47.

</div>

<div id="ref-Landres:1999" class="csl-entry">

Landres, P.B., Morgan, P. & Swanson, F.J. (1999). [Overview of the use of natural variability concepts in managing ecological systems](https://doi.org/10.1890/1051-0761(1999)009[1179:OOTUON]2.0.CO;2). *Ecological Applications*, 9, 1179–1188.

</div>

<div id="ref-Li:2002" class="csl-entry">

Li, C. (2002). [Estimation of fire frequency and fire cycle: A computational perspective](https://doi.org/10.1016/S0304-3800(02)00069-8). *Ecological Modelling*, 154, 103–120.

</div>

<div id="ref-Malamud:1998" class="csl-entry">

Malamud, B.D., Morein, G. & Turcotte, D.L. (1998). [Forest fires: An example of self-organized critical behavior](https://doi.org/10.1126/science.281.5384.1840). *Science*, 281, 1840–1842.

</div>

<div id="ref-Marchal:2017b" class="csl-entry">

Marchal, J., Cumming, S.G. & McIntire, E.J.B. (2017a). [Exploiting Poisson additivity to predict fire frequency from maps of fire weather and land cover in boreal forests of Québec, Canada](https://doi.org/10.1111/ecog.01849). *Ecography*, 40, 200–209.

</div>

<div id="ref-Marchal:2017a" class="csl-entry">

Marchal, J., Cumming, S.G. & McIntire, E.J.B. (2017b). [Land cover, more than monthly fire weather, drives fire-size distribution in Southern Québec forests: Implications for fire risk management](https://doi.org/10.1371/journal.pone.0179294). *PLoS ONE*, 12, 1–17.

</div>

<div id="ref-Marchal:2019" class="csl-entry">

Marchal, J., Cumming, S.G. & McIntire, E.J.B. (2019). [Turning Down the Heat: Vegetation Feedbacks Limit Fire Regime Responses to Global Warming](https://doi.org/10.1007/s10021-019-00398-2). *Ecosystems*.

</div>

<div id="ref-Parisien:2006" class="csl-entry">

Parisien, M.-A., Peters, V.S., Wang, Y., Little, J.M., Bosch, E.M. & Stocks, B.J. (2006). [Spatial patterns of forest fires in Canada, 1980–1999](https://doi.org/10.1071/WF06009). *International Journal of Wildland Fire*, 15, 361–374.

</div>

<div id="ref-Reed:2002" class="csl-entry">

Reed, W.J. & McKelvey, K.S. (2002). [Power-law behaviour and parametric models for the size-distribution of forest fires](https://doi.org/10.1016/S0304-3800(01)00483-5). *Ecological Modelling*, 150, 239–254.

</div>

<div id="ref-Stocks:2002" class="csl-entry">

Stocks, B.J., Mason, J.A., Todd, J.B., Bosch, E.M., Wotton, B.M., Amiro, B.D., *et al.* (2002). [Large forest fires in Canada, 1959–1997](https://doi.org/10.1029/2001JD000484). *Journal of Geophysical Research: Atmospheres*, 107, 8149.

</div>

<div id="ref-VanWagner:1978" class="csl-entry">

Van Wagner, C.E. (1978). [Age-class distribution and the forest fire cycle](https://doi.org/10.1139/x78-034). *Canadian Journal of Forest Research*, 8, 220–227.

</div>

<div id="ref-Weir:2000" class="csl-entry">

Weir, J.M.H., Johnson, E.A. & Miyanishi, K. (2000). [Fire frequency and the spatial age mosaic of the mixed-wood boreal forest in western Canada](https://doi.org/10.1890/1051-0761(2000)010[1162:FFATSA]2.0.CO;2). *Ecological Applications*, 10, 1162–1177.

</div>

</div>
