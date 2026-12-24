# Fly Survival

**Version 0.9.** A web app that compares the survival of groups of infected flies with a Cox model, as described in the protocol (section "Survival"). It draws the survival curves and the hazard ratios, runs the likelihood ratio test and the check of proportional hazards, and gives a methods paragraph and the R code of the analysis.

The analysis is R itself, with the packages `survival` and `coxme`. The app is built with shinylive, so R runs in the browser: there is no server, and the data are never uploaded. The first visit downloads R and the packages, which takes a little while; afterwards the browser has them.

## The data

A table with **one row per fly**, separated by commas, semicolons or tabs. Column names are free: you tell the app which column plays which role. The protocol uses these:

| Column | Content |
|---|---|
| `Day_of_injection` | The injection session. Used as a stratum. |
| `Box_ID` | The box the fly was kept in. Unique across the experiment, with letters in the name (`Box_03`, not `3`). |
| `Fly_ID` | One identifier per fly. |
| `Genotype`, `Sex`, `Treatment`, `Inoculum` | What the fly is and what it received. |
| `Time_post_injection` | Time of death, or of the last observation for flies that did not die. |
| `Censor` | 1 = died at that time, 0 = alive at that time (end of the observation, escape or loss). |

### Example data sets

- **`survival_CS_Prett.csv`**: real data. 779 Canton-S males and females injected with *P. rettgeri*, scored daily for 10 days, over 8 injection days with one box each.
- **`simulated_survival_3lines.csv`**: **simulated data**, to show designs with several genotypes and several boxes per day. 2,400 flies: 3 lines × 2 sexes, 4 injection days, 2 boxes per line per day, 50 flies of each sex per box. The daily mortality of each sex is that of the Canton-S data above; Line_B and Line_C multiply the hazard by 0.55 and 1.8 relative to Line_A, and each box adds a random effect with an SD of 0.3 on the log hazard. These lines do not exist.

## Using the app

1. **Data.** Load a file, or try one of the examples. **Keep only rows where** restricts the analysis to some values of a column (for example some genotypes), without editing the file.
2. **Columns.** Choose the time, the event, and the factor to **compare** (for example `Sex`), with its **reference group**: hazard ratios are given relative to it. The app asks for it rather than choosing: take the least susceptible group, the one that survives best, so that hazard ratios are above one (the mortality of each group is shown under the menu). **Compare within each level of** gives the effect of the compared factor inside each level of another column (for example sex within each `Genotype`), with one panel per level, from a single model. See "Comparing within another factor" below. Choose the **day of injection** (stratum) and the **box**.
3. **Model.**
   - *Cox model with stratum (coxph)*: each day of injection has its own baseline hazard.
   - *Mixed Cox model (coxme)*: the box is also a random effect, as in the protocol. When each day holds a single box, box and day cannot be separated, and the app says so: use the first model.
   - **Analyse deaths from** and **Analyse deaths up to**: the window of the analysis. "Up to" restricts the hazard ratio to the acute phase, censoring flies still alive then at that time. "From" has two uses. In a slowly developing infection, where death begins only after several days, the deaths before then are injection or handling losses rather than the pathogen, and leaving them in dilutes the hazard ratio with a cause of death the treatment did not produce. It is also the other half of a window when the curves cross and one hazard ratio does not describe the whole period. Either way: it keeps only the flies still alive at that time, so the curves restart at 100% and the comparison is between survivors. The curve then begins at that time rather than running flat from zero, which would say that nothing died before it, and the y axis says what the 100% refers to. Show the whole curve from injection alongside it. Read the warning the app gives with it, and the caution below. The window is shaded on the plot and reported everywhere.

The app checks the data first. It stops when a time is not a number, an event is not 0 or 1, or the comparison has fewer than two groups. It warns when a group has no death, when box labels are numbers or repeat across days, when each day holds a single box, and when no box holds more than one group (the comparison is then between boxes, so several boxes per group are needed).

## What it gives

- **Plots**: the proportion of survivors at each scoring, marked by a dot and joined by straight lines, and the log hazard ratio of each group with its 95% CI and the numbers of flies and boxes, written as "236 / 8" with the axis saying which is which. The dots show when survival was checked, so a scoring at which no fly died is visible; the lines treat mortality as progressive within an interval rather than drawing a step, which would show the interval as a time without deaths. The reference group carries no interval, only its point on the dashed line at zero, because nothing is estimated for it. The saved figure is set at 8 pt by default, with the numbers of flies and boxes one step smaller at 7 pt. The legend sits inside the survival panel, in the empty corner under the curves, so it costs no height; if a dataset fills that corner, move it with legend.position in theme_surv. PDF, PNG or SVG (SVG keeps the text editable, in Inkscape, Illustrator or PowerPoint).
- **Results**: hazard ratios with 95% CI (Wald, on the log scale), the likelihood ratio tests, the box SD of the mixed model, flies and deaths per group, and `cox.zph` on the fixed-effects fit, with time scaled by survival (the default) and as recorded. A non-significant `cox.zph` is weak evidence when deaths fall on a few scorings; what matters is whether the curves cross.
- **Methods text**: a paragraph saying in words which model was fitted, the window, the filter, the proportional hazards check, the box SD and the results, ready to paste into a manuscript.
- **R code**: the same analysis as a script, with the settings chosen, to rerun or extend it in R.

## Comparing within another factor

To ask whether the effect of one factor differs between levels of another, for example whether the
difference between sexes differs between genotypes, compare `Sex` and set **Compare within each level
of** to `Genotype`. The app then fits three models, `Genotype`, `Genotype + Sex` and `Genotype / Sex`,
and gives two likelihood ratio tests: the second against the first for the effect of sex, and the
third against the second for whether that effect differs between genotypes. `Genotype / Sex` is the
same fit as `Genotype * Sex`, written so that its `Genotype:Sex` coefficients are directly the log
hazard ratios of sex inside each genotype, which is what the panels plot. Estimates and tests
therefore come from the same models.

Fitting each genotype on its own instead would answer a different question. The fits differ in power,
so a genotype with more deaths reaches significance more readily even when the effect is identical,
and "significant in one, not in the other" is not evidence that the two differ. The simulated example
shows this plainly. It was built with the **same** sex effect in all three lines, yet fitted
separately they look different, 0.94, 0.71 and 0.83 on the log hazard scale. The interaction test on
the single model gives chi-squared 1.4 on 2 df, p = 0.50, which is the right answer.

Detecting an interaction needs a larger sample than detecting an effect of the same size.

## Two cautions

**A start time compares survivors.** Flies that died earlier are not in the analysis, so if mortality
before the start time differed between the groups, the sets being compared are differently selected. The curves before the start time tell you which case you are in: if they lie on top of each other, as they should when the early deaths are injection losses, the selection is the same in every group and cancels in the contrast; if they have already separated, read on.
In the simulated example, 82% of Line_A males but only 38% of Line_C females are still alive at 3 d,
and the sex effect measured after 3 d is smaller than the one measured before it in every line, 0.68
against 1.02 in Line_A. That is selection, not a change in biology, and it is the usual reason a late
hazard ratio looks weaker. Report the whole curve alongside, and say in the text that the late window
is conditional on surviving the early one.

**The intervals change when you compare within a factor.** One model gives the box random effect a
single SD and shares the strata baselines across levels, so the within-level intervals are usually
narrower than separate fits give. The estimates move a little too. This is the intended behaviour,
not a discrepancy to reconcile with an older analysis.

## What the app does not do

- **Three factors at once.** There is one factor to compare and one to compare within. For sex within
  genotype within age, combine two columns into one outside the app (`Genotype_Age`) and compare
  within that, or filter to one age at a time and note that the ages are then not compared.
- **A continuous predictor.** A dose works as a factor with several levels, which gives a hazard ratio
  per dose against the reference, but there is no test for a trend across doses.
- **A hazard ratio that varies with time, in one fit.** When curves cross, use the start and end of
  the window to get one hazard ratio for each part, and read the caution above. The app does not fit a
  time-varying coefficient.
- **Competing risks.** Flies removed for another purpose, or dead of something else, are censored, which
  assumes their later fate is unrelated to the treatment.

### Saving a figure for a journal

Under each figure, choose the width and height of the saved file and the size of its text. The file is written at that width in millimetres with the text at that many points, so it is placed in the manuscript without resizing: shrinking a figure afterwards shrinks its text with it. Cell Press columns are 85, 114 and 174 mm, and ask for 6 to 8 pt. The caption is rewrapped to the chosen width, and PNG is written at 600 dpi. Points, marks and line widths are scaled with the text, so the drawing does not look heavy beside it; lines are held at 0.5 pt or more so they still print. Margins and the gaps between panels scale too, so the figure tightens as the text shrinks. The shape is the one on screen: to take up less of the page, narrow the figure rather than flatten it, since flattening compresses the y axis and makes a real difference between curves look smaller than it is. The height box is there if you need it anyway. SVG keeps the text editable, so labels can be adjusted in Illustrator or Inkscape.

## Repository layout and updating

```
app_survival/   the app: app.R and the two example data sets (edit here; the folder must keep all three)
docs/           the published site, made by shinylive from app_survival/ (do not edit)
run_me.R        tidies the folder, rebuilds docs/ and checks it before you push
tools/          anything that is not part of the app (created when needed)
```

To update the app, edit `app_survival/app.R`, then open R in this folder and run:

```r
source("run_me.R")
```

It moves stray files out of `app_survival/` so they are not bundled into the page, checks the
packages, rebuilds `docs/`, writes `docs/.nojekyll`, and stops with an error if the export did not
pick up the current `app.R`. The equivalent by hand is:

```r
shinylive::export("app_survival", "docs")
file.create("docs/.nojekyll")
httpuv::runStaticServer("docs")   # check it locally
```

The empty file `docs/.nojekyll` lets GitHub Pages serve all of shinylive's files. Then commit and push. GitHub Pages serves `docs/` from the `main` branch.

To run the app in R instead: `shiny::runApp("app_survival")`.

## Citation

If you use this app, please cite the protocol: [authors, title, journal, year, DOI].
