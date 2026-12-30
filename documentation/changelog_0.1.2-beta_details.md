# Details of the changes in 0.1.2-beta

This is the long form of the 0.1.2-beta entry in the [change log](../CHANGELOG.md), which lists what to fit again and
what to open again. Read an entry here for the reason behind a change and the evidence for it. "Above" and "below" refer
to this document.

Changes since 0.1.1-beta, prepared as a development candidate. Publication remains pending.

## Major changes

- **This version accepts CmdStan 2.40.0 only.** Earlier and later versions are refused, and the
  installation needs the build records that PsyRAT writes. 0.1.1-beta installs CmdStan 2.38.0, so
  you need one new installation: choose Install Dependents when `psyrat_start` offers it, or run
  `psyrat_installdependents`. It goes beside the version you have
  ([Chapter 3](manual/03_installation.md)). Without a ready CmdStan 2.40.0 the home
  screen does not open, so its View Results button is not available either; `psyrat_startview`
  still opens a saved result. A script that finds only another version of CmdStan now falls back to
  a native engine where one supports the design, with a warning, and otherwise stops. If
  `STAN_HOME`, `CMDSTAN_HOME`, or `CMDSTAN` names the other version, a script that leaves `engine`
  at its automatic default stops in every case; clear the variable, point it to CmdStan 2.40.0, or
  name a native engine. To repeat an earlier fit exactly, keep your copy of the earlier PsyRAT and
  its CmdStan.
- **Three more dynamic gamma designs run for the first time (analyses 15, 16, and 21).** 0.1.1-beta
  refused them, as it did analyses 17 and 18 (see below). Analyses 15 and 16 are for differences
  between two events from separate trials over two or more occasions; the entries below give their
  recovery. Unless you set the iteration counts, they run 1,000 warmup and 2,000 sampling iterations
  per chain, and each fit has to pass a stricter check than those of other analyses
  ([Section 15.6](manual/15_advanced-designs.md#run-length-and-fit-check-of-analyses-15-and-16)).
  Analysis 21 gives each participant a residual correlation of their own. It takes one visit, two
  events measured on the same trials, one dimension, and no group column. With CmdStan 2.40.0 it
  reports how much these correlations vary, without a decision on whether they do
  ([Section 15.5](manual/15_advanced-designs.md)).
- **Gamma estimates no longer depend on the unit of the scores (analyses 1 to 14 and 25 to 27).**
  The prior for each event's mean score was centered at 5.5 for all data. It is now centered at
  the mean of that event's scores in the fitted group, and the prior for the residual SD follows.
  With two to four occasions and scores ten times as large or as small, G and D across occasions
  had come out .11 to .45 lower in simulated data for analyses 10 and 18. With one session and
  scores a hundred times as large or as small, D of difference scores from separate trials came
  out .89 to 1.00 instead of .75 to .84. If you ran one of these analyses in an earlier version
  and the mean score of an event was below about 3 or above about 11, start a new run. The new
  analyses 17 and 18 use the same rule. Every gamma result of these analyses changes with this
  version; the change is small where the average score of each event is near 5.5. A center set
  through `priors`, or stored in a run configuration of an earlier version, is kept. This change
  does not affect analyses 15, 16, 19 to 21, 28, and 29, which already used a center for each event.
- **Test-retest data need at least two occasions in every group and for every event.** A group or
  event with one occasion is now refused with a message that names it. Its occasion variance cannot
  be separated from the other components. Until now only a file with one occasion in all was refused.
  Data are also refused when no participant of a group has two occasions for an event, for example when half of
  the participants came only to the first visit and the others only to the second. As in earlier
  versions, a file is also refused when its participants differ in their number of occasions (or of
  event-by-occasion cells), for example when one participant missed a visit.
- **Groups or events measured at different visits can be fitted (analyses 5, 10, 14, 15, 16, 24,
  25, 27, and 29).** The visits of each fit were numbered by the list of all visits in the file, so
  a group measured at visits 2 and 3 beside one measured at 1 and 2 made the program of that group
  stop, and PsyRAT waited without end. The visits are now numbered within each fit. Data in which
  every group and event has the same visits give the same draws as before.
- **The group row of analysis 8 describes the average over participants.** The group coefficient and
  ICC of a difference score with participant-specific error took the error variances of a typical
  participant, but the error covariance as an average over participants. Both are now averages, as
  the SDs beside them already were. Expect lower values, also without residual covariance (with
  an SD of .3 between participants' log error SDs, .60 becomes .56), and a lower group line in the participant figures. The
  participants' own values do not change. Results saved earlier show the new value when you open
  them. The variances table now says for each row whom it describes.
- **Covariances are shown as covariances (analysis 7).** The window All Standard Deviation
  Components and its file printed the square root of the covariance between events, which does not
  exist for a negative covariance. They now print the covariance itself, in squared units of the
  scores, and the columns are named BP Covariance, BT Covariance, and Error Covariance.
- **Tables and figures name the coefficient they show.** Test-retest windows and figures name CE,
  CS, or CES. The SEM and ICC columns in the variance table of analysis 10 are named after the
  coefficient of the events' rows, which they show; they were named after that of the difference: a script that reads `SEM_Gen` or `ICC_Gen` from the variance table of analysis 10 can now find
  `SEM_Dep` or `ICC_Dep`. The run record of a dynamic test-retest analysis now gives CES, which its
  viewer shows first; it gave CE.
- **Saved tables say more about the run.** Their header names the measure that was analyzed, and
  for Gaussian difference scores whether the residual covariance between events was estimated.
  Files of `psyrat_report` also give the chains and iterations, so their first row of data is
  lower than before. Lists of participants (Save IDs) carry the full header. Every file of gamma
  analyses 15 and 16 says when the fit did not pass its check.
- **Saved tables of data splits no longer hold participants' IDs.** The line that describes the
  observed design numbers the participants instead.
- **The reliability surface can be saved from the dynamic viewer.** The new button writes the table
  that `psyrat_report` already wrote.
- **Unknown or unusable options are refused.** `psyrat_report` and `psyrat_criterionfigures`
  stop at an option name they do not know, `psyrat_relsummary` stops at a cutoff outside 0 to 1, and
  `psyrat_report` warns when a design does not use an option that you set. Such input was ignored
  or gave empty tables.
- **A file that cannot be written gives a message.** Saving a table over a file that is open in
  another program stopped with an unclear MATLAB error. A dialog now says what to do, and
  `psyrat_write_table` no longer writes into an old workbook that it could not replace.
- **Variance tables of analyses 5 and 10 name both numbers of occasions.** The SEM uses the selected
  number of occasions and the ICC always one, but the label gave the first number for both.
- **Native engines leave MATLAB's random numbers as they were.** Results do not change.
- **Trace plots draw one line per chain.** The stored draws are in random order, so the lines mixed
  the chains and could not show a chain that had not converged.
- **Figures without groups have no empty legend.** In the figures of ICCs and between-person SDs, a
  legend without a name put a point with a bar inside the axes, where it looked like an extra
  estimate. The tables and the estimates in the figures were right.
- **Two buttons no longer cover other things.** In the figure of dynamic reliability, "Save figure"
  covered the first number under the axis. On the import screen, "Back to Home" covered the edge of the
  button above it.
- **Every visit has to reach the trial cutoff for test-retest difference scores (analysis 10).** A
  participant with too few trials at one visit was kept when the average over visits was high
  enough. Such participants are now excluded, as in ordinary test-retest scores. The
  coefficients are calculated as before; the lists of included and excluded participants can change.
  A visit without any trial of an event is not counted.
- **Residual covariance needs the same number of trials for both events of a participant (Gaussian
  analyses 8 and 18, and analyses 10, 20, and 22).** These designs pair the trials by their order.
  After one missing trial, every later pair joined two different trials, and the residual covariance
  came out too small without a message. Such data are now refused, as other designs already did; the
  message names the participant and the counts. **If one of these analyses was fitted with unequal
  counts, remove the partner of every lost trial and fit again**
  ([Section 6.1](manual/06_preparing-data.md)).
- **Gaussian analyses 15 and 16 evaluate each event at its own trial count.** With unequal counts,
  both events used one pooled median. In an example with 10 and 40 trials, G was .667 and is now
  .561; the error can also go the other way. Results of an earlier version keep their numbers and
  show a note. A new fit gives the counts for each event, and its tables and exports have one column
  of counts for each event.
- **A chain that crashes or is ended by hand stops the run.** PsyRAT waited without end for a chain
  that ended with an error, and it pooled the partial draws of a chain that someone had ended. It
  now stops the other chains, names the chain with its last output, and saves nothing from that fit.
  (In Gamma analysis 21, a chain that fails by itself uses up the one repeat of the method.)
- **Dynamic reliability treats equal participant ids in different groups as different people.**
  Usually such data were refused with a wrong message. When two such people had the same value of
  the dimension, they were counted once, and the standardized values of everybody shifted without a
  message. **Fit again if ids start again in every group of your file and the run did finish.**
- **`psyrat_run` stops when a request cannot be carried out as written.** Earlier versions went on
  without a message in these cases: a label in `whichevents`, `whichgroups`, or `whichtimes` in
  other letter case than in the data (its rows were left out); such a list without its column (all
  rows were analyzed); a misspelled prior name (the default was used); `ssrescor` 2 without the
  settings it needs (another model was fitted); a `diffest` other than 1, 2, or 3; and `dodmap`
  without `diffest` 3. **A script with one of these needs a new fit.** When these
  values come from a run configuration, an unknown prior name or an incomplete `ssrescor` 2 only
  draws a warning, and a `dodmap` without `diffest` 3 is not used. The other cases stop as well,
  except that a restored label list is dropped with a warning when the call empties its column.
- **Import + Score ERP exports the trials in the order in which they were imported.** In
  0.1.0-beta and 0.1.1-beta, Export Handoff Table put the rows in random order. Each score kept
  its own participant, event, group, and occasion labels, but PsyRAT numbers a participant's
  trials by row, so the trial numbers were random. This matters when trials with the same number
  have something in common, such as a decline over the session. Generalizability, dependability,
  and the trial cutoffs could then be too low or too high. In a single-session example
  with 20 trials per participant, a person SD of 3, a residual SD of 10, and a trial SD of 5,
  the random order lowers generalizability from .64 to .55 and dependability from .59 to .55.
  With a trial SD of 1, both change by less than .01. Difference scores pair trials by row,
  so their covariances change too. In single-session designs with two events, chance also
  decided which event was subtracted from the other, which sets the sign of the difference but
  not the coefficients. **Results from a table that an earlier version exported need a new fit,
  whichever version fitted it.** Open the saved project, export the table again, and fit it.
  Saved projects and their scores are not affected. If the project was not saved, or if several
  files with trials of the same participant and condition were imported out of order, import the
  files into a new project in the order in which they were recorded
  ([Section 8.2](manual/08_import-score.md#82-what-the-toolbox-reads)), score the
  trials, and export. See also
  [Section 8.5](manual/08_import-score.md#85-export-handoff-table).
- **The trial-cutoff table for test-retest difference scores shows the coefficient at the
  cutoff (analysis 10).** In 0.1.0-beta and 0.1.1-beta, the coefficient and interval beside each
  event's cutoff belonged to the mean (or median) observed trial count. As values for the
  cutoff, they were too high when participants averaged more trials than the cutoff and too low
  when they averaged fewer (this can reverse for the coefficient of stability, which can fall
  as trials are added). They were also shown when no cutoff was found, where the table now
  shows -1. The table window, its saved file, and the table from `psyrat_report` were affected.
  The cutoffs, the participants retained and the numbers in the difference-score row were not
  affected. **If you used these coefficients, make the table again:** open the result with View
  Results, click Generate Figures/Tables with the same settings, and save the table. In a script,
  run `psyrat_relsummary` and `psyrat_report` again. No new fit is needed. Three texts about
  cutoff tables are corrected as well. When one event has no cutoff, the difference-score row
  shows the value at the observed trial counts, and it is no longer labeled as a projection
  beyond the observed data (0.1.1-beta did that when the other event's cutoff lay beyond them).
  In the files from `psyrat_report`, the header note on full-sample values now says which table
  it means. For a single-session difference score without a common cutoff, the header no longer
  says that the coefficient cell of the difference score prints -1, because the cell repeats the
  coefficient of the overall table.
- **Generalizability (G) for Gamma dynamic two-facet differences (analyses 15 and 16).**
  400 simulated data sets each had 40 participants, two occasions, 50 trials per event per
  occasion, and one standardized moderator. With both facets random, group G for the average of
  both occasions was 0.02 to 0.03 too low on average and within 0.10 of its planted value in 79%
  to 84% of the data sets (71% to 78% for a score from one occasion), depending on the moderator
  value and the planted parameters. For analysis 16, the average of the participant G estimates
  was within 0.10 in two earlier data sets. Individual G accuracy was not a release criterion.
- **New default priors for average scores (Gaussian family).**
  In a difference score (analyses 7 to 10, 12, 13, 15 to 22, 28, and 29), the prior for each
  event's average was normal around zero with an SD of 5 (10 in analysis 9). Averages of scalp
  ERPs can lie several times farther from zero, and part of that distance was then estimated as
  differences between occasions, trials, or participants. The SD is now 100, as in analyses 1 to 4
  and 23. With two to four occasions, D across occasions was too low, often in fits that passed
  the convergence check: in simulated data with two occasions and averages of 15 and 10
  microvolts, D of the difference score was .26 on average and is now .38 (true value .57), and G
  stays the same. With averages near zero, D is slightly lower than before (.38 instead of .41 in
  the same simulation). With one occasion, results for amplitudes change little within the limits
  below, but latencies could give G and D far too high, or D of an event far too low; most of
  those fits did not pass the check. **Fit a difference score again if an event's average is farther from zero than about
  7 units with two to four occasions or with fewer than 5 trials per event, or than about 15 units
  otherwise.** Start a new run, because a replay of a saved run configuration keeps the earlier
  SD. In analyses 5 and 24 the average had a flat prior and now has a normal prior with an SD of
  100 around the average of the scores (`priors.trt.mu`); in simulated data D and G change by less
  than .01 on average and by .03 at most. A replay of a configuration from an earlier version uses
  the new prior in these two analyses. Saved results keep their values, and their export header
  names the earlier prior.
  [Section 15.6](manual/15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)
  says when to subtract a number from the scores before the analysis.
- **Two fitted occasions and absolute dependability (D).** Bayesian Gaussian
  and Gamma estimates of stability (CS) and equivalence and stability (CES)
  carry a prior-sensitivity warning when a fitted stratum has two occasions.
  A larger projected count uses the same fitted data. Equivalence (CE) holds
  occasions fixed. The manual compares saved Gaussian refits on two constructed
  occasions with a Gamma prior comparison on a simulated two-occasion panel.
  [Worked examples](manual/appendix-e_two-occasion-dependability.md)
- **Gamma analyses 15 and 16 report the evidence for each coefficient and the
  fit's diagnostic outcome.** In the same 400 data sets, group D for a score from both occasions
  averaged 0.55 for a planted 0.43 and 0.61 for a planted 0.66, and missed by more than 0.10 in
  60% and 32% of them: two occasions do not determine it. An earlier study of two data sets
  refused the fit with the higher D because of a software error, which has been corrected. In
  those two data sets a separate arithmetic check recovered balanced group D within 0.10.
  [Recovery evidence](gamma_dynamic_twofacet_validation.md) ·
  [Arithmetic method](manual/15_advanced-designs.md#arithmetic-cross-check-for-balanced-group-d)
- The two Gamma models estimate crossed person, occasion, trial, and interaction
  effects on the observed difference, with moderators on log mean and log residual SD.
  Their SD priors have quartic tails. The two occasion SDs have a half-normal core
  with scale 0.15. Event-specific intercept prior centers use each fitted stratum's
  observed means. See the [model derivation](gamma_dynamic_twofacet_derivation.md)
  and [prior specification](priors_and_sensitivity.md). They are sampled in the same
  coordinates as analysis 10 (below). The studies above used other coordinates for the same model.
- **A scripted replay no longer writes over an output it did not name (G113).**
  `psyrat_run('config', ...)` fills `savepath` and `savename` from the sidecar like every other
  option, so a replay that named no output saved over the recorded result and the run-config
  sidecar beside it, which is usually the file being replayed. When either part of the output location comes from the sidecar and
  the output file or its `<name>_runconfig.json` already exists there, the replay now stops with
  `psyrat_run:replayWouldOverwrite` before anything is fitted and leaves the existing files untouched.
  Pass a new `savename`, or pass both `savepath` and `savename` to replace the file
  deliberately. A `psyrat_run` call without `config` still saves over an existing file, as
  documented; the GUI does not call `psyrat_run` and is unchanged.
- **An explicit `sserrvar` now wins on a scripted replay (G130).** `sserrvar` is the legacy name
  for `ssubjrel` (subject-level reliability), but the sidecar records only `ssubjrel`, so in
  0.1.1-beta the restored `ssubjrel` took precedence over an explicit `sserrvar`. A replay
  could then fit the group-level model when the subject-level one was asked for, or the
  reverse, with no message. The manual described that precedence, and the help text's
  "explicit arguments always win" contradicted it. An explicit `sserrvar` now overrides the
  restored value, with the warning `psyrat_run:ssubjrelConfigOverride` when the two differ.
  Passing `ssubjrel` and `sserrvar` with different values now stops a `psyrat_run` call, plain or
  replayed, with `psyrat_run:ssubjrelConflict` before anything is fitted; before, `ssubjrel` won
  silently. The GUI does not call `psyrat_run` and is unchanged.
- **An explicit `'dynrel', 1` now fits the static model (G131).** A Dimension-1 column switches
  dynamic reliability on, and a replay restores `dim1col` and `dim2col` from the sidecar. In
  0.1.1-beta a restored `dim1col` therefore won over an explicit `'dynrel', 1`, and the replay of
  a dynamic run fit the dynamic model with no message. A plain call that passed `'dynrel', 1`
  with a `dim1col` was also fit as dynamic. Now an explicit `'dynrel', 1` drops every
  dimension column restored from the sidecar, with the warning
  `psyrat_run:dynrelConfigOverride` naming them, and the saved result and its new sidecar record
  a static run. Passing `'dynrel', 1` together with a non-empty `dim1col` or `dim2col` stops the
  call, plain or replayed, with `psyrat_run:dynrelConflict` before anything is fitted; for
  `'dynrel', 1` with only a `dim2col`, this replaces the former `psyrat_run:dim2WithoutDim1`.
  Calls without an explicit `'dynrel', 1` behave as before, including a faithful replay of a
  dynamic run and a `dim1col` named without `dynrel`. A result produced by the old precedence
  was fitted as a dynamic analysis, and its sidecar records `"dynrel": 2`. This change does not
  by itself invalidate that fit; the usual model assumptions and convergence diagnostics still
  apply. Only where a static analysis was intended does it need a new fit, because re-exporting
  or re-summarizing cannot change the fitted model. The GUI does not call `psyrat_run` and is
  unchanged.
- `psyrat_relsummary` now stops with `relsummary:analysisMismatch` when the `analysis` key does not
  belong to the design stored in `rel.analysis` (for example `'trt'` on a nonparallel-splits
  result, or `'sing_diff'` on a subject-level difference result). Such calls previously ran and
  could return a summary under the wrong design. A result with no stored label is not checked.
  If a script of yours passed a mismatched key, its earlier output should not be used.
- `psyrat_run` refuses `weightcol` when `splits` is 1 (`psyrat_run:weightcolWithoutSplits`). It
  previously fit a single-trial model to split means with no message. A result produced that way
  from splits with unequal numbers of items was fit without the weights and needs a new fit with
  `'splits', 3`.
- `psyrat_report` refuses `'obs'` on every result except nonparallel data splits and gamma analyses
  17 and 18, the only ones that use it (`psyrat_report:obsNotUsed`). It previously accepted the
  option on the other designs and returned tables that did not reflect it.
- `psyrat_relsummary` stops with `varargin:unknownOption` when given an option name that no
  route reads (G132). A name another route reads is still accepted and not used. A misspelled
  optional name was previously ignored and the default used, so `'gcoef', 2` on a one-facet key
  returned the dependability coefficient. If a script of yours misspelled `CI`, misspelled
  `noccmode` or `nocc` on a test-retest key, or misspelled `gcoeff` or `diffgcoeff` on a key
  where that option is optional and used, its earlier summary used the default for that option
  and should be recomputed. The same holds for an optional name written in double quotes (a
  string): it was never matched, and it is now refused too. A misspelled `interactive` changed
  only whether a dialog could appear. A misspelled required name read inside a route, such as
  `'depcutof'`, now stops with `varargin:unknownOption` and no longer with that route's own
  missing-argument identifier; a misspelled `psyrat_data` or `analysis` keeps its own error.
- `psyrat_run` refuses one input column named in two roles (`psyrat_run:duplicateRole`); the
  GUI already refused this. Names are compared without regard to case. A scripted run that
  named one column in two roles, and that the loader's type checks did not stop, was fit with
  both roles filled from that column and needs a new fit with the intended columns.
- **The dynamic difference-score reference surface uses each event's own trial count (G148,
  G159).** On the non-concurrent dynamic difference designs (analyses 12 and 13), a new fit now
  stores the median trial count of each event, and the typical-person reference surface is
  evaluated at that pair. Until now this was done only for the gamma family on analysis 12; the
  Gaussian family on both analyses, and the gamma family on analysis 13, evaluated both events at
  one count, the median total divided by two. The two agree when the events have the same number
  of trials. When they do not (for example error and correct trials), the earlier surface was
  evaluated at a count that neither event had, and a new fit will report different G(z) and D(z)
  values. The figure label and the viewer's export header give the two counts when they differ.
  **The table layout changes for every such new fit, balanced or not:** the surface table of
  `psyrat_report` carries `n trials event 1` and `n trials event 2` in place of `n trials`, and
  the variance-component export carries `n_trials_event1` and `n_trials_event2` in place of
  `n_trials`, as the gamma analysis 12 tables already did. A script that reads
  the single column needs updating. With a scalar `'obs'` the Gaussian tables keep the single
  column. The per-participant estimates of analysis 13 are unchanged, because they already
  used each participant's own counts. A result saved by an earlier version holds no per-event
  median counts: its surface and its tables are unchanged, and `psyrat_dynrel_summary` now
  warns (`dynrel:noPerEventCounts`) that it assumes equal counts. To evaluate such a result at
  unequal counts without a new fit, pass `'obs', [n1 n2]` to `psyrat_dynrel_summary`. A run in
  which a group has no rows for one of the two events now stops before sampling
  (`varargin:diffeventrows`) on these designs in both families; that check previously ran only
  for the gamma analysis 12, after sampling. The concurrent designs are not affected: their
  events are paired, so one count applies to both, and `psyrat_rel_diffdynrel` refuses a
  per-event pair together with a residual correlation (`varargin:obsrescor`). The recovery test
  of Gaussian analysis 13 with 8 trials of one event and 80 of the other passes with CmdStan
  2.40.0. In 80 more simulated data sets, half of them with counts that vary between
  participants, its G and D agree with an independent sampler of the same model. The test of
  Gaussian analysis 12 passes as well. Gamma analysis 13 has no such test.
- **Gamma test-retest difference scores (analysis 10) are sampled in new coordinates.** Almost
  every fit of the earlier programs had divergent transitions: 198 of 200 simulated data sets with
  events from separate trials and four occasions, and all 60 small data sets with two occasions
  that were fitted at the default run length. The sampler now moves each participant's cell totals
  instead of standardized effects. Model, priors and likelihood are unchanged, and every reported
  quantity keeps its meaning. For events from the same trials, none of 200 simulated data sets with
  three occasions had a divergent transition (2,000 saved draws in each of four chains; the default
  is 5,000). For events from separate trials the default Adapt delta is now 0.99 (it was 0.90): of
  48 small data sets (no missing trials, all simulated from one set of variances), 11 still had a
  divergent transition at 0.90, five at 0.95 and none at 0.99. After trials had been removed from
  the 24 larger ones in two ways, eight of 48 fits had one at 0.95 and four at 0.99; of 24 data
  sets with other variances, three and none. In the 48 data sets a fit typically took 1.1 to 1.3
  times as long as with the earlier program (medians of two sizes; single fits .6 to 2.1 times). At
  the same seed, results differ from earlier ones, also when an earlier run configuration is
  repeated. In the 44 of 48 small data sets with separate trials whose earlier fit had passed
  PsyRAT's convergence check, the averages of G and D moved by at most .011. In the four that had
  not, they moved by up to .093, so refit such results. The earlier programs missed part of the
  upper tail of the occasion SDs, so interval limits can move further: in 24 small data sets with
  separate trials the lower limit of G across occasions was lower by .010 (average of four
  occasions) and .004 (one occasion) on average. For separate trials G and D also change because
  the covariances between the events now enter them (see below). The new coordinates add no
  information about occasions: with few of them, D across occasions remains poorly determined
  ([Section 15.4](manual/15_advanced-designs.md)).
- **Gamma difference scores for events measured on the same trials (analyses 7, 8 and 10) no longer
  use a wrong slope.** These models connect the two events through the gamma distribution function.
  The sampler needs the slope of the log density, and Stan returns a wrong slope of that function
  with respect to the shape. The error is large for scores below the mean once the shape exceeds
  about 10, and CmdStan 2.38.0 and 2.40.0 both have it. The density itself was right, so the
  target of the earlier fits was right too, but chains could stall, diverge or fail to converge.
  PsyRAT now computes this step itself. Its values and slopes agree with a high-precision reference
  at all 112 points checked on CmdStan 2.40.0. Model, priors and density are unchanged. At the same
  seed the draws differ from earlier ones. Refit an earlier result of these designs if it had
  divergent transitions, a high R-hat or a low effective sample size. The new calculation needs more
  memory: for 20,000 pairs of scores, 0.4 to 1.3 GB per chain.
- **The Gaussian difference of differences (analysis 9) withholds part of its output.**
  Dependability is shown only when the four trial counts are equal, and the heatmaps and the
  residual variances are no longer shown. The posterior means they need do not exist, so a few
  extreme draws could decide the values that earlier versions printed. Generalizability and both
  intraclass correlations are shown as before. The trial boxes open with the mean count of each
  event, so enter four equal counts to get dependability. In recovery checks with equal counts it
  still came out too low. When a single event or a pair is taken from such a fit, the residual SD
  and the SEM are withheld, and the dependability of a pair is given only at equal counts. No new
  fit is needed: a saved result shows the new output when you open it again. Gamma results of this
  analysis are not affected.
  [Section 9.4](manual/09_viewing-results.md#94-difference-of-differences-results)
- **Gamma analysis 5 shows no averages of its standard deviations and SEMs.** Tables and figures
  give the credible interval with `Withheld` in place of the average, because these posterior means
  are infinite. The criterion screen and the criterion table withhold the average score as well.
  G, D, the ICC, and all intervals are shown as before. A saved result shows the new output when you
  open it again.
  [Section 9.3](manual/09_viewing-results.md#93-test-retest-results)
- **Gamma analysis 10 shows no averages of its standard deviations and SEMs.** The Sources of
  Variance table and the standard deviation figures give each event's credible interval with
  `Withheld` in place of the average, as in analysis 5. A few extreme draws dominate these
  averages, because the half-t priors of the two models leave a long upper tail (mathematically the
  posterior means are infinite). The earlier sampler rarely reached the far tail, which hid the problem.
  The new one does: with separate trials, 24 participants and two occasions, a within-person SD
  with the interval 2.09 to 3.71 had an average of 1,527,235. G, D, the ICC and all intervals are
  shown as before.
- **Gamma analyses 14, 25, and 27 show no averages of variances, or of the standard deviations and
  SEMs formed from them.** Their posterior means are infinite with any number of occasions, as in
  analysis 10 above. Windows and files show `Withheld` in their place, state the reason and keep the
  credible intervals. Summaries and the tables that `psyrat_report` returns hold `NaN`, except the
  group table of analysis 25, which holds text such as `Withheld CI [0.10 0.30]`. The error variance
  of a single participant in analysis 25 has no interval, so only the word remains. The group's
  within-person standard deviation in analysis 25 was exp(mean(log SD)), which is finite; it is
  withheld too, so that the column follows one rule. G, D, the ICC, sigma(0), nu(0) and the parameters
  on the log scale keep their averages, and all intervals are as before. The notice at Analyze, the
  windows with the values and the export headers of these Restricted designs say so.
  [Section 5.4](manual/05_choosing-an-analysis.md#54-what-is-supported-and-what-carries-a-caveat)
- **The disclosure of the Restricted gamma designs no longer reads as a bound (analyses 14 and 25).**
  Every output of these two analyses said that G and D stay within about .03 and .06 of the truth.
  That is what four simulated data sets showed, all with four occasions and with scores that average
  near 5.5. With few occasions, D across occasions can be further off. The notice at Analyze, the
  viewers, the figures, the export header and the manual now say that the two numbers come from four
  simulated data sets and are no bound. No label and no result changes.
  [Section 5.4](manual/05_choosing-an-analysis.md#54-what-is-supported-and-what-carries-a-caveat)
- **The manual now says what the default noise model of the gamma family assumes.** Section 15.4 said
  that the conditional variance scales with the square of the mean. That holds for log-nu. With
  location-scale, the default on every design that supports it, each participant has one conditional
  SD per event, which does not change with the mean. If an event is noisier where its mean is higher,
  the default can give a G and a D that are too high for that event: by about .1 in simulated data
  with four occasions (analysis 10). Fit log-nu as well in that case and report both results. Several
  texts also said that the choice would change nothing in analysis 5 (test-retest); it would change
  G and D there. No default, program or result changes.
  [Section 15.4](manual/15_advanced-designs.md#154-the-gamma-scaled-chi-square-likelihood-family)
- **The caution about few occasions beside D now also appears for three and four fitted occasions
  in gamma analyses 10 and 18.** With two to four occasions, D across occasions was not recovered
  in simulated data. No estimate changes.
  [Section 15.4](manual/15_advanced-designs.md#154-the-gamma-scaled-chi-square-likelihood-family)
- **Gamma test-retest difference scores for events measured on separate trials (analysis 10) now
  use every covariance between the two events that the model estimates (S14).** The model
  estimates how the effects of trial, person by trial, and trial by occasion covary between the
  events. Earlier versions left these three covariances out of the difference score; the Gaussian
  form of analysis 10 already used them. The person-by-trial covariance enters both G and D, the
  trial-by-occasion covariance enters D, and the trial covariance enters D for the coefficients of
  equivalence and of equivalence and stability. The error covariance between the events stays at
  zero: given these effects, two scores from separate trials are independent. A small further term
  that the gamma model implies is left out; it changed the coefficients by at most .0013 in the
  cases checked. **Reported values of analysis 10 move**, on both
  gamma scales. How far depends on how strongly the effects of trials correlate between the events.
  With a correlation of .50 in a worked example with 15 trials, D for one occasion goes from .612
  to .627 (equivalence), from .315 to .310 (stability), and from .289 to .295 (both), and for four
  occasions from .751 to .783, .648 to .642, and .581 to .605. Where the true correlations were
  zero, the average change over 400 simulated panels was at most .001, and the largest change of a
  single estimate was .038. A saved result keeps its values; a new fit is needed to apply the
  change. These covariances compare the k-th trial of one event with the k-th trial of the other,
  numbered in the order of the rows, so sorting the rows of a participant differently can change
  them. With very unequal trial counts, D for equivalence can come out too high, and above G,
  because the covariances are divided by the harmonic mean of the two counts: another worked example,
  with 8 and 60 trials and trial correlations of .4 to .6, gives .829 for one occasion where the
  model implies .800 (.792 before this change). This change leaves the Stan programs as they were.
- **Dynamic difference scores for two events measured on the same trials now run under the gamma
  family (analyses 17 and 18).** Analysis 17 (one session) is Experimental and analysis 18 (two or
  more occasions) is Development-only. Both need positive scores in complete pairs of trials,
  `'gammascale', 1` and `'dispersion', 2`. They use one shape per event at each value of the
  dimension and one correlation for all pairs.
  [Chapter 16](manual/16_analysis-reference.md) gives the options and the limits.
- **The group surface of the concurrent gamma location-scale difference designs is now a
  population average throughout (G150).** On analyses 19 and 20 under the gamma family, the
  group-level G(z) and D(z) surface combines a residual variance with a cross-event residual
  covariance obtained from the copula correlation. The variance was averaged over the person
  residual-SD distribution, but the copula part of the covariance was evaluated at one point, the
  typical person, so the two terms described different populations. The copula part is now the
  average of the within-cell covariance over the person location effects, the person scale
  effects, and the other location effects (`psyrat_gamma_copula_rescov_popavg`). **Reported
  numbers change:** G(z), D(z), the two ICC surfaces, and the residual contrast SD. In every
  case examined with a positive copula correlation and appreciable differences among
  participants in residual SD, the new covariance was larger, the difference-score error
  smaller, and G(z) and D(z) higher than before. The direction is not guaranteed: when
  participants differ little in residual SD the new covariance is slightly the smaller one. The
  size depends on the copula correlation and on how much participants differ in residual SD: at
  planted values the difference in G reached .07 (copula correlation .70, SD of the person log
  residual SD .48, low coefficients) and stayed at or below .011 for a copula correlation up to
  .40 with that SD up to .24; on one observed data set (copula correlation .09) it was at most
  .007. The surface is computed from the stored draws each time it is requested, so a result
  saved by an earlier version shows the new surface in this version without a new fit; the
  export header names both versions. The per-participant tables are unchanged. The earlier
  one-point value remains available from the two surface functions as a labeled diagnostic
  (`'rescov', 'meanmatched'`); it is not offered in the GUI. The quadrature cost per draw no
  longer grows with the number of grid points. On one observed data set with 500 retained draws,
  a one-dimension surface (25 grid points) took 18 s against 16 s before, and a two-dimension
  surface (625 grid points) 22 s against about 390 s. At planted values the cost was 0.1 to
  0.4 s per retained draw, and about 10 s per draw in a stress case with very large differences
  among participants. A draw whose quadrature does not reach its tolerance by the finest level
  keeps that level's value and is counted, not fatal: the surface warns once per call
  (`psyrat:rescovunconverged`) with the number of affected draws and the largest
  level-to-level discrepancy, and returns the same count in `out.rescov_unconverged_n`,
  `out.rescov_unconverged_frac` and `out.rescov_err_max`; `psyrat_dynrel_summary` keeps it per
  stratum in `rescov_diag`. Nothing displays the count yet, so a repeat view from a cached
  summary shows no warning. What an unsettled draw costs was measured rather than assumed: at
  three wide-spread cells, against a reference escalation running to [81 32 96], the covariance
  moved by at most 0.6% and G and D by at most .00015 (1e-10 where the location spread is wide
  enough to dominate the error term). The printed discrepancy is the gap between the last two
  levels and understates that movement, by about twenty times in the scale-spread cell, so it
  indicates rather than bounds the remaining error; no upper limit is enforced. The tolerance
  was left alone, because a finer rule costs about ten times the time and the reference level
  does not settle either. The new covariance agrees with
  direct simulation from the model at four planted cells (three one-facet, one
  two-facet); the simulation script and its seeds were not kept, so those four
  values cannot be regenerated.
  Analysis 20 remains development-only. With two occasions it does not recover D: in nine
  simulated data sets every fit had divergent transitions, and D for individual participants
  came out .24 to .45 too low ([Section 5.4](manual/05_choosing-an-analysis.md)).

- **The native engine (`fitlme`) reports G, D and the ICC at the original fit.** Until now the
  value shown was the average of the bootstrap values. It is now the coefficient at the variance
  components of the original REML fit. At the same trial count, occasion count and score weights
  the interval is unchanged, and the value can lie outside it. SEMs, variance components and
  criterion scores are still averages of the bootstrap values, and so are G, D and the ICC of a
  fit whose original estimates failed the validity check. In 3,200 simulated data sets from
  eight settings, the average absolute bias fell from .063 to .035 and the mean absolute error
  from .097 to .091. Of 34 comparisons, 18 met the criterion for bias (within .05), 14 were
  inconclusive and 2 failed. The coefficients still run low in small samples, and with 12
  participants the mean absolute error of four dependability coefficients grew, by up to .026.
  **A trial cutoff that is compared with the value itself can change, and with it the
  participants retained.** The change applies to new fits. A saved result keeps its old values,
  and a replay uses the method recorded in the run-config sidecar, or the old method when the
  sidecar records none. Exports name the method. Results from CmdStan and the native HMC engine
  are unchanged.
  [Method and simulation results](native_bootstrap_contract.md)
- **The native engine has a new interval for the absolute SEM of nonparallel splits over
  occasions (analysis 24).** It applies to the 95% intervals for equivalence and for stability,
  when all participants have the same occasions and splits, the summary uses the observed
  scores, and the original fit passed its validity check. In 400 simulated data sets the earlier
  bootstrap interval contained the true value in 339 (equivalence) and 351 (stability). The new
  one, a generalized pivotal interval, contained it in 377 and 381. The coefficient table now
  shows the limits and names the method for each row. All other cases keep the bootstrap
  interval, as do results saved by an earlier version and replays of their run-config sidecars.
  The new interval needs the Statistics and Machine Learning Toolbox each time the coefficients
  are shown, saved or reported. CmdStan results are unchanged.
- **Runs at the same time no longer share files (G168).** In 0.1.0-beta and 0.1.1-beta, CmdStan
  runs that overlapped under one user account read and wrote the same files. In tests with a
  stand-in for the sampler, a run could save the other run's results, or `NaN`, marked converged
  and without a message. A run started soon after another was stopped with Ctrl+C is exposed too,
  because the stopped run's chains keep writing. **If two of your runs overlapped in either way,
  fit them again.** Runs that did not overlap are not affected, and neither are runs with a
  native engine. Each run from the GUI or `psyrat_run` now has its own folder inside
  `PsyRAT_CmdStan` on the Desktop. PsyRAT deletes it once the result is saved and names it when
  the run stops with an error. Set the environment variable `PSYRAT_KEEP_CMDSTAN_FILES` to 1 to
  keep it. Gamma 21 has separate folders there, which PsyRAT does not delete
  ([Chapter 18](manual/18_troubleshooting.md#where-cmdstans-files-go) lists the
  exceptions). A script that calls `psyrat_computevarcomp` directly still uses the shared folder
  unless it passes `cmdstanoutdir`.
- **Gamma analyses 28 and 29 no longer use an error covariance (S14).** These designs treat the
  four events of the contrast as not measured together, so their error covariances are now
  zero. Before, PsyRAT kept a small covariance that the log link adds. In two fits of observed
  data with 151 participants (analysis 28), G and D changed by less than .01%, and the ICCs
  fell by up to .13%. For analysis 29 the size is known only for made-up draws, where G and D
  changed by less than .01% and the ICCs by less than .02%. The change grows with the
  correlations between the events. No new fit is needed: a saved result shows the new values when
  you open it again. The Gaussian versions are unchanged.
- **Gamma analysis 29 no longer shows some averages.** 0.1.0-beta and 0.1.1-beta gave the posterior
  means of G and D at any trial counts. PsyRAT now withholds them when the four events differ in
  their number of trials or occasions, because a few extreme draws can dominate them. The means of
  the SEMs, of the contrast's universe-score and error variances, of the expected contrasts, and of
  each participant's residual SDs are withheld at any counts, because they have no finite value. The
  95% intervals of G, D, and the SEMs are still shown. For the means of G and D of the curve, enter
  one number of trials in the viewer, which then holds for all four events, and choose 1 occasion. No
  new fit is needed: a saved result shows the new output when you open it again. The Gaussian version
  is unchanged. See the card of analysis 29 in
  [Section 16.6](manual/16_analysis-reference.md).
- **Gamma analysis 29 is no longer called Supported.** It now has no single label, and the
  documentation gives the result for each coefficient, as for gamma analyses 15, 16, and 21. The
  evidence is one simulated data set. For the typical person, G came out at .83 for a planted .88,
  which met the criterion of the recovery test, and D, which the test does not score, at .62 for a
  planted .81. The order of the participants by G missed its criterion, and their order by D was not
  recovered. Only the documentation changes, not any result, screen, or export. The Gaussian version
  stays Supported. See [Section 5.4](manual/05_choosing-an-analysis.md) of the manual.
- **The manual now says that difference scores depend on the order of the rows (S3).** PsyRAT
  pairs the first trial of one event with the first trial of the other, the second with the
  second, and so on, in the order of the rows, whether or not the events were measured
  together. The pairs are used to estimate the covariance of the trial effects, which enters
  dependability. In test-retest designs they also set the covariance of the person-by-trial
  effects, which enters generalizability too. Sorting the rows differently can change these
  values. The calculation is unchanged. See
  [Section 6.1](manual/06_preparing-data.md).
- **The manual now has a note on difference-score dependability at unequal trial counts.** When the
  two events have different trial counts, dependability can exceed generalizability or fall outside
  0 to 1. The excess is small with ordinary trial effects, and equal trial counts avoid the
  problem. The formula is unchanged. See
  [Section 9.2](manual/09_viewing-results.md#92-single-session-results).
- **Table saves from two sessions no longer mix (G168).** In 0.1.1-beta, two MATLAB sessions that
  saved tables into one folder at the same moment could put lines of both tables into one CSV
  file, or stop with an error. If you saved tables that way, save them again. 0.1.0-beta does not
  have this problem.

## Minor changes

- The group SEM of analysis 8 averages the participants whom the overall table includes. It averaged
  everyone.
- The within-person SD of the group in analyses 6 and 25 is the average over the posterior draws of
  the SD, as in analysis 8. It rises by about 0.5% when the posterior SD of the log SD is .1. Its
  interval does not change.
- Further checks before a fit: every group needs data for every event; two columns whose names differ
  only in letter case are refused when one of them is selected; an infinite value in a dimension
  column is refused. When participant ids start again in every group, events and occasions are
  counted for each participant within the group.
- Import + Score ERP can export a study with one session whose files carry a session value. The
  table then has no occasion column, and the message names the value.
- The convergence check of gamma analysis 9 covers the correlations between the four conditions.
- A fit with the native `fitlme` engine that fails the check is no longer repeated: more iterations
  do not change it.
- Participant tables of gamma analyses 13, 19, and 20 warn once when an error variance is negative.
  The warning had been switched off there. An error during a table no longer leaves this warning
  switched off for the session.
- Results of analyses 1 and 23 contain the Stan program, as those of other analyses do. With
  verbose output, gamma analyses 19 and 20 also show the progress of their second stage.
- `psyrat_dynrel_summary` has an option `zpoints` that adds chosen values of the predictor to the
  grid, and it refuses a mistyped number of occasions. In its variance tables, the row for the
  residual variance says that it holds for the typical person at the average of the dimension.
- File names may end in capitals (`DATA.CSV`). A dot in `savename` no longer keeps `.psyrat` from
  being added, and a folder that begins with `~` works for gamma analysis 21.
- **Results of gamma analysis 20 now say not to report them,** in the results window, above the
  figure, and in the header of every export. Only the documentation said so before.
- Headers of exported tables say more: the largest R-hat and the smallest effective sample size;
  whether the overall coefficient uses the mean or the median trial count; the names of priors that
  PsyRAT does not know and did not use; the size of the simulation behind each draw of a paired
  gamma difference score; which of several fits the gamma dispersion values come from; and, for gamma
  analyses 19 and 20, how many numerical integrals missed their tolerance, if any did.
- The notes of gamma difference scores with uncorrelated errors no longer claim that the events were
  not measured together. They say that they are treated so.
- The notice for results of the native `fitlme` engine says where the point estimates come from.
- The methods paragraphs in [Section 17.2](manual/17_reporting.md#172-methods-paragraphs)
  report the check of the sampling and what it does not cover, and have a version for `fitlme`.
- An entry that a results window cannot use no longer stays in its field while another value is used.
  The window shows the value it used, or an empty field for the default count, and the Command Window
  says so. The reference cutoff of the dynamic window must lie between 0 and 1.
- Table: Sources of Variance is switched off for participant-level designs (analyses 6, 8, and 25),
  where it had no effect. The participant table of a dynamic analysis without difference scores is
  no longer offered under a name with `diff`.
- The Preferences screen refuses a number of chains that is not whole, DoD Contrast no longer leaves
  a second setup window open, and messages name the choices as the Preferences screen does.
- The settings file records the residual correlation that was fitted, and in
  `sampler_overrides_applied` whether the engine used adapt delta and max tree depth. A write that
  fails leaves an earlier file as it was. A copy of PsyRAT inside another Git repository no longer
  records the revision of that repository.
- **Averages from EP Toolkit are no longer imported as single trials.** The data type that the file
  states now decides. Before, a file with averages for several conditions or participants was read as
  trials, one for each average. The sign is a trial count equal to the number of conditions times the
  number of participants; import such files again into a new project. A file that states no data type
  and holds more than one waveform is still read as single trials, with a warning.
- The import says how many epochs of an EEGLAB file are marked for rejection, and that they are
  scored.
- An EEGLAB file without epoch information is refused unless it has exactly one event for each epoch,
  which is then matched by position, with a warning. (A file without any event keeps empty labels.) An ERPLAB file with one bin can be imported.
- Import + Score ERP asks before New Project, Open Project or Back to Home discards unsaved changes,
  refuses an invalid neighborhood or area fraction where it used the default without a word, and
  saves a project so that an interrupted save leaves the earlier file as it was.
- The built-in updater refuses a destination that exists, and it no longer mixes the new version with a
  `PsyRAT` folder in the current folder. A test version such as 0.1.2-beta counts as older than the
  final version of the same number. **From 0.1.1-beta, install the new version by hand**: the updater of
  the installed version does the installing, and that one still has these faults.
- Clearer messages: a CmdStan installation that is blocked by a leftover folder names it; a failed cleanup names the temporary folder, a failed run-config write says that
  an older file of that name does not belong to the result, and a dynamic run that failed its check
  is no longer reported as passed when trace plots are on.
- **Tutorial 2 now teaches the test-retest workflow.** [Chapter 11](manual/11_tutorial-test-retest.md)
  separates the controls and diagnostic checks from an earlier fit with
  divergent transitions. Its fitted values and trial counts are historical.
  This example establishes neither a minimum trial count nor agreement between
  current GUI and script results. The analysis, its support status and all
  diagnostic messages are unchanged. Your own fits with two occasions can have
  divergent transitions too. PsyRAT reports them, and such a fit should not be
  interpreted. The release check refits the Quick Start, the other three
  tutorials and the fit behind the subject-level figure of Section 15.1. It no
  longer compares the values printed in this tutorial.

- **The integration tests find CmdStan in the same way as a fit.** They use the CmdStan 2.40.0 that
  PsyRAT itself selects, together with the bundled MatlabStan and MatlabProcessManager, and they
  are skipped when none is ready. Only the test setup changes. (G119.)
- **Clipped and overlapping controls and figure elements now read whole** in the processing,
  results and output windows and in figures. Display only:
  - On Specify Inputs, the Estimation engine, Split type and Residual correlation popups are wide
    enough for their whole labels.
  - In the test-retest results, the occasion popup shows its whole options, including the `n'_o`
    notation. The Equivalence + Stability choice reads whole there and in Criterion Score
    Outputs.
  - In the single-session and test-retest View Results Setup windows, a row of six buttons gives
    Generate Figures/Tables enough width; a row of five is unchanged.
  - Both View Preferences lists show Mean and Median. The test-retest central-tendency label
    wraps to two lines instead of running under its list.
  - The DoD Reliability Setup window sets its eight buttons in two rows of four.
  - The Trial Browser's time-axis labels and "Time (ms)" clear the information lines below the
    plot.
  - In the dynamic View Results window, the closed Estimand selector shows its whole options
    without covering the Estimand label.
  - In two-facet dynamic View Results, the Reliability coefficient selector has room for all
    three unchanged choices, including `Equivalence + stability (both random)`, without
    covering its label.
  - The dynamic variance-components window shows whole fixed Component labels, including the
    "(reported; does not enter the conversion)" qualifier, and whole component symbols. Its
    scrollbar stays off the CI upper digits, and its modular-CUT or nonconcurrent-DoD note shows
    in full.
  - Stacked subject-level reliability panels keep each x-label clear of the next panel's title.
    On Restricted-design figures, the disclosure note sits above the panels instead of over the
    top title.

  Option text, choices, callbacks, values, rounding, column order and exported tables are
  unchanged. The variance-components window's added blank column is display-only and is not
  exported, and this correction does not touch the Restricted disclosure text or its record on
  saved figures.
  This display-only correction does not change stored results: open them to see the corrected
  windows, and generate figures again for the new layout. No refit or re-summary is needed for
  these display changes. (G125.)
- **The PDF manual is easier to read and to copy from.**
  - Runnable code blocks fit the page without continuation arrows.
  - Identifiers split across lines less often, and decimal numbers never do.
  - Quotation marks print as opening and closing quotes.
  - Headings and lead-in sentences, including introductions to quoted notices, stay with what
    they introduce.
  - The Dynamic Reliability and Data-Splits screenshots stay in their sections, before the next
    section heading.
  - Long tables of wrapped rows have more space between rows, and narrow screenshots print
    larger.
  - Screenshots of the windows corrected above were recaptured.
  - Chapter 14 prints the Formula Guide's usage template for one formula.
  - The front matter and the startup-banner captions say that some screenshots come from an
    earlier release and may show its version number. The version your installation runs is the
    one in your startup banner.

  The layout changes preserve the manual's formulas and reported values. (G126.)
- **New command-line documentation: manual Appendix D and a function reference.**
  - Appendix D (`documentation/manual/appendix-d_command-line.md`) is a command-line cookbook
    that complements Chapter 14 without repeating it: one script per design, a field map of the
    returned structures, a batch pattern, the formula functions and figures.
  - The PsyRAT Function Reference (`documentation/reference/`) documents 31 functions that the
    README or the manual directs users to: the call, the positional inputs, the options and the
    outputs of each. It ships as Markdown and as one generated PDF,
    `documentation/reference/psyrat_reference.pdf`. A unit test ties each entry's call, inputs
    and options to the code.
  - Chapter 14, the manual index, `documentation/scripted_use.md` and the README point to both.

  These additions are documentation only. No toolbox function changed, so stored results and
  estimates are unaffected. The PDF manual gains Appendix D when it is rebuilt at release.
- **Help text corrected in eight functions.** These edits changed comment lines only.
  - `help psyrat_relfigures` names the test-retest threshold option `relvalue`, the name the
    function reads. It previously said `relcutoff`, which the function now also accepts as an
    alias (G133, below).
  - `help psyrat_relsummary` says the summary is stored in the `relsummary` field. It
    previously said `rel`.
  - `help psyrat_checkconv` shows the one output the function returns.
  - `help psyrat_preflight_validate` describes the `warnings` field, which the function fills.
  - `psyrat_draw_column` has a full header: usage, inputs, output and an example.
  - `help psyrat_defaults`, `help psyrat_defineversion` and `help psyrat_printversions` print
    the whole description. A blank line previously cut each off after its first lines.
- `psyrat_run` prints one `PsyRAT design:` line per run naming the column in each role and the
  input columns not used.
- A run in batch mode (a headless `psyrat_run`, or a multi-measurement GUI run) that fails the
  convergence check now lists up to 10 failing entries, with R-hat and effective sample size where
  a value exists, in the `psyrat:modelDidNotConverge` error. For gamma designs that also check the
  coordinates the sampler works in, the parameters that PsyRAT reports come first. The identifier,
  the save-nothing behavior and the automatic reruns are unchanged.
- Seeds with more than six digits are kept and shown in full. In earlier versions the export header
  rounded them (20261222 read `2.02612e+07`). So did the seed box in Preferences: opening
  Preferences again and pressing Save turned 20261222 into 20261200, and the next fit used that
  seed. Results saved by earlier versions hold the seed that the fit used, and so does the
  `*_runconfig.json` file where one was written.
- Export headers name both the version that fit the model and the version that computed the
  summary, on the existing version line.
- The estimand note for the concurrent gamma location-scale difference designs now states what
  each term averages over (residual variance: the person residual-SD distribution; copula part of
  the residual covariance: the person location, person scale, and other location effects; see
  G150 under Major changes).
- Manual section 17.3 states that the `.psyrat` file contains the input data and local paths and is
  withheld with the dataset when participant-level data cannot be shared.
- Documentation corrections: which builders have fixed population priors; the `gammascale` default
  and migration lists; help text for `psyrat_relsummary`, `psyrat_computevarcomp`,
  `psyrat_ssrel_diff`, `psyrat_computevarcompwarp`, `psyrat_checkconv`, `psyrat_preflight_validate`
  and `psyrat_relfigures`.
- `psyrat_diffrel` accepts `est` in any case (G134). `'DEP'` or `'Gen'` previously passed the
  input check and then stopped with an undefined-variable error.
- `psyrat_relfigures` runs a test-retest call made with individual options (G133). It reads
  `noccmode` and `nocc`, and accepts `relcutoff` as an alias of `relvalue`. Such a call
  previously stopped with an undefined-variable error.
- The `psyrat:modelDidNotConverge` error advises more warmup and sampling iterations only when
  some failing entry is a parameter with a finite R-hat or effective sample size in a
  convergence table (G151). For the `fitlme` engine, and for a list made only of entries
  without a value or of placeholder rows such as `convergence_unavailable`, it says that more
  iterations will not change the result. The rule is narrow: some marker rows that keep a
  parameter or field name still bring the iterations advice.
- Closing the trace-plot prompt with the window's close button now means "Do Not Rerun". The
  close previously raised an error after estimation had finished and before the result was
  saved (G149). The failure was reproduced in a test that closes the prompt from a timer with a
  stand-in for the estimation engine, not by a mouse click on a real fit.
- A Gaussian test-retest run with fewer than five occasions prints a note that the
  posterior of the occasion SD (`sig_occ`) can depend strongly on its prior (G154). The note covers the static, subject-level and
  nonparallel-splits test-retest models; it is not printed for the difference-score or dynamic
  test-retest models, for the gamma family, or when the `fitlme` engine is forced. The priors
  note carries the same caveat.
- **PsyRAT does not accept pull requests, and new issue forms ask for what a report needs.**
  `SUPPORT.md` replaces `CONTRIBUTING.md`. It keeps the bug-report and question guidance, lists
  what to leave out of a public issue (participant-level data, participant IDs, `.psyrat` result
  files, exported tables that list participants, and the local paths in the `*_runconfig.json`
  sidecar and the `_error.txt` report), and states that PsyRAT does not accept pull requests or
  other code contributions. Pull requests are turned off on the public repository. The README's
  help section points to `SUPPORT.md`. Three issue forms in `.github/ISSUE_TEMPLATE/` cover bug
  reports, usage questions (including documentation errors), and feature requests. The
  bug-report form asks for the version string, how PsyRAT was installed and run, the MATLAB
  release, the operating system, the dependency versions, the steps to reproduce, the design,
  and the run configuration or error report. These files were published on the public
  repository before this release, in one documentation commit. The changes are documentation
  only. No toolbox function changed, so stored results and estimates are unaffected.
- `psyrat_printversions` reports MatlabProcessManager as `not found` when it is not on the MATLAB
  path, and as `unknown` when no version can be read from `processManager.m`. Either case
  previously stopped the function with an error before it printed any version. Its help text no
  longer says that MatlabStan is not reported.
- The README and `documentation/dependencies_support_matrix.md` now say that without the
  Statistics and Machine Learning Toolbox, preflight refuses the gamma concurrent
  difference-score designs (analyses 7, 8, 10, and 17 to 21) before CmdStan compiles anything. Both still
  described the behavior before 0.1.0-beta, when such a run failed after sampling. Documentation
  only.
- **Dates and times of day now work as labels on the setup screen.** When a group, event or
  occasion column held dates or times of day, Analyze stopped with a message that the specified
  labels do not exist in the data, and Select Groups, Select Events and Select Occasions failed
  to open. `psyrat_run` accepted the same files. The setup screen now lists and
  sends these labels as text, such as `2026-01-05`. No earlier result is affected, because the
  affected runs stopped before anything was fitted. Times of day are recognized in text files.
  Excel stores them as plain numbers, and PsyRAT reads them that way.
- **Two dates with times in the same second stay two labels.** PsyRAT wrote such labels to the
  whole second. Two sessions, events or groups that differed only in fractions of a second were
  therefore merged without a message, in 0.1.0-beta and 0.1.1-beta. In such a column, every label
  now gets milliseconds. In data with a time zone, PsyRAT also merged the two passes of the hour
  that repeats when daylight saving time ends. The labels of such a column now get the offset from
  UTC. If your data have such labels, set the analysis up again and refit it. An old run-config
  sidecar that names a merged label stops with a message at replay. One that selected no labels
  is replayed with the separate labels. Times are rounded to the millisecond first, because times
  computed in a spreadsheet can differ by about a microsecond. Labels in other columns keep their
  spelling, except that a time less than half a millisecond before a full second now gets that
  second.
- **Numeric group, event and occasion codes no longer stop the setup screen.** With codes such as
  11 and 22, opening Select Groups, Select Events or Select Occasions, pressing Back and opening it
  again stopped with an error. So did opening one of them after Analyze had refused a file, for
  example because a code was blank. Analyze itself stopped for a difference of differences unless
  the events had first been saved in Select Events. Both 0.1.0-beta and 0.1.1-beta have this
  error. The setup screen now stores the chosen codes in one form, and a blank code can be left
  out in the dialog. No earlier result is affected, because the affected runs stopped before
  anything was fitted. The tooltips of the Select buttons also no longer count each blank date as
  a separate label.
- The Formula Guide gives the scale of the gamma analysis 21 correlation spread. Its entry for the
  residual correlation showed only the Gaussian symbol, SD(rho_e,s), for the participant-specific
  designs. Gamma analysis 21 reports the location and spread of the participants' correlations on
  the Fisher z scale, as its component table and the manual already said. The entry and its Show
  Usage text now say so too. Text only, so no result changes.
- `psyrat_report` works again for a difference of differences without a grouping column. In
  0.1.0-beta and 0.1.1-beta it stopped with `varargin:groupidx`. The results window was not
  affected.
- For nonparallel splits (analysis 23), G is called a lower bound, and the relative SEM an upper
  bound, only when all participants have the same number of splits or a common number was
  entered. Otherwise the table says "conventional", because G can then lie on either side of its
  target. The numbers are unchanged.
- Saved participant tables of Gaussian dynamic subject-level designs (analyses 13, 16, 19 to 22, 26
  and 27) say that each row uses the participant's own residual SD, moderator values and trial
  count, and in analyses 21 and 22 the participant's own residual correlation. They previously
  carried only the description of the group curve ("typical person"). For analysis 27 the file also
  names the reliability coefficient that was selected. The numbers are unchanged.
- For the native engine, the line that names the cutoff measure now says "Bootstrap Interval"
  where it said "Credible Interval". The reports record the cutoff and that measure, and the saved
  participant lists record the engine and the settings of the fit.
- **The manual and the function reference were checked against the program.** They now describe the
  fit check of gamma analyses 15 and 16, what is withheld for the Gaussian difference of
  differences, the messages at startup, what a script does when only another version of CmdStan is
  installed, and the command-line route to criterion scores. Three window pictures were taken again,
  and a picture of output that is now withheld was removed. No result changes.
- **Recovery tests look at convergence and at the right design.** A recovery test whose fit did not
  converge is now skipped and listed by name; 45 test classes did not look. The tests of analysis 9
  and of analysis 11 with groups simulated new trial effects for each participant, although the models
  have one set for all; both are corrected, and the earlier runs of the test of analysis 9 no longer
  count as a recovery. In ten classes of subject-level
  difference scores, new checks match each participant's coefficient by id with that participant's
  true value, and the CmdStan test of analysis 10 checks the covariances between the events. Their results
  are in the [change log](../CHANGELOG.md). No result changes.
- **Release and test tools of the development repository.** The check of the tutorial fits runs the five release fits by default and fails
  on a value without an expected entry; the stored hashes of the test fixtures are compared; the
  native `fitlme` tests compare every estimate with a direct fit; a preview of the manual no longer
  replaces the released PDF. No result changes.
- **Small corrections in the manual and the technical documents**, among them: the effective sample
  sizes in two parts come with CmdStan 2.36, not 2.33; when data that the check refuses show their
  reason; and where the values of excluded participants are kept.
- **The documentation names more gaps in the recovery tests.** The availability matrix counted the
  recovery test of gamma analysis 29 as coverage, and
  [Section 5.4](manual/05_choosing-an-analysis.md) and the maturity table of
  0.1.0-beta in the change log did not list it as a gap. That test uses one simulated data set. It had passed on
  one computer and missed on another, and it now runs only when asked. The three texts say so and
  give the result of its one run for this version. They also add the other gaps that they had left
  out: analyses 2 to 4 in both families, Gaussian 5 and 8, and parts of analysis 7. The table has
  rows for gamma analyses 15 to 18 and 21, which it still called not implemented. Text only, so no
  result changes.
- **The tutorial values and pictures come from fits with CmdStan 2.40.0.** 34 of the 128 checked values
  of the Quick Start and Tutorials 1, 3, and 4 changed. Two of them are the covariances of Tutorial 3,
  which are now printed as covariances, in squared units, instead of square roots.
