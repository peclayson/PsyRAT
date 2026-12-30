# 18. Troubleshooting and FAQ

Most problems announce themselves in a dialog box or in the MATLAB console, and
most of those messages carry a "How to fix:" line. Section 18.1 lists the
messages by the point in the workflow where they appear. Section 18.2 covers the
situations that produce no message at all, which are the ones that waste the
most time. Section 18.3 deals with convergence, and 18.4 answers the questions
that come up most often.

If a run finished but its results look wrong, and you want to reproduce the
problem for someone else, keep the `*_runconfig.json` sidecar written next to
the output file. It records the seed and every estimation setting. A run that
failed before its results were saved writes no sidecar; keep its `_error.txt`
report instead (Section 7.6).

## 18.1 Error-message lookup

Find the message by when it appeared. Each entry quotes the message, or the
fragment of it that identifies the case, then says what the toolbox found and
what to change. Where a message contains a name in quotes, the toolbox
substitutes your column, participant, or file name there.

In viewer output, figures, and exported tables, messages that mention trials
say "splits" instead when the run analyzes data splits; the loading and
validation messages below keep the word "trials" regardless.

### While the data file is loaded and prepared

The first three rows appear at file selection. The rest fire when the table is
prepared, which happens after you click Analyze and name the output file; a
failure there writes an error report named after the output with an
`_error.txt` suffix and, in a batch, moves to the next measurement.

| Message | What it means | What to do |
|---|---|---|
| WARNING: File type not supported | The file extension is not one PsyRAT accepts. The accepted extensions are `.txt`, `.dat`, `.csv`, `.xls`, `.xlsx`, `.xlsb`, `.xlsm`, `.xltm`, `.xltx`, and `.ods`, in small or capital letters. | Re-export the file with one of those extensions. |
| WARNING: File type not successfully loaded | The file has a supported extension, but no delimiter the toolbox tried (comma, space, tab, semicolon, vertical bar) split it into more than one column. | Re-export as comma-separated or tab-separated text, or as a spreadsheet. |
| No data file was selected. | The file picker was cancelled. | Click Process New Data again and choose an input file. |
| Error: Column headers not properly specified / Please specify the headers for | One or more of the roles you assigned points at a header the file does not contain. The message names the roles that failed (Subject ID, Measurement, Group, Event, Occasion, Dimension 1, Dimension 2, Split Weight (n_i)). Split Weight (n_i) is the Items per split (n_i) picker. | Correct the header spelling in the file, or reassign that role on the Specify Inputs screen. |
| Error: The data in the measurement column is not numeric | The column assigned to Measurement holds text. This usually means a measurement column was assigned to the wrong header, or the exported file carries a units string or a placeholder such as `NA` in that column. | Assign a numeric column (ERP amplitudes or latencies) and reload. |
| Error: The Dimension 1 header matches more than one column | Two columns in the file share the header you selected for Dimension 1, or differ from it only in letter case. The same message exists for Dimension 2, for Split Weight (n_i), and for the participant ID, measurement, group, event and occasion. | Give every column in the input file a unique header. |
| Error: The data in the Dimension 1 column is not numeric | A dimension predictor is a continuous between-person covariate and must be numeric. The same check runs on Dimension 2. | Convert the covariate to numeric, or select a different column. |
| Error: The Split Weight (n_i) column must contain positive whole numbers | The items-per-split column holds a zero, a negative value, a fraction, or a non-finite value. | Supply the number of items averaged into each split mean as a positive integer. |
| Error: Specified groups to process do not exist in data | The group selection carried over from an earlier file, the group column changed, or a script wrote the label in other letter case (`Error` for `error`). The message names the label. The same message exists for events and for occasions. | Reopen Select Groups (or Select Events, or Select Occasions) and choose from the labels the current file contains. |
| Error: Participants differ in the number of distinct events | The count of distinct event labels is not the same for every participant. All groups are compared together, and an id that occurs in two groups counts as two participants. The table of ids and counts printed above the error names the participants to check. This compares counts; it does not check that every participant has every event. | Drop the affected participants, or restrict the run to events every participant has. |
| Error: Participants differ in the number of distinct occasion cells | The same check applied to occasions, or to event-by-occasion cells when both facets are present. | Drop the affected participants, or restrict the run to the occasions every participant completed. |
| The '...' column contains missing values | A numeric, string, categorical, or datetime label column (id, group, event, or time) has a `NaN`, `<missing>`, or `<undefined>` entry; a blank cell in a text label column is reported instead by "Input data include missing cells" below. Filling one in is not safe: every missing entry would collapse into a single level and pool observations from different participants, groups, events, or occasions. | Supply a label for every row, or drop the affected rows before loading. |
| has numeric values that convert to the SAME text label | Two distinct numeric label values render as the same text, which would merge two levels into one. MATLAB renders numbers with about five significant digits, so values that differ only past that point become indistinguishable. | Supply the label column as text, rounding or naming the levels the way you want them reported. |

### After clicking Analyze

Most of the checks below run when you click Analyze, before the save dialog
appears (the Restricted design notice comes just before the save dialog, and
the whitespace check and the difference-of-differences (DoD) single-measurement
notice just after it), and a failure returns you to the Specify Inputs screen.
The rows drawn from the Select buttons, the DoD Contrast... button and its
Configure DoD Contrast screen, and the Preferences screen fire there instead.

| Message (dialog title) | What it means | What to do |
|---|---|---|
| No measurement columns were selected. (Measurement Not Defined) | Nothing is selected for Measurement. | Select one or more numeric data columns for Measurement. |
| No groups were selected. (No Groups Selected) | Save was clicked on Specify Which Groups to Process with every group deselected. | Choose one or more groups and click Save, or click Back to leave the selection as it was. |
| No events were selected. (No Events Selected) | The same on Specify Which Events to Process. | Choose one or more events and click Save, or click Back to leave the selection as it was. |
| No occasions were selected. (No Occasions Selected) | The same on Specify Which Occasions to Process. | Choose one or more occasions and click Save, or click Back to leave the selection as it was. |
| The same source column was assigned to multiple PsyRAT inputs: (Unique variable names not provided) | One column is doing two jobs, for example serving as both Event and Occasion. The dialog names the columns involved. | Assign a different column to each of Participant ID, Group ID, Event Type, Occasion ID, Dimension 1, Dimension 2, and Items per split (n_i). |
| Measurement columns must be unique from ID, Group, Event, Occasion, Dimension, and Items-per-split columns. (Measurement column conflict) | A column selected as Measurement is also assigned to a facet or dimension role. | Remove the overlapping column from the Measurement selection. |
| The following selected measurement columns are not numeric: (Measurement data not numeric) | At least one selected measurement column holds text. The dialog names each one. | Select only numeric columns for Measurement. |
| No group column is selected. (Group Column Not Defined) | Select Groups was clicked while Group ID is set to `(none)`. The event twin reads "No event column is selected." (Event Column Not Defined) and the occasion twin "No occasion/time column is selected." (Occasion Column Not Defined). | Assign the column first, then open the selection screen. |
| Dimension 2 was selected without Dimension 1. (Dynamic reliability) | The dynamic-reliability model requires Dimension 1; Dimension 2 is optional and cannot stand alone. | Select a Dimension 1 column, or set both dimension pickers to `(none)`. |
| Dynamic reliability supports difference-of-differences (DoD) scores only as the person-specific nonconcurrent design: "Estimate subject-specific error variances" must be Yes. (Dynamic reliability) | A four-event difference-of-differences run was requested with dimension predictors but without subject-level error variances. | Set Estimate subject-specific error variances to Yes, switch to a two-event difference score, or clear the Dimension columns. |
| Reliability with data splits cannot be combined with dynamic reliability. (Reliability with splits) | An items-per-split column and a Dimension 1 column were both selected. | Clear the Dimension columns, or set Items per split (n_i) to `(none)`. |
| Reliability with data splits does not support difference scores. (Reliability with splits) | Difference-score estimation is on for a splits run. | In Preferences, set Estimate internal consistency of difference scores to No, or set Items per split (n_i) to `(none)`. |
| Reliability with data splits does not support subject-level error variances. (Reliability with splits) | Subject-level error variances are on for a splits run. | Set Estimate subject-specific error variances to No, or set Items per split (n_i) to `(none)`. |
| Single-subject error variance estimation is not supported for DIFFERENCE scores when an occasion/time facet is present (Single-subject error variance not supported for retest) | Subject-level error variances were requested for a difference score in a test-retest design, without dimension predictors. | Set Estimate subject-specific error variances to No, remove the Occasion ID column, or set Estimate internal consistency of difference scores to No. Four-event differences with occasions work with a Dimension column. Non-difference subject-level test-retest runs are supported and are not blocked here. |
| This difference-score configuration is not supported when an occasion/time facet is present (test-retest workflow). (Difference score reliability is not supported for retest) | A difference-of-differences contrast was requested alongside an Occasion column in a non-dynamic run. Two-event difference scores with an Occasion column are supported. | Set Estimate internal consistency of difference scores to Yes: 2-event difference or No, or remove the Occasion ID column and run the single-session DoD mode. Four-event differences with occasions need a Dimension column and subject-specific error variances. |
| Difference-score reliability requires an event/condition column. (Event column not specified) | Difference scores need two conditions to subtract, and no Event column is assigned. The DoD Contrast... button raises the same title with the body "DoD contrast setup requires an event column." | Assign the column that stores event labels. |
| DoD contrast setup requires exactly 4 selected events; current selection has N. (Need exactly 4 selected events) | The DoD Contrast... button was clicked with fewer or more than four events selected. | Click Select Events and choose exactly four, then configure the contrast. |
| Difference-score reliability requires exactly two event types. (Only 1 event / Only 2 events for difference score) | Fewer or more than two event types are selected. | Click Select Events and choose exactly two. |
| Difference-of-differences reliability requires exactly four event types. (Need 4 events for difference-of-differences / Need exactly 4 events for difference-of-differences) | Fewer or more than four event types are selected for a four-event contrast; the first title covers too few, the second too many. | Click Select Events and choose exactly four. |
| Residual covariance is not available for difference-of-differences. (Residual covariance not supported for DoD) | The four-event contrast is estimated with the within-person residual covariance defined to be zero, in every likelihood family. | In Preferences, set Estimate residual covariance for co-occurring events to No. Co-occurring events are supported for the two-event difference score, so you can instead set Estimate internal consistency of difference scores to Yes: 2-event difference and Gamma scale parameterization to Automatic (recommended), then click Select Events on Specify Inputs and choose exactly two events. A Gamma run with Dimension 1 selected, subject-specific error variances, and Residual correlation set to Per-subject needs one more change. With Occasion ID set to (none), choose Location-scale (absolute residual SD) for the gamma scale (Section 15.5 lists the rest of its scope). With an occasion column, set Residual correlation on Specify Inputs to Population (shared). |
| Difference-of-differences reliability requires an explicit contrast mapping. (Configure DoD contrast before Analyze) | The four selected events have not been assigned to the ERP_1 through ERP_4 slots, or the event column changed after they were. | Click DoD Contrast... and assign each slot before clicking Analyze. |
| ERP_1 to ERP_4 must map to four unique events. (DoD mapping requires unique events) | Two slots point at the same event label. | Set each ERP slot to a different event. |
| The event selection or event column changed, so the configured difference-of-differences contrast was cleared. (DoD contrast cleared) | This is a warning, not a failure. Changing the events invalidates a saved slot mapping. | Click DoD Contrast... and reconfigure the contrast before running. |
| Number of chains is invalid. (Invalid Number of Chains) | The Number of Chains field on the Preferences screen holds a value below 3, a number that is not whole, or text that does not parse as a real number; this and the five rows below fire when you click Save on that screen. | Set it to an integer of 3 or higher. The default is 4. |
| Warmup iterations are invalid. (Invalid Warmup Iterations) | Warmup iterations must be a whole number of 0 or higher. | Correct the field. |
| Sampling iterations are invalid. (Invalid Sampling Iterations) | Sampling iterations must be a whole number greater than 0. | Correct the field. |
| Random seed is invalid. (Invalid Random Seed) | The seed must be a whole number of 0 or higher. | Correct the field. The default is 12345. |
| Adapt delta is invalid. (Invalid Adapt Delta) | Adapt delta was supplied but is not strictly between 0 and 1. | Leave the field blank to use the model's default (a per-model tuned value, or CmdStan's 0.80 for the designs listed in Section 7.4), or enter something like 0.99. Gamma analysis 21 fixes its target acceptance and refuses an entry, so leave the field blank for it. |
| Max tree depth is invalid. (Invalid Max Tree Depth) | Max tree depth was supplied but is not a positive whole number. | Leave the field blank to use the model's default (CmdStan's 10 on most designs; 12 on the gamma concurrent difference designs without a Dimension 1 column, analyses 7, 8 and 10, and on gamma analyses 15, 16 and 18), or enter a positive integer such as 12. Gamma analysis 21 fixes 10 and refuses an entry, so leave the field blank for it. |
| Test-retest workflows usually require at least 10,000 iterations. (Recommended Iteration Increase) | This is advice, not a rejection. It appears when the Preferences screen opens with an Occasion column assigned and the total iteration count below 10,000. | Raise warmup and sampling in Preferences, or proceed and watch the convergence report. |
| Output file location was not selected. (File Error) | The save dialog was cancelled. | Choose a filename and folder. |
| The selected filename/path contains whitespace. (Whitespace detected) | CmdStan does not accept spaces in filenames or paths. | Choose a filename and folder with no spaces. The dialog reopens so you can pick again. |
| Difference-of-differences mode currently processes one measurement at a time. (DoD mode: single measurement only) | This is a warning that must be acknowledged before the run begins. More than one measurement column was selected, and only the first will be analyzed. The dialog names it. | Click OK to continue with the first column; the run starts once the dialog is dismissed. To analyze a different column, select a single measurement before you click Analyze. |
| The selected settings fit analysis 14 (dynamic test-retest reliability) under the gamma family. This design is RESTRICTED: with few occasions, the variance components and the pooled residual are not recovered at level ... (Restricted design: gamma two-facet) | A notice, not a rejection. Under the gamma family, an occasion column plus a Dimension 1 column (analysis 14), subject-specific error variances (analysis 25), or both (analysis 27) select one of the three Restricted two-facet designs of Section 5.4. The notice opens after the checks pass and before the save dialog, names the analysis, and the run waits until it is dismissed. | Read Section 5.4. Click OK to continue, or click OK and then Cancel at the save dialog to change the settings. The same disclosure appears in the viewer, on saved figures, and in every export header. |

### During estimation

Most of these checks run after the data file is loaded and before CmdStan
starts; the last rows of the table (from the divergence warning on) report on
the fit after sampling ends. A failure here stops that measurement and writes
an `_error.txt` report next to the output; in a multi-measurement run the next
measurement then starts. Non-fatal warnings print in the console as
"Preflight warning (identifier): message" and, in the GUI, also appear in the
modal Preflight warnings dialog before the fit, without the prefix.

| Message | What it means | What to do |
|---|---|---|
| The dataset is a table with column headers but no data rows. | The file has headers and nothing else. A headers-only export loads without complaint, so the emptiness surfaces here. (`psyrat_run` stops before this check and says "The data table has no rows.") | Check that the file was exported with its single-trial rows, then reload. |
| Dataset is missing required column header(s): | The prepared table lacks `id` or `meas`. | Confirm the Participant ID and Measurement assignments on the Specify Inputs screen. |
| Measurement column '...' is not numeric. | The prepared measurement column is not numeric. | Assign a numeric column. |
| Input data include missing cells, which CmdStan cannot process. | At least one cell anywhere in the prepared table is missing; the message names each column with missing cells, how many, the first such row of the prepared table (after your Group, Event, and Occasion selections are applied, so not the file's line number), and that row's id. A value that cannot be read as a number (`NA`, text, an empty cell) is imported as missing. When several preflight errors apply, all of them are listed, one after another, on the Command Window's Reason: line and in the `_error.txt` report; `psyrat_run` stops at the first. | Remove or impute the affected rows so every row has id, measurement, and facet values. |
| Column '...' is a logical (true/false) array, which cannot be used as a label column. | A label column (id, group, event, or time) was supplied as a MATLAB logical array. Left alone, its downstream behavior depends on the analysis, so the type is rejected outright. | Convert the column to numeric codes, a categorical, or text labels, then rerun. |
| Measurement column '...' contains non-positive values, which the Gamma / scaled-chi-square family does not support. | The Gamma family has strictly positive support. The default Gaussian family accepts negative scores, and ERP amplitudes routinely are negative. | Use the Gamma family only with strictly positive scores such as single-trial time-frequency power, or switch back to Gaussian. |
| Output filename contains whitespace / Output save path contains whitespace / Output save path does not exist | The save location fails the CmdStan filename rules, or the folder was removed between selection and the run. | Choose a space-free filename and an existing folder. |
| Estimation for the requested output '...' in '...' was refused before the fit: ... | A file named after the output cannot be created in the save folder. Usually the output, `_runconfig.json`, or `_error.txt` name is too long for that disk; a folder that already has the output's or sidecar's name is refused as well. Nothing was estimated for that output, and in a batch the other measurements still run. | Choose a shorter output name or shorten the measurement column header the name is built from, or move or rename the folder, then run that measurement again. See [Chapter 7](07_processing.md), Section 7.6. |
| Measurement column '...' contains N non-finite (Inf or -Inf) value(s) | A score is infinite. The missing-cell check does not flag `Inf`, so it is checked separately. | Remove or correct the non-finite scores; every score must be a finite number. |
| Column '...' has N label(s) containing a comma, a double quote, or a line break (for example '...'). | A label carries a character the CSV exports cannot hold as one field, so exported numbers would be misaligned. | Rename those labels without commas, quotes, or line breaks. |
| The occasion column 'time' has only one level | An Occasion ID column routes the run to the test-retest design, which one occasion cannot identify. | Set Occasion ID to `(none)`, or supply at least two occasions. |
| With an occasion column present PsyRAT fits the two-facet test-retest design, in which every group and every event needs at least two occasions | The groups and events that the message names were measured at one occasion only, so their occasion variance cannot be separated from the other components. | Leave out that group or that event, add its data from a second occasion, or analyze one occasion with Occasion ID on `(none)`. |
| A test-retest analysis needs, in every group and for every event, at least one participant with two occasions | Every participant of the groups and events that the message names was measured at one occasion only, or has another ID at each occasion. Change between occasions cannot be told from differences between participants. | Check that each participant has the same ID at every occasion. If so, leave out that group or that event, or analyze the data with Occasion ID on `(none)`. |
| Every group needs data for every event that is analyzed. No rows: ... | A group has no trial of one of the selected events. The groups are fitted one by one, so that fit would have no data for the event. | Leave out the group or the event, or analyze the groups in separate runs. |
| Reliability with data splits requires an items-per-split (n_i) column, but none was found. | A splits analysis was requested without the weight column. Both the parallel and the nonparallel model need it. | Select the weight column in Items per split (n_i) on the Specify Inputs screen. |
| Nonparallel splits were requested, but every split has the same items-per-split (n_i) count. | The nonparallel model identifies the per-item residual and the person-by-split interaction only through differences in the 1/n_i precision weights. Equal counts leave them confounded. | Supply splits with unequal n_i, or declare the splits parallel. |
| Items-per-split (n_i) variation is low (coefficient of variation ...) | A warning. The run proceeds. Below a coefficient of variation of 0.25 the per-item residual and the person-by-split interaction may be weakly identified. | Interpret the nonparallel estimates with caution, or build splits with more variable n_i. |
| Parallel splits were declared, but the items-per-split (n_i) counts are unequal across splits. | A warning. Your declaration is honored. Parallel splits assume equal n_i. | Consider declaring the splits nonparallel so the unequal weights are modeled. |
| Participants contribute different numbers of splits (from X to Y, median Z). / Observed person/occasion cells contain X to Y splits; participants have X to Y available occasions within a stratum. | A warning (preflight:splitsUnequalCounts), nonparallel splits only. For analysis 23 the coefficients use each participant's own split counts, and the reported n splits is the harmonic mean of the counts. For analysis 24 the score weights each participant's available occasions, and the reported counts are reference counts. | Check that no participant lost splits or occasions unintentionally. If the pattern is intended, report the range of counts with the coefficients. |
| Person-specific dynamic difference-of-differences requires every participant to have trials in all four events | Each participant's own per-cell counts are the divisors for this design, so a participant with an empty cell has an undefined coefficient. The message names up to five participants. | Exclude those participants, or choose events every participant completed. |
| Difference-score reliability found N event type(s) (or "N event types"); exactly 2 are required. | The prepared table, after subsetting, does not carry exactly two event labels. | Restrict the event selection to two. |
| Difference-of-differences reliability found N event type(s); exactly 4 are required. | The prepared table does not carry exactly four event labels. | Restrict the event selection to four. |
| Residual covariance pairs the trials of the two events in the order of the rows, so both events need the same number of trials. | The participant (and occasion) that the message names has more trials of one event than of the other. The data hold no trial number, so PsyRAT cannot tell which trial was lost, and every pair after it would be wrong. | Remove the partner of every lost trial, or turn off residual covariance. |
| No pairable observations were found for residual covariance estimation. | Residual-covariance estimation needs at least one within-participant paired observation for the two events in each modeled group. | Turn off residual covariance, or supply paired trials. |
| Correlated residual estimation for difference scores requires paired observations. Event counts differ for at least one | The stricter check applied once estimation reshapes events into paired rows: the two events must have equal trial counts within each participant, not merely one pairable trial. | Equalize the per-participant trial counts across the two events, or turn off residual covariance. |
| The Gamma / scaled-chi-square one-facet dynamic CONCURRENT difference score with a participant-specific residual correlation (analysis 21) is available for one visit, two events, one participant-level dimension and no groups. ... | The run routes to Gamma analysis 21 with a setting outside its scope: a group column (even one holding a single group chosen with Select Groups), a Dimension 2 column, an entry in Adapt delta or Max tree depth, or within-chain parallelization. The rest of the message names the setting. | Follow the message's How to fix. Section 15.5 lists the design's scope. |
| Gamma design 21 needs at least 1 warmup iteration per chain. / Gamma design 21 needs at least 64 saved iterations per chain (... were requested) | Preferences accept 0 warmup iterations and any positive number of sampling iterations, but Gamma analysis 21 needs at least 1 warmup and 64 sampling iterations per chain. Its second stage keeps 32 of each chain's saved iterations, and 64 if that stage is repeated. | In Preferences, set Warmup iterations to at least 1 and Sampling iterations to at least 64; in a script, pass `'warmup'` and `'sampling'` at those values. |
| Every participant needs at least two trial pairs to have a residual correlation; ... participant(s) contribute fewer than two. | Gamma analysis 21 pairs trials by their order within each participant and event and estimates each participant's residual correlation from those pairs; its method needs at least two pairs per participant. Preflight refuses participants who have trials of both events, but not the same number of each. A low median count per cell draws only a warning, so a participant with one trial of each event reaches this check. | Remove the participants with fewer than two trials of each event from the data. |
| The dimension column '...' was not found in the data table. | A dynamic-reliability run reached the standardization step without its covariate. | Reassign Dimension 1 on the Specify Inputs screen. |
| Participant '...' has a missing or infinite value for dimension '...'. | A dimension predictor is blank or infinite in at least one row of that participant. | Supply the covariate on every row, or drop the participant. |
| Dimension '...' is not constant within participant '...'. | Dimension predictors are between-person covariates and must carry one value per participant, repeated on every row. | Correct the column so each participant has a single value. |
| Dimension '...' has a non-positive between-participant standard deviation | Every participant has the same covariate value, so there is nothing to standardize and no slope to estimate. | Use a covariate that varies across participants. |
| Dimension '...' has no between-participant variation within group '...' (or fewer than two participants), so that group's scale slope is not identified. | A warning. The covariate is standardized across the whole sample, but each group is fitted separately, and in this group every participant has the same value, or there are fewer than two. That group's surface is drawn across a nominal range. | Drop the group from the run, or drop the dimension. |
| PsyRAT could not select a ready CmdStan installation. | Startup could not verify a CmdStan 2.40.0 installation. The next line gives the reason. | Follow [Chapter 3](03_installation.md) to select a verified installation or use `psyrat_installdependents` for guided setup. |
| CmdStan is unavailable (...). Falling back to the native HMC engine | A warning, not a failure. CmdStan 2.40.0 could not be found (another version counts as absent), and a native MATLAB engine implements this design. Native Hamiltonian Monte Carlo (HMC) results are Bayesian but are not bit-identical to CmdStan; native fitlme intervals are frequentist rather than credible intervals. | Install CmdStan for the reference path, or accept the approximation and say which engine you used when reporting. |
| No estimation engine can run this analysis (design '...'). | CmdStan is unavailable and no installed native engine implements this design. | Install CmdStan, or install the Statistics and Machine Learning Toolbox for the designs the native engines cover. |
| The gamma family with residual covariance (a concurrent difference design) reads its results through a Gaussian copula that needs the Statistics and Machine Learning Toolbox | The run was refused before CmdStan compiled anything, because `normcdf` and `gaminv` are missing. | Install the Statistics and Machine Learning Toolbox, set Estimate residual covariance for co-occurring events to No, or use the Gaussian family. |
| N of M parametric-bootstrap refits of the native fitlme ... model failed; at least K successful refits are required | The run was refused: fewer than 90% of the requested bootstrap replicates succeeded, or fewer than 200 when 200 or more were requested. No interval was formed. | Use CmdStan or native HMC, request more replicates (`bootstrap_reps`), or simplify the design. |
| N of M (P%) parametric-bootstrap refits of the native fitlme ... model failed and were dropped | A warning. The interval uses only the refits that succeeded, and the count is recorded in the export header and the sidecar. | Treat the interval as approximate. Many failures can signal a weakly identified model. |
| Preflight warning (preflight:fewParticipants): The dataset has only N participant(s), fewer than the recommended minimum of 20. (With a group column: Group '...' has only N participant(s), fewer than the recommended minimum of 20.) | Non-fatal. Fewer than 20 participants in the dataset, or in one group (one line per small group). Variance-component estimates, especially interaction terms, are unstable and prior-dominated at small N. | Expect wide intervals on every between-person component; report the interval, and treat a cutoff from so few participants with caution, or collect more participants. |
| Preflight warning (preflight:lowMedianTrials): Median trials per cell is X, fewer than the recommended minimum of 10 (cell = ...). | Non-fatal. The median trial count per cell (participant crossed with whichever event, occasion, and group columns are present; the message names the cell) is below 10, so within-person measurement error is poorly estimated. | Judge whether the trial counts are adequate for the scored component, and read the reliability-versus-trials curve and the cutoff before reporting; the design may need more trials than most participants supplied. |
| Preflight warning (preflight:incompleteEventTimeCells): The observed event x occasion grid is incomplete | Non-fatal. Some participant-by-event-by-occasion cells hold no trials ([Chapter 6](06_preparing-data.md), Section 6.5). Estimation is valid with an incomplete design, but quantities for those cells are model-based rather than observed. | Verify each empty cell is an intended exclusion, such as artifact rejection, and not a data-preparation error. |
| Warning: N divergent transition(s) detected. | Sampling produced divergences. This never triggers a rerun on its own and never changes the convergence flag (gamma analyses 15, 16 and 21 have stricter rules; Section 18.3), but it signals possible bias even when R-hat looks acceptable. | See Section 18.3. |
| Estimation diagnostic check failed for measurement '...'. | In a multi-measurement run the Chains did not converge dialog still appears for each measurement that fails the check; this error follows Do Not Rerun (or, in a headless `psyrat_run`, the last automatic rerun). A `fitlme` fit is not repeated, so for it the error comes at once. Nothing is saved for that measurement, and its `_error.txt` report holds this message. The message lists the entries that failed the check, each with its R-hat and effective sample size (at most 10; an entry without a value is named without a number). | Follow the last line of the message. If it advises more iterations, raise warmup and sampling and rerun that measurement. If it says more iterations will not change the entries (no failing entry has a measured R-hat or effective sample size, or the engine was `fitlme`), check the data and the model specification. |
| No reliability output was generated for measurement '...'. | Estimation returned without a reliability structure. | Review the convergence report and the CmdStan logs for that run. |
| All N selected measurements failed to process. (All Measurements Failed) | Every selected measurement failed, including the only one in a single-measurement run (the dialog then reads All 1 selected measurements failed to process.). The Specify Inputs screen reopens behind the dialog. | Read the generated `.txt` error reports; each names the reason for one measurement. They are in the save folder unless the dialog says the folder refused the write (then the console names each report's path) or that a report could not be written (then the console holds the full diagnostic). |
| Temporary directory could not be removed. | Sampling finished, but the run's temporary `psyrat_stan_*` folder in the save folder could not be deleted, usually because a file in it is still open or locked. This message appears before the results are saved, so check the lines that follow it for the save or for an error. | Delete the `psyrat_stan_*` folder whose path the message prints. |
| Run-config sidecar could not be written: | The results file was saved but the `*_runconfig.json` sidecar was not, usually a permissions problem in the save folder. | Rerun into a writable folder if you want the sidecar. The estimates already saved are unaffected. If a sidecar of that name is in the folder, do not use it: it is incomplete or belongs to an earlier run. |

### While viewing results

| Message (dialog title) | What it means | What to do |
|---|---|---|
| No PsyRAT results file was selected. (File Error) | The file picker was cancelled. | Click View Results again and choose a `.psyrat` file. |
| The file name "..." does not end in .xlsx or .csv; nothing was saved. (Unsupported File Type) | A Save Table or Save IDs button on a reliability summary, trial-cutoff, sources-of-variance, all-standard-deviations, or DoD table window was given a name whose extension, in upper or lower case, is neither .xlsx nor .csv, so no writer applied. Canceling those dialogs is silent by design. The View All Standard Deviations window of a one-facet difference-score run is the exception among these: it saves CSV only and adds .csv to any other name. The data-splits and dynamic-reliability setup screens save differently: a name ending in .xlsx gets a checked workbook, as every viewer .xlsx save does, and any other name gets CSV content under the name you typed. | Choose the Excel or CSV file type in the save dialog, or type a name ending in .xlsx or .csv, then save again. |
| ... was not saved. / "..." is a folder, so nothing was saved. (File Not Saved) | A save stopped before it replaced the chosen file, or its replacement did not complete. The second line gives the reason. The second form comes from the three CSV-only exports (Section 9.1) when the name, or the name with .csv added, is an existing folder. On an .xlsx save it is usually text the check refuses (longer than 32,767 characters, a carriage return, or other text it cannot confirm; see [Chapter 9](09_viewing-results.md)), an infinite value, a name that is a folder, or a folder that would not take the temporary file. The last line says what happened to the chosen file and names any temporary file left behind. | Save a long design line or text with a line break as .csv; for other refused text, try .csv and check the exported text before relying on it. Before removing a file the dialog names, check what it and the chosen file hold. If the dialog names a backup (a file whose name starts with psyrat_backup_), keep it until you have confirmed the chosen file still holds its original contents; it may be the only checked copy. Remove a temporary file only when you no longer need it. If the folder was the problem, save to one you can write to. |
| The estimation diagnostic check failed for at least one measurement. (Estimation diagnostics) | The saved fit failed the convergence check and was kept anyway because Do Not Rerun was chosen on a single-measurement run (a batch measurement or a headless run that fails the check saves nothing and stops with an error instead). On a native fitlme result the line reads that the REML validity or bootstrap success-count check failed. The dialog blocks until acknowledged. | Treat the coefficients as provisional and rerun with more warmup and sampling. See Section 18.3. |
| Sampling produced N divergent transition(s). (Estimation diagnostics) | The same divergence count reported in the console, repeated here so a viewer-only user sees it. The dialog blocks until acknowledged. | Rerun with a higher Adapt delta or more warmup iterations before reporting the estimates. See Section 18.3. |
| N parameter(s) were recorded as excluded from the convergence check: ... (Estimation diagnostics) | The check left out parameters the model fixes by construction (correlation-matrix diagonals, disabled terms) and lists them by name so the exclusion is visible. This is a disclosure, not a failure; the dialog blocks once so it is read. A result saved before the model-backed rule is described as carrying recorded exclusions, not certified ones. | Click OK. Nothing to change. |
| Fit N diagnostics: ...; degraded: ... (Estimation diagnostics) | The convergence diagnostics of that fit came from a degraded source: the printed summary at two significant figures because the named CSV summary could not be produced, or a CmdStan before 2.36 that reports a single effective sample size. The verdict stands, at lower precision. The dialog blocks until acknowledged. | Report the diagnostic source. For a new fit, use the verified CmdStan 2.40.0 setup in [Chapter 3](03_installation.md) and check the console for CSV summary errors. |
| Early-workflow Rhat/ESS check: passed / Final-inference readiness: unassessed (...) (Estimation diagnostics) | The dialog every result with a convergence record raises after the setup screen, clean CmdStan runs included. It states the scope of the check and, on a CmdStan result, the source and precision of the diagnostics it read. It does not block unless one of the rows above applies. | Nothing. Close it once you have read it. |
| These results were estimated with the native HMC engine (Native estimation engine) | The fit did not run through CmdStan. The equivalent notice exists for the native fitlme engine. | Record the engine alongside the estimates. Native results are not bit-identical to CmdStan. |
| No subject-level difference-score table was found for ..., so the difference rows cannot be exported and nothing was saved. (Subject Coefficients Not Saved) | Save Subject Coefficients on a subject-level difference-score run (analysis 8) found no stored difference-score summary for a group, or found one that is incomplete or malformed (the message names what is wrong). Nothing was written. | Summarize the saved draws again (open the result in View Results and click Generate Figures/Tables, or call `psyrat_relsummary` with `'analysis','sing_diff_sserr'`), then save again. No refit is needed. |
| No option is selected for "...". (Plot Line Not Defined, Cutoff Estimate Not Defined, or Central Tendency Not Defined) | Save was clicked on View Preferences after a Cmd or Ctrl click cleared the selection in one of its three lists. The list's previous choice is put back. | Click one option in that list, then click Save. |
| ... was saved. The copy of the previous ... that this save made could not be removed ... (File Saved) | An .xlsx save succeeded, but the copy it made of the file it replaced could not be deleted. The save stands, and the dialog names the copy by its full path. | Delete the named psyrat_backup file once you no longer need the previous contents. |
| ERP_1 to ERP_4 must map to four unique events. (DoD mapping requires four unique events) | Two of the four ERP popups on DoD Reliability Setup name the same event. | Set each slot to a different event. |
| Data do not reach reliability threshold after extrapolation / Set a lower reliability threshold (Data do not meet reliability threshold) | Summary generation stopped, and no output is drawn. This is not the same as a run where no participant is retained: in that case the tables still open, showing the included and excluded counts and a dash in each empty cell. | Lower the Reliability Cutoff, or accept that this measure does not reach that threshold in this dataset. |
| Trial cutoffs for adequate dependability (or generalizability) could not be calculated / Data are too variable or there are not enough trials (Cutoff not calculable) | The projected coefficient never reaches the threshold at any trial count the toolbox evaluated. The corresponding cell in the cutoff table shows -1. | Lower the threshold, or report that no cutoff exists at this threshold for these scores. |
| Projected cutoffs exceed original observed trial counts, or, from Criterion Score Outputs, The D-study reliability cutoff exceeds original observed trial counts (Extrapolation beyond data) | A cutoff was found, but beyond the largest trial count observed for that group and event in the original data. The cutoff and its coefficient stay numeric and the coefficient carries the suffix "(projection beyond observed data)"; it is a model projection, not a retained-sample estimate. In the criterion outputs the same dialog concerns the D-study trial cutoff, not the criterion score. | Report the cutoff and coefficient as model projections. A file summarized by an earlier version can still show -1 in those cells; reopen it with View Results and click Generate Figures/Tables to rebuild the summary from the saved draws. |
| NOT INTERPRETABLE AS A RELIABILITY: one or more quantities that must be variances came out negative. (Coefficient is not interpretable as a reliability) | A difference-score quantity that must be a variance is negative in part of the posterior. Nothing was clipped; the coefficient shown is the formula evaluated exactly. The dialog lays out the two possible causes; which one applies depends on whether the two conditions were evaluated at equal trial counts, which you know and it does not. | Follow the instruction in the dialog. If the two conditions were evaluated at different trial counts, re-evaluate at equal counts. If they were already equal, treat the estimated components themselves as suspect. |
| Sampled Gaussian DoD variance diagnostics (Gaussian DoD variance diagnostics) | In a Gaussian difference of differences (analysis 9), a quantity that must be a variance is negative in part of the posterior. Nothing was clipped. The dialog names the coefficients that are affected. | Do not report the coefficients that the dialog names. If only dependability is named, enter the same trial count for every event of the contrast. |

A trial cutoff printed as -1 is not a count. It records that no cutoff could be
found at the reliability threshold you specified.

## 18.2 Operational traps

### MATLAB looks hung after a fit finishes

SYMPTOM: sampling completes, the console goes quiet, and no results window
appears.

The viewer raises a blocking dialog before it builds anything. The dialog stays
in front of other MATLAB windows, but the windows of other programs can cover it.
When the fit failed its convergence check, produced
divergent transitions, excluded parameters from the check, or read its
diagnostics from a degraded summary, that dialog is titled Estimation
diagnostics; when the fit used a native engine, it is titled Native estimation
engine. Execution waits until you answer the dialog. (Every other result gets
a non-blocking Estimation diagnostics dialog after the setup screen; that one
never holds MATLAB.) The
dialog can also open on another display, which leaves nothing visible to click.

Bring every MATLAB window forward, look for the dialog, and click OK. The viewer
opens immediately afterward. The close box or Escape cancels the viewing instead;
the Command Window then says to reopen the result.

### MATLAB reports Busy while the processor is idle

SYMPTOM: the status bar says Busy, but the machine is doing no work.

This has the same cause as the entry above, seen from a different angle.
Several points in the workflow block until a dialog is dismissed: the
Restricted design notice at Analyze, the Preflight warnings dialog, the Rerun
prompt raised when chains fail to converge, the trace-plot prompt when trace
plots are on, the acknowledgment that a difference-of-differences run will
process only the first selected measurement, and the two blocking viewer
notices. In a batch the Preflight warnings dialog and the Rerun prompt are
raised again for each measurement that triggers them, so an unattended
multi-measurement run can stop partway through. For an unattended batch, use
`psyrat_run`, which never prompts ([Chapter 14](14_scripting.md)). Waiting on
a dialog uses no processor time, which is what distinguishes this from a
genuinely slow fit.

Check for a hidden dialog before assuming a run is stuck. A real CmdStan fit
keeps one processor core busy per chain (more with within-chain
parallelization on).

### Ctrl+C does not stop a run

SYMPTOM: interrupting MATLAB returns the prompt, but the machine stays loaded
and the sampler keeps running.

The models are compiled to C++ and run as separate operating-system processes,
one per chain. Interrupting MATLAB stops MATLAB's own execution; it does not
signal those processes.

To stop a run, end the CmdStan processes yourself. On macOS, open Activity
Monitor and quit each process whose name matches the model being fit. On
Windows, do the same in Task Manager. You will find one process per chain, so
expect four of them at the default setting. If PsyRAT is still waiting for the
chains, it then stops the run with an error that names the chain, stops the
other chains, and saves nothing from this fit; earlier versions could pool the
partial draws of a chain that was ended this way. Afterward, delete the leftover
`psyrat_stan_*` temporary folder in your save directory and the stopped run's
folder inside `PsyRAT_CmdStan` on your Desktop, which PsyRAT names when the run
stops. A run that is killed never reaches the cleanup step, and neither does a
run that stops with an error during estimation, so a `psyrat_stan_*` folder can
also be left beside an `_error.txt` report.

### A small dataset sits a long time before sampling starts

SYMPTOM: the console announces the run, then nothing happens for a while, and
only afterward do iteration counts appear.

Every fit writes generated Stan source and compiles it to a native executable
before sampling. Each run writes that model under a new, timestamped name into
a folder of its own, so the compile is repeated rather than reused from
a previous run. On a small dataset, compilation can make up a noticeable
share of the run. The earlier CmdStan 2.38.0 capture measured about
8 s per generated model on the setup described in [Section 3.2](03_installation.md#32-install).
With Verbose Stan output enabled the console announces the compile step.
With it disabled the wait is silent.

Wait it out, and count the compile into your estimate of how long a run takes.
Some designs compile one model per event.

### Where CmdStan's files go

Each run from the GUI or `psyrat_run` writes its CmdStan files to its own folder
inside `PsyRAT_CmdStan` on your Desktop, so runs in two MATLAB sessions do not
touch each other's files. The folder is named `psyrat_stan_` plus random
characters. It holds each model and its executable, the sample files of each
chain, a data file (`temp.data.R`) with your scores and, for gamma analysis 17,
a file of start values computed from them, so treat it as participant data. If
a run fits several models, the sample files are those of the last one.

PsyRAT deletes this folder once the result is saved. After an error or Ctrl+C
the folder stays, and PsyRAT prints where it is. A batch leaves one folder for
each measurement that failed. Delete these folders yourself once no chain is
still running. If your Desktop syncs to a cloud service, copies can remain
there.

To keep the files of every run, enter
`setenv('PSYRAT_KEEP_CMDSTAN_FILES','1')` before you start. The files of one
run can take up a gigabyte or more.

Two kinds of computer differ. If you have no Desktop folder, the files go into
the run's temporary `psyrat_stan_*` folder in your save directory, which PsyRAT
deletes when the fit ends, whatever this setting. If the path to your Desktop
contains a space, the files go to a temporary folder of your system. A warning
names that folder when the fit starts, and PsyRAT does not delete it.

Gamma 21 does not use this folder. It puts each marginal fit and its retry in
separate `gamma21_a*` folders inside `PsyRAT_CmdStan`, and PsyRAT does not
delete them. Simultaneous Gamma 21 runs can use the same save folder with
different output names. Choose different file stems, since changing the
extension alone still gives both runs the same run-configuration filename.
The `_runconfig.json` ending is reserved for these configuration files.

Gamma 21 runs using the same home folder and CmdStan installation wait for
each other's model build, then sample independently. The empty files in
`.psyrat-cmdstan-build-locks` in that home folder are used for build coordination.
Leave them in place while PsyRAT sessions are running. For concurrent runs
sharing a writable CmdStan installation, keep their effective home folder
the same so they share the build lock.
Gamma 21 also reserves `.<stem>_g21.lock` while writing results. If that
name is occupied, preserve existing files and use another output name.

### Console messages that look like errors and are not

SYMPTOM: the console fills with exception text early in sampling.

Two message families are expected and neither reflects a problem with the model
or the reported estimates. The first is a series of informational messages
saying a Metropolis proposal is about to be rejected, naming
`lkj_corr_cholesky_lpdf` and a random variable that is 0 but must be positive.
Designs that estimate a correlation matrix through its Cholesky factor produce
these when an early warmup draw pushes a diagonal element to underflow. The
sampler discards that proposal and continues, and the chain moves away from
the boundary as warmup proceeds. Rejections confined to early warmup mean
the sampler is working; rejections that persist throughout sampling would point
to an ill-conditioned model instead. Before the first iteration line, a chain can
also print this message with a location parameter that is not finite, even in a
plain one-facet design: the sampler is then still looking for its first step size
([Chapter 2](02_quick-start.md)). Gamma difference scores can print a few
other lines of this kind; [Section 15.6](15_advanced-designs.md) lists them.

The second is a warning that a `temp.data.R` file is being read as an RDump
file, and that the format is deprecated. The bundled MatlabStan writes each
model's data in that format. The notice appeared in earlier captures and in
CmdStan 2.40.0 development checks.

Both appear with Verbose Stan output (print each iteration) set to Yes or to No,
because CmdStan sends them to its error stream; the setting controls only the
compile output and the iteration log. The full
discussion is in [priors_and_sensitivity.md](../priors_and_sensitivity.md).

### A .psyrat file is enormous

SYMPTOM: a subject-level or dynamic-reliability run writes an output file of
tens of megabytes, or a difference-of-differences run writes one of hundreds of
megabytes.

The output file is a MATLAB data file holding the whole analysis state: the raw
input table as read from disk, the prepared analysis table, and the retained
posterior draws for every stored quantity. Designs that report a quantity for
each participant store one draw array per participant, so the file grows with
the number of participants multiplied by the number of retained draws. Doubling
sampling iterations doubles that part of the file.

Nothing inside the file can be removed selectively; it is one saved structure.
For long-term storage, keep the `*_runconfig.json` sidecar, the input data
file, and the tables you exported from the viewer. The sidecar records the seed
and every setting, and `psyrat_run` can replay it on the data file (a run that was saved without
converging needs one more step, see Section 14.4), although
the draws can differ under another CmdStan or PsyRAT version or with
within-chain threads (see [Chapter 14](14_scripting.md), Section 14.4). Keep
the `.psyrat` file of any result you report
([Chapter 17](17_reporting.md), Section 17.3).

### Results from an earlier release differ after updating

SYMPTOM: a replayed or reopened result from an earlier release does not match
the numbers you reported.

Some designs were corrected in version 0.1.1-beta and in this version. A native
fitlme run now fits by
restricted maximum likelihood, so rerun any fitlme analysis. A multi-occasion
nonparallel splits result (analysis 24) needs its tables exported again from
the saved fit. A gamma subject-level two-facet result (analyses 25 and 27)
keeps its old per-participant scheme, and is labeled LEGACY, until you convert
it with `psyrat_reprocess_gamma_result`
([Appendix C](appendix-c_reprocessing.md)). A new fit of gamma analysis 10, and of
gamma analyses 7 and 8 with residual covariance, gives other draws at the same seed.
For events from separate trials, analysis 10 also computes G and D differently.
Reopened gamma results of analyses 5, 10, 14, 25 and 27 show `Withheld` in place of averages
that have no finite expected value, with the same intervals as before
([Section 5.4](05_choosing-an-analysis.md#54-what-is-supported-and-what-carries-a-caveat) and
[Section 9.3](09_viewing-results.md#93-test-retest-results)). A reopened Gaussian
result of analysis 9 shows no dependability at unequal trial counts, no heatmaps,
and no residual variances
([Section 9.4](09_viewing-results.md#94-difference-of-differences-results)).
Reopened gamma results of analyses 19 and 20 show other values of G, D, and the
ICCs on the group surface; their participant tables stay the same. Those of
analyses 28 and 29 show slightly different G, D, and ICCs, and analysis 29 also
withholds some averages
([Section 16.6](16_analysis-reference.md#166-dynamic-difference-of-differences)).
In the trial-cutoff table of analysis 10, the coefficients beside the cutoffs
change when you make the table again. A
new
run of gamma analyses 1 to 14 or 25 to 27 takes the center of the prior for the mean score
from the scores, so its results differ from earlier ones: little where the event means were
near 5.5, and much where they were far from it. A replayed run configuration keeps the old
center ([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)).
A new fit of a Gaussian difference score can give other values, because the
default prior for each event's average has changed, and a replay of Gaussian
analysis 5 or 24 gives slightly different ones (same section). `CHANGELOG.md`
lists the changes.

### Replaying a gamma run configuration saved before August 3, 2026

SYMPTOM: replaying an old gamma-family configuration produces different variance
components from the run it came from.

Two dates matter. On August 7, 2026, the default scale parameterization for the
Gamma family changed from log-nu to location-scale on every design that
supports location-scale. Sidecars written from August 3, 2026 onward record
the resolved value, so replaying one of those uses the same parameterization. A sidecar written before that
date carries no value at all and replays under the current default, which for a
design that supports both parameterizations is now the other estimand. The two
are not comparable.

Pass `'gammascale', 1` explicitly when replaying a configuration older than
that date. The exceptions are the eight location-scale-only designs (analyses
13, 15, 16, 19, 20, 21, 28, and 29), which reject an explicit 1. Gaussian runs, which is to
say almost all ERP amplitude work, are unaffected.
The option reference in `help psyrat_run` lists which designs accept which
parameterization.

### The banner says the checks were reused from this session

SYMPTOM: after returning to the home screen, the Command Window prints
"Dependency and release checks reused from this MATLAB session" instead of a
fresh check, or the three version lines look unchanged after you installed
something.

The dependency and release checks run once per MATLAB session
([Chapter 3](03_installation.md)). A relaunch reuses the first check's verdicts
and prints that line so the reuse is never silent. The toolbox repeats the
checks on its own, and prints why, when the toolbox, CmdStan, MatlabStan, or
MatlabProcessManager it found has changed; the relaunch after the guided
installer or the updater always starts from a fresh check. If you changed
something it cannot see, run `psyrat_startgate_cache('clear')` and then
`psyrat_start`, or restart MATLAB. `psyrat_startgate_cache('get')` shows the
stored verdicts and the time of the most recent fresh check. The CmdStan
checks made at fit time are never reused.

### The startup release check reports a problem

SYMPTOM: `psyrat_start` prints a warning about GitHub releases before the home
screen opens.

The startup banner checks the installed version against the published releases.
Several outcomes produce a warning rather than a failure. A message saying the
installed version is newer than the latest stable release means you are running
a beta or development build. A message saying no official stable releases were
found and only prerelease (beta) versions have been published is the expected
state while the project is in beta, and means the check worked. A message that
the releases interface returned 404 means the check could not reach release
metadata. A message that the check could not be completed at all names a
network or firewall problem. If the message named a network or firewall
problem, fix it, then run `psyrat_startgate_cache('clear')` and `psyrat_start`
to repeat the check, or restart MATLAB.

None of these prevents an analysis from running or changes any result. The
toolbox loads and the home screen opens as usual. Installation problems announce
themselves differently, through the dependency messages printed above the
version banner (see [Chapter 3](03_installation.md)).

## 18.3 Convergence clinic

Every fit is checked before its results are kept, and the check is automatic. It
reads two diagnostics for every monitored parameter. The first is R-hat, the
potential scale reduction factor, which compares variation between chains with
variation within them; a fit fails when any parameter's R-hat is 1.1 or higher.
The second is the effective sample size, which counts how many independent draws
the correlated chain is worth; a fit fails when any parameter's effective sample
size falls below ten times the number of chains, which is 40 at the default of
four chains. CmdStan reports two effective sample sizes for each parameter, one
for the bulk of the posterior and one for its tails; the check uses the smaller
of the two, and both are stored with the fit, read from CmdStan's summary at
eight significant figures (the console says when it had to fall back to the
rounded printed summary, and the viewer then asks you to acknowledge the
degraded source; CmdStan before 2.36 reports a single effective sample size and
is treated the same way). Parameters the model fixes by construction, such as
correlation-matrix diagonals, are left out of the check and listed by name in
the notice and the export header. A native HMC fit applies the same two rules
and also fails when a chain accepted fewer than 10% of its proposals. A native
fitlme fit is checked instead for REML validity and a minimum count of
successful bootstrap refits. A fit passes only when every checked parameter
clears both diagnostics. The toolbox
labels this an early-workflow screen: passing it does not by itself establish
that the estimates are ready for final inference, and the console, the viewer
notice and every export header say so.

Divergent transitions are counted and reported separately. They never change the
pass or fail decision and never trigger a rerun. Gamma analyses 15, 16 and 21
have stricter rules, described below. A divergence means the sampler
could not follow the posterior geometry accurately at that point, so a nonzero
count signals that variance components and coefficients may be biased even
though R-hat looks acceptable. Treat a run with divergences as one to repeat
with a higher Adapt delta or more warmup before its numbers are reported.

Gamma analyses 15, 16 and 21 have stricter rules of their own. Analyses 15 and 16
start at 1,000 warmup and 2,000 sampling iterations unless you set the counts. They
have to pass a second check, which also fails after a divergent transition, an
R-hat of 1.01 or higher, or too few effective draws. At most two reruns follow, and
none after a divergent transition
([Section 15.6](15_advanced-designs.md#run-length-and-fit-check-of-analyses-15-and-16)).
The first stage of
analysis 21 also fails after a divergent transition. This analysis has one
automatic retry and no rerun dialog (Section 15.5).

When the check fails in an interactive run, a dialog appears reading "Chains did
not converge" and asking whether to rerun with more iterations.

![The dialog raised when a fit fails the convergence check. Rerun doubles both warmup and sampling; Do Not Rerun keeps the non-converged fit.](images/dlg_convergence_rerun.png)

Clicking Rerun doubles the warmup count and doubles the sampling count, then
fits the model again from the start with the same seed and data. If the doubled
total still falls below 1,000 iterations, the toolbox uses 500 warmup and 500
sampling instead. The loop repeats for as long as you keep choosing Rerun.
Clicking Do Not Rerun keeps the fit as it stands. On a single-measurement run
the file is saved, and the viewer raises the blocking Estimation diagnostics
notice every time it is opened; in a batch that measurement fails with an error
report instead, and nothing is saved for it. Closing the dialog with the
window's close box counts as Do Not Rerun.

Doubling is convenient rather than efficient. If a design is failing repeatedly,
step out of the loop and work through the following in order.

Raise the iteration counts outright first, in Preferences, rather than doubling
from a low starting point. The defaults are 5,000 warmup and 5,000 sampling. For
test-retest designs I would not start below 10,000 total, and the toolbox says
so when Preferences opens with an Occasion column assigned and fewer than
10,000 total iterations set. Use as many iterations as the model needs to
converge.

If more iterations alone do not settle it, and especially if divergences are
present, raise Adapt delta next. Leaving the field blank keeps each model's own
value, which lies between 0.80 and 0.99 ([Section 7.4](07_processing.md#74-specify-processing-preferences) lists them).
A higher one, typically 0.99, makes the sampler take smaller steps, which produces fewer
divergences at the cost of a slower run. Gamma analysis 10
with separate trials already runs at 0.99; there, enter 0.999 together with Max
tree depth 12, the pair that was checked. With two occasions a higher value usually lowers
the count, but not always, and it may not bring it to zero. In other designs raise Max tree
depth only after that. PsyRAT does not report tree-depth saturation itself, so
check the `treedepth__` column of the per-chain sample files, or run CmdStan's
diagnose utility on them, before raising it. PsyRAT deletes these files once the
result is saved, so set `PSYRAT_KEEP_CMDSTAN_FILES` before the run
([Where CmdStan's files go](#where-cmdstans-files-go)). This needs a Desktop folder. When a run
fits several models, only the files of the last one remain, so fit one event or group at a time
for this look. In a dynamic design a fit of one group standardizes the dimension within that group,
so its tree depths are only a guide to the full run. The default is 10 for most
designs; the gamma concurrent difference designs without a Dimension 1 column
(analyses 7, 8 and 10) and gamma analyses 15, 16 and 18 already use 12, so go
two above the default. Gamma analysis 21 fixes its sampler settings and refuses an
entry in Adapt delta or Max tree depth. Raising the depth when the problem is
not tree depth buys nothing but run time.

If the sampler still struggles, reconsider the priors. The defaults are weakly
informative on the ERP microvolt scale and are not scale-free, so scores on a
different scale can make them either informative or far too loose, and either
can produce a hard posterior geometry. So can averages far from zero.
[Chapter 15](15_advanced-designs.md) covers how to set the priors and when to
subtract a number from the scores first. The gamma priors for the mean score and the residual SD
take their centers from your scores, but most chains start near a score of 1. If
your mean score is in the millions, or as small as power in volts squared,
multiply all scores by one constant that brings them to an ordinary size.

If none of that helps, reconsider the design. A model that will not converge is
often estimating components the data cannot identify: an occasion variance from
two occasions, an interaction from thin cells, or a nonparallel splits model
from near-equal split sizes. The preflight warnings about participant counts,
median trials per cell, and low items-per-split variation are pointing at
exactly this. [Chapter 5](05_choosing-an-analysis.md) covers which designs a
given dataset can support.

## 18.4 Frequently asked questions

### Why are dependability and generalizability different for the same data?

They answer different questions and use different error terms. Dependability is
the absolute-error coefficient: it asks how well a participant's observed score
estimates that participant's universe score on the measurement scale, so the
error term includes the trial main effect divided by the number of trials.
Generalizability is the relative-error coefficient: it asks how well the ordering
of participants is reproduced, so the trial main effect drops out because it
shifts everyone equally. For a single score, dependability is therefore the
smaller of the two whenever the trial main effect is nonzero. For difference
scores the order can reverse (Section 4.4). Report the one that matches the
decision you are making, and name it.

### Why can a variance component not come out negative?

Every variance component in the estimation model is parameterized as a standard
deviation constrained to be non-negative, and the toolbox squares it. A negative
component of the kind familiar from method-of-moments ANOVA cannot occur. What
can go negative is a derived quantity in a difference-score design, where a
covariance term is subtracted from the variances that form it. The toolbox
reports that value exactly as the formula produces it, rather than clipping it to
zero and handing back a coefficient that looks ordinary and is not. A notice
explains what happened when the universe-score variance or a whole error variance
is negative. In a two-event score, a trial term that is negative on its own gives
no notice, because the error variance that contains it can still be positive.

### Why is there no progress bar?

Sampling runs in separate CmdStan processes rather than inside MATLAB, and the
toolbox does not translate their output into a MATLAB progress indicator.
Verbose Stan output (print each iteration) is on by default, and CmdStan then
prints its own iteration counter to the console, which is the closest thing
available. The warmup messages described in Section 18.2 print with either setting.

### Why do trace plots appear only for some analyses?

Trace plots are rendered for the plain one-facet internal-consistency analysis
only. For every other analysis family the toolbox prints a console line saying
plots are not supported or not rendered, and draws nothing.
Convergence is still checked for every analysis, by the criteria in Section
18.3; the plots are a visual supplement to that check, not a substitute for it.

### Can I analyze scores that are not ERP amplitudes?

Yes. The estimators are general and take a numeric score column, so reaction
times, single-trial power values, and questionnaire item scores all fit the
input format. The caution is the priors: the defaults are weakly informative on
the ERP microvolt scale and are not scale-free, so a measure on a much larger or
much smaller scale can end up with priors that are informative in a way you did
not intend. Set priors appropriate to your scale before trusting the output
([Chapter 15](15_advanced-designs.md)). In most Gaussian analyses, scores that
average more than about 200 units from zero (50 in analyses 14, 25, and 27), such
as reaction times in milliseconds, need one number subtracted first
([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)).
The gamma family needs no such step, because its
priors for the mean score and the residual SD take their centers from your scores. Only
for very large or very small numbers, multiply all scores by one constant first
([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)).

### Why are G and D of my gamma analysis near zero or near one?

The prior center may be far from your scores. Versions up to 0.1.1-beta centered the
priors of gamma analyses 1 to 14 and 25 to 27 at a score of 5.5. When the mean score of
an event was far from 5.5, G and D across few occasions could come out near zero and D
of a difference score from one session near 1, and the convergence check usually passed.
Open the result in this version and export a table. If the export says that the prior
center was "fixed at 5.5" or "set for this run: 5.5" and your scores average far from
that, start a new run. Do the same when the exported table of one of these analyses names
no center: the result then comes from an earlier version, whose center was 5.5 unless you
had set another. A replay of the saved run configuration keeps the old center
([Section 15.6](15_advanced-designs.md#156-priors-and-what-they-assume-about-your-scale)).
If the export says "taken from the scores", the center is not the reason. Analyses 15,
16, 19 to 21, 28, and 29 never have such a line, because they always took their centers
from the scores.

### Which viewer will open for my file?

The toolbox reads the analysis recorded in the results file and routes to the
viewer for that analysis family, so the choice is not yours to make and does not
depend on what you were doing when you opened the file. One-facet analyses open
the single-session viewer, test-retest analyses the test-retest viewer,
four-event difference-of-differences the DoD viewer, nonparallel splits the
splits viewer, and every dynamic-reliability variant the dynamic-reliability
viewer. [Chapter 9](09_viewing-results.md) describes each one.

### Where is the guidance on citing the toolbox?

In [Chapter 17](17_reporting.md), together with what to report about the
estimation settings and the design. Full references are in
[Appendix B](appendix-b_references.md).

### Why do my numbers differ slightly from the manual's?

**For [Tutorial 2](11_tutorial-test-retest.md), skip the numerical comparison
below.** Its archive documents a fit with divergences. No numerical
tolerance, expected divergence count or trial minimum applies to a new
run. Inspect the actual diagnostics even when a number happens to match.

For tutorials that use numerical checkpoints, first check whether the
platform, seed, engine, version and thread settings match. Within-chain
parallelization is off by default. With it on, the threaded models use Stan's `reduce_sum`, whose work
partitioning the scheduler chooses at run time, so two runs at the same seed
can differ in the trailing digits even on one machine; the export header and
the sidecar record the thread count so that setting is visible. Across
platforms or CmdStan versions the draws are not reproducible either:
floating-point arithmetic and compiler behavior differ enough between builds to
move the trailing decimals of a posterior summary.

For a numerical checkpoint outside Tutorial 2, a difference of about .02
in the point estimate can occur. A larger gap is worth checking before you conclude
there is a problem. Start with the settings: the seed should be 12345, and the
chain, warmup, and sampling counts should match what the tutorial specifies.
Then confirm the run went through CmdStan rather than a native engine: native
HMC draws are not bit-identical to CmdStan's, and native fitlme is a different
estimator whose intervals are frequentist rather than credible intervals.
Last, confirm the shipped dataset was loaded unmodified, with the same
measurement column and the same event subset. If the settings and the data check
out and the gap persists, report it (see How do I report a bug?, below).

### How do I report a bug?

Open an issue on the project's GitHub issue tracker at
`https://github.com/peclayson/PsyRAT/issues`. Include the version string
printed in the startup banner, which is also written into the header of every
exported table, and attach the `*_runconfig.json` sidecar saved next to the
analysis output. The sidecar records the seed, the estimation settings, and the
design, which together are usually enough to reproduce the problem without your
data. If the failure produced a `.txt` error report in the save folder, include
that too.

### Why does the version say beta?

The label is deliberate. It marks a release whose interfaces and defaults may
still change, and it flags that some designs carry a caveat label;
[Section 5.4](05_choosing-an-analysis.md) lists which, and `CHANGELOG.md`
records what changed in this release. Nothing about the label limits what the
toolbox will run.

### Can estimation run without CmdStan?

From a script, for a subset of designs, yes. The GUI, no. `psyrat_start` stops
when no CmdStan 2.40.0 is ready. It prints "PsyRAT could not select a ready CmdStan
installation." and the reason, and when it finds none it offers the guided
installer of [Chapter 3](03_installation.md). So without CmdStan there is no
Specify Inputs screen, no Estimation engine popup, and no View Results button. A
saved result can still be opened with `psyrat_startview`
([Appendix D](appendix-d_command-line.md), Section D.12). Two native MATLAB engines
are available through `psyrat_run` ([Chapter 14](14_scripting.md)): Native
fitlme, a frequentist restricted maximum likelihood (REML) fitter for the plain
one-facet, test-retest, and nonparallel splits designs, and Native HMC, a
sampler for many of the location-scale and difference-score designs. Leave the `engine` option at its automatic default
and `psyrat_run` falls back to whichever native engine implements the design
and says so in a console banner; the exported tables from `psyrat_report`
carry the same statement in their header. The results are not equivalent.
Native HMC is Bayesian but not bit-identical to CmdStan, and the fitlme
engine's intervals are frequentist, nearly all from a parametric bootstrap,
so they are not credible intervals. Both native engines require the Statistics
and Machine Learning Toolbox. [Chapter 5](05_choosing-an-analysis.md) lists
which designs each engine covers. Install CmdStan for the reference path and
for the GUI.

### Why can the save path not contain spaces?

CmdStan does not accept whitespace in filenames or paths, and a run that reaches
it with a space in either fails in a way that is hard to read. The toolbox
checks for whitespace three times rather than letting that happen: at the save
dialog, at the shared preflight before estimation starts, and again in the
estimation setup. Choose a folder with no spaces in any part of its path. The
same restriction applies to the folder holding CmdStan build artifacts; a
whitespace path there is replaced with a temporary folder and a warning.

### What does the weight column mean for a splits analysis?

It is n_i, the number of items or trials averaged into that split's mean score,
and it must be a positive whole number on every row. A splits input has one row
per split rather than one row per trial, so the toolbox has no other way to know
how many observations each score summarizes. The weight enters the model as the
sampling variance of a mean: a split of n_i items carries the per-item residual
variance divided by n_i. For nonparallel splits it does more than that. Variation
in n_i across splits is the only thing that separates the per-item residual from
the person-by-split interaction, which is why equal weights are rejected outright
in that mode and low variation raises a warning. [Chapter 13](13_tutorial-splits.md)
works through a splits analysis end to end.
