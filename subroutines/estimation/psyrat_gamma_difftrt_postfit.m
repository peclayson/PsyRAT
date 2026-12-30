function [RELout,gstate,gamma_rerun] = psyrat_gamma_difftrt_postfit(RELout,gstate,interactive)
%PSYRAT_GAMMA_DIFFTRT_POSTFIT Gate a Gamma 15/16 fit and decide whether to refit it.
%   [RELOUT,GSTATE,GAMMA_RERUN] = PSYRAT_GAMMA_DIFFTRT_POSTFIT(RELOUT,GSTATE,INTERACTIVE)
%   is called by psyrat_computevarcompwarp inside its fit loop, right after
%   psyrat_checkconv, once per fit. GSTATE is the run record that
%   psyrat_gamma_difftrt_prefit returned ([] for every other design).
%
%   GAMMA_RERUN tells the wrapper what to do next:
%     []  the wrapper's generic logic decides, exactly as before this
%         function existed. Returned for EVERY other design, and for a Gamma
%         15/16 fit whose early check and gate both passed (the generic
%         branch then stops the loop and prints the diagnostic scope lines).
%     1   refit: the wrapper's own doubling block doubles both iteration
%         counts (warmup and sampling) and keeps the seed (WARP, "if rerun ==
%         1"; the seed is re-read from the unchanged preferences at the top
%         of the loop), so 1,000 + 2,000 becomes 2,000 + 4,000 and then
%         4,000 + 8,000. A 15/16 refit doubles both counts AND DOES NOTHING
%         ELSE (policy refit.iteration_factor; specification 3.3). The
%         block's generic floor (a doubled total below 1,000 becomes 500 +
%         500; WARP, "if psyrat_prefs.proc.niter < 1000") is for other
%         designs and is skipped for 15/16, so small user-chosen counts keep
%         their ratio: 100 + 200 refits at 200 + 400. The console line
%         below states the doubled counts (local_next_counts). After the
%         loop psyrat_prefs holds the counts
%         of the LAST fit, but for 15/16 the wrapper writes the counts the
%         run STARTED from into the run-configuration sidecar
%         (GSTATE.requested; WARP, block before psyrat_write_runconfig), and
%         the saved result's history holds the counts of every fit.
%         REPLAY. A replay of that sidecar starts from the same first fit
%         with the same seed and is headless, so it refits wherever this
%         policy allows. To end at the same final fit it must also STOP
%         WHERE THE ORIGINAL RUN'S USER STOPPED IT: when the user of an
%         interactive original declined a refit (or dismissed its dialog)
%         after fit n, the sidecar records n
%         (estimation.gamma_difftrt_stop_after_fit, written by
%         psyrat_write_runconfig from the saved refit history), psyrat_run
%         hands it on, psyrat_gamma_difftrt_prefit stores it as
%         GSTATE.stop_after_fit, and this function stops the replay after
%         fit n with the decision reason 'stopped_as_recorded' (section 3,
%         "A RECORDED STOP").
%     0   stop: no further fit. The wrapper's post-loop code then saves the
%         result, or, when the early check failed in batch mode, raises
%         psyrat:modelDidNotConverge and saves nothing. One exception: a
%         replay that stopped with 'stopped_as_recorded' is saved in batch
%         mode as well, because the run it replays was saved at that fit
%         (psyrat_computevarcompwarp, the post-loop check; second review of
%         999267d, finding 1).
%
%   FOR EVERY OTHER DESIGN (GSTATE empty) nothing is read but the result's
%   family and analysis name, nothing is printed, RELOUT and GSTATE come back
%   unchanged, and GAMMA_RERUN is [].
%
% -------------------------------------------------------------------------
%   1. THE PREDICATE IS CHECKED AGAINST THE FIT, IN BOTH DIRECTIONS
% -------------------------------------------------------------------------
%   psyrat_gamma_difftrt_selected mirrors the engine's resolver; the fitted
%   result is the engine's actual answer. Before anything else, and so
%   before anything can be saved, the two must agree:
%     - GSTATE is not empty (the predicate said 15 or 16) but RELOUT is not a
%       Gamma result named for that same analysis: the run was given the
%       shipped iteration counts or this policy although it is another
%       design. Error psyrat:gammaDiffTrt:predicateMismatch.
%     - GSTATE is empty but RELOUT is a Gamma 15/16 result: the run was
%       fitted without the shipped setting and would escape the gate and the
%       bounded refit. The same error.
%   A Gamma 15/16 result is one whose family is 'gamma' and whose analysis
%   is 'ic_diff_dynrel_trt' (15) or 'ic_diff_dynrel_sserrvar_trt' (16); both
%   names are also used by the Gaussian arms, hence the family test. Every
%   field read is guarded with isfield, because tests drive the wrapper with
%   minimal stub results.
%
% -------------------------------------------------------------------------
%   2. THE GATE, ONCE PER FIT
% -------------------------------------------------------------------------
%   psyrat_gamma_difftrt_gate(RELOUT,[]) is called exactly once for each fit.
%   The empty selection is the gate's documented default: the policy's
%   default selection (95% intervals, production's trial-count rule, one
%   occasion; psyrat_gamma_difftrt_policy, default_selection) and the
%   participant table at all three coefficient kinds (policy
%   participant_table). That is the selection at which "in validation the
%   gate is evaluated" (specification, section 3.2). The call costs about a
%   minute or more for an analysis-16 result with many participants, so it
%   is never repeated. The full record of EVERY fit is kept in that fit's
%   element of GSTATE.attempts (field gate), because the specification
%   retains the gate record "for each analysis and fit" (section 3.2, "What
%   is retained"); the record of the last fit is also held in
%   GSTATE.final_gate (in memory only, the same array, not a second copy),
%   from which psyrat_gamma_difftrt_finalize builds the qualification
%   without recomputing anything. GSTATE.gate_calls counts the calls.
%
%   WHICH ANALYSIS'S GATE DRIVES THE DECISION. An analysis-15 run is decided
%   by the gate of analysis 15. An analysis-16 run is decided by the gate of
%   analysis 16, which contains the gate of analysis 15 (specification 3.2:
%   "The gate of analysis 16 contains that of analysis 15"), so a 16 run
%   that passes its own gate has passed both. Both gates are recorded for
%   every fit.
%
%   THE GATE'S OUTCOME, in five categories:
%     passed          the driving gate passed AND was evaluable; for an
%                     analysis-16 run, also the analysis-15 gate of the same
%                     record passed and was evaluable (the 16 set contains
%                     the 15 set). A record that says passed without these
%                     is inconsistent and is unevaluable, with the code
%                     gate_record_inconsistent:passed_not_evaluable or
%                     gate_record_inconsistent:analysis16_passed_analysis15_not.
%                     A TAIL-K CROSSING DOES NOT TAKE A FIT OUT OF THIS
%                     CATEGORY (owner ruling 1 of 2026-11-20): a quantity
%                     whose estimated right-tail k is at or above the
%                     policy's maximum, or whose k cannot be estimated, has
%                     its mean marked "not certified" and does not fail the
%                     gate. A fit whose only such items are tail-k crossings
%                     is therefore accepted without a refit, and the gate
%                     record lists the marked quantities
%                     (analysisNN.mean_not_certified).
%     failed_allowed  it failed, it was evaluable, and every failure code is
%                     on the policy's allowed list (R-hat, an effective
%                     sample size, a Monte Carlo standard error;
%                     specification 3.3, "Allowed reasons", without the
%                     tail k, which ruling 1 of 2026-11-20 took out of the
%                     failures). The gate's own refit_allowed says so; this
%                     function checks the codes against the policy again
%                     and treats any disagreement as failed_never. A record
%                     that lists 'khat_high' as a failure code (one made
%                     under policy version 3) is such a disagreement.
%     failed_never    it failed through at least one never-retried code: a
%                     divergent transition, a saturated tree depth, an
%                     E-BFMI below 0.3, or a diagnostic of a quantity that
%                     was unavailable or nonfinite (specification 3.3, "Never
%                     retried by increasing iterations").
%     failed_frozen   it is not a trusted pass and one of its codes is
%                     'frozen_chain', also when the record is unevaluable as
%                     well (pre-freeze review, A2): a chain repeated one
%                     log-density value for a run of iterations at or above
%                     the policy's length (owner ruling 2 of 2026-11-20:
%                     "classed with divergences and tree-depth saturation:
%                     no refit by adding iterations"). More draws from a
%                     sampler that got stuck do not repair it. The category
%                     is separate from failed_never only so that the
%                     decision carries its own reason, 'frozen_chain'; the
%                     decision is the same stop. It takes precedence: a fit
%                     with a frozen chain is in this category whatever else
%                     failed, a precision failure on the allowed list
%                     included, so such a fit is never refitted.
%     unevaluable     the gate could not be evaluated for a stratum (missing
%                     sampler diagnostics, missing chain order, a seam that
%                     did not reproduce the printed numbers, an incomplete
%                     gated set) or the call itself failed. Nothing
%                     unavailable counts as a pass (3.2), and none of these
%                     is a failure "only through" an allowed criterion
%                     (3.3), so it is never retried.
%
% -------------------------------------------------------------------------
%   3. THE DECISION
% -------------------------------------------------------------------------
%   E is the early check of psyrat_checkconv (out.conv.converged; R-hat
%   below 1.1 and ESS of at least 10 per chain over the monitored program
%   columns), which stays in force for 15/16 as for every design. d is the
%   number of doublings already made in this run (fits so far minus one);
%   the policy allows two (refit.max_doublings).
%
%     gate            E      d < 2                      d = 2
%     --------------  -----  -------------------------  ----------------------
%     passed          pass   accept ([])                accept ([])
%     passed          fail   refit-eligible (*)         stop: refit limit
%     passed          unav.  stop: early unavailable    stop: early unavailable
%     failed_allowed  pass   refit-eligible             stop: refit limit
%                  or fail
%     failed_allowed  unav.  stop: early unavailable    stop: early unavailable
%     failed_never    any    stop: never retried        stop: never retried
%     failed_frozen   any    stop: frozen chain         stop: frozen chain
%     unevaluable     any    stop: never retried        stop: never retried
%
%   THE EARLY CHECK HAS THREE STATES. "pass": out.conv.converged is 1.
%   "fail": it is 0 and every failure is a MEASURED one, a finite R-hat or
%   effective sample size on the wrong side of its threshold. "unav."
%   (unavailable): it is 0 and at least one failure carries no measured
%   value. More iterations can move a measured R-hat or effective sample
%   size; they cannot supply a diagnostic that is missing, so an
%   unavailable early check is NEVER RETRIED, in either refit-eligible row,
%   and the decision reason says so ('early_check_unavailable'). This is
%   the policy's rule for the gate, "an unavailable or nonfinite precision
%   diagnostic ... ends the run as unqualified ... The same holds for
%   unavailable sampler diagnostics and for an unavailable R-hat or
%   effective sample size" (psyrat_gamma_difftrt_policy,
%   refit.never_retried_reasons, group b), applied to the early check as
%   well. That extension is a READING: the policy's sentence is about the
%   gate, and the gate does not look at the coordinates the early check
%   monitors (u_po, w_*). Unavailable is any of (psyrat_checkconv):
%     - no convergence table at all, or a table in which nothing was
%       assessed (the check then fails with NOTHING LISTED);
%     - a table that is not a cell, or has no parameter row or fewer than
%       three columns ('diagnostics_unavailable');
%     - a row whose name, effective sample size or R-hat is not a text and
%       two numeric scalars ('malformed_diagnostic_row');
%     - an expected name of the table's own metadata that has no row;
%     - a row whose effective sample size or R-hat is NaN, Inf or complex,
%       or finite and impossible (an R-hat at or below zero, a negative
%       effective sample size).
%   A CONSTANT THE MODEL CONTRACT NAMES IS NOT A FAILURE AND STAYS EXCLUDED,
%   exactly as in psyrat_checkconv: a row with NaN in both columns whose
%   name is among that table's permitted constants is skipped here too.
%   The gate's own stops come first: failed_never, failed_frozen and
%   unevaluable keep their reasons whatever the early check says.
%
%   A RECORDED STOP (replays only; header, REPLAY). When GSTATE.stop_after_fit
%   holds a fit number n and a fit k >= n is refit-eligible with doublings
%   left, the run stops there with 'stopped_as_recorded' and no dialog is
%   shown, ALSO IN AN INTERACTIVE REPLAY, whose user is not asked:
%   the question was answered in the recorded run. It is checked ONLY for a
%   fit that would otherwise be refitted or asked about, so every rule that
%   stops a run earlier (a never-retried
%   reason, a frozen chain, an unavailable early check, the two-doubling
%   limit) applies first and keeps its own reason, and a fit that passes is
%   accepted as always. READING, for the owner: a replay reproduces the
%   user's stop. The alternative, a replay that refits wherever the policy
%   allows, ends at a later fit than the run it replays. WHETHER A RUN IS
%   THE RECORDED RUN is decided by psyrat_run before this function sees
%   anything: it hands the stop on only when the caller passed no option
%   that changes the fit and the loaded data have the recorded content
%   hash, and it says so on the console when it does not.
%
%   refit-eligible: a headless run refits (1) without asking. An
%   interactive run first prints one console line with the actual reason
%   and then asks with the wrapper's existing dialog (psyrat_reruncheck,
%   "Chains did not converge / Would you like to rerun with more
%   iterations?"); "Rerun" refits, "Do Not Rerun", the close box, or a
%   dialog that is already gone stop (0). The dialog is never shown when no
%   refit is possible.
%   (*) A READING, NOT A RULE OF THE SPECIFICATION. The specification
%   defines refits by the gate alone and is silent about an early check
%   that fails while the gate passes (the early check monitors program
%   columns the gate does not gate, such as the person and cell
%   coordinates). The early check's failures are R-hat and effective sample
%   size failures, the allowed kind, so they are treated as refit-eligible
%   within the same two-doubling budget. Before this function existed the
%   generic policy refitted such a fit too (up to four times).
%
%   WHAT IS SAVED (by the wrapper; psyrat_gamma_difftrt_finalize adds the
%   records):
%     - E passed: the last fit is saved, whatever the gate said. "A headless
%       fit that fails the gate while its early convergence check passed is
%       saved and marked unqualified, with reasons" (3.3, "What is saved").
%     - E failed at the last fit: the wrapper's post-loop code decides as for
%       every design. In batch mode (every headless psyrat_run) it raises
%       psyrat:modelDidNotConverge and saves nothing; otherwise (the GUI, an
%       interactive psyrat_run, a direct call without batchmode) it saves the
%       result with its notice, and the qualification record marks it
%       unqualified.
%       Exception: a replay that stopped with 'stopped_as_recorded' is
%       saved in batch mode too, also marked unqualified, because the run it
%       replays was saved at that fit (psyrat_computevarcompwarp, the
%       post-loop check; second review of 999267d, finding 1).
%   The wrapper's generic headless cap (four automatic reruns) is never
%   reached for 15/16: this function never returns [] after a failed early
%   check, so the generic branch that counts those reruns does not run, and
%   it returns 0 once two doublings are done. A 15/16 run therefore makes at
%   most three fits.
%
%   CONSOLE. One line per fit before the gate (the gate takes time), one
%   line with the outcome and the decision, and for a stop after an early
%   check that passed, the two diagnostic scope lines the generic branch
%   prints for a converged fit (psyrat_diagnostic_lines), because the
%   generic branch is skipped whenever this function decides.
%
% -------------------------------------------------------------------------
%   4. THE RECORD
% -------------------------------------------------------------------------
%   Each fit appends one element to GSTATE.attempts:
%     attempt             1, 2 or 3
%     num_warmup, num_samples, nchains, seed
%                         as the engine stamped them on the result
%                         (REL.nwarmup, REL.nsampling, REL.nchains, REL.seed);
%                         [] when absent
%     sampler_args        per stratum, the sampler arguments the capture
%                         recorded (REL.out.sampler_diag{s}.args); {} when absent
%     nstrata             the number of fitted strata (numel(REL.out.labels));
%                         NaN when unreadable. finalize compares it with the
%                         number of strata the capture recorded
%     early_check_passed  E
%     early_check_invalid the entries psyrat_checkconv listed as failed
%     early_check_unavailable
%                         true when E failed and at least one failure
%                         carries no measured value (section 3)
%     driving_analysis    15 or 16
%     gate_category       one of the five categories above
%     gate15, gate16      per analysis: applicable, passed, status,
%                         evaluable, refit_allowed, reasons, codes,
%                         failing_strata, failing_labels, worst, tail_only,
%                         counts, efficiency_notice, mean_not_certified (a
%                         small summary of the record in gate, for reading
%                         without the tables)
%     gate                the FULL gate record of this fit, per-quantity
%                         tables included, exactly as psyrat_gamma_difftrt_gate
%                         returned it; [] when the call failed
%     gate_seconds        wall-clock seconds of the gate call (timing output)
%     gate_cost           the gate's deterministic operation counts (G.cost)
%     decision            'accept', 'refit' or 'stop'
%     decision_reason     'gate_passed', 'refit_allowed_reasons',
%                         'early_check_failed', 'never_retried',
%                         'frozen_chain', 'early_check_unavailable',
%                         'refit_limit_reached', 'stopped_as_recorded',
%                         'declined_by_user', 'dialog_dismissed', or
%                         'postfit_error:<id>'
%     asked, answer       whether the dialog was shown, and its answer (NaN
%                         when not asked)
%     wall_cap_value      the wall-clock cap variable as read after this fit
%
%   Calling with the single argument 'decision_table' returns the table above
%   as a cell array, for documentation and tests; nothing else is done.
%
% -------------------------------------------------------------------------
%   5. RECORDING EVERY FIT OF A RUN (development only)
% -------------------------------------------------------------------------
%   WHY. The wrapper keeps one result: each fit overwrites the one before
%   it, and the saved file holds the draws of the LAST fit only. The history
%   above holds the gate record of every fit, but not its draws. The
%   validation specification needs the per-draw values of earlier fits too:
%   "The first fits of all first runs, scored whatever their gate outcome,
%   are reported beside the gated analysis" and, for each analysis, "the
%   first such fit is used" (section 5, "Which datasets contribute"), while
%   an analysis-16 run goes on refitting after the gate of analysis 15 has
%   passed. A run that ends in psyrat:modelDidNotConverge, in
%   psyrat:gammaDiffTrt:chainFailed or in psyrat:gammaDiffTrt:wallCap saves
%   nothing at all, so without a recording even its gate records are lost.
%   WHAT. When the environment variable PSYRAT_GAMMA_DIFFTRT_RECORD_DIR (the
%   variable of the recording hook of psyrat_gamma_difftrt_capture,
%   specification section 3.1, item 9) names an existing directory, each fit
%   is written there after its gate was evaluated and its decision made:
%     gamma_difftrt_fit_attempt<KK>_<NNNN>.mat       REL (the result of this
%         fit exactly as postfit received it, after psyrat_checkconv),
%         attempt (the attempt record of section 4, full gate record
%         included) and fit_info (schema, attempt, analysis, decision,
%         decision_reason, gate_end_posix_utc: the time at which the gate
%         evaluation and the decision of this fit were complete, as seconds
%         since 1970 UTC; matlab_version)
%     gamma_difftrt_fit_attempt<KK>_<NNNN>.done.mat  the MARKER, written
%         LAST and for every fit, whatever happened to the two steps
%         before it: schema (4), attempt, result_recorded, skipped_reason
%         ('' when the result was recorded, 'free_space',
%         'free_space_bound_unavailable', 'free_space_after_write', or
%         'error:<id>'), file, format,
%         variables, complete (true exactly when the recording above was
%         written whole), bytes, save_seconds, gate_end_posix_utc,
%         free_space_checked, free_space_source ('java', 'override' or
%         'none'), free_bytes_before, bytes_asked_free, format_planned,
%         bytes_estimated_recording, bytes_reserved_for_wrapper,
%         free_bytes_after (see FREE SPACE), chain_files_moved,
%         chain_files_reason, chain_files_folder (see CHAIN FILES),
%         data_file (see DATA FILE), and capture_record_files: for each
%         stratum the base name of the recording of the Stan data that the
%         capture wrote for THIS fit, as the capture stored it in the
%         result (out.gamma_difftrt_record{s}.file; '' where it wrote
%         none). The capture numbers its files by a free counter and not by
%         the fit, so this name is what ties a recording of Stan data to
%         its fit: it is the BOUND CAPTURE of the fit. A recording without
%         its marker was interrupted and must not be read.
%   The files are written under temporary names (.tmp.mat) and renamed, and
%   every partial file is deleted when a step fails, so no name ever
%   belongs to an unfinished file.
%   FREE SPACE (review 20261126-144350-370318522, finding 1). The wrapper's
%   own save of the result comes after this hook, on the same volume, and a
%   recording must never be what leaves too little room for it. Before the
%   result is written the free space of the volume is read (through the
%   Java runtime, when MATLAB has one) and compared with what the recording
%   AND the wrapper's save will need ON DISK, plus 1 GiB (local_space_rule).
%   BOTH ARE RESERVED AS MAT VERSION 7.3 (review 20261126-204417-8432331169,
%   finding 1): the wrapper saves with MATLAB's configured default format
%   (psyrat_save_result, step 1), which can be version 7.3, and falls back
%   to version 7.3 above 2 GB; and version 7.3 is the larger format for the
%   product's layout: 378 bytes per stored scalar on disk were measured on
%   2026-11-20 against 112 to 128 in memory, so the rule counts 3.5 bytes
%   on disk per byte in memory (version 7 needs at most about the bytes in
%   memory). The recording itself is still WRITTEN in version 7 below 2^31
%   bytes in memory; it is only reserved as 7.3. THE WRAPPER SAVES MORE
%   THAN REL: the finalized psyrat_data, whose rel is this result plus what
%   psyrat_gamma_difftrt_finalize adds, beside the run's preferences and
%   input table. The payload is bounded from above, in memory, by
%     1.25 x REL  the sensitivity record finalize adds (27 doubles, 216
%                 bytes, per draw and stratum; psyrat_gamma_difftrt_
%                 sensitivity, SIZE) against at least 33 stored cells of
%                 112 or more bytes each per draw in REL (one moderator,
%                 about 3,700 bytes): under 6 percent, rounded up to 25
%   + 3 x the attempt record  the refit history finalize stores holds the
%                 gate record of every fit, at most three (the policy's
%                 iteration ladder), each about the size of this fit's
%                 attempt record
%   + 512 MiB     the certificate and qualification records (kilobytes),
%                 the preferences, and the input table (about 300 bytes a
%                 row in memory with its text columns; the largest
%                 validation design, reference size, has about 118,000
%                 rows, some 35 MB)
%   When the bound cannot be formed (a size or the free space is not a
%   finite number: no Java runtime, or a size that whos could not give),
%   the result is NOT recorded ('free_space_bound_unavailable'). It never
%   asks for less than the rule it replaced (twice the size in memory plus
%   1 GiB). When the room is
%   short, the result is not recorded (skipped_reason 'free_space'), a
%   small .skipped.txt and the marker say so, and the fit proceeds.
%   NOT RESERVED ACROSS RUNS (finding 2 of the same review, stated and not
%   changed): two runs in parallel on one volume each read the free space
%   without reserving it, so both can pass the check and together leave too
%   little room for the two wrapper saves. Reserving space across runs is
%   the campaign's launch requirement (enough free space for every run it
%   starts, recordings and wrapper saves together), not this hook's. When
%   version 7 leaves a variable out after all, the space for version 7.3 is
%   checked again before it is written. After the recording is written the
%   free space is read again: if what remains is less than the wrapper's
%   save and 1 GiB, the recording is deleted again ('free_space_after_write')
%   and the fit proceeds. The environment variable
%   PSYRAT_GAMMA_DIFFTRT_RECORD_FREE_BYTES, when it holds a number, is used
%   in place of the free space the volume reports (a TEST SEAM; the
%   validation driver clears it for its runs, and the marker says
%   'override'). psyrat_gamma_difftrt_postfit('record_space_rule',Q), Q a
%   struct with result_bytes, other_bytes and free_bytes, returns the rule's
%   numbers and decision without recording anything, so that the rule can
%   be tested at sizes no test can hold in memory.
%   DATA FILE (review 20261126-144350-370318522, finding 3). Every fit of a
%   run writes the same data file name (temp.data.R in the engine's CmdStan
%   folder), so after a refit the bytes an earlier fit's sampler read are
%   gone. The hook therefore hashes that file for THIS fit, as the first
%   thing it does after the gate evaluation and the decision of the fit
%   (before the result is written): the file is the one the bound capture's
%   recording names (cmdstan_params.data.file), and the marker's data_file
%   holds schema, available, capture_record (the bound capture's base
%   name), file, bytes, sha256, hashed_posix_utc and reason ('' or why the
%   file was not hashed: 'no_bound_capture', 'capture_recording_missing',
%   'capture_recording_unreadable:<id>', 'data_file_not_named',
%   'data_file_missing', 'data_file_unreadable', 'error:<id>'). The bytes
%   are those the sampler read only if nothing wrote the file between the
%   sampler's launch and this point; within one run the next fit starts
%   after this hook, so that holds when no other process uses the same
%   CmdStan folder (the validation campaign gives every run its own HOME).
%   CHAIN FILES. Before the marker is written, and whether or not the
%   result was recorded (a rename needs no space), the CmdStan chain files
%   of this fit are MOVED (rename on one volume, never a copy) into
%   <directory>/chains/attempt<KK>/, with chains.json listing each file's
%   base name, size and chain number, so that a reader outside MATLAB can
%   compare the stored draws with the files the sampler wrote, for every
%   fit and not only the last (every fit writes the same file names, so a
%   refit overwrites the files of the fit before it). The marker says
%   whether they were moved and, if not, why (chain_files_reason; the
%   reason 'list_not_written' means the files WERE moved and chains.json
%   could not be written beside them).
%   WHAT IS TAKEN FROM THE ENGINE'S CMDSTAN FOLDER, AND WHAT IS NOT: the
%   chain files of THIS fit, identified by the names and sizes its capture
%   recorded, and nothing else. The data file, the compiled model, the
%   program text and every file of another fit or run stay where they are.
%   Where the files are: in the ENGINE'S CmdStan output folder, which
%   psyrat_computevarcomp resolves ("cmdstan_model_dir =
%   psyrat_resolve_cmdstan_output_dir(cmdstanoutdir)": this run's own folder
%   in HOME/Desktop/PsyRAT_CmdStan, which the wrapper gives, or PsyRAT_CmdStan
%   in the current folder when HOME has no Desktop) and hands to MatlabStan as its
%   working folder ("'working_dir', cmdstan_model_dir"); MatlabStan names
%   each chain file by its full path in that folder (StanModel:
%   fullfile(self.working_dir,...)). They are NOT in the scratch folder
%   psyrat_stan_<name> that the wrapper creates in the save folder and
%   removes. The wrapper leaves this run's CmdStan folder in place while a
%   recording is on (it deletes it after the save otherwise); without this
%   hook a refit of the run would still overwrite them. The result
%   holds base names only, and the capture's recording of the fit holds
%   the full paths. The move therefore succeeds only when the CmdStan
%   folder and the recording directory are on ONE VOLUME; on two volumes
%   the rename fails, nothing is moved, and no chains folder is left.
%   NOTHING READS THEM AFTER THIS POINT on a 15/16 path: the engine has
%   returned (extraction, the capture's reading of the timing lines, the
%   stansummary call of the convergence table and psyrat_storeconv all run
%   inside it, before psyrat_checkconv and this
%   function); the wrapper's code after this call works on RELout (the
%   divergence total, the trace-plot branch, which psyrat_checktraceplots
%   serves from the result and which runs for analysis 'ic' only, the
%   doubling block); a refit makes CmdStan write the same names anew; and
%   after the loop finalize, save and the run-configuration sidecar read
%   no chain file. Files are moved only when the capture's recorded names
%   and sizes match what is on disk and the result has one stratum; see
%   local_move_chain_files. ONLY THE BOUND CAPTURE IS USED: the recording
%   of Stan data the result of THIS fit names. When the result names none,
%   nothing is moved (chain_files_reason 'no_bound_capture'): the newest
%   capture recording in the directory is never taken in its place,
%   because it can be another fit's or another run's, whose chain files
%   may have the same base names and sizes (review
%   20261126-144350-370318522, finding 2).
%   <KK> is the number of the fit in the run and <NNNN> the first free
%   counter, so nothing is ever overwritten. The file is written in the
%   format FREE SPACE plans: version 7, the format the wrapper uses for the
%   result itself, unless a variable holds 2^31 bytes or more in memory,
%   and then version 7.3. Version 7 cannot hold a variable of 2 GB or more
%   and only warns when asked to; the variables of the written file are
%   therefore listed, and when one is missing the file is written again in
%   version 7.3 (after the space for it was checked again).
%   WHAT IT DOES NOT DO. It changes nothing in RELOUT or GSTATE, so the
%   saved result is the same with and without it (the saved result already
%   states that the recording directory was in use:
%   out.gamma_difftrt_record{s}.requested, written by the capture). It draws
%   no random number, reads no clock that the fit uses, and never throws: a
%   failed recording leaves a marker that says so (complete false, with the
%   reason) and no file that could be read as a recording, and the run goes
%   on. Its cost is one more save of the result per fit, between the gate of
%   one fit and the
%   start of the next: disk, and wall-clock time that a measurement of the
%   run from outside includes. The marker holds that time (save_seconds) so
%   that a reader can take it out again. The chain files it moves are files
%   the next fit in the same CmdStan folder would have overwritten; moved,
%   they stay on disk (their sizes are in chains.json) until whoever set
%   the directory removes them, and the CmdStan folder no longer holds the
%   chain files of the run's last fit. It goes beyond the hook of
%   specification section 3.1, item 9, which records the Stan data and the
%   sampler arguments; it is not one of the development-only inputs of item
%   8 (it changes nothing that is fitted), and the interactive path does
%   not refuse it.
%
%   No random number is drawn and nothing is kept between calls. Nothing is
%   written to disk, and no file is moved, unless the recording directory of
%   section 5 is set.
%
%   See also PSYRAT_GAMMA_DIFFTRT_PREFIT, PSYRAT_GAMMA_DIFFTRT_FINALIZE,
%   PSYRAT_GAMMA_DIFFTRT_GATE, PSYRAT_GAMMA_DIFFTRT_POLICY, PSYRAT_RERUNCHECK.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

gamma_rerun = [];
if nargin == 1 && ischar(RELout) && strcmp(RELout,'decision_table')
    RELout = local_decision_table();
    return
end
if nargin == 2 && ischar(RELout) && strcmp(RELout,'record_space_rule')
    %The free-space rule of the recording hook, on its own (header, section
    %5, FREE SPACE): what the recording and the wrapper's save are taken to
    %need on disk for a result of the given size in memory, and whether a
    %volume with the given free bytes would record. Nothing is written.
    Q = gstate;
    RELout = local_space_rule(double(Q.result_bytes),double(Q.other_bytes),false);
    RELout.free_bytes = double(Q.free_bytes);
    [RELout.records,RELout.skip_reason] = local_space_decision(RELout,RELout.free_bytes);
    gstate = [];
    return
end
if nargin < 2
    gstate = [];
end
if nargin < 3 || isempty(interactive)
    interactive = true;
end

%--- 1. The predicate against the fit, both directions --------------------
[is1516,fitted_name] = local_is_gamma1516(RELout);
if isempty(gstate)
    if is1516
        error('psyrat:gammaDiffTrt:predicateMismatch', ...
            ['The fitted result is Gamma analysis %d, but the pre-fit check ' ...
            '(psyrat_gamma_difftrt_selected) did not select it, so the run was ' ...
            'fitted without the shipped sampler setting and the bounded refit ' ...
            'policy of analyses 15/16. Nothing was saved. This is an internal ' ...
            'inconsistency: psyrat_gamma_difftrt_selected no longer mirrors the ' ...
            'analysis resolver of psyrat_computevarcomp. Please report it.'], ...
            local_number_of(fitted_name));
    end
    return
end
expected_name = local_get(gstate,'analysis_name','');
if ~is1516 || ~strcmp(fitted_name,expected_name)
    shown = fitted_name;
    if isempty(shown)
        shown = '(no analysis name)';
    end
    error('psyrat:gammaDiffTrt:predicateMismatch', ...
        ['The pre-fit check (psyrat_gamma_difftrt_selected) selected Gamma ' ...
        'analysis %d (%s), but the engine fitted ''%s'' (family ''%s''). The ' ...
        'shipped setting and the refit policy of analyses 15/16 were applied to ' ...
        'another design. Nothing was saved. This is an internal inconsistency: ' ...
        'psyrat_gamma_difftrt_selected no longer mirrors the analysis resolver ' ...
        'of psyrat_computevarcomp. Please report it.'], ...
        local_number_of(expected_name), expected_name, shown, ...
        local_text(local_get(RELout,'family','')));
end

%--- 2 and 3. Gate, decision, record ---------------------------------------
P = psyrat_gamma_difftrt_policy();
analysis = local_number_of(expected_name);
prior = local_get(gstate,'attempts',[]);
k = numel(prior) + 1;
doublings_done = k - 1;
rec = local_empty_attempt();
rec.attempt = k;
rec.driving_analysis = analysis;
rec.wall_cap_value = strtrim(getenv('PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS'));
G = [];
timing = [];
try
    %What the engine stamped on the result (psyrat_computevarcomp, "REL.niter
    %= niter" and the lines after it).
    rec.num_warmup = local_get(RELout,'nwarmup',[]);
    rec.num_samples = local_get(RELout,'nsampling',[]);
    rec.nchains = local_get(RELout,'nchains',[]);
    rec.seed = local_get(RELout,'seed',[]);
    rec.sampler_args = local_sampler_args(RELout);
    rec.nstrata = local_nstrata(RELout);
    [rec.early_check_passed,rec.early_check_invalid] = local_early_check(RELout);
    %The third state of the early check (header, section 3): failed, and at
    %least one failure has no measured value.
    rec.early_check_unavailable = ~rec.early_check_passed && local_early_unavailable(RELout);

    %The gate, once. It never throws by contract; the try/catch below keeps
    %a broken gate from discarding a finished fit.
    fprintf(['\nGamma analysis %d, fit %d: evaluating the convergence and precision ' ...
        'gate at the default selection (this can take a few minutes for many ' ...
        'participants).\n'], analysis, k);
    gate_error = '';
    try
        [G,timing] = psyrat_gamma_difftrt_gate(RELout,[]);
    catch gerr
        G = [];
        timing = [];
        gate_error = local_id(gerr);
    end
    gstate.gate_calls = local_get(gstate,'gate_calls',0) + 1;
    rec.gate = G;
    rec.gate15 = local_gate_summary(G,'analysis15');
    rec.gate16 = local_gate_summary(G,'analysis16');
    rec.gate_seconds = local_seconds(timing);
    rec.gate_cost = local_get(G,'cost',struct());
    driving = sprintf('analysis%d',analysis);
    [category,codes] = local_category(G,driving,P,gate_error);
    rec.gate_category = category;

    %The decision (table in the header).
    budget_left = doublings_done < P.refit.max_doublings;
    E = rec.early_check_passed;
    eligible = false;
    switch category
        case 'passed'
            if E
                rec.decision = 'accept';
                rec.decision_reason = 'gate_passed';
            else
                eligible = true;
                rec.decision_reason = 'early_check_failed';
            end
        case 'failed_allowed'
            eligible = true;
            rec.decision_reason = 'refit_allowed_reasons';
        case 'failed_frozen'
            %A frozen stretch of a chain (owner ruling 2 of 2026-11-20):
            %never refitted, and the record says why in its own words.
            rec.decision = 'stop';
            rec.decision_reason = 'frozen_chain';
        otherwise
            rec.decision = 'stop';
            rec.decision_reason = 'never_retried';
    end
    why = local_reason_text(category,codes,E,rec.early_check_invalid);
    %AN EARLY CHECK THAT FAILED THROUGH AN UNAVAILABLE OR NONFINITE
    %DIAGNOSTIC IS NEVER RETRIED, in either refit-eligible branch above (a
    %passed gate with a failed early check, and a gate that failed only
    %through allowed criteria). Doubling the iterations cannot supply a
    %diagnostic that is missing, so such a run would spend up to two refits
    %(hours, for analysis 16) for nothing and end as 'refit_limit_reached',
    %or, worse, come out qualified after a refit although the policy ends
    %the run of an unavailable diagnostic as unqualified. Only a fit that is
    %still eligible is touched, so the gate's own stops keep their reasons.
    if eligible && rec.early_check_unavailable
        eligible = false;
        rec.decision = 'stop';
        rec.decision_reason = 'early_check_unavailable';
        why = [why '; an early-check diagnostic is unavailable or not finite, ' ...
            'which a refit cannot supply'];
    end
    nextw = local_double(rec.num_warmup);
    nexts = local_double(rec.num_samples);
    if eligible && ~budget_left
        rec.decision = 'stop';
        rec.decision_reason = 'refit_limit_reached';
        fprintf(['\nGamma analysis %d, fit %d: %s. The %d refits this analysis allows ' ...
            'have been made, so no further refit is made. When the result is saved, ' ...
            'it is marked unqualified with these reasons.\n'], analysis, k, why, ...
            P.refit.max_doublings);
    elseif eligible && local_recorded_stop(gstate,k)
        %A REPLAY of a run whose user declined the refit offered after this
        %fit (or dismissed its dialog): stop here, without a dialog, so that
        %the replay ends at the recorded final fit. Reached only for a fit
        %that is refit-eligible with a doubling left, so every rule that
        %stops a run earlier has already applied (header, section 3).
        rec.decision = 'stop';
        rec.decision_reason = 'stopped_as_recorded';
        fprintf(['\nGamma analysis %d, fit %d: %s. A refit would be allowed, but this ' ...
            'run replays a recorded run whose user stopped it after fit %d, so no ' ...
            'refit is made and the replay ends where that run ended. When the result ' ...
            'is saved, it is marked unqualified with these reasons.\n'], ...
            analysis, k, why, local_double(local_get(gstate,'stop_after_fit',NaN)));
    elseif eligible
        %The counts the wrapper's doubling block will give the next fit: both
        %counts times the policy's factor, and nothing else (local_next_counts).
        [nw,ns] = local_next_counts(nextw,nexts,P.refit.iteration_factor);
        rule = 'both counts of this fit doubled';
        refit_text = sprintf(['refit %d of at most %d, with %s warmup and %s sampling ' ...
            'iterations (%s) and the same seed'], k, P.refit.max_doublings, ...
            local_count(nw), local_count(ns), rule);
        if interactive
            %Say why before the existing dialog, whose fixed text speaks of
            %chains that did not converge.
            fprintf(['\nGamma analysis %d, fit %d: %s. More iterations may cure this. ' ...
                'The next dialog asks whether to make %s. Its words say that the ' ...
                'chains did not converge; the reason is the one given here.\n'], ...
                analysis, k, why, refit_text);
            rec.asked = true;
            [rec.answer,dismissed] = local_ask();
            if isequal(rec.answer,1)
                rec.decision = 'refit';
            else
                rec.decision = 'stop';
                if dismissed
                    rec.decision_reason = 'dialog_dismissed';
                else
                    rec.decision_reason = 'declined_by_user';
                end
                fprintf(['\nGamma analysis %d: refit declined. When the result is saved, ' ...
                    'it is marked unqualified with the reasons above.\n'], analysis);
            end
        else
            rec.decision = 'refit';
            fprintf('\nGamma analysis %d, fit %d: %s. Making %s.\n', ...
                analysis, k, why, refit_text);
        end
    elseif strcmp(rec.decision,'stop')
        %The authority the line names. The never-retried reasons are those
        %of the release specification, section 3.3. A frozen chain is not in
        %that text: owner ruling 2 of 2026-11-20 made the rule. Neither is
        %an unavailable early check.
        authority = 'release specification, section 3.3';
        if strcmp(rec.decision_reason,'frozen_chain')
            authority = 'owner ruling 2 of 2026-11-20';
        elseif strcmp(rec.decision_reason,'early_check_unavailable')
            %Not a sentence of section 3.3: the refit policy's rule for an
            %unavailable diagnostic of the gate, applied to the early check
            %(a reading; header, section 3).
            authority = ['the refit policy''s rule for an unavailable diagnostic, ' ...
                'applied to the early check'];
        end
        fprintf(['\nGamma analysis %d, fit %d: %s. More iterations do not cure this ' ...
            '(%s), so no refit is made. When the ' ...
            'result is saved, it is marked unqualified with these reasons.\n'], ...
            analysis, k, why, authority);
    else
        fprintf(['\nGamma analysis %d, fit %d: the convergence and precision gate ' ...
            'passed at the default selection.\n'], analysis, k);
    end
catch perr
    %An unexpected error here must not discard a finished fit: stop, and
    %let the record say why. The finalize step marks the result unqualified.
    rec.gate_category = 'unevaluable';
    rec.decision = 'stop';
    rec.decision_reason = ['postfit_error:' local_id(perr)];
    fprintf(['\nGamma analysis %d, fit %d: the refit decision could not be made ' ...
        '(%s); no refit is made, and the result is marked unqualified.\n'], ...
        analysis, k, local_id(perr));
end

%Store the record of this fit, its full gate record included. final_gate is
%the same array as rec.gate (MATLAB copies on write, so no second copy is
%made in memory); finalize does not save it a second time.
if isempty(prior)
    gstate.attempts = rec;
else
    gstate.attempts(end+1) = rec;
end
gstate.final_gate = G;
gstate.final_gate_timing = timing;
gstate.final_decision = rec.decision;

%Development-only recording of this fit (validation instrumentation; see
%local_record_fit and section 5 of the header). It runs after the record
%and the decision are complete, reads RELout and rec, writes into neither,
%draws no random number, and never throws. Without the environment variable
%it returns at its first test.
local_record_fit(RELout,rec,k,analysis);

switch rec.decision
    case 'accept'
        gamma_rerun = [];
    case 'refit'
        gamma_rerun = 1;
    otherwise
        gamma_rerun = 0;
        %The generic branch prints these two lines for a converged fit and is
        %skipped here, so print them for a fit whose early check passed.
        if rec.early_check_passed
            try
                scope_lines = psyrat_diagnostic_lines(RELout);
                if numel(scope_lines) >= 2
                    fprintf('\n%s\n%s\n',scope_lines{1},scope_lines{2});
                end
            catch
                %a disclosure line is never worth stopping a saved fit for
            end
        end
end
end

% =========================================================================
% Classification
% =========================================================================

function [tf,name] = local_is_gamma1516(REL)
%True for a Gamma result of analysis 15 or 16. NAME is REL.analysis when it
%is text, else ''.
tf = false;
name = '';
if ~(isstruct(REL) && isscalar(REL))
    return
end
if isfield(REL,'analysis') && (ischar(REL.analysis) || (isstring(REL.analysis) && isscalar(REL.analysis)))
    name = char(REL.analysis);
end
fam = '';
if isfield(REL,'family') && (ischar(REL.family) || (isstring(REL.family) && isscalar(REL.family)))
    fam = lower(char(REL.family));
end
tf = strcmp(fam,'gamma') && any(strcmp(name,{'ic_diff_dynrel_trt','ic_diff_dynrel_sserrvar_trt'}));
end

function n = local_number_of(name)
%15 or 16 from the engine's analysis name; NaN for anything else.
switch name
    case 'ic_diff_dynrel_trt'
        n = 15;
    case 'ic_diff_dynrel_sserrvar_trt'
        n = 16;
    otherwise
        n = NaN;
end
end

function [category,codes] = local_category(G,driving,P,gate_error)
%The four categories of the header, for the driving analysis.
codes = {};
if ~isempty(gate_error) || ~isstruct(G) || ~isscalar(G) || ~isfield(G,driving) || ...
        ~isstruct(G.(driving)) || ~isscalar(G.(driving))
    category = 'unevaluable';
    if isempty(gate_error)
        codes = {'gate_record_unreadable'};
    else
        codes = {['building_block_error:postfit_gate_call:' gate_error]};
    end
    return
end
A = G.(driving);
codes = local_cellstr(local_get(A,'codes',{}));
passed = isequal(local_get(A,'passed',false),true);
evaluable = isequal(local_get(A,'evaluable',false),true);
if passed && ~evaluable
    %"Nothing unavailable counts as a pass" (3.2): a record that says passed
    %but could not be evaluated is not trusted.
    category = 'unevaluable';
    codes = [codes {'gate_record_inconsistent:passed_not_evaluable'}];
elseif passed && strcmp(driving,'analysis16') && ~local_trusted_pass(G,'analysis15')
    %The analysis-16 set contains the analysis-15 set (3.2), so a 16 pass
    %whose 15 gate did not pass, or was not evaluable, is inconsistent.
    category = 'unevaluable';
    codes = [codes {'gate_record_inconsistent:analysis16_passed_analysis15_not'}];
elseif passed
    category = 'passed';
elseif ~evaluable
    category = 'unevaluable';
elseif isequal(local_get(A,'refit_allowed',false),true)
    %The gate says every failure is on the allowed list. The policy is the
    %authority; check the codes against it again.
    if ~isempty(codes) && all(ismember(codes,P.refit.allowed_reasons)) && ...
            ~any(ismember(codes,P.refit.never_retried_reasons))
        category = 'failed_allowed';
    else
        category = 'failed_never';
        codes = [codes {'postfit_codes_not_on_allowed_list'}];
    end
else
    category = 'failed_never';
end
%A FROZEN STRETCH OF A CHAIN has a category of its own (header). The gate
%puts 'frozen_chain' on the never-retried list, so a fit that carries it
%arrives here as failed_never, whatever else failed; it is renamed so that
%the decision reason can say what happened. 'frozen_chain' is the gate's
%reason code for its sampler criterion c_frozen (psyrat_gamma_difftrt_gate,
%REASON CODES); the run length it applies is the policy's and is not
%repeated here.
%Pre-freeze review, A2: "whatever else failed" includes a record that is
%also UNEVALUABLE (another stratum, or the same one, has a stratum reason or
%unavailable sampler data), which the branches above class 'unevaluable';
%before this review such a fit kept that category, and its decision reason
%was 'never_retried' although a chain was frozen. It is renamed too. THE
%DECISION IS UNCHANGED in every case: the caller's switch gives both
%'unevaluable' and 'failed_frozen' decision 'stop' with eligible false;
%every later branch of the decision (early check unavailable, refit limit,
%recorded stop, refit, dialog) is reached only when eligible is true; and
%finalize reads the category only to ask whether it is 'passed', which
%neither is. What changes is decision_reason ('frozen_chain' instead of
%'never_retried'), the console wording and the displayed category. The
%early return above (no readable record, or a failed gate call) carries no
%gate codes and is not affected.
if any(strcmp(category,{'failed_never','unevaluable'})) && any(strcmp(codes,'frozen_chain'))
    category = 'failed_frozen';
end
end

function tf = local_trusted_pass(G,which)
%True when G.(which) says passed AND evaluable.
tf = isstruct(G) && isscalar(G) && isfield(G,which) && isstruct(G.(which)) && ...
    isscalar(G.(which)) && isequal(local_get(G.(which),'passed',false),true) && ...
    isequal(local_get(G.(which),'evaluable',false),true);
end

function [w,s] = local_next_counts(w,s,factor)
%The counts the NEXT fit will use: both counts of this fit times FACTOR, the
%policy's refit.iteration_factor (two: a doubling), and nothing else. The
%wrapper's doubling block (WARP, "if rerun == 1") multiplies both counts by
%a literal 2 and skips its generic 1,000-iteration floor for a Gamma 15/16
%run, so the two agree as long as the policy's factor is 2. This copy
%exists only for the console line; TestGammaDifftrtRefitPolicy pins the
%factor and pins that the line agrees with the counts the engine then
%receives, also for counts so small that the generic floor would have
%changed them. NaN in gives NaN out.
w = factor * w;
s = factor * s;
end

function tf = local_recorded_stop(gstate,k)
%True when this run replays a recorded run whose user stopped it after fit
%n (GSTATE.stop_after_fit, set by psyrat_gamma_difftrt_prefit from the
%replayed sidecar) and fit k has reached n. Anything that is not a positive
%whole number means "no recorded stop".
v = local_get(gstate,'stop_after_fit',[]);
tf = isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v >= 1 && ...
    v == round(v) && k >= v;
end

function tf = local_early_unavailable(REL)
%True when the FAILED early check of psyrat_checkconv has at least one
%failure that carries no measured value (header, section 3). The answer is
%re-derived from the convergence tables with the rules of psyrat_checkconv
%itself, table by table, because its list out.conv.invalid merges the
%tables of all strata by name and so cannot say in WHICH table a name
%failed or how. Called only for a check that failed, and FAIL-CLOSED: when
%the tables cannot be read as psyrat_checkconv reads them, the answer is
%true, and the run is not refitted.
tf = true;
try
    tables = REL.out.conv.data;
    %Normalized exactly as psyrat_checkconv does: one table, or a cell that
    %holds one table per fit.
    if isempty(tables)
        return                           %no table: failed with nothing listed
    elseif iscell(tables) && all(cellfun(@iscell,tables(:)))
        tables = reshape(tables,1,[]);
    else
        tables = {tables};
    end
    for t = 1:numel(tables)
        tbl = tables{t};
        if ~iscell(tbl) || size(tbl,1) < 2 || size(tbl,2) < 3
            return                       %'diagnostics_unavailable'
        end
        m = psyrat_diagnostic_metadata(tbl);
        names = tbl(2:end,1);
        valid = cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)),names);
        if ~all(valid)
            return                       %a row without a name
        end
        names = cellfun(@char,names,'UniformOutput',false);
        if ~isempty(setdiff(m.expected_names,names))
            return                       %an expected name has no row
        end
        assessed = 0;
        for j = 2:size(tbl,1)
            ess = tbl{j,2};
            rhat = tbl{j,3};
            if ~isnumeric(ess) || ~isnumeric(rhat) || ~isscalar(ess) || ~isscalar(rhat)
                return                   %'malformed_diagnostic_row'
            end
            if isreal(ess) && isreal(rhat) && isnan(ess) && isnan(rhat) && ...
                    any(strcmp(names{j - 1},m.permitted_constants))
                continue                 %a constant the model contract names
            end
            assessed = assessed + 1;
            if ~isreal(ess) || ~isreal(rhat) || ~isfinite(ess) || ~isfinite(rhat)
                return                   %a row without a measured value
            end
            if rhat <= 0 || ess < 0
                %Finite, and impossible: R-hat is a ratio of standard
                %deviations and an effective sample size is a count, so
                %neither can be negative, and R-hat cannot be zero. Such a
                %number fails psyrat_checkconv, but it is not a measurement
                %that more draws could move to the right side of a
                %threshold. (No known source writes one.)
                return
            end
        end
        if assessed == 0
            return                       %nothing assessed: nothing listed
        end
    end
    %Every table was read and every assessed row holds a finite R-hat and a
    %finite effective sample size: the check failed through measured values.
    tf = false;
catch
    tf = true;
end
end

function [E,invalid] = local_early_check(REL)
%The verdict of psyrat_checkconv: converged == 1, and its list of failures.
E = false;
invalid = {};
if isfield(REL,'out') && isstruct(REL.out) && isscalar(REL.out) && ...
        isfield(REL.out,'conv') && isstruct(REL.out.conv) && isscalar(REL.out.conv)
    c = REL.out.conv;
    E = isfield(c,'converged') && isequal(c.converged,1);
    if isfield(c,'invalid')
        invalid = local_cellstr(c.invalid);
    end
end
end

function S = local_gate_summary(G,which)
%The per-analysis summary of one gate record (no per-quantity tables).
names = {'applicable','passed','status','evaluable','refit_allowed','reasons', ...
    'codes','failing_strata','failing_labels','worst','tail_only','counts', ...
    'efficiency_notice','mean_not_certified'};
S = struct();
for k = 1:numel(names)
    S.(names{k}) = [];
end
S.applicable = false;
S.passed = false;
S.status = 'unavailable';
if isstruct(G) && isscalar(G) && isfield(G,which) && isstruct(G.(which)) && isscalar(G.(which))
    A = G.(which);
    for k = 1:numel(names)
        if isfield(A,names{k})
            S.(names{k}) = A.(names{k});
        end
    end
end
end

function n = local_nstrata(REL)
%The number of fitted strata, counted as the gate counts them
%(numel(REL.out.labels)); NaN when it cannot be read.
n = NaN;
if isfield(REL,'out') && isstruct(REL.out) && isscalar(REL.out) && ...
        isfield(REL.out,'labels') && iscell(REL.out.labels)
    n = numel(REL.out.labels);
end
end

function args = local_sampler_args(REL)
%Per stratum, the sampler arguments the capture recorded.
args = {};
if isfield(REL,'out') && isstruct(REL.out) && isscalar(REL.out) && ...
        isfield(REL.out,'sampler_diag') && iscell(REL.out.sampler_diag)
    D = REL.out.sampler_diag;
    args = cell(1,numel(D));
    for s = 1:numel(D)
        if isstruct(D{s}) && isscalar(D{s}) && isfield(D{s},'args')
            args{s} = D{s}.args;
        end
    end
end
end

% =========================================================================
% Interaction and text
% =========================================================================

function [answer,dismissed] = local_ask()
%The wrapper's own dialog, read exactly as the wrapper reads it in its
%generic interactive branch (psyrat_computevarcompwarp, "psyrat_reruncheck;").
%A dialog that is already gone is "do not rerun" (council G13).
dismissed = false;
psyrat_reruncheck;
psyrat_gui = findobj('Tag','psyrat_gui');
if isempty(psyrat_gui)
    answer = 0;
    dismissed = true;
else
    answer = guidata(psyrat_gui);
    close(psyrat_gui);
    delete(psyrat_gui);
end
if ~(isnumeric(answer) && isscalar(answer))
    answer = 0;
end
answer = double(answer);
end

function txt = local_reason_text(category,codes,E,invalid)
%One clause that states the actual reason.
early = '';
if ~E
    early = sprintf('the early-workflow R-hat/ESS check failed (%s)', ...
        local_list(invalid,'no entry listed'));
end
switch category
    case 'passed'
        txt = [early ', although the convergence and precision gate passed'];
    case 'failed_allowed'
        txt = sprintf(['the convergence and precision gate failed only through ' ...
            'criteria a refit may cure (%s)'], local_list(codes,'no code listed'));
    case {'failed_never','failed_frozen'}
        txt = sprintf(['the convergence and precision gate failed through criteria ' ...
            'that are never retried (%s)'], local_list(codes,'no code listed'));
    otherwise
        txt = sprintf('the convergence and precision gate could not be evaluated (%s)', ...
            local_list(codes,'no reason recorded'));
end
if ~E && ~strcmp(category,'passed')
    txt = [early '; ' txt];
end
end

function txt = local_list(c,none)
%At most six entries, then a count of the rest.
c = local_cellstr(c);
if isempty(c)
    txt = none;
    return
end
show = c(1:min(6,numel(c)));
txt = strjoin(show,', ');
if numel(c) > 6
    txt = sprintf('%s, and %d more',txt,numel(c) - 6);
end
end

function txt = local_count(n)
%An iteration count with a thousands separator.
if isnumeric(n) && isscalar(n) && isfinite(n) && n == round(n) && n >= 0
    txt = sprintf('%d',n);
    k = numel(txt) - 3;
    while k > 0
        txt = [txt(1:k) ',' txt(k+1:end)];
        k = k - 3;
    end
else
    txt = '(unknown)';
end
end

% =========================================================================
% Small helpers
% =========================================================================

function rec = local_empty_attempt()
%The one template of an attempt record; every element of gstate.attempts is
%built from it, so the struct array always concatenates.
rec = struct('attempt',NaN,'num_warmup',[],'num_samples',[],'nchains',[], ...
    'seed',[],'sampler_args',{{}},'early_check_passed',false, ...
    'early_check_invalid',{{}},'driving_analysis',NaN,'gate_category','', ...
    'gate15',struct(),'gate16',struct(),'gate_seconds',NaN, ...
    'gate_cost',struct(),'decision','','decision_reason','', ...
    'asked',false,'answer',NaN,'wall_cap_value','','gate',[],'nstrata',NaN, ...
    'early_check_unavailable',false);
end

function T = local_decision_table()
%The decision table of the header, as data. Column 2 is the early check:
%'pass', 'fail' (failed through measured values only), 'unavailable' (failed
%with at least one failure that has no measured value), 'pass_or_fail'
%(either of the first two), or 'any'. The recorded stop of a replay is not
%in the table: it applies only where the table says refit_eligible.
T = { ...
    'gate',           'early_check', 'doublings_below_limit', 'doublings_at_limit'; ...
    'passed',         'pass',        'accept',                'accept'; ...
    'passed',         'fail',        'refit_eligible',        'stop:refit_limit_reached'; ...
    'passed',         'unavailable', 'stop:early_check_unavailable', 'stop:early_check_unavailable'; ...
    'failed_allowed', 'pass_or_fail','refit_eligible',        'stop:refit_limit_reached'; ...
    'failed_allowed', 'unavailable', 'stop:early_check_unavailable', 'stop:early_check_unavailable'; ...
    'failed_never',   'any',         'stop:never_retried',    'stop:never_retried'; ...
    'failed_frozen',  'any',         'stop:frozen_chain',     'stop:frozen_chain'; ...
    'unevaluable',    'any',         'stop:never_retried',    'stop:never_retried'};
end

function v = local_get(s,name,default)
v = default;
if isstruct(s) && isscalar(s) && isfield(s,name)
    v = s.(name);
end
end

function c = local_cellstr(v)
%Text entries of V as a 1-by-n cellstr; anything else is dropped.
c = {};
if ischar(v)
    c = {v};
elseif isstring(v)
    c = cellstr(v(:)');
elseif iscell(v)
    keep = cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)),v);
    c = cellfun(@char,v(keep),'UniformOutput',false);
    c = reshape(c,1,[]);
end
end

function t = local_seconds(timing)
t = NaN;
if isstruct(timing) && isscalar(timing) && isfield(timing,'seconds') && ...
        isstruct(timing.seconds) && isfield(timing.seconds,'total') && ...
        isnumeric(timing.seconds.total) && isscalar(timing.seconds.total)
    t = double(timing.seconds.total);
end
end

function d = local_double(v)
d = NaN;
if isnumeric(v) && isscalar(v)
    d = double(v);
end
end

function txt = local_text(v)
if ischar(v)
    txt = v;
elseif isstring(v) && isscalar(v)
    txt = char(v);
else
    txt = '';
end
end

function id = local_id(err)
id = err.identifier;
if isempty(id)
    id = 'no_identifier';
end
end

% =========================================================================
% Development-only recording of every fit (header, section 5)
% =========================================================================

function local_record_fit(REL,rec,k,analysis)
%Write this fit and its attempt record to the recording directory, when one
%is set, move the fit's chain files there, and write the marker that says
%what was done. Never throws, changes none of its inputs, and draws no
%random number. See section 5 of the header for the files and their purpose.
try
    dirname = strtrim(getenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR'));
    if isempty(dirname) || ~isfolder(dirname)
        %Not requested (every ordinary run), or the directory is missing.
        %The capture already records a missing directory in the result
        %(out.gamma_difftrt_record{s}.reason = 'directory_missing').
        return
    end
catch
    return
end
%save can raise a warning (the 2 GB limit of version 7). The last warning
%is global state that a caller may read, so it is put back afterward.
[lastmsg,lastid] = lastwarn;
base = '';
file = '';
tmpfile = '';
%What the marker will say. It is written last and in every case.
%Schema 4 (review 20261126-144350-370318522, findings 1 to 3): the fields of
%FREE SPACE and DATA FILE were added, and chain files are moved only for the
%bound capture.
D = struct('schema',4,'attempt',k,'file','','format','','variables',{{}}, ...
    'complete',false,'result_recorded',false,'skipped_reason','', ...
    'bytes',NaN,'gate_end_posix_utc',NaN,'free_space_checked',false, ...
    'free_space_source','none','free_bytes_before',NaN,'bytes_asked_free',NaN, ...
    'format_planned','','bytes_estimated_recording',NaN,'bytes_reserved_for_wrapper',NaN, ...
    'free_bytes_after',NaN,'save_seconds',NaN, ...
    'chain_files_moved',false,'chain_files_reason','not_attempted', ...
    'chain_files_folder','','data_file',local_data_file_template('not_attempted'), ...
    'capture_record_files',{{}});

% ---- 1. the result of this fit ---------------------------------------------
try
    %The time at which the gate evaluation and the decision of this fit
    %were complete. datetime reads the system clock and no timer of the run.
    gate_end = posixtime(datetime('now','TimeZone','UTC'));
    D.gate_end_posix_utc = gate_end;
    %Which recording of Stan data the capture wrote for THIS fit.
    D.capture_record_files = local_capture_record_files(REL);
    %The data file the sampler of THIS fit read, hashed now, before the
    %result is written: the earliest point the hook reaches after the fit
    %(header, section 5, DATA FILE). Never throws.
    D.data_file = local_hash_data_file(dirname,D.capture_record_files);
    n = 1;
    base = sprintf('gamma_difftrt_fit_attempt%02d_%04d',k,n);
    while isfile(fullfile(dirname,[base '.mat'])) || isfile(fullfile(dirname,[base '.done.mat'])) || ...
            isfile(fullfile(dirname,[base '.tmp.mat'])) || isfile(fullfile(dirname,[base '.skipped.txt']))
        n = n + 1;
        base = sprintf('gamma_difftrt_fit_attempt%02d_%04d',k,n);
    end
    S = struct();
    S.REL = REL;
    S.attempt = rec;
    S.fit_info = struct('schema',1,'attempt',k,'analysis',analysis, ...
        'decision',rec.decision,'decision_reason',rec.decision_reason, ...
        'gate_end_posix_utc',gate_end,'matlab_version',version);
    needed = {'REL','attempt','fit_info'};

    %FREE SPACE (header, section 5; review 20261126-144350-370318522,
    %finding 1). The wrapper's own save of the result comes after this
    %hook on the same volume, and a recording must never be what leaves too
    %little room for it. The rule counts what the recording AND the
    %wrapper's save need ON DISK, both reserved as version 7.3, the
    %wrapper's payload bounded from the result as the header states
    %(local_space_rule), plus 1 GiB for the next fit's chain files and
    %other writes. The sizes are those of the variables in memory: REL for
    %the result, the attempt record for the rest. The rule may over-ask,
    %and can then skip a recording on a nearly full volume that would have
    %fitted; it must not under-ask. Without a bound (a size or the free
    %space not a finite number) nothing is recorded (local_space_decision).
    wR = whos('REL');
    wO = whos('rec');
    E = local_space_rule(wR.bytes,wO.bytes,false);
    [free_bytes,D.free_space_source] = local_free_bytes(dirname);
    D.free_space_checked = isfinite(free_bytes);
    D.free_bytes_before = free_bytes;
    D.bytes_asked_free = E.need_bytes;
    D.format_planned = E.format;
    D.bytes_estimated_recording = E.recording_bytes;
    D.bytes_reserved_for_wrapper = E.wrapper_bytes;
    [room,why_not] = local_space_decision(E,free_bytes);
    if ~room
        D.skipped_reason = why_not;
        local_write_skipped(dirname,base,k,free_bytes,E.need_bytes,'before the recording was written');
    else
        %Written under a temporary name and renamed, so that the name a
        %reader looks for never belongs to an unfinished file.
        file = fullfile(dirname,[base '.mat']);
        tmpfile = fullfile(dirname,[base '.tmp.mat']);
        format = E.format;
        save(tmpfile,'-struct','S',['-' format]);
        listed = who('-file',tmpfile);
        if ~all(ismember(needed,listed)) && strcmp(format,'v7')
            %Version 7 left a variable out (2 GB or more although the sizes
            %in memory did not say so): version 7.3, but only when there is
            %room for it as well, counted again in that format.
            E = local_space_rule(wR.bytes,wO.bytes,true);
            [free_bytes,~] = local_free_bytes(dirname);
            D.bytes_asked_free = E.need_bytes;
            D.bytes_estimated_recording = E.recording_bytes;
            D.bytes_reserved_for_wrapper = E.wrapper_bytes;
            [room,why_not] = local_space_decision(E,free_bytes);
            if ~room
                local_delete_quietly(tmpfile);
                tmpfile = '';
                D.skipped_reason = why_not;
                local_write_skipped(dirname,base,k,free_bytes,E.need_bytes, ...
                    'before version 7.3 was written (version 7 could not hold the result)');
            else
                format = 'v7.3';
                save(tmpfile,'-struct','S','-v7.3');
                listed = who('-file',tmpfile);
            end
        end
        if isempty(D.skipped_reason)
            if ~all(ismember(needed,listed))
                error('psyrat:gammaDiffTrt:recordIncomplete','The recording does not hold every variable.');
            end
            movefile(tmpfile,file,'f');
            info = dir(file);
            D.file = [base '.mat'];
            D.format = format;
            D.variables = reshape(listed,1,[]);
            D.bytes = info(1).bytes;
            D.result_recorded = true;
            %The wrapper's save must still fit after the recording. When it
            %does not (the estimate was low), the recording goes again.
            [free_after,~] = local_free_bytes(dirname);
            D.free_bytes_after = free_after;
            if ~(isfinite(free_after) && free_after >= E.reserve_after_bytes)
                %(not readable now counts as too little: no safe bound)
                local_delete_quietly(file);
                file = '';
                D.file = '';
                D.format = '';
                D.variables = {};
                D.bytes = NaN;
                D.result_recorded = false;
                D.skipped_reason = 'free_space_after_write';
                local_write_skipped(dirname,base,k,free_after,E.reserve_after_bytes, ...
                    'after the recording was written; it was deleted again');
            end
        end
    end
catch err
    %A recording problem must never disturb the run, and must leave nothing
    %that could be read as a recording: every partial file is removed, and
    %the recording itself too (no marker exists yet).
    local_delete_quietly(tmpfile);
    local_delete_quietly(file);
    D.file = '';
    D.format = '';
    D.variables = {};
    D.bytes = NaN;
    D.result_recorded = false;
    D.skipped_reason = ['error:' local_id(err)];
end
clear S
if isempty(base)
    %Not even a name could be formed: nothing was written, nothing is moved.
    lastwarn(lastmsg,lastid);
    return
end

% ---- 2. the chain files of this fit -----------------------------------------
%Moved whether or not the result was recorded (header, section 5, CHAIN
%FILES): a rename needs no space, and the files are what an independent
%reading of the draws needs. Never throws.
M = local_move_chain_files(REL,dirname,k,D.capture_record_files);
D.chain_files_moved = M.moved;
D.chain_files_reason = M.reason;
D.chain_files_folder = M.folder;

% ---- 3. the marker, last ------------------------------------------------------
%Written under a temporary name and renamed into place: it is never there
%in part. If it cannot be written, a recording without it must not stay.
tmpdone = fullfile(dirname,[base '.done.tmp.mat']);
try
    D.complete = D.result_recorded;
    D.save_seconds = posixtime(datetime('now','TimeZone','UTC')) - D.gate_end_posix_utc;
    save(tmpdone,'-struct','D','-v7');
    movefile(tmpdone,fullfile(dirname,[base '.done.mat']),'f');
catch
    local_delete_quietly(tmpdone);
    if D.result_recorded
        local_delete_quietly(fullfile(dirname,D.file));
    end
end
lastwarn(lastmsg,lastid);
end

function names = local_capture_record_files(REL)
%For each stratum, the base name of the recording of the Stan data that the
%capture wrote for this fit, as the capture stored it in the result
%(psyrat_gamma_difftrt_capture: out.gamma_difftrt_record{s}.file, set when
%.written is true); '' for a stratum without one, and {} when the result
%has no such record. Never throws.
names = {};
try
    g = REL.out.gamma_difftrt_record;
    if iscell(g)
        names = repmat({''},1,numel(g));
        for s = 1:numel(g)
            r = g{s};
            if isstruct(r) && isscalar(r) && isfield(r,'written') && isequal(r.written,true) && ...
                    isfield(r,'file') && ischar(r.file)
                names{s} = r.file;
            end
        end
    end
catch
    names = {};
end
end

function M = local_move_chain_files(REL,dirname,k,recnames)
%Move the CmdStan chain files of this fit into
%<recording directory>/chains/attempt<KK>/ and list them in chains.json.
%Never throws. M.moved says whether they were moved, M.reason why not
%('' when moved and listed; 'list_not_written' when the files were moved
%but chains.json could not be written), M.folder the destination relative
%to the directory.
%Nothing is moved unless EVERY one of these holds:
%  - the Java runtime is available: a file is moved with rename, which
%    cannot cross a volume and so can never become a copy;
%  - the recording directory is given as an absolute path;
%  - the result has one fitted stratum (with several, the files of all but
%    the last stratum were overwritten inside the engine);
%  - the capture's own recording of this fit, the BOUND capture (the file
%    the result names, RECNAMES{1}; when the result names none, nothing is
%    moved: 'no_bound_capture', review 20261126-144350-370318522, finding
%    2), names the files by absolute paths, and their base names and
%    CURRENT sizes are
%    the names and sizes the capture stored in the result
%    (sampler_diag.chain_files and chain_file_bytes), so that a file
%    another fit or run wrote under the same name is never touched;
%  - the destination folder does not exist yet.
%If one rename fails (another volume, a file still held open), the files
%already moved are put back. Nothing else in the CmdStan folder is touched.
M = struct('moved',false,'reason','','folder','');
try
    if ~usejava('jvm')
        M.reason = 'no_java_runtime';
        return
    end
    if ~java.io.File(dirname).isAbsolute()
        %The destination must not depend on which folder the Java runtime
        %resolves a relative name against.
        M.reason = 'recording_directory_not_absolute';
        return
    end
    out = REL.out;
    if ~(isfield(out,'sampler_diag') && iscell(out.sampler_diag) && ...
            numel(out.sampler_diag) == 1 && isstruct(out.sampler_diag{1}))
        M.reason = 'not_one_stratum';
        return
    end
    sd = out.sampler_diag{1};
    if ~(isfield(sd,'chain_files') && iscellstr(sd.chain_files) && ~isempty(sd.chain_files) && ...
            isfield(sd,'chain_file_bytes') && numel(sd.chain_file_bytes) == numel(sd.chain_files)) %#ok<ISCLSTR>
        M.reason = 'result_names_no_chain_files';
        return
    end
    names = reshape(sd.chain_files,1,[]);
    %The capture's recording of THIS fit, by the name the result of this
    %fit carries, and by nothing else. A result that names none has no
    %bound capture: the newest recording in the directory can belong to an
    %earlier fit or run whose chain files share these base names and sizes.
    recfile = local_bound_capture_file(dirname,recnames);
    if isempty(recfile)
        M.reason = 'no_bound_capture';
        return
    end
    if ~isfile(recfile)
        M.reason = 'no_capture_recording';
        return
    end
    R = load(recfile,'record_info');
    full = reshape(R.record_info.chain_files,1,[]);
    if ~iscellstr(full) || numel(full) ~= numel(names) %#ok<ISCLSTR>
        M.reason = 'capture_recording_names_other_files';
        return
    end
    for c = 1:numel(full)
        [~,stem,ext] = fileparts(full{c});
        info = dir(full{c});
        if ~strcmp([stem ext],names{c}) || numel(info) ~= 1 || info.bytes ~= sd.chain_file_bytes(c)
            M.reason = 'names_or_sizes_differ';
            return
        end
        %A relative name would be resolved by the Java runtime against its
        %own start folder, not against MATLAB's current folder. MatlabStan
        %records absolute paths (StanModel: fullfile(working_dir,...)); a
        %name that is not absolute is not moved.
        if ~java.io.File(full{c}).isAbsolute()
            M.reason = 'chain_file_path_not_absolute';
            return
        end
    end
    rel = fullfile('chains',sprintf('attempt%02d',k));
    dest = fullfile(dirname,rel);
    if isfolder(dest)
        M.reason = 'destination_exists';
        return
    end
    mkdir(dest);
    moved = false(1,numel(full));
    for c = 1:numel(full)
        moved(c) = java.io.File(full{c}).renameTo(java.io.File(fullfile(dest,names{c})));
        if ~moved(c)
            break
        end
    end
    if ~all(moved)
        for c = find(moved)
            java.io.File(fullfile(dest,names{c})).renameTo(java.io.File(full{c}));
        end
        rmdir(dest);
        M.reason = 'rename_failed';
        return
    end
    M.moved = true;
    M.folder = rel;
    %The chain number CmdStan echoed in each file's header, as the capture
    %read it; the position in the list when it was not recorded.
    chain = 1:numel(names);
    if isfield(sd,'args_echo') && isstruct(sd.args_echo) && isfield(sd.args_echo,'chain_id') && ...
            numel(sd.args_echo.chain_id) == numel(names) && all(isfinite(sd.args_echo.chain_id))
        chain = double(reshape(sd.args_echo.chain_id,1,[]));
    end
    %One entry per file. The entries are handed to jsonencode as a cell, so
    %that "files" is written as a list whatever the number of chains.
    F = struct('name',names,'bytes',num2cell(double(reshape(sd.chain_file_bytes,1,[]))), ...
        'chain',num2cell(chain));
    J = struct('schema',1,'attempt',k,'original_folder',fileparts(full{1}),'files',{num2cell(F)});
    %From here on the files are moved. If their list cannot be written, the
    %marker says so: the files are in M.folder without chains.json.
    M.reason = 'list_not_written';
    fid = fopen(fullfile(dest,'chains.json'),'w');
    if fid > 0
        fprintf(fid,'%s\n',jsonencode(J));
        fclose(fid);
        M.reason = '';
    end
catch err
    %The chain files stay where they are, or where they were moved.
    if ~M.moved
        M.reason = ['error:' local_id(err)];
    else
        M.reason = ['list_not_written:' local_id(err)];
    end
end
end

function recfile = local_bound_capture_file(dirname,recnames)
%The full name of the bound capture's recording of this fit: the base name
%the result of THIS fit carries (RECNAMES{1}, from
%out.gamma_difftrt_record{1}.file), in the recording directory. '' when the
%result names none, or names something that is not a plain base name (a
%name with a folder part could point outside the directory). Never throws.
recfile = '';
try
    if iscell(recnames) && ~isempty(recnames) && ischar(recnames{1}) && ~isempty(recnames{1})
        [folder,stem,ext] = fileparts(recnames{1});
        if isempty(folder) && strcmp([stem ext],recnames{1})
            recfile = fullfile(dirname,recnames{1});
        end
    end
catch
    recfile = '';
end
end

function d = local_data_file_template(reason)
%The marker's record of the data file of a fit (header, section 5, DATA
%FILE), not yet hashed.
d = struct('schema',1,'available',false,'capture_record','','file','', ...
    'bytes',NaN,'sha256','','hashed_posix_utc',NaN,'reason',reason);
end

function d = local_hash_data_file(dirname,recnames)
%Hash the Stan data file of THIS fit: the file named by the CmdStan
%parameters in the bound capture's recording (header, section 5, DATA FILE).
%Never throws; whatever stops the hash is the reason.
d = local_data_file_template('');
try
    recfile = local_bound_capture_file(dirname,recnames);
    if isempty(recfile)
        d.reason = 'no_bound_capture';
        return
    end
    [~,stem,ext] = fileparts(recfile);
    d.capture_record = [stem ext];
    if ~isfile(recfile)
        d.reason = 'capture_recording_missing';
        return
    end
    try
        R = load(recfile,'cmdstan_params');
    catch err
        d.reason = ['capture_recording_unreadable:' local_id(err)];
        return
    end
    if ~(isfield(R,'cmdstan_params') && isstruct(R.cmdstan_params) && isfield(R.cmdstan_params,'data') && ...
            isstruct(R.cmdstan_params.data) && isfield(R.cmdstan_params.data,'file') && ...
            ischar(R.cmdstan_params.data.file) && ~isempty(R.cmdstan_params.data.file))
        d.reason = 'data_file_not_named';
        return
    end
    d.file = R.cmdstan_params.data.file;
    if ~isfile(d.file)
        d.reason = 'data_file_missing';
        return
    end
    [d.sha256,d.bytes] = local_sha256_file(d.file);
    if isempty(d.sha256)
        d.reason = 'data_file_unreadable';
        return
    end
    d.hashed_posix_utc = posixtime(datetime('now','TimeZone','UTC'));
    d.available = true;
catch err
    d.available = false;
    d.reason = ['error:' local_id(err)];
end
end

function [h,nbytes] = local_sha256_file(file)
%SHA-256 of a file's bytes as lower-case hexadecimal text, read in blocks;
%'' when the file cannot be opened.
h = '';
nbytes = NaN;
fid = fopen(file,'r');
if fid < 0
    return
end
closer = onCleanup(@() fclose(fid));
md = java.security.MessageDigest.getInstance('SHA-256');
nbytes = 0;
while true
    block = fread(fid,2^22,'uint8=>uint8');
    if isempty(block)
        break
    end
    nbytes = nbytes + numel(block);
    md.update(typecast(block(:),'int8'));
end
clear closer
h = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end

function E = local_space_rule(result_bytes,other_bytes,force_v73)
%What a recording asks to be free (header, section 5, FREE SPACE; review
%20261126-204417-8432331169, finding 1). RESULT_BYTES is the size in memory
%of the result (REL), OTHER_BYTES that of the attempt record.
%FORCE_V73 writes the recording in version 7.3 whatever the sizes say (its
%RESERVATION is version 7.3 in any case).
%  format               'v7' or 'v7.3': the format the recording is WRITTEN in
%  recording_bytes      its reservation on disk, as version 7.3
%  wrapper_format       'v7.3': the wrapper saves in MATLAB's configured
%                       default format, which can be version 7.3, so its
%                       save is always reserved as version 7.3
%  wrapper_payload_bytes  the finalized psyrat_data in memory, bounded from
%                       above as the header states: 1.25 x REL + 3 x the
%                       attempt record + 512 MiB
%  wrapper_bytes        that payload on disk, as version 7.3
%  need_bytes           recording plus wrapper plus 1 GiB, and never less
%                       than the rule of the first fix (twice the size in
%                       memory plus 1 GiB)
%  reserve_after_bytes  what must still be free once the recording is on
%                       disk: the wrapper's save plus 1 GiB
%  bound_formed         false when a size is not a finite, nonnegative
%                       number; nothing is then recorded
%The factor 3.5: version 7.3 measured 378 bytes per stored scalar on disk
%(2026-11-20) against 112 to 128 in memory (378/112 = 3.375).
V7_LIMIT = 2^31;            %a variable of this many bytes in memory cannot be written in version 7
PER_BYTE_V73 = 3.5;
FINALIZE_FACTOR = 1.25;     %REL plus the sensitivity record finalize adds (under 6 percent)
HISTORY_FITS = 3;           %the refit history holds the gate record of up to three fits
FIXED_ALLOWANCE = 2^29;     %512 MiB: certificate, qualification, preferences, input table
MARGIN = 2^30;
E = struct('format','v7','recording_bytes',NaN,'wrapper_format','v7.3', ...
    'wrapper_payload_bytes',NaN,'wrapper_bytes',NaN,'margin_bytes',MARGIN, ...
    'need_bytes',NaN,'reserve_after_bytes',NaN,'bound_formed',false);
sizes = [result_bytes other_bytes];
if ~(isnumeric(sizes) && numel(sizes) == 2 && all(isfinite(sizes)) && all(sizes >= 0))
    return                  %no bound: need_bytes stays NaN
end
if force_v73 || max(result_bytes,other_bytes) >= V7_LIMIT
    E.format = 'v7.3';
end
E.recording_bytes = PER_BYTE_V73 * (result_bytes + other_bytes);
E.wrapper_payload_bytes = FINALIZE_FACTOR * result_bytes + HISTORY_FITS * other_bytes + FIXED_ALLOWANCE;
E.wrapper_bytes = PER_BYTE_V73 * E.wrapper_payload_bytes;
E.need_bytes = max(2 * (result_bytes + other_bytes) + MARGIN, ...
    E.recording_bytes + E.wrapper_bytes + MARGIN);
E.reserve_after_bytes = E.wrapper_bytes + MARGIN;
E.bound_formed = true;
end

function [room,why] = local_space_decision(E,free_bytes)
%Whether a recording may be written: the bound was formed, the free space
%is known, and it holds the bound. WHY is '' when it may,
%'free_space_bound_unavailable' when the bound or the free space is not a
%finite number, and 'free_space' when the room is short.
room = false;
if ~(isequal(E.bound_formed,true) && isfinite(E.need_bytes) && isnumeric(free_bytes) && ...
        isscalar(free_bytes) && isfinite(free_bytes))
    why = 'free_space_bound_unavailable';
elseif free_bytes < E.need_bytes
    why = 'free_space';
else
    room = true;
    why = '';
end
end

function [free_bytes,source] = local_free_bytes(dirname)
%The free bytes of the volume of the recording directory: the test seam
%PSYRAT_GAMMA_DIFFTRT_RECORD_FREE_BYTES when it holds a number, else what
%the Java runtime reports, else NaN (not checked). Never throws.
free_bytes = NaN;
source = 'none';
try
    seam = str2double(strtrim(getenv('PSYRAT_GAMMA_DIFFTRT_RECORD_FREE_BYTES')));
    if isfinite(seam) && seam >= 0
        free_bytes = seam;
        source = 'override';
    elseif usejava('jvm')
        free_bytes = double(java.io.File(dirname).getUsableSpace());
        source = 'java';
    end
catch
    free_bytes = NaN;
    source = 'none';
end
end

function local_write_skipped(dirname,base,k,free_bytes,need_bytes,when)
%The small text file that says a fit's result was not recorded for lack of
%space. Never throws.
try
    fid = fopen(fullfile(dirname,[base '.skipped.txt']),'w');
    if fid > 0
        fprintf(fid,['fit %d was not recorded: %.0f bytes were free on the volume %s, and %.0f ' ...
            'are needed (the recording and the wrapper''s own save of the result in the formats ' ...
            'they are written in, plus 1 GiB).\n'],k,free_bytes,when,need_bytes);
        fclose(fid);
    end
catch
end
end

function local_delete_quietly(f)
%Delete a file if it exists; never throws and raises no warning.
try
    if ~isempty(f) && isfile(f)
        delete(f);
    end
catch
end
end
