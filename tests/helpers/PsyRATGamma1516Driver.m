classdef PsyRATGamma1516Driver
    % PsyRATGamma1516Driver  MATLAB side of the validation campaign of the Gamma
    % analyses 15 and 16: one dataset, one run through the toolbox, and every
    % file the scoring tools read.
    %
    % Authority: R4_SPEC_CONSOLIDATED.md (revision of 2026-11-19), cited below
    % as "Spec n". File formats: the scoring tools under harness/scoring of the
    % release folder (fitfile.py, datahash.py, p5.py, score_pd.py), cited by
    % file name. Nothing here decides a label; the driver produces records.
    %
    % ------------------------------------------------------------------------
    % THE TWO ENTRY POINTS (the contract with the Python orchestration)
    % ------------------------------------------------------------------------
    %   PsyRATGamma1516Driver.generate(specFile)
    %       Generates the dataset that run_spec.json describes and fits
    %       nothing. Writes, into the run folder: dataset.csv,
    %       generating_values.json and, last, generate_result.json. The three
    %       files hold no clock time and no path, so that generating one
    %       specification twice gives the same bytes twice. Used to build the
    %       campaign manifest before the freeze (accounting.py: "All datasets
    %       are generated before the manifest is frozen").
    %   PsyRATGamma1516Driver.run(specFile)
    %       Generates the dataset again, requires its hash to equal
    %       data_sha256 of the specification, fits it once through psyrat_run
    %       with whatever refits the product makes (Spec 3.3), and writes one
    %       fit file per fit of the run, check3.json, the role's extra files,
    %       and then, atomically, run_result.json; after it the compact
    %       copies and compact_result.json (COMPACT COPIES). It never throws: every
    %       outcome, an error in this file included, ends in a status:
    %       completed, check3_failed, dataset_refused, chain_failed, wall_cap,
    %       early_check_failed, refused_to_run, driver_error.
    %   PsyRATGamma1516Driver.builderCheck(specFile)
    %       No fit: the Stan data and the program that production BUILDS for
    %       the specification (the real psyrat_run, stopped at the sampler
    %       launch by the snapshot variables of psyrat_run_stan), with check 3
    %       and the transmitted prior centers on them. Writes
    %       builder_check.json.
    %   Both take an optional second argument SEAMS, a struct of TEST SEAMS
    %   (below). A result made with any seam lists it in "test_seams" and can
    %   therefore never be mistaken for a campaign result.
    %
    % ------------------------------------------------------------------------
    % run_spec.json: fields this driver adds to the contract, and its readings
    % ------------------------------------------------------------------------
    %   expected_generator_table_sha256  Optional. When present, run verifies
    %       the original table including dim1/dim2 and the transmitted score
    %       rows before psyrat_run. run_result.json records generation_binding.
    %   seeds.generator   REQUIRED HERE, NOT IN THE CONTRACT. The master seed of
    %       the generator's stream family (PsyRATGamma1516Generator.
    %       campaignDesign and campaignStreams take one master seed; "phase"
    %       and "position" select the substreams). The contract names only
    %       seeds.sampler. A specification without seeds.generator is refused:
    %       no seed is ever assumed.
    %   position          For P4 and P5 it is the position of the SOURCE
    %       dataset, because those roles are fitted on the score table of
    %       their source (datahash.py: "a P4 dataset and the P5 refits use the
    %       score table of their source dataset and so carry the SAME hash").
    %   cell              The names of scoring_config.json ("two moderators",
    %       "three, missing") or the generator's ('two_moderators',
    %       'three_missing'); blanks and commas are mapped to underscores.
    %   variant           null, or an object with any of
    %       occasion_prior   {row, family, scale}: the alternative occasion-SD
    %                        prior of a P5 direct refit. row is a row name of
    %                        scoring_config.json (p5.rows), family 'halft3' or
    %                        'halfnormal', scale the core's scale. REQUIRED for
    %                        role P5.
    %       base_fits        {"a15": {run_folder, fit_index}, "a16": {...}}:
    %                        the fit of the source dataset used for each
    %                        analysis in Stage S (Spec 6, "Refits"). Default:
    %                        source_run_folder and, per analysis, the first
    %                        fit of that run whose gate passed. Chosen or
    %                        named, the base fit is compared only when its
    %                        run is of source_dataset_id, its run's and its
    %                        own data_sha256 are the hash of the regenerated
    %                        source dataset, it is bound to the bytes its
    %                        sampler read, and its gate passed for the
    %                        analysis (localP5Base; review
    %                        20261126-144350-370318522, finding 5).
    %       score_family     'lognormal' (the default of role P6; Spec 6, P6).
    %       replicator_seed  integer: seed of the P6 replicator's own stream.
    %                        Default: seeds.sampler (a reading, recorded).
    %       rescale_power10  k: every transmitted score is multiplied by 10^k
    %                        through its seven-digit decimal text, so that the
    %                        mantissa is unchanged (Spec 4, A6, "Design").
    %                        Generating values are then not written.
    %       check            {design_name, generating_prior, fit_prior,
    %                        fixed_centers}: REQUIRED for role "check" (checks
    %                        2 and 5 and A6 part iii), which no stage of
    %                        section 5 to 7 defines. generating_prior and
    %                        fit_prior are 'shipped' or 'realistic'.
    %       no_wall_cap      true: the development-only wall-clock cap is not
    %                        set (see WALL-CLOCK CAP).
    %       verbose          1 (default, quiet) or 2, passed to psyrat_run.
    %   remainder_reading null, 'omit', 'event_rows' or
    %       'difference_from_printed' (top level; PRIMARY QUANTITIES, reading
    %       2). Required for a role whose ranks are scored.
    %   out_dir           must be absolute and free of whitespace.
    %
    % ------------------------------------------------------------------------
    % WHAT EACH ROLE GENERATES AND FITS (Spec 5, "Arms"; Spec 6; Spec 7)
    % ------------------------------------------------------------------------
    %   role   design           generating prior  fitted prior   centers
    %   S1     S1               shipped           shipped        fixed
    %   S2,S3  S2, S3           realistic         realistic      fixed
    %   S4     the cell         realistic         realistic      fixed
    %   P4     the cell (data   realistic         shipped        data-derived
    %          of its S4 source)
    %   P5     small (data of   realistic         realistic with fixed
    %          its S4 source)                     one alternative
    %                                             occasion-SD prior
    %   P6     small, lognormal realistic         realistic      fixed
    %          scores
    %   D1     reference_size   realistic         shipped        data-derived
    %   pilot  as the role named by pilot_of
    %   check  as variant.check says
    %   "Fixed" is PsyRATGamma1516Prior.fixedCenters(): 1.70475 for both log
    %   means and 0.606136 for both log residual SDs, "the constants
    %   production used before ruling R2" (Spec 3.9), supplied through the
    %   development-only field priors.gamma.dynamic_trt_fixed_centers.
    %   WHERE RANKS ARE SCORED (S1 to S4, and their pilots) the generating
    %   prior must BE the fitted prior. That is enforced twice: before the
    %   fit, the generator's configuration must equal
    %   PsyRATGamma1516Prior.specFromPriors(the priors handed to psyrat_run,
    %   the fixed centers); after the fit, the same must hold for the priors
    %   and the centers the result records (REL.priors, REL.out.
    %   mu_prior_center, REL.out.log_sigma_prior_center), FOR EVERY FIT of
    %   the run. A difference before the fit refuses the run. A fit for which
    %   it does not hold afterward gets no primary flag and no generating
    %   value; the reason is in its entry of run_result.json and in the key
    %   generating_values of its fit file.
    %   READINGS (none is a ruling): P6 is fitted as the cell it belongs to
    %   (realistic-region priors, fixed centers; Spec 6 says only "Three
    %   datasets of the small cell with lognormal scores"); a pilot cell run
    %   uses the S4 setting and the pilot's reference-size run the D1 setting
    %   (Spec 6, P4, notes that the draft does not say which priors the
    %   pilot's cell runs use).
    %
    % ------------------------------------------------------------------------
    % EVERY FIT OF A RUN, NOT ONLY THE LAST
    % ------------------------------------------------------------------------
    % The saved result holds the draws of the final fit only, and a run that
    % ends in an error saves nothing. The driver therefore sets the recording
    % directory PSYRAT_GAMMA_DIFFTRT_RECORD_DIR to <out_dir>/record for the
    % run. Two hooks write there:
    %   psyrat_gamma_difftrt_capture   gamma_difftrt_record_stratum001_<n>.mat
    %       per fit: the Stan data, the sampler arguments, the CmdStan
    %       parameters (Spec 3.1, item 9);
    %   psyrat_gamma_difftrt_postfit   gamma_difftrt_fit_attempt<k>_0001.mat
    %       and its .done.mat per fit: the result of that fit, its attempt
    %       record with the full gate record, and the time at which its gate
    %       evaluation ended (section 5 of that file's header).
    % From each recorded fit the driver writes <fit_id>.fit.json and
    % <fit_id>.draws.bin (fitfile.py, schema psyrat-g1516-fit/1) under
    % <out_dir>/fits, with fit_id = <run_id>.fit<k>. The copy of the final fit
    % is compared with the saved result and then deleted; the recordings of
    % earlier fits are kept, because they are the only stored draws of those
    % fits (Spec 10, "Always kept").
    %
    % WHAT A FIT FILE HOLDS. One column per row of the gate's per-quantity
    % table of that fit (psyrat_gamma_difftrt_gate, G.strata(1).quantities),
    % in this order: the directly gated rows (hyper.cor_id[i,j],
    % loglik.joint, loglik.event1, loglik.event2), every record of the first
    % call of the per-draw seam, and for an analysis-16 result the participant
    % records of the second and third call. Names, classes, set membership,
    % outcomes, criteria and diagnostics are copied from the gate's table; the
    % draws are computed again here, by the seam at the gate's own selection,
    % and brought into chain order through the stored index
    % (psyrat_gamma_difftrt_chainorder with the stratum's record and binding).
    % Before anything is written, the gate's own diagnostics are computed
    % again on each column as it will be written and must equal the gate's
    % record (extractFit, WHAT IS VERIFIED, which also says what that cannot
    % detect), and the set of columns must be exactly the set of table
    % rows. Otherwise no file is written for that fit and its entry in
    % run_result.json gives the reason. The four sampler columns come from
    % the capture (REL.out.sampler_diag{1}: lp, energy, divergent, treedepth).
    %
    % ------------------------------------------------------------------------
    % PRIMARY (RANKED) QUANTITIES AND THEIR GENERATING VALUES (Spec 5)
    % ------------------------------------------------------------------------
    % primaryNames lists the gate names of the primary quantities;
    % oracleValues maps every gate name the oracle can state to its value at
    % the generating parameters, at production's default projection (each
    % event's median number of trials per occupied cell, rounded with halves
    % away from zero, and one occasion; for a participant the median of that
    % participant's counts over the occasions attended, not rounded; Spec 1.4
    % and Spec 4, A2). TestGamma1516Driver proves the map quantity by
    % quantity against production on a result whose draws are constant at
    % the generating parameters.
    % TWO READINGS in the list, to be entered in the pre-check record:
    %   1. The residual-contrast SD is realized as the gated variance row
    %      varcomp.sigma^2_pto,e_delta(0), and its generating value is the
    %      residual contrast VARIANCE (scoring_config.json,
    %      primary_quantities.readings.residual_contrast_sd).
    %   2. NOT RESOLVED BY ANY TEXT. Spec 5 lists nine observed-scale
    %      components of the difference score, among them "the highest-order
    %      remainder". Production reports no remainder of the difference: its
    %      table holds R_1(0) and R_2(0), the remainder of each event, and
    %      sigma^2_pto,e_delta(0), which pools the remainder contrast with
    %      both observation variances. The reading is NOT this driver's to
    %      choose: the run specification names it in remainder_reading (the
    %      orchestration passes what the frozen configuration holds), and a
    %      role whose ranks are scored is refused while it is null.
    %        'omit'                    nothing is ranked for it (63 and 72
    %                                  primary quantities with one moderator,
    %                                  71 and 80 with two)
    %        'event_rows'              varcomp.R_1(0) and varcomp.R_2(0) as
    %                                  substitutes (65 and 74; 73 and 82).
    %                                  They are components of each event, not
    %                                  of the difference
    %        'difference_from_printed' the specification's own quantity (64
    %                                  and 73; 72 and 81, the counts of Spec
    %                                  5): the printed residual difference
    %                                  variance minus the two printed
    %                                  observation variances, draw by draw,
    %                                  written as one more column,
    %                                  derived.sigma^2_pto_delta(0), which the
    %                                  gate does not gate (in15 and in16
    %                                  false), with the seventh entry of the
    %                                  oracle's differenceComponents as its
    %                                  generating value. The per-draw seam
    %                                  does not return this component (its
    %                                  records are the surface, the residual
    %                                  SD, the table rows and the participant
    %                                  rows), so it cannot be taken directly.
    %      The condition scoring_config.json states for reading 1 is checked
    %      for every fit and recorded (residual_contrast_identity): the
    %      variance row must equal the square of the seam's residual SD at
    %      the reference profile draw for draw. No generating value is
    %      written for a fit in which it does not hold.
    % An analysis-15 RESULT carries no primary flag and no generating value:
    % fitfile.py requires every ranked quantity of analysis 15 to be ranked
    % and gated for analysis 16 as well, which an analysis-15 result cannot
    % satisfy. Scored fits are made under analysis 16 (Spec 10).
    %
    % ------------------------------------------------------------------------
    % CHECK 3 FOR EVERY DATASET (Spec 3.7), BOUND TO WHAT CMDSTAN READ
    % ------------------------------------------------------------------------
    % check3.json compares, for every fit of the run, the Stan data that the
    % capture's hook recorded with the generated table: the number of rows,
    % the scores as seven-digit text, and the participant, occasion, trial and
    % event indices (one-to-one correspondence, and whether the map is the
    % identity). It also holds three hashes by the rule of datahash.py:
    %   data_sha256_generated        of the generated table;
    %   data_sha256_from_stan_data   of the recorded Stan data struct, with
    %                                Stan's own indices and scores printed by
    %                                the same C conversion the data writer
    %                                uses;
    %   data_sha256_from_data_file   of the scores and indices PARSED FROM THE
    %                                TEXT of the data file CmdStan read
    %                                (temp.data.R in the CmdStan working
    %                                folder, named by the recorded CmdStan
    %                                parameters), with the SHA-256 of that
    %                                file's bytes.
    % WHAT THE CAPTURE'S RECORDING HOLDS, AND WHERE THE DATA FILE IS
    % (psyrat_gamma_difftrt_capture, local_record; bundled StanModel, set.data).
    % The recording holds stan_data, the struct itself (fit.model.data, the
    % struct MatlabStan was handed and wrote to the data file), and
    % cmdstan_params, whose data.file is the full path of that data file:
    % temp.data.R in MatlabStan's working folder. That folder is the ENGINE'S
    % CmdStan output folder (psyrat_computevarcomp passes it as working_dir:
    % this run's own folder in HOME/Desktop/PsyRAT_CmdStan, which the wrapper
    % keeps while a recording is on), not the scratch folder
    % psyrat_stan_<name> that the wrapper removes when a run ends. The data
    % file therefore still exists when the driver reads it after the run, as
    % long as no other fit has used the same CmdStan folder in between.
    % THE BYTES EVERY FIT READ (review 20261126-144350-370318522, finding 3).
    % The capture records the data struct and the file's path, not the
    % file's bytes, and the file is overwritten by every fit. The recording
    % hook of psyrat_gamma_difftrt_postfit therefore hashes the data file
    % that the fit's BOUND capture names, for every fit, right after that
    % fit's gate evaluation and decision and before it writes anything
    % (its section 5, DATA FILE); the marker holds the hash (data_file). For
    % every fit the recorded struct is written again with the bundled
    % writer (mstan.rdump) and hashed, and the fit is BOUND to the planned
    % dataset (check3.json, fits{k}.data_bound; localDataBinding) only when
    % the struct is the generated table AND the hash the hook took equals
    % the hash of the re-serialized struct. hash_bound is true only when
    % every fit is bound in that way and the last fit's file, read again
    % after the run, gives the generated table's hash. The binding holds
    % for the bytes the sampler read only if nothing wrote the data file
    % between the sampler's launch and the hook: within a run the next fit
    % starts after the hook, and between runs the campaign gives every run
    % its own HOME and so its own CmdStan folder.
    % SCORING ELIGIBILITY OF A FIT (findings 3, 4 and 6). A fit carries
    % generating values and no not_for_scoring reason of its own only when
    % (a) it is bound as above, (b) the sampler seed agrees with
    % seeds.sampler in the attempt record, in the capture's arguments, in
    % the capture's recording and in the echo of EVERY chain (localSeedCheck;
    % its record is seed_check of the fit entry and of the fit file), and
    % (c) check 3 passed for the RUN. Missing evidence is a failure.
    %
    % ------------------------------------------------------------------------
    % WHAT THE SAFEGUARDS DO TO WHAT IS WRITTEN
    % ------------------------------------------------------------------------
    %   check 3 fails           every fit file of the run carries the
    %                           top-level key not_for_scoring (the fit's own
    %                           failure: 'check3_not_passed'; a failure of
    %                           another fit of the run:
    %                           'check3_not_passed_for_the_run'); no
    %                           generating value is written for any fit of
    %                           the run; run_result.json has
    %                           check3_failed true. The status check3_failed
    %                           takes the place of 'completed' ONLY: a run
    %                           that ended as chain_failed, wall_cap or
    %                           early_check_failed keeps that status (it says
    %                           how the run ended), with status_before_check3
    %   the seed evidence of a  that fit file carries not_for_scoring
    %   fit is missing or       'seed_not_verified:<reason>' and no
    %   differs from the plan   generating value (localSeedCheck)
    %   a fit is not bound to   that fit file carries not_for_scoring
    %   the bytes its sampler   'data_not_bound_to_the_planned_dataset:
    %   read                    <reason>' and no generating value
    %   participant or event    no generating value is written for that fit
    %   index not IDENTICAL     (a one-to-one map that exchanges the two
    %                           events passes check 3 as the specification
    %                           words it, and would attach every
    %                           event-specific generating value to the wrong
    %                           event)
    %   a test seam was used    every fit file carries not_for_scoring
    %   the fitted prior is     no generating value for that fit (rank-scored
    %   not the generating one  roles)
    %   a column does not       the fit file is written with every column;
    %   reproduce the gate's    the column says so (matlab.order_check); the
    %   record, or could not    file carries order_unverified:<number of such
    %   be compared with it     columns> (extractFit)
    %   a closure file resolves the run is refused (repoState)
    %   outside worktree_root
    %   no remainder reading    the run is refused, for every role but 'check'
    %   the stored draws are    the fit file is written and carries
    %   not num_samples per     draw_count_differs_from_sampler_arguments
    %   chain in nchains chains
    % not_for_scoring is a list of reasons ('test_seam:<name>',
    % 'check3_not_passed', 'check3_not_passed_for_the_run',
    % 'seed_not_verified:<reason>',
    % 'data_not_bound_to_the_planned_dataset:<reason>',
    % 'stan_data_hash_unavailable',
    % 'order_unverified:<n>', 'draw_count_differs_from_sampler_arguments')
    % and is present only when it is not empty; a scoring tool must reject a
    % file that has it.
    % data_sha256 of a fit file is the hash computed from the Stan data
    % recorded for THAT FIT; data_sha256_generated is the generator's.
    % THE PRIOR IDENTITY AFTER A FIT has three values, never a bare flag:
    % 'holds' (the result records the fixed centers the generator used),
    % 'does_not_hold', and 'not_applicable' (a role fitted with the shipped,
    % data-derived centers: P4, D1, and 'check' without fixed centers); a fit
    % whose result could not be read has 'unknown'. run_result.json:
    % prior_identity.after_fit (the run: 'does_not_hold' if any fit, else
    % 'unknown' if any, else the common value) and after_fit_by_fit; each fit
    % entry: prior_identity_after_fit.state; each fit file:
    % generating_values.prior_identity_after_fit.
    %
    % ------------------------------------------------------------------------
    % THE CHAIN FILES OF EVERY FIT, AND THE COLUMNS THAT COPY THEM
    % ------------------------------------------------------------------------
    % The chain files of a fit are written to the engine's CmdStan output
    % folder (the run's own, in HOME/Desktop/PsyRAT_CmdStan), under the same names
    % for every fit. The recording hook of psyrat_gamma_difftrt_postfit moves
    % those of each fit, by rename, into record/chains/attempt<KK>/ (so the
    % CmdStan folder and the run folder must be on one volume, or nothing is
    % moved and chain_files of the fit entry is null) and lists them
    % in chains.json there: schema, attempt, original_folder, and files, a
    % list of {name, bytes, chain} in the order of the chains of the result
    % (chain is the number CmdStan echoed in the file, or the position when
    % it was not recorded). A fit entry of run_result.json names the folder
    % (chain_files: folder, list), or null when nothing was moved. In a fit
    % file every quantity has csv_column: the name of the column of those
    % files that the quantity's draws are a direct copy of, or null when the
    % draws are formed in MATLAB (the surface, the residual SDs, the
    % observed-scale components, the participant rows, the remainder the
    % driver forms). The name is the gate's stan_name with CmdStan's
    % spelling of an index: sd_occ[1] is sd_occ.1, cor_id[1,4] is
    % cor_id.1.4, a scalar keeps its name. The sampler columns of a fit file
    % are lp__, energy__, divergent__ and treedepth__ of the same files.
    % Chain c of a fit file is the c-th file of the list. THE HOOK TAKES
    % THE CHAIN FILES OF THE FIT OUT OF THE ENGINE'S CMDSTAN FOLDER AND
    % TOUCHES NOTHING ELSE THERE (the data file, the compiled model and
    % every file of another fit stay). They are moved for every fit, also
    % for one whose result was not recorded for lack of space; the marker
    % of the fit says which happened, and the fit entry carries the reason
    % when they were not moved (chain_files_reason). They are moved only
    % for a fit whose result names its capture recording (the bound
    % capture); without one nothing is moved ('no_bound_capture'). THE DRIVER NEVER
    % DELETES THEM: the orchestration removes record/chains after it has
    % recorded an identical read-back of the stored draws; their sizes are
    % in chains.json. Because a run without its chain files cannot be
    % scored, the driver refuses a run (refused_to_run) when it can see
    % that the engine's CmdStan folder and the run folder are on different
    % volumes; run_result.json records what it saw (cmdstan_folder).
    % WHICH RECORDING OF STAN DATA BELONGS TO WHICH FIT is taken from the
    % marker of the fit, which carries the name the capture stored in the
    % result of that fit (capture_record_files). check3.json says how every
    % fit was matched (record_matching, record_matched_by, notes).
    %
    % ------------------------------------------------------------------------
    % DESIGNS THE PRODUCT DOES NOT LOAD, AND run_spec.missing_occasions
    % ------------------------------------------------------------------------
    % psyrat_run reads its table through psyrat_loadfile, which stops with
    % meas:mismatchedoccasions unless every participant has the same NUMBER
    % of distinct event-by-occasion cells (and, before that, the same number
    % of distinct events: meas:mismatchedevents). The
    % designs of the specification in which some participants miss an
    % occasion (arms S2 and S3, the cells "missing" and "three, missing") do
    % not meet that rule: the last participants have fewer cells than the
    % others. This is a conflict between the specification and the product
    % and it is the owner's to rule. The driver does not work around the
    % loader. It RECOGNIZES the condition from the generated table, with the
    % loader's own counting (loadability), before the product is called:
    % run and builderCheck end as refused_to_run with the reason
    % design_not_loadable:participants_differ_in_cell_count and the counts
    % per participant (loadability in run_result.json and
    % builder_check.json); generate still writes the dataset and records the
    % same (generate_result.json).
    %   missing_occasions             'as_specified' (default; the refusal
    %       above applies) or 'complete': the participants the specification
    %       marks as missing an occasion are generated with every occasion,
    %       and everything else of the design is the same draw of the same
    %       design stream (PsyRATGamma1516Generator.build). It is recorded
    %       in run_result.json, generate_result.json, generating_values.json
    %       and every fit file.
    %   missing_occasions_configured  the value the frozen campaign
    %       configuration names, which the orchestration copies into the run
    %       specification (default 'as_specified'). A fit file of a run whose
    %       missing_occasions is another value carries not_for_scoring
    %       'missing_occasions_not_the_configured_value:<value>'.
    % 'COMPLETE' IS ANOTHER DATASET FROM THE SAME SEEDS. It is NOT the
    % dataset 'as_specified' with the missing rows added, and it has another
    % data_sha256. What is the same and what is not
    % (PsyRATGamma1516Generator, drawEffects and generate; gammaUnit of
    % PsyRATGamma1516Prior):
    %   the same  the design stream's draws (moderators, the counts of every
    %             cell that exists as specified); the hyperparameters; the
    %             person and the occasion effects.
    %   the same only when the largest trial count of the design is the
    %   same in both variants: the trial effects and the three interaction
    %             blocks. They are drawn in blocks whose sizes hold the
    %             number of trial levels (the largest count of any cell). If
    %             an absent cell held the largest count, 'complete' has more
    %             trial levels, and every effect from the trial block on is
    %             another draw. That can happen where counts vary by cell:
    %             arm S3 and the cell "missing". It cannot happen in arm S2
    %             and the cell "three, missing", whose counts are fixed.
    %   not the same  the scores. The data stream is used for all rows at
    %             once: one normal per row in table order, then one uniform
    %             per row, then again for the rows not accepted. With more
    %             rows, the rows that come before the first added row keep
    %             their normal but get another uniform: where a row is
    %             accepted at the first attempt in both variants its score
    %             is the same, otherwise not. From the first added row on,
    %             every row has other draws.
    % testCompleteIsAnotherDatasetFromTheSameSeeds documents this on
    % datasets, so that nobody reads 'complete' as the same data plus rows.
    %
    % ------------------------------------------------------------------------
    % THE TOOLCHAIN OF A RUN (run_result.json, "toolchain")
    % ------------------------------------------------------------------------
    % toolchain {make_local_sha256, stanc_sha256, make_settings_sha256,
    % matlabstan_sha256, stan_version, stanc_version, stancflags}: copied
    % from what the SAVED
    % RESULT records (toolchainFromResult names each field), never computed
    % by the driver from the installed tree. One value across chains and
    % strata, or null. A key whose evidence is absent, marked not available,
    % or inconsistent is null, and the run's warnings carry one line for it
    % ("TOOLCHAIN INCOMPLETE: <key> is null (<why>; source: ...)"). That is
    % all the driver does: it writes null and says why. What a null key
    % means for a run (stop, count as a crash, exempt) is the policy of the
    % campaign tools and is not stated here. One case is null BY DESIGN and
    % a reader must expect it: a run that saved no result (a failed chain,
    % the wall-clock cap, a failed early check) takes the CmdStan keys from
    % the results recorded for its fits, which must agree, and has
    % matlabstan_sha256 null with toolchain_evidence.source 'fit_recordings'
    % ('none' when no result could be read), because the fit certificate is
    % stored by finalize, which such a run never reaches.
    % toolchain_evidence says where the
    % values came from (source: saved_result, fit_recordings, none, no_fit),
    % which keys are null and why, and where the copy of MatlabStan that ran
    % lies, and the hash of each stratum's model binary, which is recorded
    % and never compared (every fit compiles under a new model name, so the
    % binary differs from fit to fit). Each fit entry carries the same keys
    % from its own result.
    %
    % ------------------------------------------------------------------------
    % COMPACT COPIES (compact_result.json, written AFTER run_result.json)
    % ------------------------------------------------------------------------
    % The product stores draws as cells of single numbers, which costs about
    % 378 bytes per number in its saved file. For the saved result and for
    % every recording of a whole result that is still in the run folder, the
    % driver writes into compact/ a copy in which each such cell is one
    % numeric array (PsyRATCompactResult) and verifies it (the items of that
    % file's header: no warning while loading, only values it can vouch for,
    % read back from disk, classes and sizes compared, the variables the
    % original file lists).
    % ORDER. The copies take minutes for a large result, and a run must not
    % be recorded as cut off because its copies were. So run_result.json is
    % written FIRST, complete in every field: there each original that will
    % be copied has compact = {status: "pending", verified: false, see:
    % "compact_result.json"}. Then the copies are made. Then
    % compact_result.json is written, atomically (temporary name, rename):
    %   schema             "psyrat-g1516-compact/1"
    %   run_id
    %   run_result_sha256  SHA-256 of the run_result.json it belongs to
    %   n_originals, n_verified, seconds
    %   entries            a LIST, one object per original:
    %       original         path relative to the run folder
    %                        (result/g1516_result.psyrat, or
    %                        record/gamma_difftrt_fit_attempt<KK>_0001.mat)
    %       kind             "saved_result" or "recording"
    %       fit_index        null, or the fit the recording is of
    %       file             the compact copy, relative to the run folder
    %       sha256, bytes    of the copy as read back from disk; null when
    %                        there is no verified copy
    %       verified         true or false
    %       original_sha256  of the original, taken before it was loaded and
    %                        found again after its last read (a copy of an
    %                        original that changed meanwhile is refused)
    %       original_bytes
    %       warning          "" or the warning raised while loading
    %       reason           "" or why it is not verified
    %       n_converted, n_values, seconds
    % compact_result.json IS THE AUTHORITY on the copies; run_result.json
    % only says that they were pending when it was written. A run folder
    % with run_result.json and without compact_result.json is a run that
    % ended and whose copies were not finished (or that had nothing to
    % copy): its originals are to be kept. An unverified copy is not left on
    % disk. The driver never deletes an original; the campaign may, and only
    % where verified is true and original_sha256 is the hash of the file it
    % is about to delete. PsyRATCompactResult.restoreFile gives back the
    % variables of the original. Cost and memory: estimates in
    % PsyRATCompactResult (the peak is close to twice the result in memory
    % when one field holds most of the draws); not measured.
    %
    % ------------------------------------------------------------------------
    % TIME, AND THE RECORDING'S SHARE OF IT
    % ------------------------------------------------------------------------
    % elapsed_minutes of fit k runs from the driver's entry to the end of that
    % fit's gate evaluation, MINUS the seconds the recordings of fits 1 to
    % k - 1 took (each recording's marker holds its save_seconds), because the
    % product in a user's hands never spends them. The uncorrected number is
    % kept beside it (elapsed_minutes_with_recording). This is an entry for
    % the pre-check record: the recording is validation instrumentation, it
    % goes beyond the hook of Spec 3.1, item 9 (which records the Stan data
    % and the sampler arguments, not the whole result), and its time is taken
    % out of the measurement that the caps of Spec 1.3 apply to.
    %
    % ------------------------------------------------------------------------
    % MEMORY
    % ------------------------------------------------------------------------
    % One result is held at a time; the saved result is loaded only to be
    % compared with the final fit's recording and is released before the
    % extraction; a result outlives its fit only for roles P5 and P6 (small
    % cell).
    % MEASURED ONCE (2026-11-20, MATLAB R2025b on macOS; a synthetic result in
    % the production layout, 24 participants, one fit of 8,000 draws, run
    % through the real wrapper, gate and seam with a stub engine): the
    % resident size of the MATLAB process was 2.36 GB after the toolbox call
    % and 2.68 GB at the end of the driver. Those are sizes of the whole
    % process at two moments, not peaks, and they include MATLAB itself,
    % whose share was not measured. The estimate this header gave before
    % (about 0.5 GB beyond MATLAB's base for this size) was too low.
    % WHAT THAT IMPLIES, AS AN ESTIMATE AND NOT A MEASUREMENT. A result
    % stores about 112 bytes per draw value (the num2cell form), and both
    % the result and the driver's arrays grow in proportion to the draws
    % and, for the participant-level part, to the participants. If MATLAB's
    % own share of the 2.4 to 2.7 GB is taken as 1 GB (an assumption) and
    % all of the rest is scaled by participants and by draws, which
    % overstates it because the hyperparameter columns do not grow with the
    % participants, the reference-size design (151 participants, 6.3 times
    % 24) needs about 10 to 12 GB for a first fit of 8,000 draws, about
    % twice that after one refit (16,000 draws) and about four times that
    % after two (32,000 draws: 35 to 45 GB), and the 24-participant designs
    % about 7 to 8 GB at 32,000 draws. The final fit's comparison with the
    % saved result holds a second copy of the result for its duration. These
    % figures decide whether a refitted reference-size run fits in memory at
    % all, so they must be replaced by measurements: every run records
    % rss_bytes_after_fit and rss_bytes_at_end in run_result.json, and the
    % first real fit of each design size gives the number for that size.
    %
    % ------------------------------------------------------------------------
    % WALL-CLOCK CAP
    % ------------------------------------------------------------------------
    % cap_minutes is the cap of the RUN (Spec 1.3). The product's
    % development-only cap, PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS, is per fit
    % and counted from the launch of that fit's chains. The driver sets it to
    % the seconds that remain of the run's cap when psyrat_run is called. That
    % bounds the SAMPLING of each fit, not the run: the product's clock starts
    % when the chains are launched (psyrat_gamma_difftrt_wait), so
    % compilation, reading, the capture and the gate lie outside it, and a
    % refit starts a new clock. Any fit, the first included, can therefore
    % end after the run's cap. Each fit entry states whether its gate
    % evaluation ended after the cap ("after_cap"), and the orchestration
    % remains responsible for stopping a run at its cap from outside. The
    % result of a capped-variable run records the cap as a development-only
    % input (psyrat_gamma_difftrt_finalize, label_precluded_by).
    %
    % ------------------------------------------------------------------------
    % INTERRUPTION
    % ------------------------------------------------------------------------
    % run_result.json is written when everything the run itself produces is
    % on disk, to a temporary name in the run folder and then renamed, so a
    % folder without it is the folder of a run that did not end. Only the
    % compact copies and compact_result.json come after it (COMPACT COPIES).
    % Such a folder may hold dataset.csv, generating_values.json,
    % result/ (the saved result and its sidecar, if the fit had ended),
    % record/ (complete recordings, and at most one recording without its
    % .done file), fits/ (fit files, each .draws.bin written and renamed
    % before its .fit.json), and names ending in .tmp. The driver refuses a
    % run folder that already holds run_result.json, fits/, record/,
    % result/ or compact/, so a repeat needs a new folder and inherits
    % nothing. The
    % driver writes nothing outside out_dir.
    %
    % ------------------------------------------------------------------------
    % TEST SEAMS (second argument; never used by the orchestration)
    % ------------------------------------------------------------------------
    %   fit_fcn          handle called in place of psyrat_run, with the same
    %                    name-value arguments
    %   repo_state_fcn   handle(worktree_root) returning a struct with head
    %                    (text), dirty (logical), detail (text) and
    %                    toolbox_under_root (logical), in place of the git
    %                    queries
    %   alter_table_fcn  handle(meas) returning the scores to use, applied to
    %                    the transmitted scores before the refusal rule (to
    %                    produce a refused dataset, which the generator cannot
    %                    be made to produce on demand)
    %   cmdstan_version  text reported in place of the detected version
    %   alter_column_fcn handle(name, x) handed to extractFit, which applies
    %                    it to each chain-ordered column before the column is
    %                    verified (to show what a damaged column leads to)
    %   alter_stan_data_fcn  builderCheck only: handle(stan_data) returning
    %                    the Stan data to compare with the generated table,
    %                    in place of what production built (to show a failed
    %                    check 3 of builderCheck)
    %   volume_fcn       handle(folder) returning the name of the volume of a
    %                    folder, in place of the Java file store (to show the
    %                    refusal of a run whose CmdStan folder and run folder
    %                    are on two volumes)
    %
    % Random numbers: the generator and the replicator use explicit RandStream
    % objects. The global stream is saved on entry and restored on exit,
    % because the production path can reseed it (MatlabStan's mcmc store).

    properties (Constant)
        SpecSchema = 'psyrat-g1516-run/1'
        ResultSchema = 'psyrat-g1516-result/1'
        GenerateSchema = 'psyrat-g1516-generate/1'
        GeneratingSchema = 'psyrat-g1516-generating/1'
        FitSchema = 'psyrat-g1516-fit/1'
        Check3Schema = 'psyrat-g1516-check3/1'
        P5Schema = 'psyrat-g1516-p5/1'
        DataHeader = 'psyrat-g1516-data/1'
        Roles = {'S1','S2','S3','S4','P4','P5','P6','D1','pilot','check'}
        % The readings of "the highest-order remainder" of Spec 5 that a run
        % specification may name in remainder_reading (class header, PRIMARY
        % QUANTITIES, reading 2). None is a default: the reading is the frozen
        % configuration's, and the orchestration passes it.
        RemainderReadings = {'omit', 'event_rows', 'difference_from_printed'}
        % Name of the column this driver forms for 'difference_from_printed'.
        DerivedRemainderName = 'derived.sigma^2_pto_delta(0)'
        % The quantity whose draws are the value witness of a P5 entry. It
        % must equal p5.value_witness_quantity of scoring_config.json (its
        % default); the witness is taken from the stored field b, column 1,
        % so another name there needs a change here too.
        P5WitnessQuantity = 'varcomp.alpha_1(0)'
        % The keys of "toolchain" in run_result.json (toolchainFromResult).
        % The values of run_spec.missing_occasions (class header).
        MissingOccasions = {'as_specified', 'complete'}
        ToolchainKeys = {'make_local_sha256', 'stanc_sha256', 'make_settings_sha256', 'matlabstan_sha256', ...
            'stan_version', 'stanc_version', 'stancflags'}
        % Tolerance of the comparison of the gate's diagnostics recomputed on a
        % written column with the gate's table (R-hat, bulk and tail effective
        % sample size, Monte Carlo standard error of the mean).
        DiagnosticRelTol = 1e-12
        % Tolerance of the comparison of a written column with the gate's
        % record of it (mean and endpoints), relative to the size of the
        % number plus the posterior SD. Check 5 (c) of Spec 3.7 uses 1e-9.
        RecordRelTol = 1e-9
        % Number of replicated datasets of the P6 predictive checks (Spec 6).
        P6Replicates = 500
    end

    methods (Static)

        % =================================================================
        % Entry point 1: generate
        % =================================================================
        function result = generate(specFile, seams)
            if nargin < 2 || isempty(seams), seams = struct(); end
            savedRng = localSaveRng();
            R = struct('schema', PsyRATGamma1516Driver.GenerateSchema, 'run_id', [], 'dataset_id', [], ...
                'status', 'driver_error', 'message', '', 'data_sha256', [], 'refusal', [], 'n_scores', [], ...
                'files', [], 'generator_table_sha256', [], 'design', [], 'matlab_release', version('-release'), ...
                'test_seams', {localSeamNames(seams)});
            outDir = '';
            try
                spec = localReadSpec(specFile, false);
                outDir = spec.out_dir;
                R.run_id = spec.run_id;
                R.dataset_id = spec.dataset_id;
                for name = {'generate_result.json', 'run_result.json'}
                    if isfile(fullfile(outDir, name{1}))
                        error('PsyRATGamma1516Driver:occupied', ...
                            'the folder already holds %s: nothing is generated into a folder that is in use', name{1});
                    end
                end
                S = PsyRATGamma1516Driver.roleSettings(spec);
                D = localGenerate(spec, S, seams);
                R.data_sha256 = D.hash;
                R.refusal = D.refusal;
                R.n_scores = numel(D.meas);
                R.generator_table_sha256 = D.truth.tableSha256;
                R.design = localDesignSummary(D.truth.design);
                % Whether psyrat_run could load this table (loadability); a
                % dataset that it could not is still generated and says so.
                R.missing_occasions = spec.missing_occasions;
                R.loadability = D.loadability;
                files = struct();
                csv = fullfile(outDir, 'dataset.csv');
                localWriteDataset(csv, D);
                files.dataset_csv = PsyRATGamma1516Driver.sha256File(csv);
                gv = fullfile(outDir, 'generating_values.json');
                localAtomicText(gv, PsyRATGamma1516Driver.toJson(localGeneratingRecord(spec, S, D)));
                files.generating_values_json = PsyRATGamma1516Driver.sha256File(gv);
                R.files = files;
                if isempty(D.refusal)
                    R.status = 'generated';
                    R.message = 'dataset generated';
                else
                    R.status = 'dataset_refused';
                    R.message = ['the transmitted scores failed the dataset check: ' D.refusal.rule];
                end
            catch err
                if any(strcmp(err.identifier, {'PsyRATGamma1516Driver:refused', 'PsyRATGamma1516Driver:occupied'}))
                    R.status = 'refused_to_run';
                else
                    R.status = 'driver_error';
                end
                R.message = localErrorText(err);
                if strcmp(err.identifier, 'PsyRATGamma1516Driver:occupied')
                    outDir = '';                 % the folder is in use: nothing is written into it
                elseif isempty(outDir)
                    outDir = localFolderOf(specFile);
                    if ~isempty(outDir) && (isfile(fullfile(outDir, 'generate_result.json')) || isfile(fullfile(outDir, 'run_result.json')))
                        outDir = '';
                    end
                end
            end
            localRestoreRng(savedRng);
            try
                if ~isempty(outDir) && isfolder(outDir)
                    localAtomicText(fullfile(outDir, 'generate_result.json'), PsyRATGamma1516Driver.toJson(R));
                end
            catch
                % nothing more can be written; the caller sees the missing file
            end
            result = R;
        end

        % =================================================================
        % Entry point 2: run
        % =================================================================
        function result = run(specFile, seams)
            if nargin < 2 || isempty(seams), seams = struct(); end
            savedRng = localSaveRng();
            started = localNow();
            R = localEmptyResult(started, seams);
            outDir = '';
            % PSYRAT_GAMMA_DIFFTRT_RECORD_FREE_BYTES is a test seam of the
            % recording hook (psyrat_gamma_difftrt_postfit, section 5, FREE
            % SPACE). It is cleared for the run, so that a run of this driver
            % always checks the real free space, and put back afterward.
            oldEnv = {'PSYRAT_GAMMA_DIFFTRT_RECORD_DIR', getenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR'); ...
                'PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS', getenv('PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS'); ...
                'PSYRAT_GAMMA_DIFFTRT_RECORD_FREE_BYTES', getenv('PSYRAT_GAMMA_DIFFTRT_RECORD_FREE_BYTES')};
            stage = 'reading the specification';
            writeResult = true;
            try
                % ---- 1. the specification and the run folder ---------------
                spec = localReadSpec(specFile, true);
                outDir = spec.out_dir;
                R.run_id = spec.run_id;
                R.dataset_id = spec.dataset_id;
                R.role = spec.role;
                R.analysis = spec.analysis;
                R.run_index = spec.run_index;
                R.seed = spec.seeds.sampler;
                R.cap_minutes = spec.cap_minutes;
                R.remainder_reading = spec.remainder_reading;
                R.missing_occasions = spec.missing_occasions;
                R.missing_occasions_configured = spec.missing_occasions_configured;
                localRequireFreshFolder(outDir);

                % ---- 2. the pinned worktree (Design, B: "the driver checks
                % HEAD, a clean status and closure hashes before every run") --
                stage = 'checking the worktree';
                if isfield(seams, 'repo_state_fcn') && ~isempty(seams.repo_state_fcn)
                    repo = seams.repo_state_fcn(spec.worktree_root);
                else
                    repo = PsyRATGamma1516Driver.repoState(spec.worktree_root);
                end
                R.toolbox_head = repo.head;
                R.worktree = repo;
                if ~strcmp(repo.head, spec.expected_head)
                    localRefuse('the worktree is at %s, the specification expects %s', repo.head, spec.expected_head);
                end
                if repo.dirty
                    localRefuse('the worktree has uncommitted changes: %s', repo.detail);
                end
                if ~repo.toolbox_under_root
                    localRefuse('a file of the fit or summary closure on the MATLAB path is not the one under worktree_root (%s)', repo.detail);
                end

                % ---- 2b. the engine's CmdStan folder and the run folder: ONE VOLUME
                % The chain files of a fit are written to the engine's CmdStan
                % folder and moved beside the fit's recording by rename
                % (psyrat_gamma_difftrt_postfit, section 5). A rename cannot
                % cross a volume, and a run without its chain files cannot be
                % scored (the read-back of the stored draws needs them), so
                % the run is refused when the two folders are seen to be on
                % different volumes. Where it cannot be seen, the run goes on
                % and says so.
                stage = 'checking the CmdStan folder';
                V = localCmdstanFolderCheck(outDir, seams);
                R.cmdstan_folder = V;
                if ~isempty(V.note)
                    R.warnings{end+1} = V.note;
                end
                if isequal(V.same_volume, false)
                    localRefuse(['the engine''s CmdStan folder %s is on the volume %s and the run folder %s on the volume %s: ' ...
                        'the chain files of a fit could not be moved beside its recording, and a run without them ' ...
                        'cannot be scored. Use a HOME and a run folder on one volume.'], ...
                        V.folder, V.volume_cmdstan, outDir, V.volume_run);
                end

                % ---- 3. the dataset, again, and its hash --------------------
                stage = 'generating the dataset';
                t0 = localNow();
                S = PsyRATGamma1516Driver.roleSettings(spec);
                if ~strcmp(S.base_role, 'check') && isempty(spec.remainder_reading)
                    localRefuse(['remainder_reading is null: the reading of "the highest-order remainder" (Spec 5) ' ...
                        'is part of the frozen configuration, and no role but "check" is run without it']);
                end
                D = localGenerate(spec, S, seams);
                R.timing_seconds.dataset = localNow() - t0;
                R.data_sha256 = D.hash;
                R.loadability = D.loadability;      % for every run that generated its dataset
                if isfield(spec,'expected_generator_table_sha256')
                    % The canonical score-row hash omits moderators. The generator's
                    % full original table includes the participant-level dim columns.
                    % A rescaled fit binds that original table AND its own score rows.
                    R.generation_binding = struct('expected_data_sha256',spec.data_sha256,'data_sha256',D.hash, ...
                        'expected_generator_table_sha256',spec.expected_generator_table_sha256, ...
                        'generator_table_sha256',D.truth.tableSha256,'verified', ...
                        strcmp(D.hash,spec.data_sha256) && strcmp(D.truth.tableSha256,spec.expected_generator_table_sha256));
                    if ~strcmp(D.truth.tableSha256,spec.expected_generator_table_sha256)
                        localRefuse('the regenerated original participant table differs from expected_generator_table_sha256');
                    end
                end
                if ~strcmp(D.hash, spec.data_sha256)
                    localRefuse(['the regenerated dataset has data_sha256 %s, the specification fixes %s: ' ...
                        'this is not the dataset of the manifest'], D.hash, spec.data_sha256);
                end
                t0 = localNow();
                localWriteDataset(fullfile(outDir, 'dataset.csv'), D);
                localAtomicText(fullfile(outDir, 'generating_values.json'), ...
                    PsyRATGamma1516Driver.toJson(localGeneratingRecord(spec, S, D)));
                R.timing_seconds.data_write = localNow() - t0;
                if ~isempty(D.refusal)
                    R.status = 'dataset_refused';
                    R.message = ['the transmitted scores failed the dataset check: ' D.refusal.rule];
                    R.refusal = D.refusal;
                    error('PsyRATGamma1516Driver:ended', 'ended');
                end

                % ---- 3b. a table production's loader does not load ------------
                % Recognized here, before the product is called, so that the
                % run ends as refused with the reason and the counts and not
                % as an error of psyrat_loadfile (class header, DESIGNS THE
                % PRODUCT DOES NOT LOAD).
                R.loadability = D.loadability;
                if ~D.loadability.loadable
                    localRefuse(['%s: production''s loader requires the same number of distinct event-by-occasion ' ...
                        'cells for every participant (psyrat_loadfile.m, meas:mismatchedoccasions) and this table has ' ...
                        '%s (design %s, missing_occasions %s)'], D.loadability.reason, ...
                        D.loadability.participants_by_count, S.design_name, spec.missing_occasions);
                end

                % ---- 4. priors, and the identity of the generating prior ----
                stage = 'preparing the fit';
                [priors, passPriors] = localFitPriors(S);
                R.prior_identity = localPriorIdentityBefore(S, priors);
                if S.rank_scored && ~R.prior_identity.before_fit
                    localRefuse(['the generating prior is not the prior that would be fitted (%s); ' ...
                        'ranks would be scored against another prior'], R.prior_identity.detail);
                end

                % ---- 5. the fit, through the toolbox -------------------------
                stage = 'fitting';
                recordDir = fullfile(outDir, 'record');
                resultDir = fullfile(outDir, 'result');
                mkdir(recordDir);
                mkdir(resultDir);
                mkdir(fullfile(outDir, 'fits'));
                saveName = 'g1516_result.psyrat';
                args = localFitArgs(spec, S, D, priors, passPriors, resultDir, saveName);
                setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR', recordDir);
                setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_FREE_BYTES', '');
                capSeconds = [];
                if ~S.no_wall_cap && ~isempty(spec.cap_minutes)
                    capSeconds = max(1, floor(60 * spec.cap_minutes - (localNow() - started)));
                    setenv('PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS', sprintf('%d', capSeconds));
                else
                    setenv('PSYRAT_GAMMA_DIFFTRT_WALLCAP_SECONDS', '');
                end
                R.wall_cap_seconds_set = capSeconds;
                fitFcn = @psyrat_run;
                if isfield(seams, 'fit_fcn') && ~isempty(seams.fit_fcn)
                    fitFcn = seams.fit_fcn;
                end
                fitStart = localNow();
                fitErr = [];
                try
                    fitFcn(args{:});
                catch caught
                    fitErr = caught;
                end
                fitEnd = localNow();
                R.timing_seconds.toolbox_call = fitEnd - fitStart;
                localRestoreEnv(oldEnv);
                R.rss_bytes_after_fit = localRss();
                savedFile = fullfile(resultDir, saveName);
                if isempty(fitErr)
                    R.status = 'completed';
                    R.message = 'psyrat_run returned';
                    if ~isfile(savedFile)
                        R.status = 'driver_error';
                        R.message = 'psyrat_run returned without an error, but no result file was saved';
                    end
                else
                    switch fitErr.identifier
                        case 'psyrat:gammaDiffTrt:chainFailed'
                            R.status = 'chain_failed';
                        case 'psyrat:gammaDiffTrt:wallCap'
                            R.status = 'wall_cap';
                        case 'psyrat:modelDidNotConverge'
                            R.status = 'early_check_failed';
                        otherwise
                            R.status = 'driver_error';
                    end
                    R.message = ['psyrat_run ended with ' localErrorText(fitErr)];
                    if isfile(savedFile)
                        R.warnings{end+1} = 'a result file exists although psyrat_run raised an error';
                    end
                end
                if isfile(savedFile)
                    R.saved_result = struct('file', ['result/' saveName], ...
                        'sha256', PsyRATGamma1516Driver.sha256File(savedFile), 'bytes', localBytes(savedFile));
                end
                ctx = struct('spec', spec, 'S', S, 'D', D, 'outDir', outDir, 'started', started, ...
                    'fitStart', fitStart, 'fitEnd', fitEnd, 'repo', repo, 'seams', seams, ...
                    'savedFile', savedFile, 'priorsHanded', priors);

                % ---- 6. check 3 (Spec 3.7), BEFORE anything is written from a fit ----
                stage = 'check 3';
                t0 = localNow();
                [nfit, times, savedTool] = localCountRecordedFits(recordDir, savedFile);
                C3 = localCheck3(ctx, nfit, times);
                localAtomicText(fullfile(outDir, 'check3.json'), PsyRATGamma1516Driver.toJson(rmfield(C3, 'by_fit')));
                R.check3 = struct('file', 'check3.json', 'passed', C3.passed, 'hash_bound', C3.hash_bound, ...
                    'n_fits_checked', numel(C3.fits), 'record_matching', C3.record_matching);
                R.timing_seconds.check3 = localNow() - t0;
                if nfit > 0 && ~C3.passed
                    % "This check is repeated for every scored dataset, where a
                    % failure also stops work": a status of its own.
                    R.warnings{end+1} = ['CHECK 3 FAILED: the data handed to CmdStan were not shown to be the generated ' ...
                        'table (check3.json); the status of the run itself was ' R.status '; work stops (Spec 3.7)'];
                    R.status_before_check3 = R.status;
                    R.check3_failed = true;
                    if strcmp(R.status, 'completed')
                        % A run that ended otherwise (a failed chain, the cap,
                        % the early check) keeps that status; check 3 is then
                        % the separate flag check3_failed.
                        R.status = 'check3_failed';
                        R.message = 'check 3 failed: see check3.json';
                    end
                end

                % ---- 7. every recorded fit -> fit files ----------------------
                stage = 'writing the fit files';
                t0 = localNow();
                [fits, kept, notes] = localProcessFits(ctx, nfit, times, C3);
                R.fits = fits;
                R.n_fits = numel(fits);
                R.warnings = [R.warnings, notes];
                % The toolchain, from the evidence of the saved result (of the
                % recordings of the fits where the run saved none).
                [R.toolchain, R.toolchain_evidence, tnotes] = localToolchain(savedTool, fits);
                R.warnings = [R.warnings, tnotes];
                % Three-valued, never a bare flag: 'holds', 'does_not_hold', or
                % 'not_applicable' (data-derived centers); 'unknown' for a fit
                % whose result could not be read. One entry per fit. For the
                % run: 'does_not_hold' if any fit says so, else 'unknown' if
                % any fit is unknown, else the value all fits share.
                states = repmat({'unknown'}, 1, numel(fits));
                for k = 1:numel(fits)
                    if isfield(fits{k}, 'prior_identity_after_fit') && isstruct(fits{k}.prior_identity_after_fit)
                        states{k} = fits{k}.prior_identity_after_fit.state;
                    end
                end
                R.prior_identity.after_fit_by_fit = states;
                if isempty(states) || (~any(strcmp(states, 'does_not_hold')) && any(strcmp(states, 'unknown')))
                    R.prior_identity.after_fit = 'unknown';
                elseif any(strcmp(states, 'does_not_hold'))
                    R.prior_identity.after_fit = 'does_not_hold';
                elseif all(strcmp(states, 'holds'))
                    R.prior_identity.after_fit = 'holds';
                else
                    R.prior_identity.after_fit = 'not_applicable';
                end
                R.timing_seconds.driver_extraction = localNow() - t0;
                R.cmdstan_version = localCmdstanVersion(seams);

                % ---- 8. what the role needs beyond the fit files --------------
                stage = 'writing the files of the role';
                t0 = localNow();
                extra = localRoleFiles(ctx, kept, fits);
                clear kept
                R.role_files = extra.files;
                R.role_records = extra.records;
                R.warnings = [R.warnings, extra.notes];
                R.timing_seconds.role_files = localNow() - t0;

                % ---- 9. the originals that will get a compact copy -----------
                % The copies are made AFTER run_result.json is written (class
                % header, COMPACT COPIES); here each original is only marked.
                R = localCompactPending(R);
                R.rss_bytes_at_end = localRss();
            catch err
                if strcmp(err.identifier, 'PsyRATGamma1516Driver:ended')
                    % a status was set above; nothing more to do
                elseif strcmp(err.identifier, 'PsyRATGamma1516Driver:refused')
                    R.status = 'refused_to_run';
                    R.message = err.message;
                elseif strcmp(err.identifier, 'PsyRATGamma1516Driver:occupied')
                    % The folder belongs to another run: refuse, and write
                    % nothing into it (the result is returned to the caller).
                    R.status = 'refused_to_run';
                    R.message = err.message;
                    writeResult = false;
                else
                    R.driver_error_after_status = R.status;
                    R.status = 'driver_error';
                    R.message = sprintf('while %s: %s', stage, localErrorText(err));
                end
                if isempty(outDir)
                    % The specification could not be read, so the folder is
                    % the folder of its file. A folder that already holds the
                    % result of a run is never written into.
                    outDir = localFolderOf(specFile);
                    if isempty(outDir) || isfile(fullfile(outDir, 'run_result.json'))
                        writeResult = false;
                    end
                end
            end
            localRestoreEnv(oldEnv);
            localRestoreRng(savedRng);

            % ---- 10. run_result.json, atomically, BEFORE the compact copies ------
            R.matlab_version = version;
            R.ended_utc = localUtcText(localNow());
            R.timing_seconds.total = localNow() - started;
            try
                R.disk_bytes = localFolderBytes(outDir);
            catch
                R.disk_bytes = [];
            end
            result = R;
            if ~writeResult
                return
            end
            wrote = false;
            try
                if ~isempty(outDir) && isfolder(outDir)
                    localAtomicText(fullfile(outDir, 'run_result.json'), localSafeJson(R));
                    wrote = true;
                end
            catch werr
                % Last resort: a minimal record, so that a status exists.
                try
                    M = struct('schema', PsyRATGamma1516Driver.ResultSchema, 'run_id', R.run_id, ...
                        'status', 'driver_error', 'message', ['run_result.json could not be written: ' ...
                        localErrorText(werr) '; the status before that was ' R.status]);
                    localAtomicText(fullfile(outDir, 'run_result.json'), PsyRATGamma1516Driver.toJson(M));
                catch
                end
            end

            % ---- 11. the compact copies and compact_result.json ----------------
            % Only after run_result.json is in place, so that a run cut off
            % from outside during the copies is a run that ended, with its
            % originals and without verified copies. Never throws. The
            % answer is returned to the caller beside the result (field
            % compact_result); run_result.json is not written again.
            if wrote
                result.compact_result = localCompactCopies(R, outDir);
            end
        end

        % =================================================================
        % Roles
        % =================================================================
        function S = roleSettings(spec)
            % What a role generates and fits (table in the class header).
            role = spec.role;
            base = role;
            if strcmp(role, 'pilot')
                base = spec.pilot_of;
            end
            V = spec.variant;
            if isempty(V), V = struct(); end
            S = struct('role', role, 'base_role', base, 'design_name', '', 'generating_prior', '', ...
                'fit_prior', '', 'fixed_centers', false, 'family', 'gamma', 'rank_scored', false, ...
                'occasion_prior', [], 'rescale_power10', [], 'no_wall_cap', false, 'verbose', 1, ...
                'fit_file_role', base, 'readings', {{}});
            cellName = '';
            if ~isempty(spec.cell)
                cellName = regexprep(strtrim(char(spec.cell)), '[ ,]+', '_');
            end
            needsCell = any(strcmp(base, {'S4', 'P4', 'P5', 'P6'}));
            if needsCell && ~any(strcmp(cellName, PsyRATGamma1516Generator.realisticCellNames()))
                localRefuse('role %s needs a cell of Spec 6; got ''%s''', base, cellName);
            end
            switch base
                case 'S1'
                    S.design_name = 'S1'; S.generating_prior = 'shipped'; S.fit_prior = 'shipped';
                    S.fixed_centers = true; S.rank_scored = true;
                case {'S2', 'S3'}
                    S.design_name = base; S.generating_prior = 'realistic'; S.fit_prior = 'realistic';
                    S.fixed_centers = true; S.rank_scored = true;
                case 'S4'
                    S.design_name = cellName; S.generating_prior = 'realistic'; S.fit_prior = 'realistic';
                    S.fixed_centers = true; S.rank_scored = true;
                case 'P4'
                    S.design_name = cellName; S.generating_prior = 'realistic'; S.fit_prior = 'shipped';
                    S.fixed_centers = false;
                case 'P5'
                    if ~strcmp(cellName, 'small')
                        localRefuse('P5 refits belong to the small cell (Spec 6, P5); got ''%s''', cellName);
                    end
                    S.design_name = 'small'; S.generating_prior = 'realistic'; S.fit_prior = 'realistic';
                    S.fixed_centers = true;
                    if ~isfield(V, 'occasion_prior') || ~isstruct(V.occasion_prior) || ...
                            ~all(isfield(V.occasion_prior, {'row', 'family', 'scale'}))
                        localRefuse('role P5 needs variant.occasion_prior with row, family and scale');
                    end
                    op = V.occasion_prior;
                    if ~any(strcmp(op.family, {'halft3', 'halfnormal'})) || ~(isnumeric(op.scale) && isscalar(op.scale) && op.scale > 0)
                        localRefuse('variant.occasion_prior.family must be halft3 or halfnormal, with a positive scale');
                    end
                    S.occasion_prior = op;
                case 'P6'
                    if ~strcmp(cellName, 'small')
                        localRefuse('P6 datasets belong to the small cell (Spec 6, P6); got ''%s''', cellName);
                    end
                    S.design_name = 'small'; S.generating_prior = 'realistic'; S.fit_prior = 'realistic';
                    S.fixed_centers = true; S.family = 'lognormal';
                    S.readings{end+1} = 'P6 is fitted with the realistic-region priors and fixed centers of its cell';
                    if isfield(V, 'score_family') && ~strcmp(V.score_family, 'lognormal')
                        localRefuse('role P6 generates lognormal scores; variant.score_family is ''%s''', char(V.score_family));
                    end
                case 'D1'
                    S.design_name = 'reference_size'; S.generating_prior = 'realistic'; S.fit_prior = 'shipped';
                    S.fixed_centers = false;
                case 'check'
                    if ~isfield(V, 'check') || ~isstruct(V.check) || ...
                            ~all(isfield(V.check, {'design_name', 'generating_prior', 'fit_prior', 'fixed_centers'}))
                        localRefuse('role check needs variant.check with design_name, generating_prior, fit_prior and fixed_centers');
                    end
                    S.design_name = char(V.check.design_name);
                    S.generating_prior = char(V.check.generating_prior);
                    S.fit_prior = char(V.check.fit_prior);
                    S.fixed_centers = logical(V.check.fixed_centers);
                    S.fit_file_role = 'check';
                otherwise
                    localRefuse('unknown role ''%s''', base);
            end
            if ~all(ismember({S.generating_prior, S.fit_prior}, {'shipped', 'realistic'}))
                localRefuse('prior sets are ''shipped'' or ''realistic''');
            end
            if strcmp(role, 'pilot')
                S.readings{end+1} = sprintf('a pilot run of %s uses the setting of %s', base, base);
            end
            if isfield(V, 'rescale_power10') && ~isempty(V.rescale_power10)
                k = V.rescale_power10;
                if ~(isnumeric(k) && isscalar(k) && k == round(k))
                    localRefuse('variant.rescale_power10 must be a whole number');
                end
                S.rescale_power10 = double(k);
                S.rank_scored = false;
            end
            if isfield(V, 'no_wall_cap') && ~isempty(V.no_wall_cap)
                S.no_wall_cap = logical(V.no_wall_cap);
            end
            if isfield(V, 'verbose') && ~isempty(V.verbose)
                S.verbose = double(V.verbose);
            end
            S.variant = V;
        end

        % =================================================================
        % Primary quantities and generating values
        % =================================================================
        function names = primaryNames(nmod, resultAnalysis, scoredAnalysis, nsub, reading)
            % Gate names of the primary quantities of Spec 5 for a RESULT of
            % analysis resultAnalysis (15 or 16), ranked for scoredAnalysis.
            %   nmod     number of moderators of the design (1 or 2)
            %   nsub     number of participants (needed for analysis 16: "the
            %            first, the second, and the last participant")
            %   reading  what stands for "the highest-order remainder" of the
            %            difference score, which production does not report
            %            (class header): 'omit' (nothing; 63 and 72 primary
            %            quantities with one moderator), 'event_rows'
            %            (varcomp.R_1(0) and varcomp.R_2(0) as substitutes; 65
            %            and 74), or 'difference_from_printed' (the
            %            specification's own quantity, formed by this driver
            %            as DerivedRemainderName; 64 and 73, the counts of
            %            Spec 5). There is no default.
            % The names are those of psyrat_gamma_difftrt_gate. The sampled
            % correlation cor_id[3,4] is the table row rho_sigma1,sigma2 in an
            % analysis-16 result and the directly gated hyper.cor_id[3,4] in an
            % analysis-15 result (gate, local_hyper_map).
            assert(ischar(reading) && any(strcmp(reading, PsyRATGamma1516Driver.RemainderReadings)), ...
                'PsyRATGamma1516Driver:reading', 'The remainder reading must be one of: %s.', ...
                strjoin(PsyRATGamma1516Driver.RemainderReadings, ', '));
            nterm = 1 + 2 * (nmod == 2);
            names = {};
            % 14 SDs
            for tag = {'p', 'sigma', 'i', 'o', 'pt', 'po', 'io'}
                for e = 1:2
                    names{end+1} = sprintf('varcomp.s_%s,%d', tag{1}, e); %#ok<AGROW>
                end
            end
            % 11 correlations
            names = [names, {'varcomp.rho_p', 'varcomp.rho_ps,1', 'varcomp.rho_ps,2', ...
                'hyper.cor_id[1,4]', 'hyper.cor_id[2,3]'}];
            if resultAnalysis == 16
                names{end+1} = 'varcomp.rho_sigma1,sigma2';
            else
                names{end+1} = 'hyper.cor_id[3,4]';
            end
            names = [names, {'varcomp.rho_i', 'varcomp.rho_o', 'varcomp.rho_pt', 'varcomp.rho_po', 'varcomp.rho_io'}];
            % 4 intercepts
            names = [names, {'varcomp.alpha_1(0)', 'varcomp.alpha_2(0)', 'varcomp.logsigma_1(0)', 'varcomp.logsigma_2(0)'}];
            % 4 moderator coefficients per moderator term
            for j = 1:nterm
                names = [names, {sprintf('varcomp.b_dim,1_%d', j), sprintf('varcomp.b_dim,2_%d', j), ...
                    sprintf('varcomp.b_sigma_dim,1_%d', j), sprintf('varcomp.b_sigma_dim,2_%d', j)}]; %#ok<AGROW>
            end
            % reference profile: G and D (6), the two single-observation ICCs (6)
            tags = PsyRATGamma1516Oracle.KindLabels;
            for k = 1:3
                for q = {'G', 'D', 'ICCg', 'ICCd'}
                    names{end+1} = sprintf('surface.%s.reference.%s', tags{k}, q{1}); %#ok<AGROW>
                end
            end
            % the residual-contrast SD, realized as the gated variance row (reading 1)
            names{end+1} = 'varcomp.sigma^2_pto,e_delta(0)';
            % upper corner: G and D of the three kinds (6)
            corner = 'corner_2';
            if nmod == 2, corner = 'corner_22'; end
            for k = 1:3
                names{end+1} = sprintf('surface.%s.%s.G', tags{k}, corner); %#ok<AGROW>
                names{end+1} = sprintf('surface.%s.%s.D', tags{k}, corner); %#ok<AGROW>
            end
            % observed-scale components of the difference score at the reference profile
            for tag = {'p', 'o', 'i', 'po', 'pt', 'io'}
                names{end+1} = sprintf('varcomp.sigma^2_%s_delta(0)', tag{1}); %#ok<AGROW>
            end
            switch reading
                case 'event_rows'
                    names = [names, {'varcomp.R_1(0)', 'varcomp.R_2(0)'}];
                case 'difference_from_printed'
                    names{end+1} = PsyRATGamma1516Driver.DerivedRemainderName;
                case 'omit'
            end
            names = [names, {'varcomp.Q_1(0)', 'varcomp.Q_2(0)'}];
            % the joint log likelihood, in total and for each event (3)
            names = [names, {'loglik.joint', 'loglik.event1', 'loglik.event2'}];
            if scoredAnalysis == 16
                assert(resultAnalysis == 16, 'PsyRATGamma1516Driver:primary', ...
                    'Participant quantities exist in an analysis-16 result only.');
                % first, second and last participant: G, D and the absolute SEM
                % under the combined universe (9)
                for p = unique([1 2 nsub], 'stable')
                    id = PsyRATGamma1516Driver.participantLabel(p);
                    names = [names, {sprintf('participant.CES.%s.G', id), sprintf('participant.CES.%s.D', id), ...
                        sprintf('participant.CES.%s.SEMd', id)}]; %#ok<AGROW>
                end
            end
        end

        function id = participantLabel(p)
            % The label the generator gives participant p ('P001', ...), which
            % is the text psyrat_gamma_difftrt_reported_draws puts in a
            % participant's profile and the gate in its row name.
            id = sprintf('P%03d', p);
        end

        function params = oracleParams(hyper)
            % The generator's hyperparameter set under the names the oracle
            % reads. The generator stores a 2-by-2 correlation matrix per
            % two-event block; the oracle takes the correlation itself.
            params = struct('b', hyper.b, 'b_dim', hyper.b_dim, 'b_sigma', hyper.b_sigma, ...
                'b_sigma_dim', hyper.b_sigma_dim, 'sd_id', hyper.sd_id, 'cor_id', hyper.cor_id, ...
                'sd_occ', hyper.sd_occ, 'sd_trl', hyper.sd_trl, 'sd_oid', hyper.sd_oid, ...
                'sd_tid', hyper.sd_tid, 'sd_to', hyper.sd_to, ...
                'cor_o', hyper.cor_occ(1, 2), 'cor_t', hyper.cor_trl(1, 2), 'cor_po', hyper.cor_oid(1, 2), ...
                'cor_pt', hyper.cor_tid(1, 2), 'cor_ot', hyper.cor_to(1, 2));
        end

        function V = oracleValues(truth, loglik, resultAnalysis, target)
            % Generating value of every gate name the oracle can state.
            %   truth, loglik   from PsyRATGamma1516Generator (hyper, design,
            %                   effects.person; total and per-event log
            %                   likelihood of the transmitted scores)
            %   resultAnalysis  15 or 16: which result the names are for
            %   target          'population_marginal' (production's default
            %                   surface target) or 'typical_person'
            % V.names, V.values (parallel), V.projection (group_counts, nocc,
            % participant_counts, zmin, zmax, target).
            % Projection: production's default (Spec 1.4; Spec 4, A2), computed
            % from the DESIGN, independently of any fit; localProcessFits
            % compares it with what the fit resolved.
            if nargin < 4 || isempty(target), target = 'population_marginal'; end
            design = truth.design;
            hyper = truth.hyper;
            params = PsyRATGamma1516Driver.oracleParams(hyper);
            [groupCounts, participantCounts] = PsyRATGamma1516Oracle.designCounts(design.counts);
            nocc = 1;                                   % "one occasion" (Spec 3.2, default selection)
            dstudy = struct('ntrials', groupCounts, 'nocc', nocc);
            nmod = design.nmod;
            zmin = min(design.z, [], 1);
            zmax = max(design.z, [], 1);
            names = {}; values = [];
            kinds = PsyRATGamma1516Oracle.KindNames;
            tags = PsyRATGamma1516Oracle.KindLabels;

            % ---- group surface: the reference profile and every corner ------
            profiles = {'reference', zeros(1, nmod)};
            if nmod == 1
                profiles = [profiles; {'corner_1', zmin(1)}; {'corner_2', zmax(1)}];
            else
                ax = [zmin; zmax];                      % row a: first (1) or last (2) node of each axis
                for a = 1:2
                    for c = 1:2
                        profiles = [profiles; {sprintf('corner_%d%d', a, c), [ax(a, 1), ax(c, 2)]}]; %#ok<AGROW>
                    end
                end
            end
            ref = [];
            for r = 1:size(profiles, 1)
                o = PsyRATGamma1516Oracle.evaluate(params, dstudy, profiles{r, 2}, 'Target', target);
                if r == 1, ref = o; end
                for k = 1:3
                    stem = sprintf('surface.%s.%s.', tags{k}, profiles{r, 1});
                    names = [names, {[stem 'G'], [stem 'D'], [stem 'ICCg'], [stem 'ICCd']}]; %#ok<AGROW>
                    values = [values, o.(kinds{k}).G, o.(kinds{k}).D, o.(kinds{k}).iccG, o.(kinds{k}).iccD]; %#ok<AGROW>
                end
            end

            % ---- variance-component table at z = 0 --------------------------
            % Facet tags of the table: p person, o occasion, i trial, po
            % person by occasion, pt person by trial, io trial by occasion;
            % the oracle's component order is P, O, T, PO, PT, OT, POT.
            sym = {'p', 'o', 'i', 'po', 'pt', 'io'};
            for k = 1:6
                for e = 1:2
                    names{end+1} = sprintf('varcomp.sigma^2_%s,%d(0)', sym{k}, e); %#ok<AGROW>
                    values(end+1) = ref.eventVariance(e, k); %#ok<AGROW>
                end
                names{end+1} = sprintf('varcomp.sigma_%s,12(0)', sym{k}); %#ok<AGROW>
                values(end+1) = ref.covariance(k); %#ok<AGROW>
                names{end+1} = sprintf('varcomp.sigma^2_%s_delta(0)', sym{k}); %#ok<AGROW>
                values(end+1) = ref.contrastVariance(k); %#ok<AGROW>
            end
            for e = 1:2
                names = [names, {sprintf('varcomp.R_%d(0)', e), sprintf('varcomp.Q_%d(0)', e), ...
                    sprintf('varcomp.sigma^2_pto,e,%d(0)', e)}]; %#ok<AGROW>
                values = [values, ref.eventVariance(e, 7), ref.observationVariance(e), ref.residualVariance(e)]; %#ok<AGROW>
            end
            names = [names, {'varcomp.sigma_pto,12(0)', 'varcomp.sigma^2_pto,e_delta(0)'}];
            values = [values, ref.covariance(7), ref.residualContrastVariance];
            % The highest-order remainder OF THE DIFFERENCE SCORE (Spec 5; the
            % seventh entry of the oracle's differenceComponents). Production
            % prints no row for it; the driver forms it under its own name when
            % the run's remainder reading is 'difference_from_printed'.
            names{end+1} = PsyRATGamma1516Driver.DerivedRemainderName;
            values(end+1) = ref.differenceComponents(7);

            % ---- sampled hyperparameters (gate, local_hyper_map) --------------
            for e = 1:2
                names = [names, {sprintf('varcomp.alpha_%d(0)', e), sprintf('varcomp.logsigma_%d(0)', e), ...
                    sprintf('varcomp.sigma_%d(0)', e)}]; %#ok<AGROW>
                values = [values, hyper.b(e), hyper.b_sigma(e), exp(hyper.b_sigma(e))]; %#ok<AGROW>
            end
            sds = {'p', hyper.sd_id(1:2); 'sigma', hyper.sd_id(3:4); 'i', hyper.sd_trl; 'o', hyper.sd_occ; ...
                'pt', hyper.sd_tid; 'po', hyper.sd_oid; 'io', hyper.sd_to};
            for k = 1:size(sds, 1)
                for e = 1:2
                    names{end+1} = sprintf('varcomp.s_%s,%d', sds{k, 1}, e); %#ok<AGROW>
                    values(end+1) = sds{k, 2}(e); %#ok<AGROW>
                end
            end
            names = [names, {'varcomp.rho_p', 'varcomp.rho_ps,1', 'varcomp.rho_ps,2', ...
                'hyper.cor_id[1,4]', 'hyper.cor_id[2,3]'}];
            values = [values, hyper.cor_id(1, 2), hyper.cor_id(1, 3), hyper.cor_id(2, 4), ...
                hyper.cor_id(1, 4), hyper.cor_id(2, 3)];
            if resultAnalysis == 16
                names{end+1} = 'varcomp.rho_sigma1,sigma2';
            else
                names{end+1} = 'hyper.cor_id[3,4]';
            end
            values(end+1) = hyper.cor_id(3, 4);
            names = [names, {'varcomp.rho_i', 'varcomp.rho_o', 'varcomp.rho_pt', 'varcomp.rho_po', 'varcomp.rho_io'}];
            values = [values, hyper.cor_trl(1, 2), hyper.cor_occ(1, 2), hyper.cor_tid(1, 2), ...
                hyper.cor_oid(1, 2), hyper.cor_to(1, 2)];
            % Slopes: element 2j - 2 + e of the generator's vector belongs to
            % moderator term j and event e (the Stan program's interleaving);
            % the table names it b_dim,<e>_<j>.
            for j = 1:design.nterm
                for e = 1:2
                    names = [names, {sprintf('varcomp.b_dim,%d_%d', e, j), sprintf('varcomp.b_sigma_dim,%d_%d', e, j)}]; %#ok<AGROW>
                    values = [values, hyper.b_dim(2 * j - 2 + e), hyper.b_sigma_dim(2 * j - 2 + e)]; %#ok<AGROW>
                end
            end

            % ---- joint log likelihood of the transmitted scores ---------------
            if isfinite(loglik.total)
                names = [names, {'loglik.joint', 'loglik.event1', 'loglik.event2'}];
                values = [values, loglik.total, loglik.event(1), loglik.event(2)];
            end

            % ---- participants (analysis 16) -------------------------------------
            if resultAnalysis == 16
                for p = 1:design.nsub
                    person = struct('z', design.z(p, :), 'scaleEffect', truth.effects.person(p, 3:4), ...
                        'cellCounts', transpose(squeeze(design.counts(p, :, :))));
                    own = PsyRATGamma1516Oracle.participant(params, person, nocc);
                    id = PsyRATGamma1516Driver.participantLabel(p);
                    for k = 1:3
                        stem = sprintf('participant.%s.%s.', tags{k}, id);
                        names = [names, {[stem 'G'], [stem 'D'], [stem 'ICCg'], [stem 'ICCd'], ...
                            [stem 'SEMg'], [stem 'SEMd']}]; %#ok<AGROW>
                        values = [values, own.(kinds{k}).G, own.(kinds{k}).D, own.(kinds{k}).iccG, ...
                            own.(kinds{k}).iccD, own.(kinds{k}).semRelative, own.(kinds{k}).semAbsolute]; %#ok<AGROW>
                    end
                end
            end
            assert(numel(unique(names)) == numel(names), 'PsyRATGamma1516Driver:oracle', ...
                'The oracle map names a quantity twice.');
            V = struct('names', {names}, 'values', values, 'projection', struct('group_counts', groupCounts, ...
                'nocc', nocc, 'participant_counts', participantCounts, 'zmin', zmin, 'zmax', zmax, 'target', target));
        end

        % =================================================================
        % The data hash (datahash.py is the definition)
        % =================================================================
        function text = canonicalText(participant, occasion, event, trial, score)
            % The exact text whose bytes are hashed: the header line, the
            % number of rows, and one line per score,
            % <participant>,<occasion>,<event>,<trial>,<score>, the score in C
            % '%.6e' form or NaN, Inf, -Inf. Every line ends with a line feed.
            n = numel(score);
            assert(numel(participant) == n && numel(occasion) == n && numel(event) == n && numel(trial) == n, ...
                'PsyRATGamma1516Driver:hash', 'The five columns must have the same length.');
            idx = [participant(:), occasion(:), event(:), trial(:)];
            assert(all(idx(:) == round(idx(:)) & idx(:) >= 1), 'PsyRATGamma1516Driver:hash', ...
                'Indices are 1-based positive integers.');
            score = double(score(:));
            head = sprintf('%s\n%d\n', PsyRATGamma1516Driver.DataHeader, n);
            if all(isfinite(score))
                body = sprintf('%d,%d,%d,%d,%.6e\n', transpose([idx, score]));
            else
                lines = cell(n, 1);
                for r = 1:n
                    lines{r} = sprintf('%d,%d,%d,%d,%s\n', idx(r, 1), idx(r, 2), idx(r, 3), idx(r, 4), ...
                        PsyRATGamma1516Driver.formatScore(score(r)));
                end
                body = [lines{:}];
            end
            text = [head body];
        end

        function s = formatScore(y)
            % A score as it is hashed (datahash.format_score).
            if isnan(y)
                s = 'NaN';
            elseif isinf(y)
                if y > 0, s = 'Inf'; else, s = '-Inf'; end
            else
                s = sprintf('%.6e', y);
            end
        end

        function h = dataHash(participant, occasion, event, trial, score)
            h = PsyRATGamma1516Driver.sha256Text( ...
                PsyRATGamma1516Driver.canonicalText(participant, occasion, event, trial, score));
        end

        function rec = refusalRecord(score)
            % The generator's refusal decision as the recomputable record of
            % datahash.refusal_criterion, or [] when the dataset is acceptable.
            % The scores are those CmdStan receives (the transmitted scores).
            % Three rules, decided from the scores alone and applied in this
            % order of precedence; the first rule that any score breaks is
            % the rule of the record, and only the scores that break it are
            % counted and located:
            %   1. non_finite_score: a score is NaN, Inf or -Inf.
            %   2. non_positive_score: every score is finite, and a score is
            %      not greater than zero (zero, including -0, or negative).
            %   3. score_below_smallest_normal_double: every score is finite
            %      and positive, and a score is below realmin
            %      (2.2250738585072014e-308), the smallest normal double.
            %      CmdStan's data reader rejects such a value ("beyond
            %      numeric range") and every chain stops at once (ruling of
            %      2026-11-27, item 3). realmin itself is accepted.
            score = double(score(:));
            n = numel(score);
            rec = [];
            bad = find(~isfinite(score));
            rule = 'non_finite_score';
            if isempty(bad)
                bad = find(~(score > 0));
                rule = 'non_positive_score';
            end
            if isempty(bad)
                % Reached only when every score is finite and positive, so
                % this finds exactly the positive scores below realmin.
                bad = find(score < realmin);
                rule = 'score_below_smallest_normal_double';
            end
            if ~isempty(bad)
                rec = struct('rule', rule, 'n_scores', n, 'n_offending', numel(bad), ...
                    'first_offending_row', bad(1), ...
                    'first_offending_value', PsyRATGamma1516Driver.formatScore(score(bad(1))));
            end
        end

        % =================================================================
        % Writing a fit file (fitfile.py, schema psyrat-g1516-fit/1)
        % =================================================================
        function [jsonFile, binSha] = writeFitFile(folder, meta, X, samplerX)
            % Write <fit_id>.draws.bin and <fit_id>.fit.json.
            %   meta      struct with every key of the schema except draws,
            %             which is filled here (its sampler_columns may be
            %             given; default lp__, energy__, divergent__,
            %             treedepth__)
            %   X         iterations by chains by K: one column per entry of
            %             meta.quantities, chain 1 first, sampling order
            %             within a chain
            %   samplerX  iterations by chains by number of sampler columns
            % The binary is little-endian float64 in column-major order, which
            % is the order MATLAB stores a 3-D array in, so fwrite of the
            % arrays is the layout fitfile.py reads. Both files are written
            % to a temporary name and renamed, the binary first: a .fit.json
            % never exists without its draws.
            cols = {'lp__', 'energy__', 'divergent__', 'treedepth__'};
            if isfield(meta, 'draws') && isstruct(meta.draws) && isfield(meta.draws, 'sampler_columns')
                cols = reshape(meta.draws.sampler_columns, 1, []);
            end
            [niter, nchains, K] = size(X);
            assert(K == numel(meta.quantities), 'PsyRATGamma1516Driver:fitfile', ...
                'One column of draws per listed quantity is required.');
            assert(size(samplerX, 1) == niter && size(samplerX, 2) == nchains && size(samplerX, 3) == numel(cols), ...
                'PsyRATGamma1516Driver:fitfile', 'The sampler columns do not have the shape of the draws.');
            binName = [meta.fit_id '.draws.bin'];
            binFile = fullfile(folder, binName);
            fid = fopen([binFile '.tmp'], 'w', 'ieee-le');
            assert(fid > 0, 'PsyRATGamma1516Driver:fitfile', 'Cannot write %s.', binFile);
            closer = onCleanup(@() fclose(fid));
            fwrite(fid, double(X), 'float64', 0, 'ieee-le');
            fwrite(fid, double(samplerX), 'float64', 0, 'ieee-le');
            clear closer
            localRename([binFile '.tmp'], binFile);
            binSha = PsyRATGamma1516Driver.sha256File(binFile);
            meta.draws = struct('file', binName, 'sha256', binSha, 'dtype', 'float64-le', ...
                'iterations', niter, 'chains', nchains, 'n_quantities', K, 'sampler_columns', {cols});
            jsonFile = fullfile(folder, [meta.fit_id '.fit.json']);
            localAtomicText(jsonFile, PsyRATGamma1516Driver.toJson(meta));
        end

        function [X, names, samplerX] = readFitFile(jsonFile)
            % Read a fit file back (tests; the pruning condition of Spec 10
            % "the stored extract has been read back").
            meta = jsondecode(fileread(jsonFile));
            d = meta.draws;
            ncol = d.n_quantities + numel(d.sampler_columns);
            fid = fopen(fullfile(fileparts(jsonFile), d.file), 'r', 'ieee-le');
            assert(fid > 0, 'PsyRATGamma1516Driver:fitfile', 'Cannot read the draws of %s.', jsonFile);
            closer = onCleanup(@() fclose(fid));
            flat = fread(fid, Inf, 'float64=>double', 0, 'ieee-le');
            clear closer
            assert(numel(flat) == d.iterations * d.chains * ncol, 'PsyRATGamma1516Driver:fitfile', ...
                'The draws file has another size than its metadata implies.');
            A = reshape(flat, d.iterations, d.chains, ncol);
            X = A(:, :, 1:d.n_quantities);
            samplerX = A(:, :, d.n_quantities + 1:end);
            if iscell(meta.quantities)
                names = cellfun(@(q) q.name, meta.quantities, 'UniformOutput', false);
            else
                names = {meta.quantities.name};
            end
            names = reshape(names, 1, []);
        end

        % =================================================================
        % Extraction of one fit: the per-draw values behind the gate's table
        % =================================================================
        function E = extractFit(REL, G, alter)
            % Chain-ordered draws of every row of the gate's per-quantity table.
            %   REL    the result of one fit (one fitted stratum)
            %   G      the gate record of that fit (psyrat_gamma_difftrt_gate)
            %   alter  TEST SEAM, and nothing else: a handle(name, x) that
            %          returns the iterations-by-chains column to use in place
            %          of x, applied before the column is verified, so that a
            %          test can show that a damaged column is refused
            % E.ok, E.reason; E.names (the gate's row names, in the order of
            % the columns), E.rows (the row of the gate's table behind each
            % column), E.X (iterations by chains by K), E.samplerX
            % (iterations by chains by 4: lp, energy, divergent, treedepth),
            % E.max_rel_deviation, E.max_diagnostic_deviation, E.n_rhat_by_tie_state,
            % E.seam_seconds, E.verify_seconds, E.resolved (what the seam resolved).
            %
            % WHAT IS VERIFIED BEFORE A COLUMN COUNTS AS WRITABLE (localVerifyColumn).
            % The gate's own diagnostics are computed again ON THE COLUMN AS IT
            % WILL BE WRITTEN, by the call the gate makes for that row
            % (psyrat_mcmc_precision with the row's two endpoints as thresholds
            % and the row's tail option, on the iterations-by-chains matrix),
            % and must equal the gate's table: rank-normalized split R-hat, bulk
            % and tail effective sample size, and the Monte Carlo standard
            % error of the mean, each to a relative 1e-12 (R-hat may instead
            % equal one of the three values PsyRATRhatTieStates gives for the
            % column, the known rounding ambiguity of the two middle folded
            % draws). The mean, the seam's point value, and, where the summary
            % stores an interval, the two quantiles OF THE WRITTEN COLUMN must
            % equal the gate's record to a relative 1e-9.
            % WHAT THAT DETECTS: other draws; a column in the stored (permuted)
            % order; draws moved between chains; a general permutation of the
            % draws within a chain. Each changes the split-chain statistics.
            % WHAT IT CANNOT DETECT, by construction of those statistics:
            %   - a chain written back to front. Its two halves are the same
            %     set of half-chains, and a reversed sequence has the same
            %     autocovariance at every lag, so R-hat, both effective
            %     sample sizes and the standard error are unchanged;
            %   - an exchange of whole chains.
            % Both limits are closed outside this file: the recording hook
            % moves each fit's chain files beside the recording
            % (record/chains/attempt<KK>), every column that is a direct copy
            % of a column of those files says so in the fit file (csv_column),
            % and the orchestration compares lp__ and those columns with the
            % files chain by chain and iteration by iteration. Within this
            % file, chain order rests on the capture's verified index and on
            % lp__ coming from the same non-permuted extract.
            % A COLUMN THAT FAILS IS MARKED, NOT DROPPED. E.n_unverified counts
            % the columns that are not 'verified' and E.n_mismatch those of
            % them that were compared and differ. E.order_check holds
            % per column 'verified', 'mismatch:<first comparison that failed>'
            % or 'not_reverified:gate_kernel_<status>' (a row whose precision
            % kernel did not run in the gate has no diagnostics to compare:
            % its record is copied as it stands). The caller writes the file
            % and keeps it out of the scoring (not_for_scoring) when any
            % column is not verified.
            if nargin < 3, alter = []; end
            E = struct('ok', false, 'reason', '', 'names', {{}}, 'rows', [], 'X', [], 'samplerX', [], ...
                'order_check', {{}}, 'n_unverified', 0, 'n_mismatch', 0, ...
                'max_rel_deviation', NaN, 'max_diagnostic_deviation', NaN, 'n_rhat_by_tie_state', 0, ...
                'seam_seconds', NaN, 'verify_seconds', NaN, 'resolved', []);
            if ~(isstruct(G) && isscalar(G) && isfield(G, 'strata') && isstruct(G.strata) && ~isempty(G.strata))
                E.reason = 'gate_record_unavailable';
                return
            end
            if numel(G.strata) ~= 1
                E.reason = 'more_than_one_stratum';   % the validation designs have one
                return
            end
            s = 1;
            % ---- chain order: the stratum's index record and its binding ------
            if ~(isfield(REL, 'out') && isfield(REL.out, 'draw_index') && numel(REL.out.draw_index) >= s && ...
                    isfield(REL.out, 'b') && numel(REL.out.b) >= s)
                E.reason = 'chain_order_unavailable:no_draw_index';
                return
            end
            index = REL.out.draw_index{s};
            binding = struct('stratum', s);
            binding.order_source = REL.out.b{s};
            [xb, okb, whyb] = psyrat_gamma_difftrt_chainorder_field(REL.out, 'b', s);
            if ~okb
                E.reason = ['chain_order_unavailable:' whyb];
                return
            end
            T = G.strata(s).quantities;
            if ~istable(T) || height(T) == 0
                E.reason = 'gate_table_empty';
                return
            end
            tnames = reshape(T.name, 1, []);
            if numel(unique(tnames)) ~= numel(tnames)
                E.reason = 'gate_table_has_duplicate_names';
                return
            end
            rowOf = containers.Map(tnames, 1:numel(tnames));
            P = psyrat_gamma_difftrt_policy();

            niter = size(xb, 1); nchains = size(xb, 2); ndraws = niter * nchains;
            edge = (1 - G.selection.CI) / 2;           % the summary's own expression for the tail area

            K = numel(tnames);
            X = nan(niter, nchains, K);
            filled = false(1, K);
            order = zeros(1, 0);
            pts = nan(1, K);                           % the seam's point value of each seam row

            % ---- (a) rows the gate takes from their own stored draws -----------
            for r = 1:K
                name = tnames{r};
                x = [];
                if strncmp(name, 'hyper.cor_id[', 13)
                    ij = sscanf(name, 'hyper.cor_id[%d,%d]');
                    [xc, ok, why] = psyrat_gamma_difftrt_chainorder_field(REL.out, 'cor_id', s);
                    if ~ok, E.reason = ['chain_order_unavailable:' why]; return, end
                    x = xc(:, :, ij(1), ij(2));
                elseif strcmp(name, 'loglik.joint')
                    [xl, ok, why] = psyrat_gamma_difftrt_chainorder_field(REL.out, 'joint_log_lik', s);
                    if ~ok, E.reason = ['draws_unavailable:joint_log_lik:' why]; return, end
                    x = xl(:, :, 1);
                elseif any(strcmp(name, {'loglik.event1', 'loglik.event2'}))
                    [xl, ok, why] = psyrat_gamma_difftrt_chainorder_field(REL.out, 'joint_log_lik_event', s);
                    if ~ok, E.reason = ['draws_unavailable:joint_log_lik_event:' why]; return, end
                    x = xl(:, :, 1 + strcmp(name, 'loglik.event2'));
                end
                if isempty(x), continue, end
                X(:, :, r) = x;
                filled(r) = true;
                order(end+1) = r; %#ok<AGROW>
            end

            % ---- (b) the per-draw seam, at the gate's own selection -------------
            % The gate passes its selection without reltype and sets reltype
            % per call: once for an analysis-15 result, once per coefficient
            % kind of the participant table for an analysis-16 result.
            kinds = reshape(double(G.selection.reltype), 1, []);
            seamsel = rmfield(G.selection, 'reltype');
            is16 = strcmp(REL.analysis, 'ic_diff_dynrel_sserrvar_trt');
            ncall = 1;
            if is16, ncall = numel(kinds); end
            tags = {'CE', 'CS', 'CES'};
            t0 = localNow();
            for c = 1:ncall
                sc = seamsel;
                sc.reltype = kinds(c);
                Q = psyrat_gamma_difftrt_reported_draws(REL, 'all', sc);
                if ~(isstruct(Q) && numel(Q) == 1 && islogical(Q.seam_ok) && Q.seam_ok && isempty(Q.reasons))
                    why = 'no_reason_given';
                    if isstruct(Q) && ~isempty(Q) && iscellstr(Q(1).reasons) && ~isempty(Q(1).reasons) %#ok<ISCLSTR>
                        why = Q(1).reasons{1};
                    end
                    E.reason = ['seam_not_ok:' why];
                    return
                end
                if Q.ndraws ~= ndraws
                    E.reason = 'seam_draw_count_differs_from_index';
                    return
                end
                if c == 1
                    E.resolved = struct('ci', Q.ci, 'surface_target', Q.surface_target, 'obs_ev', Q.obs_ev, ...
                        'nocc', Q.nocc, 'z1', Q.z1, 'z2', Q.z2);
                end
                qs = Q.quantities;
                isPart = strncmp({qs.name}, 'participant.', 12);
                if c == 1
                    take = find(true(1, numel(qs)));
                else
                    take = find(isPart);
                end
                % Gate names of the records taken (the gate adds the
                % coefficient kind to a participant's name; local_describe).
                gname = cell(1, numel(take));
                for j = 1:numel(take)
                    q = qs(take(j));
                    if isPart(take(j))
                        idstr = q.profile(numel('participant:') + 1:end);
                        lastdot = find(q.name == '.', 1, 'last');
                        gname{j} = ['participant.' tags{kinds(c)} '.' idstr '.' q.name(lastdot + 1:end)];
                    else
                        gname{j} = q.name;
                    end
                end
                % Stored order to chain order, in blocks of at most 64 MB.
                per = max(1, floor(64e6 / (8 * ndraws)));
                for first = 1:per:numel(take)
                    block = first:min(numel(take), first + per - 1);
                    M = nan(ndraws, numel(block));
                    for j = 1:numel(block)
                        d = qs(take(block(j))).draws;
                        if ~(isnumeric(d) && isreal(d) && numel(d) == ndraws)
                            E.reason = ['no_usable_draw_vector:' gname{block(j)}];
                            return
                        end
                        M(:, j) = double(d(:));
                    end
                    [Xc, ok, why] = psyrat_gamma_difftrt_chainorder(M, index, binding);
                    if ~ok
                        E.reason = ['chain_order_unavailable:' why];
                        return
                    end
                    for j = 1:numel(block)
                        name = gname{block(j)};
                        if ~isKey(rowOf, name)
                            E.reason = ['seam_record_without_gate_row:' name];
                            return
                        end
                        r = rowOf(name);
                        if filled(r)
                            E.reason = ['gate_row_filled_twice:' name];
                            return
                        end
                        X(:, :, r) = Xc(:, :, j);
                        filled(r) = true;
                        order(end+1) = r; %#ok<AGROW>
                        pts(r) = localScalarOrNaN(qs(take(block(j))).pt);
                    end
                end
                clear Q qs
            end
            E.seam_seconds = localNow() - t0;
            if ~all(filled)
                missing = tnames(~filled);
                E.reason = sprintf('gate_rows_without_draws:%d:%s', numel(missing), missing{1});
                return
            end

            % ---- (c) every column against the gate's record of it ---------------
            t0 = localNow();
            hasTie = exist('PsyRATRhatTieStates', 'class') == 8;
            worst = 0; worstDiag = 0; nTie = 0;
            check = repmat({'verified'}, 1, K);
            for r = 1:K
                x = X(:, :, r);
                if ~isempty(alter)
                    x = alter(tnames{r}, x);
                    X(:, :, r) = x;
                end
                if any(strcmp(T.kernel_status{r}, {'error', 'not_run'}))
                    % The gate has no diagnostics for this row; its record is
                    % copied as it stands and the column is not re-verified.
                    check{r} = ['not_reverified:gate_kernel_' T.kernel_status{r}];
                    continue
                end
                [dev, ddev, ok, why, tie] = localVerifyColumn(x, pts(r), T, r, P, edge, hasTie);
                if isfinite(dev), worst = max(worst, dev); end
                worstDiag = max(worstDiag, ddev);
                nTie = nTie + tie;
                if ~ok
                    check{r} = ['mismatch:' why];
                end
            end
            E.verify_seconds = localNow() - t0;

            % ---- (d) sampler columns, from the capture ---------------------------
            if ~(isfield(REL.out, 'sampler_diag') && numel(REL.out.sampler_diag) >= s && isstruct(REL.out.sampler_diag{s}))
                E.reason = 'sampler_diag_unavailable';
                return
            end
            sd = REL.out.sampler_diag{s};
            cols = {'lp', 'energy', 'divergent', 'treedepth'};
            SX = nan(niter, nchains, numel(cols));
            for j = 1:numel(cols)
                if ~isfield(sd, cols{j}) || ~isequal(size(sd.(cols{j})), [niter nchains])
                    E.reason = ['sampler_diag_unavailable:' cols{j}];
                    return
                end
                SX(:, :, j) = double(sd.(cols{j}));
            end

            % Columns in the order in which they were produced (direct rows,
            % the first seam call, then the participant tables).
            E.names = tnames(order);
            E.rows = order;
            E.order_check = check(order);
            E.n_unverified = nnz(~strcmp(E.order_check, 'verified'));
            E.n_mismatch = nnz(strncmp(E.order_check, 'mismatch:', 9));   % the rest were not re-verified
            E.X = X(:, :, order);
            E.samplerX = SX;
            E.max_rel_deviation = worst;
            E.max_diagnostic_deviation = worstDiag;
            E.n_rhat_by_tie_state = nTie;
            E.ok = true;
        end

        % =================================================================
        % Whether production's loader would load a generated table
        % =================================================================
        function L = loadability(p, e, o, nsub)
            % The two coverage rules of psyrat_loadfile.m, applied to the
            % participant, event and occasion index of every row of a table
            % that has both an event and a time column, as the loader applies
            % them, within each group:
            %   meas:mismatchedevents     the number of DISTINCT EVENTS with
            %                             at least one score must be the same
            %                             for every participant
            %   meas:mismatchedoccasions  the number of DISTINCT (EVENT,
            %                             OCCASION) PAIRS with at least one
            %                             score must be the same for every
            %                             participant
            % (the loader groups the scores by id, event and time and counts
            % the groups per id; it compares COUNTS, not which cells they
            % are). A table that breaks either rule cannot be read through
            % psyrat_run, whatever the model could do with it.
            %   L.loadable            both counts are uniform
            %   L.reason              '' or 'design_not_loadable:
            %                         participants_differ_in_event_count' or
            %                         '...in_cell_count' (the first rule the
            %                         loader would stop at)
            %   L.cells_per_participant, L.events_per_participant
            %                         1 by nsub, in the order of the
            %                         participant index
            %   L.cell_counts, L.participants_with_count
            %                         the distinct cell counts and how many
            %                         participants have each
            %   L.participants_by_count  text, the participant labels by count
            p = double(p(:)); e = double(e(:)); o = double(o(:));
            pe = unique([p e], 'rows');
            peo = unique([p e o], 'rows');
            eventsPer = reshape(accumarray(pe(:, 1), 1, [nsub 1]), 1, []);
            cellsPer = reshape(accumarray(peo(:, 1), 1, [nsub 1]), 1, []);
            counts = unique(cellsPer);
            L = struct('loadable', true, 'reason', '', 'cells_per_participant', cellsPer, ...
                'events_per_participant', eventsPer, 'cell_counts', counts, ...
                'participants_with_count', arrayfun(@(c) nnz(cellsPer == c), counts), 'participants_by_count', '');
            parts = cell(1, numel(counts));
            for k = 1:numel(counts)
                who = find(cellsPer == counts(k));
                parts{k} = sprintf('%d cells: %d participant(s), %s to %s', counts(k), numel(who), ...
                    PsyRATGamma1516Driver.participantLabel(who(1)), PsyRATGamma1516Driver.participantLabel(who(end)));
            end
            L.participants_by_count = strjoin(parts, '; ');
            if numel(unique(eventsPer)) > 1
                L.loadable = false;
                L.reason = 'design_not_loadable:participants_differ_in_event_count';
            elseif numel(counts) > 1
                L.loadable = false;
                L.reason = 'design_not_loadable:participants_differ_in_cell_count';
            end
        end

        % =================================================================
        % The toolchain of a fit, from the evidence a result holds
        % =================================================================
        function [T, info] = toolchainFromResult(REL)
            % What a result RECORDS about the toolchain that made it. Nothing
            % is computed from the installed tree here: a value is copied
            % from the result or it is null.
            %   make_local_sha256  out.sampler_diag{s}.cmdstan_build
            %   stanc_sha256       (the capture hashed make/local and
            %   make_settings_sha256  bin/stanc of the CmdStan home the fit
            %                      used; make_local_sha256 is 'absent' when
            %                      that CmdStan has no make/local;
            %                      make_settings_sha256 is the hash of the
            %                      C++ build settings as make evaluates
            %                      them in that home, compiler and flags,
            %                      psyrat_cmdstan_make_settings)
            %   stan_version       out.sampler_diag{s}.args_echo, one entry
            %   stanc_version      per chain, as CmdStan echoed it into the
            %   stancflags         chain's header ('major.minor.patch';
            %                      the stanc line; stancflags as the capture
            %                      stores it: 'sha256:<hex>' of the echoed
            %                      text, or '<empty>' for a flag line that is
            %                      present and empty)
            %   matlabstan_sha256  out.gamma_difftrt_certificate.fit.files:
            %                      the entry of kind 'directory' whose path
            %                      begins 'bundled_dependents/MatlabStan-',
            %                      status 'hashed'. It is the hash of the
            %                      copy of MatlabStan that ran, taken by the
            %                      fit certificate, which finalize stores,
            %                      so only a SAVED result has it.
            % (Fields of psyrat_gamma_difftrt_capture and
            % psyrat_gamma_difftrt_certificate as written for the fit
            % certificate; a result of a toolbox without them has none.)
            % ONE VALUE ACROSS CHAINS AND STRATA is required for every key. A
            % key is null when its field is absent in any stratum or chain,
            % when it holds the capture's mark for "not available" ('', or
            % '<not_echoed>'; for the stanc version also '<empty>'), or when
            % the values differ. info.why.<key> says which ('' when the key
            % has a value), info.missing lists the null keys, and
            % info.matlabstan_location is the certificate's note on where
            % that copy lies ('toolbox' or 'outside_toolbox').
            keys = PsyRATGamma1516Driver.ToolchainKeys;
            T = struct();
            why = struct();
            for k = 1:numel(keys)
                T.(keys{k}) = [];
                why.(keys{k}) = '';
            end
            info = struct('missing', {{}}, 'why', why, 'matlabstan_location', [], 'n_strata', 0, ...
                'model_binary_sha256', {{}});
            sdiag = {};
            try
                if iscell(REL.out.sampler_diag)
                    sdiag = REL.out.sampler_diag;
                end
            catch
                sdiag = {};
            end
            info.n_strata = numel(sdiag);
            % key, group, field, values that mean "not available"
            spec = { ...
                'make_local_sha256', 'cmdstan_build', 'make_local_sha256', {''}; ...
                'stanc_sha256',      'cmdstan_build', 'stanc_sha256',      {''}; ...
                'make_settings_sha256', 'cmdstan_build', 'make_settings_sha256', {''}; ...
                'stan_version',      'args_echo',     'stan_version',      {'', '<not_echoed>'}; ...
                'stanc_version',     'args_echo',     'stanc_version',     {'', '<empty>', '<not_echoed>'}; ...
                'stancflags',        'args_echo',     'stancflags',        {'', '<not_echoed>'}};
            for k = 1:size(spec, 1)
                [T.(spec{k, 1}), info.why.(spec{k, 1})] = localToolValue(sdiag, spec{k, 2}, spec{k, 3}, spec{k, 4});
            end
            % ---- the model binary of each stratum: recorded, NEVER COMPARED ------
            % cmdstan_build.model_binary_sha256 is the hash of the executable
            % CmdStan compiled for this fit. It is NOT a key of "toolchain":
            % every fit is compiled under a new model name
            % (psyrat_computevarcomp, psyrat_modelname: a time stamp and a
            % random number), and stanc writes that name into the program it
            % generates (the model class and its name string), so two fits of
            % one unchanged toolchain have different binaries. The product
            % says the same of it ("informational", psyrat_cmdstan_make_
            % settings). It is kept in the evidence, per stratum, for a reader
            % who wants to know which binary ran.
            for sIdx = 1:numel(sdiag)
                h = '';
                try
                    h = char(sdiag{sIdx}.cmdstan_build.model_binary_sha256);
                catch
                end
                info.model_binary_sha256{end+1} = h;
            end
            % ---- the copy of MatlabStan that ran, from the fit certificate ------
            try
                files = REL.out.gamma_difftrt_certificate.fit.files;
                paths = {files.path};
                j = find(strncmp(paths, 'bundled_dependents/MatlabStan-', 30) & strcmp({files.kind}, 'directory'));
                if numel(j) ~= 1
                    info.why.matlabstan_sha256 = sprintf('the fit certificate has %d directory entries for MatlabStan', numel(j));
                elseif ~(strcmp(files(j).status, 'hashed') && ischar(files(j).sha256) && ~isempty(files(j).sha256))
                    % sprintf, not concatenation: the status comes from a
                    % stored record and may be an empty of any shape.
                    info.why.matlabstan_sha256 = sprintf('the fit certificate did not hash the MatlabStan directory (status %s)', ...
                        char(files(j).status));
                else
                    T.matlabstan_sha256 = files(j).sha256;
                    if isfield(files, 'location'), info.matlabstan_location = files(j).location; end
                end
            catch
                info.why.matlabstan_sha256 = 'the result holds no fit certificate (out.gamma_difftrt_certificate.fit.files)';
            end
            for k = 1:numel(keys)
                if isempty(T.(keys{k}))
                    info.missing{end+1} = keys{k};
                end
            end
        end

        % =================================================================
        % Check 2 material: two runs of one dataset, analyses 15 and 16
        % =================================================================
        function repo = repoState(root)
            % The commit and the state of the pinned worktree, and whether
            % every file of the fit and summary closure that WHICH can resolve
            % is the file under it (so that a stub left on the path by an
            % aborted test, or another checkout, cannot stand in for the
            % product). Fields: head, dirty, detail, toolbox_under_root,
            % outside (names that resolve to another file, and essential
            % names that do not resolve), unresolved (other names WHICH
            % cannot resolve; reported, not refused), closure_source,
            % n_checked.
            repo = struct('head', '', 'dirty', true, 'detail', '', 'toolbox_under_root', false, ...
                'outside', {{}}, 'unresolved', {{}}, 'closure_source', 'list stated in PsyRATGamma1516Driver', 'n_checked', 0);
            if ~isfolder(root)
                repo.detail = 'worktree_root does not exist';
                return
            end
            [st, out] = system(sprintf('git -C "%s" rev-parse HEAD', root));
            if st ~= 0
                repo.detail = ['git rev-parse failed: ' strtrim(out)];
                return
            end
            repo.head = strtrim(out);
            [st, out] = system(sprintf('git -C "%s" status --porcelain', root));
            if st ~= 0
                repo.detail = ['git status failed: ' strtrim(out)];
                return
            end
            repo.dirty = ~isempty(strtrim(out));
            if repo.dirty
                lines = strsplit(strtrim(out), newline);
                repo.detail = sprintf('%d path(s), first: %s', numel(lines), strtrim(lines{1}));
            end
            % THE CLOSURE, FROM THE FILES THEMSELVES: every .m file under
            % subroutines/, psyrat_run.m, the run-time folders of the bundled
            % MatlabStan (its root, +mstan and psis; not Examples and Tests)
            % and of the bundled process manager, and the four test helpers a
            % run uses. For each, the name MATLAB would call must resolve, with
            % WHICH, to THAT file (java.nio.file.Files.isSameFile, which
            % follows links and the case rules of the file system). A name
            % that resolves to another file, inside the worktree or outside,
            % is refused: a stub or another checkout would run in its place.
            % A name that does not resolve at all is refused when it is on
            % the short list of files every run calls (localClosureNames), and
            % reported otherwise (a folder that is not on the path cannot run).
            files = localClosureFiles(root);
            essential = localClosureNames();
            repo.closure_source = 'every .m file of subroutines/, psyrat_run.m, bundled MatlabStan and process manager, four test helpers';
            for k = 1:size(files, 1)
                name = files{k, 1};
                w = which(name);
                if isempty(w)
                    if any(strcmp(name, essential))
                        repo.outside{end+1} = [name ' (not on the path)'];
                    else
                        repo.unresolved{end+1} = name;
                    end
                    continue
                end
                repo.n_checked = repo.n_checked + 1;
                same = false;
                try
                    same = java.nio.file.Files.isSameFile(java.io.File(w).toPath(), java.io.File(files{k, 2}).toPath());
                catch
                end
                if ~same
                    repo.outside{end+1} = [name ' -> ' w];
                end
            end
            for k = 1:numel(essential)
                if ~any(strcmp(essential{k}, files(:, 1)))
                    repo.outside{end+1} = [essential{k} ' (no such file in the worktree)'];
                end
            end
            repo.toolbox_under_root = isempty(repo.outside) && repo.n_checked > 0;
            if ~repo.toolbox_under_root
                first = 'no closure file was found under worktree_root';
                if ~isempty(repo.outside), first = repo.outside{1}; end
                repo.detail = strtrim([repo.detail ' ' sprintf('%d name(s), first: %s', numel(repo.outside), first)]);
            end
        end

        function [stanData, program] = emitStanData(args, folder)
            % The Stan data and the program text that PRODUCTION builds for the
            % arguments of a run, without a fit: the real psyrat_run is called
            % with the two snapshot variables of psyrat_run_stan set
            % (PSYRAT_EMIT_MODEL_FILE, PSYRAT_EMIT_DATA_FILE), which makes the
            % engine write the program and the Stan data and stop with
            % PsyRAT:emitModelOnly before any CmdStan call. Everything above
            % the sampler launch is the product's: argument parsing, the
            % loader, the row sort, the index numbering, the priors, the
            % centers. Any other outcome is an error.
            modelFile = fullfile(folder, 'emitted_program.stan');
            dataFile = fullfile(folder, 'emitted_stan_data.mat');
            old = {'PSYRAT_EMIT_MODEL_FILE', getenv('PSYRAT_EMIT_MODEL_FILE'); ...
                'PSYRAT_EMIT_DATA_FILE', getenv('PSYRAT_EMIT_DATA_FILE')};
            setenv('PSYRAT_EMIT_MODEL_FILE', modelFile);
            setenv('PSYRAT_EMIT_DATA_FILE', dataFile);
            % The wrapper makes a folder psyrat_stan_<name> in the save path
            % and removes it on its normal path only; the snapshot stop is an
            % error, so the folder stays. It is removed here, by name, when it
            % was not there before the call.
            savepath = '';
            for k = 1:2:numel(args)
                if ischar(args{k}) && strcmp(args{k}, 'savepath'), savepath = args{k + 1}; end
            end
            before = localStanFolders(savepath);
            thrown = [];
            try
                evalc('psyrat_run(args{:});');
            catch err
                thrown = err;
            end
            localRestoreEnv(old);
            left = setdiff(localStanFolders(savepath), before);
            for k = 1:numel(left)
                try
                    rmdir(fullfile(savepath, left{k}), 's');
                catch
                end
            end
            if isempty(thrown)
                error('PsyRATGamma1516Driver:emit', 'psyrat_run returned although the snapshot variables were set.');
            end
            if ~strcmp(thrown.identifier, 'PsyRAT:emitModelOnly')
                rethrow(thrown);
            end
            L = load(dataFile);
            stanData = L.stan_data;
            program = fileread(modelFile);
        end

        function B = builderCheck(specFile, seams)
            % Check 3 and the transmitted prior centers on the Stan data that
            % production BUILDS for a run specification, with no fit
            % (emitStanData). Writes builder_check.json into out_dir and
            % returns it; never throws.
            %   check3                 as in check3.json, for the built data
            %   transmitted_centers    the four centers in the Stan data
            %   centers_as_the_role_requires
            %                          fixed roles: equal to
            %                          PsyRATGamma1516Prior.fixedCenters();
            %                          data-derived roles: the log of each
            %                          event's sample mean and that plus
            %                          0.5 * (log 2 - nu_center), as transmitted
            %   program_sha256, occasion_prior_statement, stan_data_fields
            % Two uses: before the freeze it shows for every dataset, in
            % seconds, that the product would be handed the generated table;
            % in the tests it exercises the product's own builder for every
            % role without CmdStan.
            if nargin < 2 || isempty(seams), seams = struct(); end
            savedRng = localSaveRng();
            B = struct('schema', 'psyrat-g1516-builder/1', 'run_id', [], 'dataset_id', [], 'role', [], ...
                'analysis', [], 'status', 'driver_error', 'message', '', 'data_sha256_generated', [], ...
                'check3', [], 'transmitted_centers', [], 'centers_expected', [], ...
                'centers_as_the_role_requires', false, 'program_sha256', [], 'program_lines', [], ...
                'occasion_prior_statement', [], 'stan_data_fields', {{}}, 'test_seams', {localSeamNames(seams)});
            outDir = '';
            try
                spec = localReadSpec(specFile, false);
                outDir = spec.out_dir;
                B.run_id = spec.run_id; B.dataset_id = spec.dataset_id; B.role = spec.role; B.analysis = spec.analysis;
                S = PsyRATGamma1516Driver.roleSettings(spec);
                D = localGenerate(spec, S, seams);
                B.data_sha256_generated = D.hash;
                B.missing_occasions = spec.missing_occasions;
                B.loadability = D.loadability;
                if ~isempty(D.refusal)
                    B.status = 'dataset_refused';
                    error('PsyRATGamma1516Driver:ended', 'ended');
                end
                if ~D.loadability.loadable
                    % As in run: recognized before the product is called.
                    B.status = 'refused_to_run';
                    B.message = sprintf(['%s: production''s loader requires the same number of distinct ' ...
                        'event-by-occasion cells for every participant (psyrat_loadfile.m, meas:mismatchedoccasions) ' ...
                        'and this table has %s (design %s, missing_occasions %s)'], D.loadability.reason, ...
                        D.loadability.participants_by_count, S.design_name, spec.missing_occasions);
                    error('PsyRATGamma1516Driver:ended', 'ended');
                end
                [priors, pass] = localFitPriors(S);
                folder = fullfile(outDir, 'builder_check');
                if ~isfolder(folder), mkdir(folder); end
                args = localFitArgs(spec, S, D, priors, pass, folder, 'not_saved.psyrat');
                [sd, program] = PsyRATGamma1516Driver.emitStanData(args, folder);
                if isfield(seams, 'alter_stan_data_fcn') && ~isempty(seams.alter_stan_data_fcn)
                    sd = seams.alter_stan_data_fcn(sd);     % test seam: to show a failed check 3
                end
                B.check3 = localCompareStanData(localEmptyStanDataCheck(), sd, D);
                B.transmitted_centers = B.check3.transmitted_centers;
                if S.fixed_centers
                    B.centers_expected = PsyRATGamma1516Prior.fixedCenters();
                else
                    % Ruling R2, as psyrat_gamma_difftrt_centers states it, with
                    % the seven digits of the data writer.
                    mu = [log(mean(D.meas(D.index.e == 1))), log(mean(D.meas(D.index.e == 2)))];
                    ls = mu + 0.5 * (log(2) - priors.gamma.nu_center);
                    B.centers_expected = reshape(PsyRATGamma1516Generator.asTransmitted([mu, ls]), 1, []);
                end
                B.centers_as_the_role_requires = isequal(size(B.transmitted_centers), size(B.centers_expected)) && ...
                    all(abs(B.transmitted_centers - B.centers_expected) <= 1e-12 * max(1, abs(B.centers_expected)));
                B.program_sha256 = PsyRATGamma1516Driver.sha256Text(program);
                lines = strsplit(program, newline);
                B.program_lines = numel(lines);
                hit = lines(contains(lines, 'sd_occ ~'));
                if ~isempty(hit), B.occasion_prior_statement = strtrim(hit{1}); end
                B.stan_data_fields = reshape(fieldnames(sd), 1, []);
                B.status = 'built';
                if ~B.check3.passed || ~B.check3.indices_identical
                    B.status = 'check3_failed';
                end
            catch err
                if ~strcmp(err.identifier, 'PsyRATGamma1516Driver:ended')
                    if strcmp(err.identifier, 'PsyRATGamma1516Driver:refused')
                        B.status = 'refused_to_run';
                    end
                    B.message = localErrorText(err);
                end
            end
            localRestoreRng(savedRng);
            try
                if ~isempty(outDir) && isfolder(outDir)
                    localAtomicText(fullfile(outDir, 'builder_check.json'), PsyRATGamma1516Driver.toJson(B));
                end
            catch
            end
        end

        function C = compareRuns(folder15, folder16, oneSided)
            % The comparisons of check 2 (Spec 3.7) that the recordings of two
            % runs allow: one dataset fitted under analysis 15 and under
            % analysis 16 with the same seed. FIRST FITS are compared, so the
            % refit policy plays no part ("with the refit policy switched
            % off").
            %   C.stan_data_equal       every field of the recorded Stan data
            %   C.sampler_args_equal    the recorded sampler arguments
            %   C.stored_draws_equal    the stored draws of both results are
            %                           the same set of COMPLETE DRAWS: each
            %                           draw is one row holding its value of
            %                           every compared field, and the two
            %                           sets of rows are equal after sorting
            %                           the rows (sortrows). Two columns
            %                           exchanged, or one field's draws
            %                           reordered apart from the others,
            %                           change the rows and are found;
            %                           a common reordering of the draws is
            %                           not a difference here
            %   C.stored_draws_equal_in_order  and row for row
            %   C.fields, C.differences
            % A DRAW FIELD is a field of REL.out that holds one entry per
            % stratum (a 1-by-1 cell here) whose entry is either the num2cell
            % form of a draws-by-... array (b, cor_id, ...) or a numeric
            % draws-by-... array (r_occ, joint_log_lik_event, ...), with as
            % many rows as b has draws. Both storage forms are compared
            % (review 20261126-144350-370318522, finding 12). b and b_sigma
            % must be among the compared fields; when one is not, nothing is
            % called equal.
            % THE UNION OF THE FIELD NAMES is visited (review
            % 20261126-204417-8432331169, finding 6): a field that is a draw
            % field of one result only makes the comparison fail, with its
            % name ('stored_draws:<name>:draw field of one result only'),
            % unless it is named in ONESIDED (optional, a cell of names): the
            % draw fields one of the two analyses stores by design. Those are
            % listed in C.one_sided_fields, never compared, and never silently
            % passed over. (An analysis-16 result stores the participants' z =
            % 0 log residual draws er_var_ss1 and er_var_ss2, formed in
            % MATLAB, which an analysis-15 result does not: psyrat_computevarcomp,
            % cases 15 and 16.)
            % NOT COVERED HERE: byte identity of the emitted program text. The
            % recording hook does not hold the program; builderCheck gives the
            % program's SHA-256 for a specification, so two specifications
            % that differ in the analysis alone can be compared there.
            C = struct('stan_data_equal', false, 'sampler_args_equal', false, 'stored_draws_equal', false, ...
                'stored_draws_equal_in_order', false, 'fields', {{}}, 'differences', {{}}, 'one_sided_fields', {{}});
            if nargin < 3 || isempty(oneSided), oneSided = {}; end
            A = load(fullfile(folder15, 'record', 'gamma_difftrt_record_stratum001_0001.mat'));
            B = load(fullfile(folder16, 'record', 'gamma_difftrt_record_stratum001_0001.mat'));
            C.stan_data_equal = isequaln(A.stan_data, B.stan_data);
            if ~C.stan_data_equal, C.differences{end+1} = 'stan_data'; end
            C.sampler_args_equal = isequaln(A.sampler_args, B.sampler_args);
            if ~C.sampler_args_equal, C.differences{end+1} = 'sampler_args'; end
            FA = localLoadRecordedFit(fullfile(folder15, 'record'), fullfile(folder15, 'result', 'g1516_result.psyrat'), 1);
            FB = localLoadRecordedFit(fullfile(folder16, 'record'), fullfile(folder16, 'result', 'g1516_result.psyrat'), 1);
            if ~(FA.found && FB.found)
                C.differences{end+1} = ['first fit not stored: ' FA.problem ' ' FB.problem];
                return
            end
            fa = fieldnames(FA.REL.out); fb = fieldnames(FB.REL.out);
            common = union(fa, fb, 'stable');       % every name of either result
            expected = {'b', 'b_sigma'};
            % The number of draws, from b of each result.
            na = localDrawArray(FA.REL.out, 'b', NaN); nb = localDrawArray(FB.REL.out, 'b', NaN);
            if isempty(na) || isempty(nb)
                C.differences{end+1} = 'stored_draws:b is not a draw field of both results';
                return
            end
            na = size(na, 1); nb = size(nb, 1);
            if na ~= nb
                C.differences{end+1} = sprintf('stored_draws:%d draws against %d', na, nb);
                return
            end
            rowsA = zeros(na, 0); rowsB = zeros(nb, 0);
            fieldsOk = true;
            for k = 1:numel(common)
                f = common{k};
                ma = localDrawArray(FA.REL.out, f, na);
                mb = localDrawArray(FB.REL.out, f, nb);
                if isempty(ma) && isempty(mb)
                    continue                         % not a draw field of either result
                end
                if xor(isempty(ma), isempty(mb))
                    % A draw field of one result only (absent from the other,
                    % or not a draw field there).
                    if any(strcmp(f, oneSided))
                        C.one_sided_fields{end+1} = f;
                    else
                        fieldsOk = false;
                        C.fields{end+1} = f;
                        C.differences{end+1} = ['stored_draws:' f ':draw field of one result only'];
                    end
                    continue
                end
                C.fields{end+1} = f;
                if ~isequal(size(ma), size(mb)) || ~strcmp(class(ma), class(mb))
                    % A draw field of both results, of another shape or class.
                    fieldsOk = false;
                    C.differences{end+1} = ['stored_draws:' f ':form_differs'];
                    continue
                end
                % One row per draw: the field's values of that draw, in column
                % order (a draws-by-... array, reshaped to draws-by-columns).
                rowsA = [rowsA, reshape(double(ma), na, [])]; %#ok<AGROW>
                rowsB = [rowsB, reshape(double(mb), nb, [])]; %#ok<AGROW>
            end
            missing = setdiff(expected, C.fields);
            if ~isempty(missing)
                fieldsOk = false;
                C.differences{end+1} = ['stored_draws:expected fields not compared: ' strjoin(missing, ', ')];
            end
            ordered = fieldsOk && isequaln(rowsA, rowsB);
            sorted = fieldsOk && isequal(size(rowsA), size(rowsB)) && isequaln(sortrows(rowsA), sortrows(rowsB));
            if fieldsOk && ~sorted
                % Name the fields whose own complete rows differ as sets.
                for k = 1:numel(C.fields)
                    ma = localDrawArray(FA.REL.out, C.fields{k}, na);
                    mb = localDrawArray(FB.REL.out, C.fields{k}, nb);
                    if ~isequaln(sortrows(reshape(double(ma), na, [])), sortrows(reshape(double(mb), nb, [])))
                        C.differences{end+1} = ['stored_draws:' C.fields{k}]; %#ok<AGROW>
                    end
                end
                if ~any(strncmp(C.differences, 'stored_draws:', 13))
                    C.differences{end+1} = 'stored_draws:the fields are paired with each other in other draws';
                end
            end
            C.stored_draws_equal = sorted && ~isempty(C.fields);
            C.stored_draws_equal_in_order = ordered && ~isempty(C.fields);
        end

        % =================================================================
        % JSON and hashes
        % =================================================================
        function text = toJson(value)
            % JSON text of a MATLAB value, written by this file so that every
            % number is exact and no NaN literal can appear.
            %   struct (scalar)      object, fields in their order
            %   struct array, cell   array
            %   char, string scalar  string
            %   logical              true or false (an array of them: array)
            %   numeric scalar       a whole number below 2^53 in magnitude as
            %                        an integer, any other finite number with
            %                        17 significant digits (which reads back
            %                        to the same double); NaN and Inf as null
            %   numeric vector       array; a matrix: array of its rows
            %   []                   null;  {} and zeros(1,0): empty array
            % An object whose keys are not valid field names (the analyses
            % "15" and "16") is given as PsyRATGamma1516Driver.jsonMap.
            text = localEncodeJson(value);
        end

        function m = jsonMap(varargin)
            % An object with arbitrary keys: jsonMap('15', a, '16', b).
            kv = reshape(varargin, 2, []);
            m = struct('JSONMAP__', {transpose(kv)});
        end

        function h = sha256Text(text)
            % SHA-256 of the bytes of an ASCII text, as lower-case hexadecimal.
            digest = java.security.MessageDigest.getInstance('SHA-256');
            bytes = uint8(text);
            if ~isempty(bytes)
                digest.update(typecast(bytes(:), 'int8'));
            end
            h = lower(reshape(dec2hex(typecast(digest.digest(), 'uint8'), 2).', 1, []));
        end

        function h = sha256File(file)
            % SHA-256 of a file's bytes, read in pieces of 16 MB.
            fid = fopen(file, 'r');
            assert(fid > 0, 'PsyRATGamma1516Driver:hash', 'Cannot read %s.', file);
            closer = onCleanup(@() fclose(fid));
            digest = java.security.MessageDigest.getInstance('SHA-256');
            while true
                piece = fread(fid, 16 * 2^20, 'uint8=>uint8');
                if isempty(piece), break, end
                digest.update(typecast(piece(:), 'int8'));
            end
            clear closer
            h = lower(reshape(dec2hex(typecast(digest.digest(), 'uint8'), 2).', 1, []));
        end

        function n = longestRun(v)
            % Largest number of consecutive, exactly equal values of a vector
            % (1 when no value repeats; 0 for an empty vector). Spec 3.8: "the
            % longest run of identical log-density values in each chain".
            v = v(:);
            if isempty(v), n = 0; return, end
            change = [true; v(2:end) ~= v(1:end-1)];
            starts = find(change);
            n = max(diff([starts; numel(v) + 1]));
        end
    end
end

% ==========================================================================
% Specification
% ==========================================================================
function spec = localReadSpec(specFile, forRun)
% Read and check run_spec.json. A problem refuses the run.
if ~(ischar(specFile) || (isstring(specFile) && isscalar(specFile))) || ~isfile(specFile)
    localRefuse('the specification file does not exist');
end
try
    spec = jsondecode(fileread(char(specFile)));
catch err
    localRefuse('the specification is not readable JSON: %s', err.message);
end
if ~isstruct(spec) || ~isscalar(spec)
    localRefuse('the specification must be one JSON object');
end
required = {'schema', 'run_id', 'dataset_id', 'role', 'design', 'cell', 'analysis', 'phase', 'position', ...
    'seeds', 'run_index', 'data_sha256', 'source_dataset_id', 'source_run_folder', 'variant', 'cap_minutes', ...
    'worktree_root', 'expected_head', 'out_dir'};
missing = required(~isfield(spec, required));
if ~isempty(missing)
    localRefuse('the specification lacks: %s', strjoin(missing, ', '));
end
if ~strcmp(spec.schema, PsyRATGamma1516Driver.SpecSchema)
    localRefuse('unknown specification schema ''%s''', char(string(spec.schema)));
end
for f = {'run_id', 'dataset_id', 'role', 'design', 'phase', 'worktree_root', 'expected_head', 'out_dir'}
    if ~ischar(spec.(f{1})) || isempty(spec.(f{1}))
        localRefuse('%s must be non-empty text', f{1});
    end
end
if ~any(strcmp(spec.role, PsyRATGamma1516Driver.Roles))
    localRefuse('unknown role ''%s''', spec.role);
end
if strcmp(spec.role, 'pilot')
    if ~isfield(spec, 'pilot_of') || ~any(strcmp(spec.pilot_of, {'S1', 'S2', 'S3', 'S4', 'D1'}))
        localRefuse('a pilot run names the role it rehearses in pilot_of (S1, S2, S3, S4 or D1; Spec 3.8)');
    end
end
if isfield(spec,'expected_generator_table_sha256') && ...
        ~(ischar(spec.expected_generator_table_sha256) && isrow(spec.expected_generator_table_sha256) && ...
        ~isempty(regexp(spec.expected_generator_table_sha256,'^[0-9a-f]{64}$','once')))
    localRefuse('expected_generator_table_sha256, when supplied, must be a lower-case SHA-256 digest');
end
if ~any(strcmp(spec.design, {'one_moderator', 'two_moderators'}))
    localRefuse('design must be one_moderator or two_moderators');
end
if ~(isnumeric(spec.analysis) && isscalar(spec.analysis) && any(spec.analysis == [15 16]))
    localRefuse('analysis must be 15 or 16');
end
layout = PsyRATGamma1516Generator.campaignLayout();
if ~any(strcmp(spec.phase, layout.phases))
    localRefuse('unknown phase ''%s''', spec.phase);
end
whole = @(v) isnumeric(v) && isscalar(v) && isfinite(v) && v == round(v);
if ~whole(spec.position) || spec.position < 1
    localRefuse('position must be a positive whole number');
end
if ~whole(spec.run_index) || ~any(spec.run_index == [1 2 3])
    localRefuse('run_index must be 1, 2 or 3');
end
if ~isstruct(spec.seeds) || ~isfield(spec.seeds, 'sampler') || ~whole(spec.seeds.sampler) || spec.seeds.sampler < 0
    localRefuse('seeds.sampler must be a nonnegative whole number');
end
if ~isfield(spec.seeds, 'generator') || ~whole(spec.seeds.generator) || spec.seeds.generator < 0 || spec.seeds.generator >= 2^32
    localRefuse(['seeds.generator is required: the master seed of the generator''s stream family ' ...
        '(a whole number from 0 to 2^32 - 1). The contract names seeds.sampler only; no seed is assumed']);
end
if ~isempty(spec.cap_minutes) && ~(isnumeric(spec.cap_minutes) && isscalar(spec.cap_minutes) && spec.cap_minutes > 0)
    localRefuse('cap_minutes must be a positive number or null');
end
if ~isempty(spec.variant) && ~(isstruct(spec.variant) && isscalar(spec.variant))
    localRefuse('variant must be an object or null');
end
if isempty(regexp(spec.out_dir, '^(/|[A-Za-z]:[\\/])', 'once'))
    % Both recording hooks get this folder through an environment variable,
    % and the wrapper changes the working folder during a fit.
    localRefuse('out_dir must be an absolute path');
end
if any(isspace(spec.out_dir))
    localRefuse('out_dir must contain no whitespace: psyrat_run refuses such a save path, and CmdStan such a folder');
end
if ~isfolder(spec.out_dir)
    localRefuse('out_dir does not exist: the orchestration creates the run folder');
end
if ~isfield(spec, 'remainder_reading')
    spec.remainder_reading = [];
end
if ~isempty(spec.remainder_reading) && ~(ischar(spec.remainder_reading) && ...
        any(strcmp(spec.remainder_reading, PsyRATGamma1516Driver.RemainderReadings)))
    localRefuse('remainder_reading must be null or one of: %s', strjoin(PsyRATGamma1516Driver.RemainderReadings, ', '));
end
% missing_occasions: how the participants the specification marks as missing
% an occasion are generated (class header, DESIGNS THE PRODUCT DOES NOT
% LOAD). missing_occasions_configured: the value the frozen campaign
% configuration names, as the orchestration copies it into the run
% specification. Both default to 'as_specified'.
for f = {'missing_occasions', 'missing_occasions_configured'}
    if ~isfield(spec, f{1}) || isempty(spec.(f{1}))
        spec.(f{1}) = 'as_specified';
    end
    if ~(ischar(spec.(f{1})) && any(strcmp(spec.(f{1}), PsyRATGamma1516Driver.MissingOccasions)))
        localRefuse('%s must be one of: %s', f{1}, strjoin(PsyRATGamma1516Driver.MissingOccasions, ', '));
    end
end
if forRun
    if ~ischar(spec.data_sha256) || numel(spec.data_sha256) ~= 64 || ~all(ismember(spec.data_sha256, '0123456789abcdef'))
        localRefuse('data_sha256 must be the 64 lower-case hexadecimal digits of the dataset''s hash');
    end
end
end

function localRequireFreshFolder(outDir)
% A run folder is used once (class header, INTERRUPTION). The refusal has its
% own identifier, because nothing may then be written into the folder: a
% run_result.json that is already there belongs to another run.
for name = {'run_result.json', 'fits', 'record', 'result', 'compact'}
    if exist(fullfile(outDir, name{1}), 'file') || exist(fullfile(outDir, name{1}), 'dir')
        error('PsyRATGamma1516Driver:occupied', ...
            'the run folder already holds %s: a run folder is used once, and a repeat needs a new one', name{1});
    end
end
end

function localRefuse(varargin)
error('PsyRATGamma1516Driver:refused', varargin{:});
end

function args = localFitArgs(spec, S, D, priors, passPriors, resultDir, saveName)
% The arguments of psyrat_run for a run: the generated table in memory, its
% columns, the Gamma family, a two-event difference, the analysis, the
% sampler seed, and CmdStan as the only engine. No iteration count is
% passed, so the product applies its shipped setting (Spec 3.3).
args = {'data', D.data, 'idcol', 'id', 'meascol', 'meas', 'eventcol', 'event', ...
    'timecol', 'time', 'dim1col', 'dim1', 'savepath', resultDir, 'savename', saveName, ...
    'family', 'gamma', 'diffest', 2, 'ssubjrel', 1 + (spec.analysis == 16), ...
    'seed', spec.seeds.sampler, 'engine', 'cmdstan', 'verbose', S.verbose};
if D.truth.design.nmod == 2
    args = [args, {'dim2col', 'dim2'}];
end
if passPriors
    args = [args, {'priors', priors}];
end
end

function names = localStanFolders(folder)
% The psyrat_stan_* folders in a save path.
names = {};
if ischar(folder) && isfolder(folder)
    L = dir(fullfile(folder, 'psyrat_stan_*'));
    names = {L([L.isdir]).name};
end
end

function essential = localClosureNames()
% Names every run calls, which must therefore be on the path: the entry
% point, the wrapper and the engine, the 15/16 policy files, the gate and
% its kernels, the per-draw seam and the summary, MatlabStan's sampler
% front end and data writer, and the test helpers of the campaign.
essential = {'psyrat_run', 'psyrat_loadfile', 'psyrat_computevarcompwarp', 'psyrat_computevarcomp', ...
    'psyrat_checkconv', 'psyrat_default_priors', 'psyrat_defaults', ...
    'psyrat_gamma_difftrt_prefit', 'psyrat_gamma_difftrt_postfit', 'psyrat_gamma_difftrt_finalize', ...
    'psyrat_gamma_difftrt_selected', 'psyrat_gamma_difftrt_policy', 'psyrat_gamma_difftrt_gate', ...
    'psyrat_gamma_difftrt_capture', 'psyrat_gamma_difftrt_wait', 'psyrat_gamma_difftrt_chainorder', ...
    'psyrat_gamma_difftrt_chainorder_field', 'psyrat_gamma_difftrt_centers', ...
    'psyrat_mcmc_precision', 'psyrat_pareto_khat', 'psyrat_nuts_diag', ...
    'psyrat_dynrel_summary', 'psyrat_gamma_difftrt_reported_draws', ...
    'stan', 'StanModel', 'StanFit', 'mcmc', 'mstan.rdump', 'mstan.read_stan_csv', 'processManager', ...
    'PsyRATGamma1516Driver', 'PsyRATGamma1516Generator', 'PsyRATGamma1516Prior', 'PsyRATGamma1516Oracle'};
end

function files = localClosureFiles(root)
% {name as MATLAB calls it, full path} for every file of the closure that
% exists under ROOT (PsyRATGamma1516Driver.repoState). A file in a package
% folder +pkg is called pkg.name.
files = cell(0, 2);
stan = fullfile(root, 'bundled_dependents', 'MatlabStan-2.15.1.0');
sets = {fullfile(root, 'subroutines', '**', '*.m'), fullfile(root, 'psyrat_run.m'), ...
    fullfile(stan, '*.m'), fullfile(stan, '+mstan', '**', '*.m'), fullfile(stan, 'psis', '**', '*.m'), ...
    fullfile(root, 'bundled_dependents', 'MatlabProcessManager-0.5.1', '*.m'), ...
    fullfile(root, 'tests', 'helpers', 'PsyRATGamma1516Driver.m'), ...
    fullfile(root, 'tests', 'helpers', 'PsyRATGamma1516Generator.m'), ...
    fullfile(root, 'tests', 'helpers', 'PsyRATGamma1516Prior.m'), ...
    fullfile(root, 'tests', 'helpers', 'PsyRATGamma1516Oracle.m')};
for i = 1:numel(sets)
    L = dir(sets{i});
    for k = 1:numel(L)
        if L(k).isdir, continue, end
        [~, name] = fileparts(L(k).name);
        % Package prefix from the folders named +something on the way down.
        parts = strsplit(L(k).folder, filesep);
        pk = parts(strncmp(parts, '+', 1));
        for j = numel(pk):-1:1
            name = [pk{j}(2:end) '.' name]; %#ok<AGROW>
        end
        files(end+1, :) = {name, fullfile(L(k).folder, L(k).name)}; %#ok<AGROW>
    end
end
end

function text = localSafeJson(R)
% run_result.json even when one nested value cannot be written: a field
% (or one fit entry) that fails to encode is replaced by a text saying so,
% and everything else is kept.
try
    text = PsyRATGamma1516Driver.toJson(R);
    return
catch
end
f = fieldnames(R);
parts = cell(1, numel(f));
for k = 1:numel(f)
    v = R.(f{k});
    try
        if strcmp(f{k}, 'fits') && iscell(v)
            items = cell(1, numel(v));
            for j = 1:numel(v)
                try
                    items{j} = PsyRATGamma1516Driver.toJson(v{j});
                catch err
                    items{j} = PsyRATGamma1516Driver.toJson(struct('fit_index', j, ...
                        'not_encodable', localErrorText(err)));
                end
            end
            body = ['[' strjoin(items, ',') ']'];
        else
            body = PsyRATGamma1516Driver.toJson(v);
        end
    catch err
        body = PsyRATGamma1516Driver.toJson(['<not encodable: ' localErrorText(err) '>']);
    end
    parts{k} = [PsyRATGamma1516Driver.toJson(f{k}) ':' body];
end
text = ['{' strjoin(parts, ',') '}'];
end

% ==========================================================================
% Dataset
% ==========================================================================
function D = localGenerate(spec, S, seams)
% The dataset of a specification: table, truth, indices, hash, refusal.
switch S.generating_prior
    case 'shipped',   genSpec = PsyRATGamma1516Prior.shippedSpec();
    case 'realistic', genSpec = PsyRATGamma1516Prior.realisticSpec();
end
options = struct('family', S.family);
% The design of the arm or cell, as the specification states it or with
% nobody missing an occasion (run_spec.missing_occasions). Both come from
% the same design stream: PsyRATGamma1516Generator.build, missingOccasions.
design = S.design_name;
if strcmp(spec.missing_occasions, 'complete')
    design = PsyRATGamma1516Generator.campaignDesign(spec.seeds.generator, spec.phase, S.design_name, ...
        struct('missingOccasions', 'complete'));
end
[data, truth, loglik] = PsyRATGamma1516Generator.campaignDataset(spec.seeds.generator, spec.phase, ...
    design, spec.position, genSpec, options);
wanted = 1 + strcmp(spec.design, 'two_moderators');
if truth.design.nmod ~= wanted
    localRefuse('the specification says %s, the design %s has %d moderator(s)', spec.design, S.design_name, truth.design.nmod);
end
meas = data.meas;
altered = false;
if ~isempty(S.rescale_power10)
    % Rescaled through the seven-digit text, and then put in the transmitted
    % form again: the data writer prints a vector with an element above the
    % largest 32-bit integer with six decimals (rdump.m), so a large factor
    % changes what CmdStan receives.
    meas = PsyRATGamma1516Generator.asTransmitted(localRescale(meas, S.rescale_power10));
    altered = true;
end
if isfield(seams, 'alter_table_fcn') && ~isempty(seams.alter_table_fcn)
    meas = seams.alter_table_fcn(meas);
    altered = true;
end
data.meas = meas;
idx = truth.index;
D = struct();
D.data = data;
D.truth = truth;
D.loglik = loglik;
D.meas = meas;
D.index = idx;
D.genSpec = genSpec;
D.altered = altered;
D.hash = PsyRATGamma1516Driver.dataHash(idx.p, idx.o, idx.e, idx.t, meas);
D.refusal = PsyRATGamma1516Driver.refusalRecord(meas);
D.loadability = PsyRATGamma1516Driver.loadability(idx.p, idx.e, idx.o, truth.design.nsub);
% The generator's own refusal rule is the same rule (its three cases are
% those of refusalRecord); the two must agree unless the scores were altered
% after generation.
if ~altered && (truth.refused ~= ~isempty(D.refusal))
    error('PsyRATGamma1516Driver:refusal', 'The generator and the refusal record disagree about this dataset.');
end
end

function y = localRescale(y, k)
% Multiply every score by 10^k through its seven-digit decimal text, so that
% the mantissa is unchanged (Spec 4, A6: "built from the seven-digit decimal
% values so that mantissas are unchanged").
for r = 1:numel(y)
    if ~isfinite(y(r)) || y(r) == 0, continue, end
    t = sprintf('%.6e', y(r));
    cut = find(t == 'e', 1, 'last');
    y(r) = sscanf(sprintf('%se%d', t(1:cut - 1), sscanf(t(cut + 1:end), '%d') + k), '%f');
end
end

function localWriteDataset(file, D)
% dataset.csv: the generator's indices and the toolbox's input columns. The
% scores are written as they are hashed; the moderators with 17 digits.
idx = D.index;
data = D.data;
n = height(data);
two = any(strcmp(data.Properties.VariableNames, 'dim2'));
lines = cell(n, 1);
for r = 1:n
    base = sprintf('%d,%d,%d,%d,%s,%s,%s,%s,%.17g', idx.p(r), idx.o(r), idx.e(r), idx.t(r), ...
        data.id{r}, data.time{r}, data.event{r}, PsyRATGamma1516Driver.formatScore(D.meas(r)), data.dim1(r));
    if two
        base = sprintf('%s,%.17g', base, data.dim2(r));
    end
    lines{r} = [base newline];
end
head = 'participant,occasion,event,trial,id,time,event_label,meas,dim1';
if two, head = [head ',dim2']; end
localAtomicText(file, [head newline lines{:}]);
end

function s = localDesignSummary(design)
s = struct('name', design.name, 'participants', design.nsub, 'occasions', design.nocc, ...
    'moderators', design.nmod, 'scores', design.nobs, 'trial_levels', design.ntrl, ...
    'cells_absent', nnz(~design.present), 'count_rule', design.countRule);
end

function G = localGeneratingRecord(spec, S, D)
% generating_values.json: what the dataset was generated from, and the
% oracle's value of every reported quantity at those parameters.
truth = D.truth;
h = truth.hyper;
G = struct();
G.schema = PsyRATGamma1516Driver.GeneratingSchema;
G.dataset_id = spec.dataset_id;
G.role = spec.role;
G.design_name = S.design_name;
G.phase = spec.phase;
G.position = spec.position;
G.generator_seed = spec.seeds.generator;
G.streams = truth.streams;
G.generating_prior = S.generating_prior;
G.score_family = S.family;
G.rescale_power10 = S.rescale_power10;
G.data_sha256 = D.hash;
G.generator_table_sha256 = truth.tableSha256;
G.refused = ~isempty(D.refusal);
G.design = localDesignSummary(truth.design);
G.moderators = truth.design.z;
G.hyperparameters = struct('b', h.b, 'b_sigma', h.b_sigma, 'b_dim', h.b_dim, 'b_sigma_dim', h.b_sigma_dim, ...
    'sd_id', h.sd_id, 'sd_trl', h.sd_trl, 'sd_occ', h.sd_occ, 'sd_tid', h.sd_tid, 'sd_oid', h.sd_oid, ...
    'sd_to', h.sd_to, 'cor_id', h.cor_id, 'cor_trl', h.cor_trl(1, 2), 'cor_occ', h.cor_occ(1, 2), ...
    'cor_tid', h.cor_tid(1, 2), 'cor_oid', h.cor_oid(1, 2), 'cor_to', h.cor_to(1, 2));
G.person_effects = truth.effects.person;
G.log_likelihood = struct('total', D.loglik.total, 'event1', D.loglik.event(1), 'event2', D.loglik.event(2));
G.score_summary = struct('smallest', truth.summary.smallestScore, 'largest', truth.summary.largestScore, ...
    'shape_range', truth.summary.shapeRange);
G.remainder_reading = spec.remainder_reading;
G.missing_occasions = spec.missing_occasions;
G.values_available = false;
G.values_unavailable_reason = '';
G.projection = [];
G.values_analysis16 = [];
G.values_analysis15_only = [];
if ~isempty(S.rescale_power10)
    % A RESCALED DATASET PAIRS TWO KINDS OF FIELD IN THIS RECORD, and the
    % record says so in words (second reviewer, review of d2c3324): refused
    % and data_sha256 are those of the scores AFTER rescaling, the scores
    % CmdStan would receive (refusalRecord and dataHash of the rescaled
    % scores; a large negative power can put an accepted dataset below the
    % smallest normal double, and the generator's own flag, set before the
    % rescaling, does not see that); log_likelihood and score_summary are
    % those of the scores BEFORE rescaling, as the generator computed them.
    % The fields keep their names and values, so nothing that reads the
    % record changes; the sentence is what a reader needs.
    G.values_unavailable_reason = ['the scores were rescaled; the oracle states values in the generating units. In this ' ...
        'record, refused and data_sha256 are those of the scores after rescaling; log_likelihood and score_summary are ' ...
        'those of the scores before rescaling'];
    return
end
try
    V16 = PsyRATGamma1516Driver.oracleValues(truth, D.loglik, 16);
    G.projection = V16.projection;
    G.values_analysis16 = struct('names', {V16.names}, 'values', V16.values);
    % An analysis-15 result names one quantity differently (cor_id[3,4]).
    G.values_analysis15_only = struct('names', {{'hyper.cor_id[3,4]'}}, 'values', h.cor_id(3, 4));
    G.values_available = true;
catch err
    G.values_unavailable_reason = localErrorText(err);
end
end

% ==========================================================================
% Priors
% ==========================================================================
function [priors, pass] = localFitPriors(S)
% The priors handed to psyrat_run. pass is false when they are exactly the
% shipped defaults, so that a shipped-default run passes no priors at all
% and its result is a default run.
priors = psyrat_default_priors();
if strcmp(S.fit_prior, 'realistic')
    ov = PsyRATGamma1516Prior.realisticPriorOverrides();
    f = fieldnames(ov.gamma);
    for k = 1:numel(f)
        priors.gamma.(f{k}) = ov.gamma.(f{k});
    end
end
if ~isempty(S.occasion_prior)
    priors.gamma.dynamic_trt_occ_sd_family = S.occasion_prior.family;
    priors.gamma.dynamic_trt_occ_sd_scale = S.occasion_prior.scale;
end
if S.fixed_centers
    % Development-only input (Spec 3.1, item 8): four numbers, two log means
    % and then two log residual SDs.
    priors.gamma.dynamic_trt_fixed_centers = PsyRATGamma1516Prior.fixedCenters();
end
pass = ~isequaln(priors, psyrat_default_priors());
end

function I = localPriorIdentityBefore(S, priors)
% Whether the generator's prior is the prior that will be fitted.
I = struct('required', S.rank_scored, 'before_fit', false, 'after_fit', [], 'detail', '');
switch S.generating_prior
    case 'shipped',   gen = PsyRATGamma1516Prior.shippedSpec();
    case 'realistic', gen = PsyRATGamma1516Prior.realisticSpec();
end
if ~S.fixed_centers
    I.detail = 'the fitted centers are derived from the data, so no fixed generating prior equals the fitted prior';
    return
end
fit = PsyRATGamma1516Prior.specFromPriors(priors, priors.gamma.dynamic_trt_fixed_centers);
I.before_fit = isequal(rmfield(gen, 'name'), rmfield(fit, 'name'));
if ~I.before_fit
    I.detail = localSpecDifference(gen, fit);
end
end

function A = localPriorIdentityAfter(S, REL)
% The same comparison with what ONE FIT records as fitted: its priors
% (REL.priors) and the centers the builder transmitted for it
% (REL.out.mu_prior_center, REL.out.log_sigma_prior_center). A.ok is true
% only when the generator's configuration equals the fitted one.
% A.state says which of three cases it is: 'holds', 'does_not_hold', or
% 'not_applicable' for a role fitted with data-derived centers, where no
% fixed generating prior can equal the fitted one and none is meant to.
A = struct('ok', false, 'state', 'does_not_hold', 'detail', '', 'transmitted_centers', []);
if ~S.fixed_centers
    A.state = 'not_applicable';
    A.detail = 'the fitted centers are derived from the data';
    return
end
if ~isfield(REL, 'priors') || ~isfield(REL, 'out') || ...
        ~isfield(REL.out, 'mu_prior_center') || ~isfield(REL.out, 'log_sigma_prior_center')
    A.detail = 'the result does not record its priors or its transmitted centers';
    return
end
switch S.generating_prior
    case 'shipped',   gen = PsyRATGamma1516Prior.shippedSpec();
    case 'realistic', gen = PsyRATGamma1516Prior.realisticSpec();
end
try
    centers = [reshape(REL.out.mu_prior_center(:, 1), 1, []), reshape(REL.out.log_sigma_prior_center(:, 1), 1, [])];
    A.transmitted_centers = centers;
    fit = PsyRATGamma1516Prior.specFromPriors(REL.priors, centers);
    A.ok = isequal(rmfield(gen, 'name'), rmfield(fit, 'name'));
    if A.ok
        A.state = 'holds';
    else
        A.detail = localSpecDifference(gen, fit);
    end
catch err
    A.ok = false;
    A.detail = localErrorText(err);
end
end

function txt = localSpecDifference(a, b)
txt = '';
f = setdiff(fieldnames(a), {'name'});
for k = 1:numel(f)
    if ~isequal(a.(f{k}), b.(f{k}))
        txt = [txt f{k} ' ']; %#ok<AGROW>
    end
end
txt = ['fields that differ: ' strtrim(txt)];
end

% ==========================================================================
% Fits
% ==========================================================================
function F = localLoadRecordedFit(recordDir, savedFile, k)
% The recording of fit k: REL, attempt, and where it came from. Falls back to
% the saved result for the final fit when no recording exists (a toolbox
% without the recording of psyrat_gamma_difftrt_postfit). Never throws: a
% file that cannot be read costs this fit, with the reason in F.problem.
F = struct('found', false, 'source', '', 'REL', [], 'attempt', [], 'file', '', 'bytes', NaN, 'problem', '');
base = sprintf('gamma_difftrt_fit_attempt%02d_0001', k);
done = fullfile(recordDir, [base '.done.mat']);
file = fullfile(recordDir, [base '.mat']);
if isfile(done) && isfile(file)
    try
        dn = load(done);
        if isfield(dn, 'complete') && isequal(dn.complete, true)
            L = load(file);
            % The recording must be the recording of fit k: its own record
            % (fit_info.attempt) and its marker (attempt) must say k. A file
            % under the name of fit k that says another number is not used,
            % and the saved result is not taken in its place: the folder
            % then holds something this driver does not understand.
            said = [NaN NaN];
            if isfield(L, 'fit_info') && isstruct(L.fit_info) && isfield(L.fit_info, 'attempt') && isnumeric(L.fit_info.attempt) && isscalar(L.fit_info.attempt)
                said(1) = double(L.fit_info.attempt);
            end
            if isfield(dn, 'attempt') && isnumeric(dn.attempt) && isscalar(dn.attempt)
                said(2) = double(dn.attempt);
            end
            if ~isequal(said, [k k])
                F.problem = sprintf('recording_attempt_mismatch:the_recording_says_%g_and_its_marker_%g', said(1), said(2));
                return
            end
            F.REL = L.REL;
            F.attempt = L.attempt;
            F.found = true;
            F.source = 'recording';
            F.file = file;
            F.bytes = dn.bytes;
            return
        end
        F.problem = 'recording_marked_incomplete';
    catch err
        F.problem = ['recording_unreadable:' localErrorText(err)];
    end
elseif isfile(file)
    F.problem = 'recording_without_its_marker';
elseif isfile(fullfile(recordDir, [base '.skipped.txt']))
    F.problem = 'recording_skipped_for_lack_of_free_space';
elseif isfile(done)
    % A marker without a recording: the hook says why the result of this
    % fit was not recorded (marker field skipped_reason).
    try
        dn = load(done);
        if isfield(dn, 'skipped_reason') && ischar(dn.skipped_reason) && ~isempty(dn.skipped_reason)
            F.problem = ['result_not_recorded:' dn.skipped_reason];
        end
    catch
    end
end
if isfile(savedFile)
    try
        L = load(savedFile, '-mat');
        REL = L.psyrat_data.rel;
        H = REL.out.conv.gamma_difftrt_refit;
        if isstruct(H.attempts) && numel(H.attempts) == k
            F.REL = REL;
            F.attempt = H.attempts(k);
            F.found = true;
            F.source = 'saved_result';
        end
    catch err
        if isempty(F.problem)
            F.problem = ['saved_result_unreadable:' localErrorText(err)];
        end
    end
end
end

function [n, times, saved] = localCountRecordedFits(recordDir, savedFile)
% The number of fits the run made, and what the markers say about each.
% A fit counts when ANY trace of it exists (a recording, a marker, or an
% entry in the saved result's history), so a fit whose marker is missing is
% reported as not recorded and is never dropped without notice.
%   times(k).gate_end      seconds since 1970 UTC at which the gate evaluation
%                          of fit k ended (NaN when unknown)
%   saved                  .available, and when it is: .toolchain and .info,
%                          what the SAVED result records about the toolchain
%   times(k).save_seconds  what the recording of fit k took (NaN when unknown)
%   times(k).capture_record  base name of the capture's recording of the Stan
%                          data of fit k (stratum 1), as the marker gives it
%                          from the result itself; '' when the marker has none
%   times(k).chain_files_moved, .chain_files_reason
%                          what the marker says about the fit's chain files
%                          ([] and '' when the marker does not say)
%   times(k).data_file     the marker's record of the Stan data file of fit
%                          k, hashed by the hook when the fit ended
%                          (psyrat_gamma_difftrt_postfit, section 5, DATA
%                          FILE); [] when the marker has none (a marker of
%                          schema 3 or older, or no marker)
P = psyrat_gamma_difftrt_policy();
most = size(P.refit.iteration_ladder, 1);
saved = struct('available', false, 'toolchain', [], 'info', []);
n = 0;
for k = 1:most
    base = fullfile(recordDir, sprintf('gamma_difftrt_fit_attempt%02d_0001', k));
    if isfile([base '.done.mat']) || isfile([base '.mat']) || isfile([base '.tmp.mat']) || isfile([base '.skipped.txt'])
        n = k;
    end
end
if isfile(savedFile)
    try
        L = load(savedFile, '-mat', 'psyrat_data');
        n = max(n, numel(L.psyrat_data.rel.out.conv.gamma_difftrt_refit.attempts));
    catch
    end
    % While the saved result is in memory: what it records about the
    % toolchain (toolchainFromResult), so that it is not loaded again for it.
    try
        [saved.toolchain, saved.info] = PsyRATGamma1516Driver.toolchainFromResult(L.psyrat_data.rel);
        saved.available = true;
    catch
    end
    clear L
end
times = repmat(struct('gate_end', NaN, 'save_seconds', NaN, 'capture_record', '', ...
    'chain_files_moved', [], 'chain_files_reason', '', 'data_file', []), 1, n);
for k = 1:n
    done = fullfile(recordDir, sprintf('gamma_difftrt_fit_attempt%02d_0001.done.mat', k));
    if isfile(done)
        try
            dn = load(done);
            times(k).gate_end = double(dn.gate_end_posix_utc);
            times(k).save_seconds = double(dn.save_seconds);
            if isfield(dn, 'capture_record_files') && iscell(dn.capture_record_files) && ...
                    ~isempty(dn.capture_record_files) && ischar(dn.capture_record_files{1})
                times(k).capture_record = dn.capture_record_files{1};
            end
            if isfield(dn, 'chain_files_moved')
                times(k).chain_files_moved = isequal(dn.chain_files_moved, true);
                times(k).chain_files_reason = char(dn.chain_files_reason);
            end
            if isfield(dn, 'data_file') && isstruct(dn.data_file) && isscalar(dn.data_file)
                times(k).data_file = dn.data_file;
            end
        catch
        end
    end
end
end

function [fits, kept, notes] = localProcessFits(ctx, nfit, times, C3)
% One entry and, where the draws can be written, one fit file per fit.
% Nothing here can end the run: every file that is read is read inside a
% try, and an error while one fit is processed costs that fit's files.
spec = ctx.spec; S = ctx.S; D = ctx.D;
recordDir = fullfile(ctx.outDir, 'record');
fitDir = fullfile(ctx.outDir, 'fits');
fits = cell(1, nfit);
kept = repmat(struct('fit_index', NaN, 'REL', [], 'available', false, 'fit_id', '', 'gate15', false, 'gate16', false, ...
    'data_bound', false, 'seed_agrees', false, 'check3_run_passed', false), 1, 0);
% Check 3 is a property of the RUN ("where a failure also stops work",
% Spec 3.7). A failure for any fit of the run keeps EVERY fit out of the
% scoring and withholds every generating value (review
% 20261126-144350-370318522, finding 4); each fit's own check stays in its
% entry (check3_passed) for diagnosis.
runCheck3 = isequal(C3.passed, true);
notes = {};
truth = D.truth;
nsub = truth.design.nsub;
nmod = truth.design.nmod;
P = psyrat_gamma_difftrt_policy();
ladder = P.refit.iteration_ladder;
seamNames = localSeamNames(ctx.seams);
% Results are large (class header, MEMORY). One is held at a time, and a
% result outlives its fit only for the two roles whose files need it.
keepResults = any(strcmp(S.base_role, {'P5', 'P6'})) && ~strcmp(spec.role, 'pilot');
previousGateEnd = ctx.fitStart;
recordingSeconds = 0;            % what the recordings of EARLIER fits took
recordingUnknown = false;
for k = 1:nfit
    t0 = localNow();
    fitId = sprintf('%s.fit%d', spec.run_id, k);
    e = struct('fit_index', k, 'fit_id', fitId, 'is_first_fit', k == 1, 'is_refit', k > 1, ...
        'source', '', 'fit_json', [], 'draws_bin', [], 'draws_unavailable_reason', [], ...
        'not_for_scoring', {{}}, 'fit_json_sha256', [], 'draws_sha256', [], 'n_quantities', [], ...
        'iterations', [], 'chains', [], 'num_warmup', [], 'num_samples', [], 'seed', [], 'on_ladder', [], ...
        'early_check_passed', [], 'gate_category', [], 'decision', [], 'decision_reason', [], 'gate', [], ...
        'elapsed_minutes', [], 'elapsed_minutes_with_recording', [], 'recording_seconds_before_this_fit', [], ...
        'elapsed_is_upper_bound', false, 'after_cap', [], 'gate_seconds', [], 'recording_save_seconds', [], ...
        'unattributed_seconds', [], 'chains_detail', [], 'max_rel_deviation_from_gate_record', [], ...
        'max_diagnostic_deviation_from_gate_record', [], 'n_rhat_by_tie_state', [], 'projection_agrees', [], ...
        'prior_identity_after_fit', [], 'check3_passed', [], 'check3_run_passed', runCheck3, ...
        'seed_check', [], 'data_sha256', [], 'data_binding', [], 'residual_contrast_identity', [], ...
        'derived_remainder', [], 'primary_count', [], 'generating_values_written', false, ...
        'generating_values_withheld_reason', [], 'recording_file', [], 'recording_bytes', []);
    % ---- time: from the start of the run to the end of this fit's gate ---------
    % evaluation (Spec 1.3), with the seconds the recordings of EARLIER fits
    % took taken out, because the product in a user's hands never spends
    % them. Both numbers are kept.
    gateEnd = times(k).gate_end;
    if ~isfinite(gateEnd)
        gateEnd = ctx.fitEnd;          % no marker: the end of the toolbox call is an upper bound
        e.elapsed_is_upper_bound = true;
    end
    e.elapsed_minutes_with_recording = max(0, (gateEnd - ctx.started) / 60);
    e.recording_seconds_before_this_fit = recordingSeconds;
    e.elapsed_minutes = max(0, e.elapsed_minutes_with_recording - recordingSeconds / 60);
    e.recording_save_seconds = localFiniteOrNull(times(k).save_seconds);
    if recordingUnknown
        e.elapsed_is_upper_bound = true;   % an earlier recording's time is unknown and was not taken out
    end
    if ~isempty(spec.cap_minutes)
        e.after_cap = e.elapsed_minutes > spec.cap_minutes;
    end
    if isfinite(times(k).save_seconds)
        recordingSeconds = recordingSeconds + times(k).save_seconds;
    elseif isfile(fullfile(recordDir, sprintf('gamma_difftrt_fit_attempt%02d_0001.mat', k)))
        recordingUnknown = true;
    end

    try
        F = localLoadRecordedFit(recordDir, ctx.savedFile, k);
        e.source = F.source;
        if ~F.found
            e.draws_unavailable_reason = 'fit_not_recorded';
            if ~isempty(F.problem), e.draws_unavailable_reason = ['fit_not_recorded:' F.problem]; end
            notes{end+1} = sprintf('fit %d: %s', k, e.draws_unavailable_reason); %#ok<AGROW>
            fits{k} = e;
            previousGateEnd = gateEnd;
            continue
        end
        REL = F.REL; A = F.attempt;
        F.REL = [];                          % one copy of the result
        % What THIS fit's result records about its toolchain (the CmdStan
        % fields of the capture; the MatlabStan hash is in the saved result
        % only, because finalize stores the fit certificate).
        [e.toolchain, tinfo] = PsyRATGamma1516Driver.toolchainFromResult(REL);
        e.toolchain_missing = tinfo.missing;
        e.num_warmup = A.num_warmup; e.num_samples = A.num_samples; e.seed = A.seed;
        e.on_ladder = k <= size(ladder, 1) && isequal([A.num_warmup A.num_samples], ladder(k, :));
        e.early_check_passed = A.early_check_passed;
        % Attempt field of policy version 4: the early check failed through
        % an unavailable or nonfinite diagnostic ([] in an older record).
        e.early_check_unavailable = [];
        if isfield(A, 'early_check_unavailable')
            e.early_check_unavailable = isequal(A.early_check_unavailable, true);
        end
        e.gate_category = A.gate_category;
        e.decision = A.decision;
        e.decision_reason = A.decision_reason;
        e.gate_seconds = A.gate_seconds;
        if strcmp(F.source, 'recording')
            e.recording_file = ['record/' sprintf('gamma_difftrt_fit_attempt%02d_0001.mat', k)];
            e.recording_bytes = F.bytes;
        end
        [gate15, gate16] = localGateBlocks(A.gate, REL);
        e.gate = PsyRATGamma1516Driver.jsonMap('15', gate15, '16', gate16);
        e.chains_detail = localChainsDetail(REL);
        % THE LONGEST RUN OF IDENTICAL LOG-DENSITY VALUES PER CHAIN has one
        % source, the gate's record (strata(1).sampler.lp_longest_repeat_run:
        % the largest number of consecutive, exactly equal values of a chain,
        % 1 when none repeats). The driver's own count over the sampler
        % record's lp (longestRun, the same definition) is kept only to be
        % compared with it; a difference is recorded and keeps the fit file
        % out of the scoring (null when the gate has no number).
        e.lp_longest_run_equals_gate_record = [];
        if isstruct(e.chains_detail) && isfield(e.chains_detail, 'longest_identical_lp_run')
            own = e.chains_detail.longest_identical_lp_run;
            fromGate = gate15.sampler.lp_longest_repeat_run;
            if iscell(fromGate) && ~isempty(fromGate)
                fromGate = cell2mat(fromGate);
                e.lp_longest_run_equals_gate_record = isequal(double(reshape(own, 1, [])), fromGate);
                e.chains_detail.longest_identical_lp_run_recomputed = own;
                e.chains_detail.longest_identical_lp_run = fromGate;
            end
        end
        if isstruct(e.chains_detail) && isfield(e.chains_detail, 'total_seconds_max') && isfinite(e.chains_detail.total_seconds_max)
            % What lies between the previous fit's gate and this one's and is
            % neither sampling nor the gate: compilation, the data file,
            % reading the chains, extraction, the early check, the capture,
            % and the previous fit's recording.
            e.unattributed_seconds = (gateEnd - previousGateEnd) - e.chains_detail.total_seconds_max - A.gate_seconds;
        end
        previousGateEnd = gateEnd;

        % ---- the final fit's recording duplicates the saved result ------------
        % Compared now, before the extraction needs its memory, and the saved
        % result is released at once.
        if k == nfit && strcmp(F.source, 'recording') && isfile(ctx.savedFile)
            try
                Lsaved = load(ctx.savedFile, '-mat');
                e.recording_equals_saved_result = localSameDraws(REL, Lsaved.psyrat_data.rel);
                clear Lsaved
                if e.recording_equals_saved_result
                    delete(F.file);
                    e.recording_file = [];
                    e.recording_bytes = [];
                    e.recording_deleted_as_duplicate_of_saved_result = true;
                else
                    notes{end+1} = 'the recording of the final fit differs from the saved result in a stored draw field; both are kept'; %#ok<AGROW>
                end
            catch err
                notes{end+1} = ['the saved result could not be compared with the final recording: ' localErrorText(err)]; %#ok<AGROW>
            end
        end

        % ---- what this fit says about its prior, and check 3 of this fit --------
        PA = localPriorIdentityAfter(S, REL);
        e.prior_identity_after_fit = PA;
        c3 = [];
        if k <= numel(C3.by_fit), c3 = C3.by_fit{k}; end
        e.check3_passed = isstruct(c3) && c3.passed;

        % ---- scoring eligibility of THIS fit, beside check 3 of the run --------
        % (review 20261126-144350-370318522, findings 3 and 6). A fit is
        % eligible for scoring only when, for that fit, (a) the Stan input
        % it was fitted to is bound to the planned dataset by the bytes its
        % sampler read (localDataBinding), (b) the sampler seed agrees with
        % the planned seed in every piece of evidence (localSeedCheck), and
        % (c) check 3 of the run passed. Missing evidence is a failure.
        SC = localSeedCheck(spec.seeds.sampler, A, REL, c3);
        e.seed_check = SC;
        dataBound = isstruct(c3) && isequal(c3.data_bound, true);
        e.data_binding = struct('bound', dataBound, 'reason', 'no_check3_record_for_this_fit', ...
            'data_file_at_fit_end', [], 'equals_reserialized_stan_data', []);
        if isstruct(c3)
            e.data_binding.reason = c3.data_bound_reason;
            e.data_binding.data_file_at_fit_end = c3.data_file_at_fit_end;
            e.data_binding.equals_reserialized_stan_data = c3.data_file_at_fit_end_equals_reserialized;
        end

        % ---- the draws ----------------------------------------------------------
        try
            alter = [];
            if isfield(ctx.seams, 'alter_column_fcn'), alter = ctx.seams.alter_column_fcn; end
            E = PsyRATGamma1516Driver.extractFit(REL, A.gate, alter);
        catch err
            E = struct('ok', false, 'reason', ['extraction_error:' localErrorText(err)]);
        end
        if ~E.ok
            e.draws_unavailable_reason = E.reason;
            fits{k} = e;
            continue
        end
        e.max_rel_deviation_from_gate_record = E.max_rel_deviation;
        e.max_diagnostic_deviation_from_gate_record = E.max_diagnostic_deviation;
        e.n_rhat_by_tie_state = E.n_rhat_by_tie_state;
        e.n_columns_order_unverified = E.n_unverified;
        e.n_columns_order_mismatch = E.n_mismatch;
        T = A.gate.strata(1).quantities;
        is16 = strcmp(REL.analysis, 'ic_diff_dynrel_sserrvar_trt');
        X = E.X;
        names = E.names;
        samplerX = E.samplerX;
        resolved = E.resolved;
        Einfo = rmfield(E, {'X', 'samplerX'});
        clear E                              % one copy of the draws from here on

        % ---- the condition of the residual-contrast reading -----------------------
        % scoring_config.json, primary_quantities.readings.residual_contrast_sd:
        % the variance row must be the square of the seam's residual SD at the
        % reference profile, draw for draw.
        RC = struct('available', false, 'max_rel_deviation', [], 'bitwise_equal', [], 'holds', false);
        if any(strcmp(names, 'varcomp.sigma^2_pto,e_delta(0)')) && any(strcmp(names, 'surface.reference.sige'))
            vrow = localColumn(X, names, 'varcomp.sigma^2_pto,e_delta(0)');
            sq = localColumn(X, names, 'surface.reference.sige') .^ 2;
            RC.available = true;
            RC.max_rel_deviation = max(abs(vrow(:) - sq(:)) ./ max(abs(vrow(:)), realmin));
            RC.bitwise_equal = isequal(vrow, sq);
            RC.holds = RC.max_rel_deviation <= PsyRATGamma1516Driver.DiagnosticRelTol;
        end
        e.residual_contrast_identity = RC;

        % ---- generating values and primary flags: every condition, in order --------
        gen = containers.Map('KeyType', 'char', 'ValueType', 'double');
        prim15 = {}; prim16 = {};
        why = '';
        if ~is16
            why = 'analysis_15_result';        % class header: the schema cannot rank one
        elseif ~isempty(S.rescale_power10)
            why = 'scores_rescaled';
        elseif S.rank_scored && ~PA.ok
            % B1 of the review: ranks would be scored against another prior.
            why = ['fitted_prior_is_not_the_generating_prior:' PA.detail];
        elseif ~(isstruct(c3) && c3.passed)
            why = 'check3_not_passed';
        elseif ~runCheck3
            % This fit passed, another fit of the run did not (finding 4).
            why = 'check3_not_passed_for_the_run';
        elseif ~(c3.participant_identical && c3.event_identical)
            % A generating value belongs to a participant and to an event.
            why = 'participant_or_event_indices_not_identical';
        elseif ~SC.agrees
            why = ['seed_not_verified:' SC.reason];
        elseif ~dataBound
            why = ['data_not_bound_to_the_planned_dataset:' e.data_binding.reason];
        elseif isempty(spec.remainder_reading)
            why = 'remainder_reading_not_given';
        elseif ~RC.holds
            why = 'residual_contrast_row_is_not_the_squared_residual_sd';
        end
        if isempty(why)
            try
                V = PsyRATGamma1516Driver.oracleValues(truth, D.loglik, 16, resolved.surface_target);
                zend = resolved.z1(end);
                if nmod == 2, zend = [zend, resolved.z2(end)]; end
                e.projection_agrees = isequal(reshape(double(resolved.obs_ev), 1, []), V.projection.group_counts) && ...
                    isequal(double(resolved.nocc), V.projection.nocc) && ...
                    max(abs(reshape(zend, 1, []) - V.projection.zmax)) <= 1e-9;
                if e.projection_agrees
                    for j = 1:numel(V.names)
                        gen(V.names{j}) = V.values(j);
                    end
                    prim15 = PsyRATGamma1516Driver.primaryNames(nmod, 16, 15, nsub, spec.remainder_reading);
                    prim16 = PsyRATGamma1516Driver.primaryNames(nmod, 16, 16, nsub, spec.remainder_reading);
                else
                    why = 'projection_or_upper_corner_differs_from_the_design';
                end
            catch err
                % An oracle problem costs the generating values, not the draws.
                why = ['oracle_error:' localErrorText(err)];
            end
        end

        % ---- the remainder of the difference score, formed here ---------------------
        % Reading 'difference_from_printed': the specification's own quantity,
        % the printed residual difference variance minus the two printed
        % observation variances, draw by draw. It is not a row of the gate.
        derived = [];
        if isempty(why) && strcmp(spec.remainder_reading, 'difference_from_printed')
            a = localColumn(X, names, 'varcomp.sigma^2_pto,e_delta(0)');
            q1 = localColumn(X, names, 'varcomp.Q_1(0)'); q2 = localColumn(X, names, 'varcomp.Q_2(0)');
            % FORMED AS (a - Q_1) - Q_2, IN THAT ORDER, FROM THE COLUMNS AS
            % THEY ARE WRITTEN (X is the array the file is written from, and
            % nothing changes these three columns after this line). The
            % validator recomputes the column from the three written columns
            % in this order and by default requires equality bit for bit
            % (fitfile.py, remainder_difference, formation_rel_tol 0); the
            % two subtractions are plain IEEE double operations in both.
            derived = (a - q1) - q2;
            e.derived_remainder = struct('name', PsyRATGamma1516Driver.DerivedRemainderName, ...
                'smallest_draw', min(derived(:)), 'share_of_draws_not_positive', mean(derived(:) <= 0), ...
                'largest_cancellation', max(abs(a(:)) ./ max(abs(derived(:)), realmin)), ...
                'minuend', 'varcomp.sigma^2_pto,e_delta(0)', 'subtrahends', {{'varcomp.Q_1(0)', 'varcomp.Q_2(0)'}}, ...
                'note', ['formed as (varcomp.sigma^2_pto,e_delta(0) - varcomp.Q_1(0)) - varcomp.Q_2(0); a ' ...
                'relative rounding error of about eps times largest_cancellation is possible']);
        end
        need = setdiff(prim16, [names, {PsyRATGamma1516Driver.DerivedRemainderName}]);
        if isempty(why) && (~isempty(need) || ~all(isKey(gen, prim16)))
            why = sprintf('primary_quantity_without_a_gate_row_or_generating_value:%s', ...
                strjoin([need, prim16(~isKey(gen, prim16))], ';'));
        end
        if ~isempty(why)
            prim15 = {}; prim16 = {}; derived = [];
            e.derived_remainder = [];          % no column, so no record of one
            e.generating_values_withheld_reason = why;
            if S.rank_scored
                notes{end+1} = sprintf('fit %d: NO GENERATING VALUE WAS WRITTEN (%s)', k, why); %#ok<AGROW>
            end
        end

        % ---- the quantity list, from the gate's own table ---------------------------
        K = numel(names);
        quantities = cell(1, K + ~isempty(derived));
        crit = {'c_rhat', 'c_ess_bulk', 'c_ess_tail', 'c_mcse_abs', 'c_mcse_rel_mean', 'c_mcse_rel_sd', ...
            'c_ess_lower', 'c_ess_upper', 'c_khat'};
        vals = {'rhat', 'ess_bulk', 'ess_tail', 'ess_mean', 'mcse_mean', 'ess_lower', 'ess_upper', 'khat', 'mean', 'sd'};
        for j = 1:K
            r = Einfo.rows(j);
            name = names{j};
            q = struct();
            q.name = name;
            q.class = T.class{r};                    % exactly the gate's class
            q.in15 = T.in15(r) && T.gated(r);
            q.in16 = T.in16(r) && T.gated(r);
            q.primary15 = any(strcmp(name, prim15));
            q.primary16 = any(strcmp(name, prim16));
            q.generating_value = [];
            if q.primary16
                q.generating_value = gen(name);
            end
            has = T.printed_lower(r) && T.printed_upper(r);
            q.has_printed_interval = has;
            q.printed_lower = [];
            q.printed_upper = [];
            if has
                q.printed_lower = T.thr_lower(r);
                q.printed_upper = T.thr_upper(r);
            end
            q.structural_constant = [];
            outcome = T.outcome{r};
            if ~T.gated(r)
                outcome = 'not_gated';
            end
            if strcmp(outcome, 'excluded')
                % The contract value of an excluded constant is the value every
                % stored draw equals (the gate checked that before excluding it).
                q.structural_constant = struct('contract_value', X(1, 1, j));
            end
            c = struct();
            for m = 1:numel(crit)
                c.(crit{m}) = T.(crit{m}){r};
            end
            v = struct();
            for m = 1:numel(vals)
                v.(vals{m}) = localFiniteOrNull(T.(vals{m})(r));
            end
            % The gate's own state of the row, copied: outcome (which may be
            % 'mean_not_certified': every criterion met except the tail-k
            % rule; a MARK, not a failure, owner ruling 1 of 2026-11-20) and
            % the column not_certified ('', 'khat_high', 'khat_unavailable';
            % gate record schema 2). A record without that column (schema 1)
            % gives ''.
            notCertified = '';
            if any(strcmp(T.Properties.VariableNames, 'not_certified'))
                notCertified = char(T.not_certified{r});
            end
            q.matlab = struct('outcome', outcome, 'not_certified', notCertified, 'criteria', c, 'values', v, ...
                'role', T.role{r}, 'profile', T.profile{r}, 'reason', T.reason{r}, 'order_check', Einfo.order_check{j});
            % The column of the chain files this column is a direct copy of, or
            % null for a quantity a calculator derives (localCsvName).
            q.csv_column = localCsvName(T.stan_name{r}, name);
            quantities{j} = q;
        end
        if ~isempty(derived)
            c = struct();
            for m = 1:numel(crit), c.(crit{m}) = 'not_applicable'; end
            v = struct();
            for m = 1:numel(vals), v.(vals{m}) = []; end
            v.mean = mean(derived(:)); v.sd = std(derived(:));
            name = PsyRATGamma1516Driver.DerivedRemainderName;
            quantities{K + 1} = struct('name', name, 'class', 'positive', 'in15', false, 'in16', false, ...
                'primary15', any(strcmp(name, prim15)), 'primary16', any(strcmp(name, prim16)), ...
                'generating_value', gen(name), 'has_printed_interval', false, 'printed_lower', [], ...
                'printed_upper', [], 'structural_constant', [], 'matlab', struct('outcome', 'not_gated', ...
                'not_certified', '', 'criteria', c, 'values', v, 'role', 'derived_by_the_validation_driver', 'profile', 'reference', ...
                'reason', 'varcomp.sigma^2_pto,e_delta(0) - varcomp.Q_1(0) - varcomp.Q_2(0), draw by draw', ...
                'order_check', 'not_reverified:formed_by_the_driver'), 'csv_column', []);
            X = cat(3, X, derived);
        end
        e.primary_count = PsyRATGamma1516Driver.jsonMap('15', numel(prim15), '16', numel(prim16));
        e.generating_values_written = ~isempty(prim16);

        % ---- what keeps this file out of the scoring ----------------------------------
        % A file made through a test seam, or for a fit whose data were not
        % shown to be the generated table, carries the top-level key
        % not_for_scoring; the scoring tools reject any file that has it.
        nfs = strcat('test_seam:', seamNames);
        if ~strcmp(spec.missing_occasions, spec.missing_occasions_configured)
            % The design variant of this run is not the one the campaign
            % configuration names (run_spec.missing_occasions_configured).
            nfs{end+1} = ['missing_occasions_not_the_configured_value:' spec.missing_occasions];
        end
        if ~(isstruct(c3) && c3.passed)
            nfs{end+1} = 'check3_not_passed';
        elseif ~runCheck3
            % Check 3 failed for another fit of the run: every fit stays out
            % (finding 4).
            nfs{end+1} = 'check3_not_passed_for_the_run';
        end
        if ~SC.agrees
            nfs{end+1} = ['seed_not_verified:' SC.reason];
        end
        if ~dataBound
            nfs{end+1} = ['data_not_bound_to_the_planned_dataset:' e.data_binding.reason];
        end
        dataHash = D.hash;
        if isstruct(c3) && ischar(c3.data_sha256_from_stan_data)
            dataHash = c3.data_sha256_from_stan_data;      % the hash of what THIS fit was given
        else
            nfs{end+1} = 'stan_data_hash_unavailable';
        end
        e.data_sha256 = dataHash;
        % The stored draws against the sampler arguments of the fit: the file
        % says sampling = num_samples of the attempt record, and its draws
        % must be that many per chain in that many chains. A result with
        % another number of draws (a test's smaller synthetic result, or a
        % chain that was cut short) is written and kept out of the scoring.
        e.draws_match_sampler_arguments = isequal(double(size(X, 1)), double(A.num_samples)) && ...
            isequal(double(size(X, 2)), double(A.nchains));
        if ~e.draws_match_sampler_arguments
            nfs{end+1} = 'draw_count_differs_from_sampler_arguments';
        end
        if isequal(e.lp_longest_run_equals_gate_record, false)
            nfs{end+1} = 'lp_longest_run_differs_from_gate_record';
        end
        if Einfo.n_unverified > 0
            % A column that does not reproduce the gate's record, or could not
            % be re-verified, keeps the file out of the scoring; the columns
            % say which (matlab.order_check).
            nfs{end+1} = sprintf('order_unverified:%d', Einfo.n_unverified);
        end
        e.not_for_scoring = nfs;
        chainDir = fullfile(recordDir, 'chains', sprintf('attempt%02d', k));
        if isfile(fullfile(chainDir, 'chains.json'))
            e.chain_files = struct('folder', sprintf('record/chains/attempt%02d', k), 'list', 'chains.json');
        else
            e.chain_files = [];
        end
        % Why they were not moved, as the marker of the fit says it ('' when
        % they were moved or the marker does not say).
        e.chain_files_reason = times(k).chain_files_reason;

        args = struct('adapt_delta', [], 'max_treedepth', [], 'num_warmup', [], 'num_samples', [], 'nchains', []);
        if isfield(REL.out, 'sampler_diag') && isstruct(REL.out.sampler_diag{1}) && isfield(REL.out.sampler_diag{1}, 'args')
            args = REL.out.sampler_diag{1}.args;
        end
        meta = struct();
        meta.schema = PsyRATGamma1516Driver.FitSchema;
        meta.fit_id = fitId;
        meta.dataset_id = spec.dataset_id;
        meta.data_sha256 = dataHash;
        meta.data_sha256_generated = D.hash;
        meta.missing_occasions = spec.missing_occasions;
        meta.missing_occasions_configured = spec.missing_occasions_configured;
        meta.role = S.fit_file_role;
        meta.spec_role = spec.role;
        meta.pilot_of = [];
        if strcmp(spec.role, 'pilot'), meta.pilot_of = spec.pilot_of; end
        meta.design = spec.design;
        meta.cell = spec.cell;
        meta.stratum = 1;
        meta.run_index = spec.run_index;
        % seed is the PLANNED seed of the run (fitfile.py: "the seed of the
        % run"). What the sampler evidence says about it is seed_check; a fit
        % whose evidence does not agree, or is missing, carries
        % not_for_scoring 'seed_not_verified:<reason>' (finding 6).
        meta.seed = spec.seeds.sampler;
        meta.seed_check = SC;
        % The evidence of scoring eligibility beside the seed: the binding
        % of this fit to the bytes its sampler read, and check 3 of the fit
        % and of the run. Fields a reader may print; the scoring tools need
        % not read them, because not_for_scoring carries every failure.
        meta.data_binding = e.data_binding;
        meta.check3 = struct('fit_passed', e.check3_passed, 'run_passed', runCheck3);
        meta.fit_index = k;
        meta.is_first_fit = k == 1;
        meta.is_refit = k > 1;
        meta.sampler = struct('chains', size(X, 2), 'warmup', localFiniteOrNull(double(A.num_warmup)), ...
            'sampling', localFiniteOrNull(double(A.num_samples)), ...
            'max_treedepth', localFiniteOrNull(double(args.max_treedepth)), ...
            'adapt_delta', localFiniteOrNull(double(args.adapt_delta)));
        meta.quantities = quantities;
        meta.gate = e.gate;
        meta.elapsed_minutes = e.elapsed_minutes;
        meta.elapsed_minutes_with_recording = e.elapsed_minutes_with_recording;
        % The product's own decision after this fit, as the attempt record of
        % psyrat_gamma_difftrt_postfit holds it: decision ('accept', 'refit',
        % 'stop'), its reason (among them 'frozen_chain',
        % 'early_check_unavailable' and 'stopped_as_recorded', which are never
        % followed by a refit), and whether the early check passed. Written
        % here as well as in run_result.json, so that a fit file read without
        % a result file (a run ended from outside) still says it.
        meta.decision = e.decision;
        meta.decision_reason = e.decision_reason;
        meta.early_check_passed = e.early_check_passed;
        meta.early_check_unavailable = e.early_check_unavailable;
        meta.generating_values = struct('written', e.generating_values_written, 'withheld_reason', {why}, ...
            'required_for_ranks', S.rank_scored, 'prior_identity_after_fit', PA.state, ...
            'remainder_reading', {spec.remainder_reading}, 'residual_contrast_identity', RC);
        if ~isempty(nfs)
            meta.not_for_scoring = nfs;          % never present and empty (fitfile.py rejects that)
        end
        if ~isempty(e.derived_remainder)
            % The driver's own record of the derived column, beside the
            % validator's recomputation of it (fitfile.py, derived_remainder).
            meta.derived_remainder = e.derived_remainder;
        end
        meta.provenance = struct('commit', ctx.repo.head, 'matlab_version', version, ...
            'cmdstan_version', localCmdstanVersion(ctx.seams), 'policy_version', P.version, ...
            'driver', 'PsyRATGamma1516Driver', 'phase', spec.phase, ...
            'result_analysis', spec.analysis, 'draws_source', F.source, ...
            'surface_target', resolved.surface_target, 'gate_selection_ci', A.gate.selection.CI, ...
            'max_rel_deviation_from_gate_record', Einfo.max_rel_deviation, ...
            'max_diagnostic_deviation_from_gate_record', Einfo.max_diagnostic_deviation, ...
            'columns_order_unverified', Einfo.n_unverified, ...
            'columns_order_mismatch', Einfo.n_mismatch, ...
            'test_seams', {seamNames});
        [jsonFile, binSha] = PsyRATGamma1516Driver.writeFitFile(fitDir, meta, X, samplerX);
        e.fit_json = ['fits/' fitId '.fit.json'];
        e.draws_bin = ['fits/' fitId '.draws.bin'];
        e.fit_json_sha256 = PsyRATGamma1516Driver.sha256File(jsonFile);
        e.draws_sha256 = binSha;
        e.n_quantities = size(X, 3);
        e.iterations = size(X, 1);
        e.chains = size(X, 2);
        e.extraction_seconds = localNow() - t0;
        e.seam_seconds = Einfo.seam_seconds;
        e.verify_seconds = Einfo.verify_seconds;
        e.chain_files_note = 'see chain_files; csv_column of each quantity names the column of those files it copies';
        one = struct('fit_index', k, 'REL', [], 'available', true, 'fit_id', fitId, ...
            'gate15', gate15.passed, 'gate16', gate16.passed, 'data_bound', dataBound, ...
            'seed_agrees', isequal(SC.agrees, true), 'check3_run_passed', runCheck3);
        if keepResults
            one.REL = REL;
        end
        kept(end+1) = one; %#ok<AGROW>
        clear REL X samplerX
    catch err
        e.fit_json = [];
        e.draws_bin = [];
        e.draws_unavailable_reason = ['driver_error:' localErrorText(err)];
        notes{end+1} = sprintf('fit %d: %s', k, e.draws_unavailable_reason); %#ok<AGROW>
    end
    fits{k} = e;
end
end

function x = localColumn(X, names, name)
% The column of one quantity (iterations by chains). A function and not an
% anonymous function, which would keep its own copy of the draws alive.
x = X(:, :, find(strcmp(names, name), 1));
end

function c = localCsvName(stanName, gateName) %#ok<INUSD>
% The column of the CmdStan chain files that a written column is a DIRECT
% COPY of, or [] for a derived quantity. The gate records the Stan name of
% every row that is a sampled quantity (its table's stan_name: the
% hyperparameters, whether a table row prints them or they are gated from
% their stored draws, and the three log-likelihood scalars) and checks that
% such a row's draws equal the stored draws of that parameter element for
% element. CmdStan names an element of a vector name.i and of a matrix
% name.i.j in the header of its CSV files, which the bundled reader
% (+mstan/read_stan_csv.m) takes over as they are; a scalar keeps its name.
% So 'sd_id[1]' is the column sd_id.1, 'cor_id[1,2]' is cor_id.1.2, 'cor_t'
% is cor_t, and 'joint_log_lik_event[2]' is joint_log_lik_event.2.
c = [];
if ischar(stanName) && ~isempty(stanName)
    c = strrep(strrep(strrep(stanName, '[', '.'), ',', '.'), ']', '');
end
end

function same = localSameDraws(A, B)
% Whether the recording of the final fit (A) and the saved result (B) hold
% the same stored draws and capture records, so that the recording is a
% duplicate. Everything under out must be equal, field for field, EXCEPT
% what psyrat_gamma_difftrt_finalize writes after the last fit, which the
% recording (made in postfit, before finalize) cannot have:
%   out.conv                          the refit history and the run-time
%                                     record, and the divergence total
%   out.gamma_difftrt_certificate     the fit certificate
%   out.gamma_difftrt_sensitivity     the sensitivity records
% (psyrat_gamma_difftrt_finalize.m, local_certificate_and_sensitivity: the
% two assignments to RELout.out). Those three are left out on both sides;
% the other fields must be the same set and equal.
same = false;
if ~(isfield(A, 'out') && isfield(B, 'out')), return, end
finalizeOwns = {'conv', 'gamma_difftrt_certificate', 'gamma_difftrt_sensitivity'};
fa = setdiff(fieldnames(A.out), finalizeOwns);
fb = setdiff(fieldnames(B.out), finalizeOwns);
if ~isequal(sort(fa), sort(fb)), return, end
for k = 1:numel(fa)
    if ~isequaln(A.out.(fa{k}), B.out.(fa{k})), return, end
end
same = true;
end

function [dev, ddev, ok, why, tie] = localVerifyColumn(x, pt, T, r, P, edge, hasTie)
% One column as it will be written (iterations by chains) against the gate's
% record of row r (PsyRATGamma1516Driver.extractFit, WHAT IS VERIFIED).
%   dev    largest relative deviation of the mean, the seam's point value and
%          the quantiles of the written column from the gate's record
%   ddev   largest relative deviation of a recomputed diagnostic
%   ok     every comparison within its tolerance
%   why    the first comparison that failed
%   tie    1 when R-hat agreed through one of the three tie states only
dev = 0; ddev = 0; ok = true; why = ''; tie = 0;
v = double(x(:));
if ~all(isfinite(v))
    % The gate fails such a row as a whole; there is nothing to compare.
    return
end
tol = PsyRATGamma1516Driver.RecordRelTol;
dtol = PsyRATGamma1516Driver.DiagnosticRelTol;
sd = std(v);
thr = [T.thr_lower(r), T.thr_upper(r)];

% ---- mean, point value, and the quantiles OF THE WRITTEN COLUMN ------------
pairs = {mean(v), T.mean(r), 'mean'};
if isfinite(pt)
    pairs = [pairs; {mean(v), pt, 'seam_point_value'}; {pt, T.pt(r), 'gate_point_value'}];
end
if T.printed_lower(r) && T.printed_upper(r)
    % Two scalar-probability calls, the form the summary and the gate use.
    pairs = [pairs; {quantile(v, edge), thr(1), 'lower_endpoint'}; {quantile(v, 1 - edge), thr(2), 'upper_endpoint'}];
end
for i = 1:size(pairs, 1)
    a = pairs{i, 1}; b = pairs{i, 2};
    if isnan(a) && isnan(b), continue, end
    if ~(isfinite(a) && isfinite(b))
        ok = false; dev = Inf;
        if isempty(why), why = pairs{i, 3}; end
        continue
    end
    scale = max(abs(a), abs(b)) + sd;
    if scale == 0, continue, end
    d = abs(a - b) / scale;
    dev = max(dev, d);
    if d > tol
        ok = false;
        if isempty(why), why = pairs{i, 3}; end
    end
end

% ---- the gate's diagnostics, recomputed as the gate computes them -----------
% psyrat_gamma_difftrt_gate, local_diagnose: the right-tail k is requested for
% a positive quantity only; the thresholds are the row's two endpoints.
if strcmp(T.kernel_status{r}, 'not_run')
    return
end
tail = 'none';
if strcmp(T.class{r}, 'positive')
    tail = P.gate.positive.khat_tail;
end
try
    k = psyrat_mcmc_precision(x, 'thresholds', thr, 'tail', tail);
catch
    ok = false;
    if isempty(why), why = 'precision_kernel_error'; end
    return
end
names = {'ess_bulk', 'ess_tail', 'mcse_mean'};
for i = 1:numel(names)
    a = k.(names{i}); b = T.(names{i})(r);
    if isnan(a) && isnan(b), continue, end
    d = abs(a - b) / max(abs(b), realmin);
    if ~(d <= dtol)
        ok = false;
        if isempty(why), why = names{i}; end
    end
    if isfinite(d), ddev = max(ddev, d); end
end
a = k.rhat; b = T.rhat(r);
if ~(isnan(a) && isnan(b))
    same = abs(a - b) <= dtol * max(1, abs(b));
    if ~same && hasTie
        % The same column can give one of three R-hat values, depending only
        % on how rounding orders the two middle folded draws.
        S = PsyRATRhatTieStates.compute(x);
        if S.available && any(abs(S.rhat_states - b) <= dtol * max(1, abs(b)))
            same = true;
            tie = 1;
        end
    end
    if ~same
        ok = false;
        if isempty(why), why = 'rhat'; end
    elseif ~tie
        ddev = max(ddev, abs(a - b) / max(1, abs(b)));
    end
end
end

function [g15, g16] = localGateBlocks(G, REL)
% The gate record of both analyses in the form fitfile.py reads (gate record
% schema 2, policy version 4; owner rulings of 2026-11-20). EVERYTHING HERE
% IS COPIED FROM THE PRODUCT'S RECORD; the driver decides nothing.
%   passed, codes, refit_allowed, reasons, applicable, evaluable
%       analysisNN of the gate. codes never hold a tail-k code: under
%       ruling 1 an unmet tail-k rule marks a quantity and fails nothing.
%   sampler   c_divergent, c_treedepth, c_ebfmi, c_frozen (ruling 2: a run of
%       lp_frozen_run_min or more identical log-density values in a chain
%       fails the sampler part), lp_longest_repeat_run (one whole number per
%       chain, as a list; null when the gate could not compute it) and
%       lp_frozen_run_min, from strata(1).sampler.
%   mean_not_certified   count, n_khat_high, n_khat_unavailable, quantities:
%       analysisNN.mean_not_certified. count is the product's count of TABLE
%       ROWS of the analysis's gated set in that state, which are the
%       columns of the fit file (for analysis 16 the participant rows of all
%       three coefficient kinds are among them). The product's two other
%       counts are carried beside it: count_at_kind (per coefficient kind:
%       the rows outside the participant table plus the participant rows of
%       that kind) and n_participant_rows.
%   whatif_not_a_criterion   analysisNN.whatif_not_a_criterion, verbatim
%       (question, count, quantities, khat, reasons, would_pass,
%       verdict_would_differ). DESCRIPTIVE: nothing in this file reads it.
samp = struct('c_divergent', 'unavailable', 'c_treedepth', 'unavailable', 'c_ebfmi', 'unavailable', ...
    'c_frozen', 'unavailable', 'lp_longest_repeat_run', [], 'lp_frozen_run_min', []);
if isstruct(G) && isscalar(G) && isfield(G, 'strata') && isstruct(G.strata) && ~isempty(G.strata) && ...
        isfield(G.strata(1), 'sampler') && isstruct(G.strata(1).sampler)
    gs = G.strata(1).sampler;
    for f = {'c_divergent', 'c_treedepth', 'c_ebfmi', 'c_frozen'}
        if isfield(gs, f{1}) && ischar(gs.(f{1}))
            samp.(f{1}) = gs.(f{1});
        end
    end
    if isfield(gs, 'lp_longest_repeat_run') && isnumeric(gs.lp_longest_repeat_run) && ...
            ~isempty(gs.lp_longest_repeat_run) && all(isfinite(gs.lp_longest_repeat_run(:)))
        % A cell of numbers is written as a list whatever its length.
        samp.lp_longest_repeat_run = num2cell(double(reshape(gs.lp_longest_repeat_run, 1, [])));
    end
    if isfield(gs, 'lp_frozen_run_min') && isnumeric(gs.lp_frozen_run_min) && isscalar(gs.lp_frozen_run_min) && ...
            isfinite(gs.lp_frozen_run_min)
        samp.lp_frozen_run_min = double(gs.lp_frozen_run_min);
    end
end
noMarks = struct('count', 0, 'n_khat_high', 0, 'n_khat_unavailable', 0, 'quantities', {{}}, ...
    'count_at_kind', [], 'n_participant_rows', 0);
blocks = cell(1, 2);
names = {'analysis15', 'analysis16'};
for a = 1:2
    b = struct('passed', false, 'codes', {{'gate_record_unavailable'}}, 'refit_allowed', false, ...
        'sampler', samp, 'applicable', true, 'evaluable', false, 'reasons', {{}}, ...
        'mean_not_certified', noMarks, 'whatif_not_a_criterion', []);
    if isstruct(G) && isscalar(G) && isfield(G, names{a}) && isstruct(G.(names{a}))
        A = G.(names{a});
        b.applicable = isequal(A.applicable, true);
        if isfield(A, 'mean_not_certified') && isstruct(A.mean_not_certified) && isscalar(A.mean_not_certified)
            M = A.mean_not_certified;
            b.mean_not_certified = struct('count', double(M.count), 'n_khat_high', double(M.n_khat_high), ...
                'n_khat_unavailable', double(M.n_khat_unavailable), 'quantities', {localNameList(M.quantities)}, ...
                'count_at_kind', {num2cell(double(reshape(M.count_at_kind, 1, [])))}, ...
                'n_participant_rows', double(M.n_participant_rows));
        end
        if isfield(A, 'whatif_not_a_criterion') && isstruct(A.whatif_not_a_criterion) && isscalar(A.whatif_not_a_criterion)
            W = A.whatif_not_a_criterion;
            % Verbatim, with the two lists written as lists whatever their length.
            % (A cell is written as a JSON list also when it has one element;
            % a single name that arrives as text is put into a cell first.)
            if isfield(W, 'quantities'), W.quantities = localNameList(W.quantities); end
            if isfield(W, 'reasons'), W.reasons = localNameList(W.reasons); end
            if isfield(W, 'khat') && isnumeric(W.khat), W.khat = num2cell(double(reshape(W.khat, 1, []))); end
            b.whatif_not_a_criterion = W;
        end
        if ~b.applicable
            % The gate of analysis 16 on an analysis-15 result: not a
            % failure of the fit, and never a pass.
            b.codes = {'not_applicable'};
        else
            b.passed = isequal(A.passed, true) && isequal(A.evaluable, true);
            b.evaluable = isequal(A.evaluable, true);
            b.codes = reshape(A.codes, 1, []);
            b.reasons = reshape(A.reasons, 1, []);
            b.refit_allowed = isequal(A.refit_allowed, true);
            if ~b.passed && isempty(b.codes)
                b.codes = {'gate_record_inconsistent'};
            end
            if b.passed
                b.codes = {};
            end
        end
    end
    blocks{a} = b;
end
g15 = blocks{1};
g16 = blocks{2};
if g16.passed && ~g15.passed
    % The gate of 16 contains that of 15 (Spec 3.2); postfit treats such a
    % record as unevaluable, and so does this file.
    g16.passed = false;
    g16.codes = {'gate_record_inconsistent'};
    g16.refit_allowed = false;
end
if nargin > 1 && isfield(REL, 'analysis') && strcmp(REL.analysis, 'ic_diff_dynrel_trt')
    g16.applicable = false;
end
end

function d = localChainsDetail(REL)
% Per chain: adapted step size, leapfrog steps, divergences, tree depth, the
% longest run of identical lp__, and the sampler's own seconds (Spec 3.8).
d = [];
try
    sd = REL.out.sampler_diag{1};
    nch = size(sd.lp, 2);
    d = struct();
    d.stepsize_adapted = reshape(sd.stepsize_adapted, 1, []);
    d.n_leapfrog_total = sum(sd.n_leapfrog, 1);
    d.n_leapfrog_mean = mean(sd.n_leapfrog, 1);
    d.n_leapfrog_max = max(sd.n_leapfrog, [], 1);
    d.divergences = sum(sd.divergent ~= 0, 1);
    d.treedepth_max = max(sd.treedepth, [], 1);
    runs = zeros(1, nch);
    for c = 1:nch
        runs(c) = PsyRATGamma1516Driver.longestRun(sd.lp(:, c));
    end
    d.longest_identical_lp_run = runs;
    d.warmup_seconds = reshape(sd.warmup_seconds, 1, []);
    d.sampling_seconds = reshape(sd.sampling_seconds, 1, []);
    total = d.warmup_seconds + d.sampling_seconds;
    d.total_seconds_max = max(total);
    d.slowest_over_fastest = max(total) / min(total);
    d.trapped_by_stepsize = any(d.stepsize_adapted < 1e-6);   % Spec 3.8, "Trapped chain, as amended"
    d.args = sd.args;
    d.args_echo_mismatches = sd.args_echo.mismatches;
    d.chain_file_bytes = reshape(sd.chain_file_bytes, 1, []);
catch err
    d = struct('unavailable', localErrorText(err));
end
end

% ==========================================================================
% Check 3
% ==========================================================================
function C = localCheck3(ctx, nfit, times)
% Spec 3.7, check 3, for every fit of the run; class header for the limit.
% C.by_fit{k} is the check of fit k ([] when no recording of its Stan data
% could be attributed to it).
D = ctx.D;
idx = D.index;
recordDir = fullfile(ctx.outDir, 'record');
C = struct('schema', PsyRATGamma1516Driver.Check3Schema, 'run_id', ctx.spec.run_id, ...
    'dataset_id', ctx.spec.dataset_id, 'data_sha256_generated', D.hash, 'n_rows_generated', numel(D.meas), ...
    'passed', false, 'hash_bound', false, 'n_fits', nfit, 'fits', {{}}, 'by_fit', {cell(1, nfit)}, ...
    'record_matching', '', 'record_matched_by', {{}}, 'notes', {{}});
% ---- which recording belongs to which fit ---------------------------------------
% The capture numbers its files by a free counter, not by the fit, so a
% counter says nothing by itself. The capture also stores the base name of
% the file it wrote in the result of that fit, and the hook of postfit copies
% that name into the fit's marker. A fit is given THE RECORDING ITS MARKER
% NAMES. Only for a fit whose marker names none (a marker that could not be
% read, a toolbox without the name in its marker) the times are used: the
% one recording, not already given away, that was created after the gate
% of the fit before it ended and before its own; and where the times are not
% all known, the remaining recordings in the order of their counters, when
% there are exactly as many as such fits. Every fit that was not matched by
% name is named in the notes with the rule that was used, and record_matching
% says which rule the run needed: by_name, by_creation_time, by_counter,
% mixed, or not_possible.
L = dir(fullfile(recordDir, 'gamma_difftrt_record_stratum001_*.mat'));
[~, o] = sort({L.name});
files = {L(o).name};
owner = nan(1, numel(files));
created = nan(1, numel(files));
loaded = cell(1, numel(files));
for j = 1:numel(files)
    try
        loaded{j} = load(fullfile(recordDir, files{j}));
        created(j) = posixtime(datetime(loaded{j}.record_info.created, ...
            'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss.SSS', 'TimeZone', 'local'));
    catch
    end
end
ends = [times.gate_end];
how = repmat({''}, 1, nfit);            % the rule that gave fit k its recording
for k = 1:nfit
    name = times(k).capture_record;
    if isempty(name), continue, end
    j = find(strcmp(files, name));
    if numel(j) == 1 && isnan(owner(j))
        owner(j) = k;
        how{k} = 'name';
    else
        how{k} = 'named_recording_not_usable';
        C.notes{end+1} = sprintf(['fit %d: its marker names the recording %s, which is not in the record folder or is ' ...
            'named by another fit too; check 3 was not made for this fit'], k, name);
    end
end
rest = find(cellfun(@isempty, how));     % fits whose marker names no recording
if ~isempty(rest)
    timesKnown = numel(ends) == nfit && all(isfinite(ends)) && issorted(ends) && all(isfinite(created(isnan(owner))));
    if timesKnown && any(isnan(owner))
        % Exactly one recording in the interval of the fit, or none is used:
        % with several, the times do not say which the fit was given.
        lower = [-Inf, ends(1:end-1)];
        for k = rest
            j = find(isnan(owner) & created > lower(k) & created <= ends(k));
            if numel(j) == 1
                owner(j) = k;
                how{k} = 'creation_time';
                C.notes{end+1} = sprintf(['fit %d: its marker names no recording of Stan data; %s was attributed to it ' ...
                    'by its creation time'], k, files{j});
            elseif numel(j) > 1
                how{k} = 'ambiguous';
                C.notes{end+1} = sprintf(['fit %d: its marker names no recording of Stan data, and %d recordings were ' ...
                    'created in its interval (%s); none is used, because the times do not say which of them the fit ' ...
                    'was given'], k, numel(j), strjoin(files(j), ', '));
            end
        end
    elseif nnz(isnan(owner)) == numel(rest)
        free = find(isnan(owner));
        for i = 1:numel(rest)
            owner(free(i)) = rest(i);
            how{rest(i)} = 'counter';
            C.notes{end+1} = sprintf(['fit %d: its marker names no recording of Stan data and the times are not all ' ...
                'known; %s was attributed to it by its counter'], rest(i), files{free(i)});
        end
    else
        C.notes{end+1} = sprintf(['%d recording(s) of Stan data are left for %d fit(s) whose markers name none, and no ' ...
            'times to attribute them: check 3 was not made for those fits'], nnz(isnan(owner)), numel(rest));
    end
end
if ~isempty(files) && any(isnan(owner))
    C.notes{end+1} = sprintf('%d recording(s) of Stan data in the record folder belong to no fit of the run and were not used (%s)', ...
        nnz(isnan(owner)), strjoin(files(isnan(owner)), ', '));
end
matched = ismember(how, {'name', 'creation_time', 'counter'});
if nfit > 0 && all(strcmp(how, 'name'))
    C.record_matching = 'by_name';
elseif nfit > 0 && all(strcmp(how, 'creation_time'))
    C.record_matching = 'by_creation_time';
elseif nfit > 0 && all(strcmp(how, 'counter'))
    C.record_matching = 'by_counter';
elseif any(matched)
    C.record_matching = 'mixed';
else
    C.record_matching = 'not_possible';
end
C.record_matched_by = how;

all_ok = nfit > 0; all_bound = nfit > 0;
lastFile = ''; lastFit = 0;
for k = 1:nfit
    j = find(owner == k, 1);
    if isempty(j) || isempty(loaded{j})
        all_ok = false; all_bound = false;
        C.notes{end+1} = sprintf('fit %d: no readable recording of its Stan data', k);
        continue
    end
    R = loaded{j};
    f = struct('fit_index', k, 'record_file', ['record/' files{j}], 'record_matched_by', how{k}, ...
        'stan_data_available', false, 'n_rows_stan', [], 'rows_equal', false, 'scores_equal_to_seven_digits', false, ...
        'participant_one_to_one', false, 'occasion_one_to_one', false, 'trial_one_to_one', false, ...
        'event_one_to_one', false, 'participant_identical', false, 'event_identical', false, ...
        'occasion_identical', false, 'trial_identical', false, 'indices_identical', false, ...
        'data_sha256_from_stan_data', [], 'stan_data_reserialized_sha256', [], ...
        'data_file_sha256_at_capture', [], 'data_file_bytes_at_capture', [], ...
        'data_file_at_capture_equals_reserialized', [], 'transmitted_centers', [], 'passed', false, ...
        'data_file_named_by_capture', [], 'data_file_at_fit_end', [], ...
        'data_file_at_fit_end_equals_reserialized', [], 'data_bound', false, 'data_bound_reason', '', ...
        'capture_sampler_seed', [], 'moderator_design', []);
    try
        sd = R.stan_data;
        f = localCompareStanData(f, sd, D);
        if f.stan_data_available
            % The recorded struct through the bundled writer, for the binding
            % of fits whose data file was overwritten by a later fit.
            try
                again = fullfile(recordDir, sprintf('stan_data_fit%02d.data.R', k));
                mstan.rdump(again, sd);
                f.stan_data_reserialized_sha256 = PsyRATGamma1516Driver.sha256File(again);
                delete(again);
            catch err
                C.notes{end+1} = sprintf('fit %d: the recorded Stan data could not be written again (%s)', k, localErrorText(err));
            end
        end
        % Where the capture hashed the data file at the time of the fit (the
        % change proposed with this unit, unit12b_capture_data_file.diff),
        % every fit is bound to the bytes CmdStan read, not only the last.
        if isfield(R, 'data_file') && isstruct(R.data_file) && isfield(R.data_file, 'available') && R.data_file.available
            f.data_file_sha256_at_capture = R.data_file.sha256;
            f.data_file_bytes_at_capture = R.data_file.bytes;
            if ischar(f.stan_data_reserialized_sha256)
                f.data_file_at_capture_equals_reserialized = strcmp(R.data_file.sha256, f.stan_data_reserialized_sha256);
            end
        end
        if isfield(R, 'cmdstan_params') && isstruct(R.cmdstan_params) && isfield(R.cmdstan_params, 'data') && ...
                isstruct(R.cmdstan_params.data) && isfield(R.cmdstan_params.data, 'file')
            lastFile = char(R.cmdstan_params.data.file);
            lastFit = k;
            f.data_file_named_by_capture = lastFile;
        end
        % The sampler seed the capture recorded for this fit (one of the
        % pieces of seed evidence of localSeedCheck).
        if isfield(R, 'sampler_args') && isstruct(R.sampler_args) && isfield(R.sampler_args, 'seed') && ...
                isnumeric(R.sampler_args.seed) && isscalar(R.sampler_args.seed)
            f.capture_sampler_seed = double(R.sampler_args.seed);
        end
    catch err
        C.notes{end+1} = sprintf('fit %d: the recording could not be used (%s)', k, localErrorText(err));
    end
    bound = f.passed && f.indices_identical && ischar(f.data_sha256_from_stan_data) && ...
        strcmp(f.data_sha256_from_stan_data, D.hash);
    f.hash_equals_generated = bound;
    % THE BYTES THIS FIT'S SAMPLER READ (review 20261126-144350-370318522,
    % finding 3). The recorded struct says what MatlabStan was handed; the
    % data file is what CmdStan read, and every fit of a run writes it under
    % the same name. The recording hook hashed it for THIS fit when the fit
    % ended (the marker's data_file). The fit is bound to the planned
    % dataset only when that hash equals the hash of the recorded struct
    % written again with the bundled writer, and the struct is the
    % generated table (bound above). Missing evidence is a failure.
    % THE MODERATOR DESIGN (review 20261126-204417-8432331169, finding 3).
    % Scores and indices do not hold the moderators: two participants'
    % moderator values exchanged in the struct (and so in the file) leave
    % the data hash, the row counts and the largest moderator value as they
    % were. The design matrix the product sent (Xdim_vec) is therefore
    % compared with the generated participant-level assignments.
    f.moderator_design = localModeratorDesign(R, D);
    [f.data_bound, f.data_bound_reason, f.data_file_at_fit_end, f.data_file_at_fit_end_equals_reserialized] = ...
        localDataBinding(f, times(k), files{j}, bound);
    if ~f.data_bound
        C.notes{end+1} = sprintf('fit %d: not bound to the planned dataset by the bytes its sampler read (%s)', ...
            k, f.data_bound_reason);
    end
    all_ok = all_ok && f.passed;
    % hash_bound now requires every fit to be bound by its own bytes, not
    % only by the re-serialized struct.
    all_bound = all_bound && bound && f.data_bound;
    C.fits{end+1} = f;
    C.by_fit{k} = f;
end
if nfit == 0
    C.notes{end+1} = 'the run made no fit that reached the capture; check 3 has nothing to compare';
    return
end
C.passed = all_ok;

% ---- the data file CmdStan read for the LAST recorded fit, by its text -------------
F = struct('path_recorded', ~isempty(lastFile), 'exists', false, 'belongs_to_fit', lastFit, 'bytes', [], ...
    'sha256', [], 'equals_reserialized_stan_data', [], 'n_scores_parsed', [], ...
    'data_sha256_from_data_file', [], 'hash_equals_generated', false, 'copy', []);
if ~isempty(lastFile) && isfile(lastFile)
    try
        F.exists = true;
        F.bytes = localBytes(lastFile);
        F.sha256 = PsyRATGamma1516Driver.sha256File(lastFile);
        last = C.by_fit{lastFit};
        if isstruct(last) && ischar(last.stan_data_reserialized_sha256)
            F.equals_reserialized_stan_data = strcmp(F.sha256, last.stan_data_reserialized_sha256);
        end
        txt = fileread(lastFile);
        y = localRdumpVector(txt, 'meas');
        sp = localRdumpVector(txt, 'ID'); so = localRdumpVector(txt, 'OCC'); st = localRdumpVector(txt, 'TRL');
        m1 = localRdumpVector(txt, 'meas1'); m2 = localRdumpVector(txt, 'meas2');
        se = 1 * (m1 == 1) + 2 * (m2 == 1);
        F.n_scores_parsed = numel(y);
        if numel(y) == numel(sp) && numel(y) == numel(so) && numel(y) == numel(st) && numel(y) == numel(se) && all(se >= 1)
            F.data_sha256_from_data_file = PsyRATGamma1516Driver.dataHash(sp, so, se, st, y);
            F.hash_equals_generated = strcmp(F.data_sha256_from_data_file, D.hash);
        end
        % The recorded Stan data are part of the always-kept record (Spec 10).
        copyfile(lastFile, fullfile(recordDir, 'stan_data_last_fit.data.R'));
        F.copy = 'record/stan_data_last_fit.data.R';
    catch err
        C.notes{end+1} = ['the data file could not be parsed: ' localErrorText(err)];
    end
else
    C.notes{end+1} = 'the Stan data file named by the recorded CmdStan parameters does not exist any more, or no path was recorded';
end
C.data_file = F;
C.hash_bound = all_bound && F.hash_equals_generated;
if nfit > 1
    C.notes{end+1} = sprintf(['the data file is overwritten by every fit: the file hashed here after the run is that ' ...
        'of fit %d; every fit is bound through the hash the recording hook took of the file when that fit ended ' ...
        '(fits{k}.data_file_at_fit_end, data_bound)'], lastFit);
end
end

function m = localDrawArray(out, f, n)
% The draws of field F of a result's OUT as a numeric array (draws first),
% when F is a draw field (compareRuns): a 1-by-1 cell whose entry is the
% num2cell form of a numeric array, or a numeric array, with N rows (any
% number when N is NaN). [] otherwise.
m = [];
try
    v = out.(f);
    if ~(iscell(v) && numel(v) == 1)
        return
    end
    v = v{1};
    if iscell(v) && ~isempty(v)
        v = cell2mat(v);
    end
    if (isnumeric(v) || islogical(v)) && ~isempty(v) && (isnan(n) || size(v, 1) == n)
        m = v;
    end
catch
    m = [];
end
end

function [ok, why, rec, same] = localDataBinding(f, t, recordName, bound)
% Whether one fit is bound to the planned dataset by the bytes its sampler
% read (localCheck3). F is the fit's check, T its entry of the markers'
% times (T.data_file: what the recording hook hashed when the fit ended),
% RECORDNAME the recording of Stan data attributed to the fit, BOUND whether
% the recorded struct is the generated table. Returns the verdict, the
% reason when it is false, the hook's record, and whether its hash equals
% that of the re-serialized struct ([] when it could not be compared).
ok = false; why = ''; same = [];
rec = t.data_file;
if ~bound
    why = 'recorded_stan_data_are_not_the_generated_table';
elseif ~(isstruct(rec) && isscalar(rec) && all(isfield(rec, {'available', 'sha256', 'capture_record', 'file', 'reason'})))
    why = 'no_hash_of_the_data_file_at_fit_end';       % a marker without the record (schema 3 or older)
elseif ~isequal(rec.available, true)
    why = ['data_file_not_hashed_at_fit_end:' char(rec.reason)];
elseif ~strcmp(char(rec.capture_record), recordName)
    % The hook hashed the file the BOUND capture of the fit names; the
    % recording check 3 used must be that capture.
    why = 'data_file_hashed_for_another_capture_recording';
elseif ~(ischar(f.data_file_named_by_capture) && strcmp(char(rec.file), f.data_file_named_by_capture))
    why = 'hashed_file_is_not_the_data_file_the_capture_names';
elseif ~ischar(f.stan_data_reserialized_sha256)
    why = 'recorded_stan_data_could_not_be_written_again';
else
    same = strcmp(char(rec.sha256), f.stan_data_reserialized_sha256);
    if ~same
        why = 'data_file_bytes_at_fit_end_are_not_the_recorded_stan_data';
    elseif ~(isstruct(f.moderator_design) && isequal(f.moderator_design.ok, true))
        % The bytes are the struct, but the struct's moderator design is not
        % the generated one (review 20261126-204417-8432331169, finding 3).
        why = 'moderator_design_is_not_the_generated_participant_assignments';
        if isstruct(f.moderator_design) && ~isempty(f.moderator_design.reason)
            why = [why ':' f.moderator_design.reason];
        end
    else
        ok = true;
    end
end
end

function M = localModeratorDesign(R, D)
% Whether the moderator design of a fit's recorded Stan data (Xdim_vec,
% NOBS x KDIM in column-major order, KDIM = 2 x the number of moderator
% terms) is the generated participant-level assignment (review
% 20261126-204417-8432331169, finding 3). Production builds it as
% [meas1.*z1, meas2.*z1] for one moderator and, for two, as
% [meas1.*z1, meas2.*z1, meas1.*z2, meas2.*z2, meas1.*z1.*z2, meas2.*z1.*z2]
% (psyrat_computevarcomp, the Gamma difference designs): column 2j-1 is term
% j on the rows of event 1 and 0 elsewhere, column 2j term j on the rows of
% event 2. The expected matrix is formed the same way from the generator's
% terms (D.truth.design.terms: the standardized moderators and, with two,
% their product) at each row's generated participant and event. It is
% compared row by row, which requires the Stan rows to be the generated
% rows (indices_identical, part of BOUND in localCheck3); the struct holds
% the values before the data writer rounds them, and production standardizes
% the participants' values again (psyrat_zscore_subjectlevel, the
% generator's convention), so a relative tolerance of 1e-9 is used, the
% tolerance of the projection check of the upper corner. An exchange of two
% participants' values moves entries by the difference of two standardized
% values, far above it. Missing fields are a failure.
TOL = 1e-9;
M = struct('ok', false, 'reason', '', 'kdim', [], 'max_rel_deviation', []);
try
    if ~(isfield(R, 'stan_data') && isstruct(R.stan_data) && all(isfield(R.stan_data, {'KDIM', 'Xdim_vec'})))
        M.reason = 'stan_data_hold_no_moderator_design';
        return
    end
    sd = R.stan_data;
    terms = D.truth.design.terms;
    n = numel(D.meas);
    K = double(sd.KDIM);
    M.kdim = K;
    if K ~= 2 * size(terms, 2) || numel(sd.Xdim_vec) ~= n * K
        M.reason = sprintf('moderator_design_has_%d_columns_or_another_number_of_rows', K);
        return
    end
    X = reshape(double(sd.Xdim_vec), n, K);
    idx = D.index;
    E = zeros(n, K);
    for j = 1:size(terms, 2)
        E(:, 2 * j - 1) = (idx.e(:) == 1) .* terms(idx.p(:), j);
        E(:, 2 * j) = (idx.e(:) == 2) .* terms(idx.p(:), j);
    end
    M.max_rel_deviation = max(abs(X(:) - E(:)) ./ max(1, abs(E(:))));
    M.ok = M.max_rel_deviation <= TOL;
    if ~M.ok
        M.reason = 'moderator_values_differ_from_the_generated_participant_assignments';
    end
catch err
    M.ok = false;
    M.reason = ['moderator_design_unreadable:' localErrorText(err)];
end
end

function SC = localSeedCheck(planned, A, REL, c3)
% Whether the sampler of one fit used the planned seed (review
% 20261126-144350-370318522, finding 6). Every piece of evidence must be
% present and must equal the planned seed; a missing piece is a failure:
%   attempt_record     the seed of the fit's attempt record (postfit: REL.seed,
%                      the seed the engine was called with)
%   capture_args       the seed the capture read from the arguments MatlabStan
%                      passed (REL.out.sampler_diag{1}.args.seed)
%   capture_recording  the seed in the capture's recording of this fit
%                      (sampler_args.seed; check 3's record of the fit)
%   every chain's echo CmdStan's '# seed = ...' line in each chain header,
%                      compared by the capture with capture_args: every
%                      chain's header must have been read (args_echo.checked,
%                      one per chain of the fit) and none may report the seed
%                      as different ('seed:chain<c>' in args_echo.mismatches)
%                      or absent ('seed:chain<c>' in args_echo.absent). With
%                      capture_args equal to the planned seed, that makes
%                      every chain's echoed seed the planned seed.
% SC.agrees is the verdict, SC.reason the first failure ('' when it agrees).
SC = struct('planned', planned, 'attempt_record', [], 'capture_args', [], 'capture_recording', [], ...
    'nchains', [], 'chains_echo_read', [], 'chain_ids', [], 'echo_seed_mismatches', {{}}, ...
    'echo_seed_absent', {{}}, 'agrees', false, 'reason', '');
isNum = @(v) isnumeric(v) && isscalar(v) && isfinite(double(v));
echo = [];
try
    if isstruct(A) && isfield(A, 'seed') && isNum(A.seed)
        SC.attempt_record = double(A.seed);
    end
    if isstruct(A) && isfield(A, 'nchains') && isNum(A.nchains)
        SC.nchains = double(A.nchains);
    end
    sd = [];
    if isfield(REL, 'out') && isfield(REL.out, 'sampler_diag') && iscell(REL.out.sampler_diag) && ...
            ~isempty(REL.out.sampler_diag) && isstruct(REL.out.sampler_diag{1})
        sd = REL.out.sampler_diag{1};
    end
    if isstruct(sd) && isfield(sd, 'args') && isstruct(sd.args) && isfield(sd.args, 'seed') && isNum(sd.args.seed)
        SC.capture_args = double(sd.args.seed);
    end
    if isstruct(c3) && isfield(c3, 'capture_sampler_seed') && isNum(c3.capture_sampler_seed)
        SC.capture_recording = double(c3.capture_sampler_seed);
    end
    if isstruct(sd) && isfield(sd, 'args_echo') && isstruct(sd.args_echo) && ...
            all(isfield(sd.args_echo, {'checked', 'mismatches', 'absent'}))
        echo = sd.args_echo;
        SC.chains_echo_read = reshape(logical(echo.checked), 1, []);
        if isfield(echo, 'chain_id')
            SC.chain_ids = reshape(double(echo.chain_id), 1, []);
        end
        m = localNameList(echo.mismatches);
        a = localNameList(echo.absent);
        SC.echo_seed_mismatches = m(strncmp(m, 'seed:', 5));
        SC.echo_seed_absent = a(strncmp(a, 'seed:', 5));
    end
catch err
    SC.reason = ['seed_evidence_unreadable:' localErrorText(err)];
    return
end
if ~isNum(planned) || double(planned) ~= fix(double(planned))
    SC.reason = 'planned_seed_not_an_integer';
elseif isempty(SC.attempt_record)
    SC.reason = 'attempt_record_has_no_seed';
elseif SC.attempt_record ~= double(planned)
    SC.reason = sprintf('attempt_record_seed_%d_is_not_the_planned_%d', SC.attempt_record, double(planned));
elseif isempty(SC.capture_args)
    SC.reason = 'capture_recorded_no_sampler_seed';
elseif SC.capture_args ~= double(planned)
    SC.reason = sprintf('capture_sampler_seed_%d_is_not_the_planned_%d', SC.capture_args, double(planned));
elseif isempty(SC.capture_recording)
    SC.reason = 'capture_recording_has_no_sampler_seed';
elseif SC.capture_recording ~= double(planned)
    SC.reason = sprintf('capture_recording_seed_%d_is_not_the_planned_%d', SC.capture_recording, double(planned));
elseif isempty(echo)
    SC.reason = 'no_chain_echo_record';
elseif isempty(SC.nchains) || numel(SC.chains_echo_read) ~= SC.nchains || ~all(SC.chains_echo_read)
    SC.reason = 'not_every_chain_header_was_read';
elseif ~isempty(SC.echo_seed_mismatches)
    SC.reason = ['chain_echo_seed_differs:' strjoin(SC.echo_seed_mismatches, ',')];
elseif ~isempty(SC.echo_seed_absent)
    SC.reason = ['chain_echo_has_no_seed:' strjoin(SC.echo_seed_absent, ',')];
else
    SC.agrees = true;
end
end

function f = localCompareStanData(f, sd, D)
% The Stan data of one fit against the generated table: check 3 of Spec 3.7
% ("the same number of rows as the generated table, the same scores to seven
% significant digits, and person, occasion, trial, and event indices in
% one-to-one correspondence with the generator's"), and beyond it whether
% each index is IDENTICAL to the generator's, and the data hash of what the
% fit was given. Fills the fields of f that localCheck3 declares.
if ~(isstruct(sd) && all(isfield(sd, {'meas', 'ID', 'OCC', 'TRL', 'meas1', 'meas2', 'NOBS'})))
    return
end
idx = D.index;
f.stan_data_available = true;
y = double(sd.meas(:));
sp = double(sd.ID(:)); so = double(sd.OCC(:)); st = double(sd.TRL(:));
se = 1 * (double(sd.meas1(:)) == 1) + 2 * (double(sd.meas2(:)) == 1);
f.n_rows_stan = numel(y);
f.rows_equal = numel(y) == numel(D.meas) && double(sd.NOBS) == numel(D.meas);
if f.rows_equal
    % Both printed as the data writer prints a non-integer double.
    f.scores_equal_to_seven_digits = strcmp(sprintf('%.6e\n', y), sprintf('%.6e\n', D.meas));
    f.participant_one_to_one = localOneToOne(idx.p, sp);
    f.occasion_one_to_one = localOneToOne(idx.o, so);
    f.trial_one_to_one = localOneToOne(idx.t, st);
    f.event_one_to_one = localOneToOne(idx.e, se);
    f.participant_identical = isequal(idx.p, sp);
    f.event_identical = isequal(idx.e, se);
    f.occasion_identical = isequal(idx.o, so);
    f.trial_identical = isequal(idx.t, st);
    f.indices_identical = f.participant_identical && f.event_identical && ...
        f.occasion_identical && f.trial_identical;
    if all(se >= 1)
        f.data_sha256_from_stan_data = PsyRATGamma1516Driver.dataHash(sp, so, se, st, y);
    end
end
if all(isfield(sd, {'mu_prior_center', 'log_sigma_prior_center'}))
    f.transmitted_centers = [reshape(double(sd.mu_prior_center), 1, []), ...
        reshape(double(sd.log_sigma_prior_center), 1, [])];
end
f.passed = f.rows_equal && f.scores_equal_to_seven_digits && f.participant_one_to_one && ...
    f.occasion_one_to_one && f.trial_one_to_one && f.event_one_to_one;
end

function f = localEmptyStanDataCheck()
f = struct('stan_data_available', false, 'n_rows_stan', [], 'rows_equal', false, 'scores_equal_to_seven_digits', false, ...
    'participant_one_to_one', false, 'occasion_one_to_one', false, 'trial_one_to_one', false, ...
    'event_one_to_one', false, 'participant_identical', false, 'event_identical', false, ...
    'occasion_identical', false, 'trial_identical', false, 'indices_identical', false, ...
    'data_sha256_from_stan_data', [], 'transmitted_centers', [], 'passed', false);
end

function tf = localOneToOne(a, b)
% Whether the pairs (a(i), b(i)) define a one-to-one correspondence between
% the values of a and the values of b.
tf = false;
a = double(a(:)); b = double(b(:));
if numel(a) ~= numel(b) || isempty(a), return, end
pairs = unique([a b], 'rows');
tf = size(pairs, 1) == numel(unique(a)) && size(pairs, 1) == numel(unique(b));
end

function v = localRdumpVector(txt, name)
% The numbers of the line "<name> <- c(...)" of an R dump, read from its
% text (mstan.rdump writes one variable per line).
tok = regexp(txt, ['(?m)^' regexptranslate('escape', name) ' <- c\(([^\)]*)\)'], 'tokens', 'once');
if isempty(tok)
    error('PsyRATGamma1516Driver:rdump', 'The data file holds no vector named %s.', name);
end
v = sscanf(tok{1}, '%f,');
end

% ==========================================================================
% Files of a role: P5 entries and P6 predictive checks
% ==========================================================================
function extra = localRoleFiles(ctx, kept, fits)
extra = struct('files', {{}}, 'notes', {{}}, 'records', []);
base = ctx.S.base_role;
if ~strcmp(ctx.spec.role, 'pilot') && strcmp(base, 'P5')
    extra = localP5(ctx, kept, extra);
elseif ~strcmp(ctx.spec.role, 'pilot') && strcmp(base, 'P6')
    extra = localP6(ctx, kept, fits, extra);
end
end

function PC = localP5PriorCheck(S, RELr, RELb)
% A direct refit of P5 must differ from its base fit in the occasion-SD
% prior ALONE (Spec 6, "Refits": "with only the occasion-SD prior changed").
% Checked on what the two results record as fitted:
%   occasion_prior_is_the_variant   the refit's family and scale are those of
%                                   variant.occasion_prior
%   other_priors_as_expected        every other field of priors.gamma equals
%                                   the set this driver handed to psyrat_run
%   other_priors_equal_base         and equals the base fit's
%   centers_equal_base              the transmitted centers of the two fits
PC = struct('ok', false, 'occasion_prior_is_the_variant', false, 'other_priors_as_expected', false, ...
    'other_priors_equal_base', false, 'centers_equal_base', false, 'differences', {{}});
occ = {'dynamic_trt_occ_sd_family', 'dynamic_trt_occ_sd_scale'};
try
    gr = RELr.priors.gamma;
    PC.occasion_prior_is_the_variant = strcmpi(char(gr.dynamic_trt_occ_sd_family), S.occasion_prior.family) && ...
        isequal(double(gr.dynamic_trt_occ_sd_scale), double(S.occasion_prior.scale));
    if ~PC.occasion_prior_is_the_variant
        PC.differences{end+1} = 'refit: occasion prior is not the variant';
    end
    want = localFitPriors(S);
    f = setdiff(fieldnames(want.gamma), occ);
    okE = true;
    for k = 1:numel(f)
        if ~isfield(gr, f{k}) || ~isequal(gr.(f{k}), want.gamma.(f{k}))
            okE = false;
            PC.differences{end+1} = ['refit against the set handed over: ' f{k}];
        end
    end
    PC.other_priors_as_expected = okE;
    gb = RELb.priors.gamma;
    f = setdiff(union(fieldnames(gr), fieldnames(gb)), occ);
    okB = true;
    for k = 1:numel(f)
        if ~isfield(gr, f{k}) || ~isfield(gb, f{k}) || ~isequal(gr.(f{k}), gb.(f{k}))
            okB = false;
            PC.differences{end+1} = ['refit against base: ' f{k}];
        end
    end
    PC.other_priors_equal_base = okB;
    PC.centers_equal_base = isequal(RELr.out.mu_prior_center, RELb.out.mu_prior_center) && ...
        isequal(RELr.out.log_sigma_prior_center, RELb.out.log_sigma_prior_center);
    if ~PC.centers_equal_base
        PC.differences{end+1} = 'transmitted centers differ between refit and base';
    end
    PC.ok = PC.occasion_prior_is_the_variant && okE && okB && PC.centers_equal_base;
catch err
    PC.differences{end+1} = ['prior check failed: ' localErrorText(err)];
end
end

function extra = localP5(ctx, kept, extra)
% One P5 entry per analysis (p5.py, schema psyrat-g1516-p5/1): the product's
% sensitivity row of the BASE fit for this alternative prior, with the
% collapsed weights and the redrawn per-draw cell values, against the fitted
% row of THIS refit's own table.
spec = ctx.spec; S = ctx.S;
row = S.occasion_prior.row;
classOf = @(n) localP5Class(n);
for analysis = [15 16]
    stemName = sprintf('%s__%s.a%d', spec.source_dataset_id, row, analysis);
    meta = struct('schema', PsyRATGamma1516Driver.P5Schema, 'analysis', sprintf('%d', analysis), ...
        'dataset_id', spec.source_dataset_id, 'row', row, 'refit_dataset_id', spec.dataset_id, ...
        'refit_run_id', spec.run_id, 'base_fit_id', [], 'refit_fit_id', [], 'compared', false, ...
        'not_compared_reason', '', 'row_record', struct('available', false, 'reasons', {{'not_computed'}}, ...
        'kish_fraction', [], 'weight_khat', [], 'quadrature_ok', false), 'cells', {{}}, ...
        'base', [], 'refit', [], 'bin', [], 'witness', [], 'prior_check', []);
    % Fifteen cell records exist whatever happens (p5.py requires them): the
    % policy's quantities, each unavailable until the table says otherwise.
    try
        PQ = psyrat_gamma_difftrt_policy();
        qn = {PQ.sensitivity.quantities.name};
        dc = cell(1, numel(qn));
        for c = 1:numel(qn)
            dc{c} = struct('name', qn{c}, 'class', classOf(qn{c}), 'available', false, 'reason', 'not compared', ...
                'printed_mean', [], 'printed_lower', [], 'printed_upper', [], 'product_influence_khat', []);
        end
        meta.cells = dc;
    catch
    end
    try
        % ---- the refit: the first fit of this run that passed the analysis's gate
        pick = [];
        for j = 1:numel(kept)
            passed = (analysis == 15 && kept(j).gate15) || (analysis == 16 && kept(j).gate16);
            if passed && kept(j).available
                pick = j;
                break
            end
        end
        % ---- the base fit of the source dataset for this analysis
        [RELb, baseId, whyBase] = localP5Base(ctx, analysis);
        if isempty(pick)
            meta.not_compared_reason = sprintf('no fit of this run passed the gate of analysis %d', analysis);
        elseif ~kept(pick).data_bound
            % The refit must be a fit of the same dataset as its base, by the
            % bytes its sampler read (finding 5 seen from the refit's side).
            meta.not_compared_reason = sprintf(['fit %d of this run, the refit, is not bound to the bytes its ' ...
                'sampler read (data_binding of its entry)'], kept(pick).fit_index);
        elseif ~kept(pick).seed_agrees
            % Nor is a refit compared whose seed evidence failed, or whose
            % run failed check 3: the driver keeps such a fit out of the
            % scoring (review 20261126-204417-8432331169, finding 4).
            meta.not_compared_reason = sprintf(['fit %d of this run, the refit, did not pass the seed check ' ...
                '(seed_check of its entry)'], kept(pick).fit_index);
        elseif ~kept(pick).check3_run_passed
            meta.not_compared_reason = sprintf('fit %d of this run, the refit, belongs to a run whose check 3 did not pass', ...
                kept(pick).fit_index);
        elseif isempty(RELb)
            meta.not_compared_reason = whyBase;
        elseif exist('psyrat_gamma_difftrt_sensitivity', 'file') ~= 2 || exist('psyrat_gamma_difftrt_sensitivity_table', 'file') ~= 2
            meta.not_compared_reason = 'the sensitivity engine is not in this toolbox';
        else
            RELr = kept(pick).REL;
            meta.base_fit_id = baseId;
            meta.refit_fit_id = kept(pick).fit_id;
            meta.prior_check = localP5PriorCheck(S, RELr, RELb);
            opts = struct('return_draws', true);
            recb = psyrat_gamma_difftrt_sensitivity(RELb, 1);
            Tb = psyrat_gamma_difftrt_sensitivity_table(RELb, 1, [], recb, opts);
            recr = psyrat_gamma_difftrt_sensitivity(RELr, 1);
            Tr = psyrat_gamma_difftrt_sensitivity_table(RELr, 1, [], recr, opts);
            j = localP5Row(Tb, S.occasion_prior);
            if ~meta.prior_check.ok
                meta.not_compared_reason = ['the refit does not differ from its base fit in the occasion-SD prior alone: ' ...
                    strjoin(meta.prior_check.differences, '; ')];
            elseif ~Tb.complete || ~Tr.complete || isempty(j)
                meta.not_compared_reason = sprintf('sensitivity table not completed (base %s, refit %s) or the row is not among the alternatives', ...
                    Tb.status, Tr.status);
            else
                rowB = Tb.rows(j);
                rowR = Tr.rows(1);               % the fitted row of the refit's own table
                meta.row_record = struct('available', logical(rowB.available), 'reasons', {reshape(rowB.reasons, 1, [])}, ...
                    'kish_fraction', localFiniteOrNull(rowB.kish_fraction), 'weight_khat', localFiniteOrNull(rowB.weight_khat), ...
                    'quadrature_ok', logical(rowB.c_quadrature));
                nq = numel(Tb.quantities);
                cells = cell(1, nq);
                ib = RELb.out.draw_index{1}; bb = struct('stratum', 1); bb.order_source = RELb.out.b{1};
                ir = RELr.out.draw_index{1}; br = struct('stratum', 1); br.order_source = RELr.out.b{1};
                nb = numel(RELb.out.sampler_diag{1}.lp); nr = numel(RELr.out.sampler_diag{1}.lp);
                Wb = nan(nb, 1); Vb = nan(nb, nq); Vr = nan(nr, nq);
                haveCells = ~isempty(rowB.cells) && ~isempty(rowR.cells);
                for c = 1:nq
                    cellRec = struct('name', Tb.quantities(c).name, 'class', classOf(Tb.quantities(c).name), ...
                        'available', false, 'reason', 'row unavailable', 'printed_mean', [], 'printed_lower', [], ...
                        'printed_upper', [], 'product_influence_khat', []);
                    if haveCells
                        cb = rowB.cells(c); cr = rowR.cells(c);
                        ok = logical(cb.available) && numel(cb.draws) == nb && numel(cr.draws) == nr;
                        cellRec.available = ok;
                        cellRec.reason = strjoin(reshape(cb.reasons, 1, []), ';');
                        if ok
                            cellRec.reason = '';
                            cellRec.printed_mean = cb.estimate(1);
                            cellRec.printed_lower = cb.estimate(2);
                            cellRec.printed_upper = cb.estimate(3);
                            cellRec.product_influence_khat = localFiniteOrNull(cb.khat_influence);
                            Vb(:, c) = cb.draws(:);
                            Vr(:, c) = cr.draws(:);
                            Wb = cb.weights(:);
                        elseif isempty(cellRec.reason)
                            cellRec.reason = 'cell without per-draw values on one side';
                        end
                    end
                    cells{c} = cellRec;
                end
                meta.cells = cells;
                meta.compared = true;
                meta.not_compared_reason = [];
                if rowB.available && haveCells
                    % Stored order to chain order, each side through its own index.
                    % VALUE WITNESS. The stored draws of b[1] of each fit travel
                    % through the SAME chain-order call as the weights and
                    % the cell values, as one more column. In chain order
                    % they must be the column varcomp.alpha_1(0) of that
                    % fit's fit file, which shows that the weights and the
                    % values beside them are in that order too.
                    wb = cell2mat(RELb.out.b{1}); wr = cell2mat(RELr.out.b{1});
                    [XB, okb, whyb] = psyrat_gamma_difftrt_chainorder([Wb, Vb, wb(:, 1)], ib, bb);
                    [XR, okr, whyr] = psyrat_gamma_difftrt_chainorder([Vr, wr(:, 1)], ir, br);
                    if ~okb || ~okr
                        error('PsyRATGamma1516Driver:p5', 'chain order unavailable (%s %s)', whyb, whyr);
                    end
                    witB = XB(:, :, end); witR = XR(:, :, end);
                    XB = XB(:, :, 1:end-1); XR = XR(:, :, 1:end-1);
                    witName = [stemName '.p5.witness.bin'];
                    witFile = fullfile(ctx.outDir, witName);
                    fid = fopen([witFile '.tmp'], 'w', 'ieee-le');
                    closer = onCleanup(@() fclose(fid));
                    fwrite(fid, double(witB), 'float64', 0, 'ieee-le');     % base: iterations x chains
                    fwrite(fid, double(witR), 'float64', 0, 'ieee-le');     % refit: iterations x chains
                    clear closer
                    localRename([witFile '.tmp'], witFile);
                    meta.witness = struct('file', witName, 'sha256', PsyRATGamma1516Driver.sha256File(witFile), ...
                        'quantity', PsyRATGamma1516Driver.P5WitnessQuantity, 'stored_field', 'b', 'column', 1, ...
                        'layout', {{'base', 'refit'}}, 'dtype', 'float64-le', ...
                        'note', ['each array is iterations x chains, column major; it passed through the same ' ...
                        'chain-order call as the weights and values of its side']);
                    extra.files{end+1} = witName;
                    lpb = RELb.out.sampler_diag{1}.lp; lpr = RELr.out.sampler_diag{1}.lp;
                    binName = [stemName '.p5.bin'];
                    binFile = fullfile(ctx.outDir, binName);
                    fid = fopen([binFile '.tmp'], 'w', 'ieee-le');
                    closer = onCleanup(@() fclose(fid));
                    fwrite(fid, double(lpb), 'float64', 0, 'ieee-le');      % base_lp
                    fwrite(fid, double(XB), 'float64', 0, 'ieee-le');       % weights, then 15 base arrays
                    fwrite(fid, double(lpr), 'float64', 0, 'ieee-le');      % refit_lp
                    fwrite(fid, double(XR), 'float64', 0, 'ieee-le');       % 15 refit arrays
                    clear closer
                    localRename([binFile '.tmp'], binFile);
                    meta.bin = struct('file', binName, 'sha256', PsyRATGamma1516Driver.sha256File(binFile));
                    meta.base = struct('iterations', size(lpb, 1), 'chains', size(lpb, 2));
                    meta.refit = struct('iterations', size(lpr, 1), 'chains', size(lpr, 2));
                    extra.files{end+1} = binName;
                end
            end
        end
    catch err
        meta.compared = false;
        meta.not_compared_reason = ['the entry could not be formed: ' localErrorText(err)];
        meta.bin = [];
    end
    name = [stemName '.p5.json'];
    localAtomicText(fullfile(ctx.outDir, name), PsyRATGamma1516Driver.toJson(meta));
    extra.files{end+1} = name;
    extra.records.(sprintf('p5_analysis%d', analysis)) = struct('compared', meta.compared, ...
        'not_compared_reason', {meta.not_compared_reason}, 'prior_check', {meta.prior_check}, ...
        'base_fit_id', {meta.base_fit_id}, 'refit_fit_id', {meta.refit_fit_id});
end
end

function c = localP5Class(name)
if strncmp(name, 'G.', 2) || strncmp(name, 'D.', 2)
    c = 'coefficient';
elseif strncmp(name, 'occasion.', 9)
    c = 'occasion_component';
else
    c = 'sem';
end
end

function j = localP5Row(T, op)
% The row of the product's table whose alternative prior is the one refitted.
j = [];
fam = 'half_t';
if strcmp(op.family, 'halfnormal'), fam = 'half_normal'; end
for r = 2:numel(T.rows)
    p = T.rows(r).prior;
    if isstruct(p) && isfield(p, 'family') && isfield(p, 'scale') && ...
            strcmp(regexprep(char(string(p.family)), '[^a-z]', ''), regexprep(fam, '[^a-z]', '')) && ...
            abs(double(p.scale) - op.scale) <= 1e-12
        j = r;
        return
    end
end
end

function [REL, fitId, why] = localP5Base(ctx, analysis)
% The base fit of the source dataset for one analysis (Spec 6, "Refits":
% "the fit of that dataset used for that analysis in section 5").
REL = []; fitId = ''; why = '';
V = ctx.S.variant;
folder = ctx.spec.source_run_folder;
k = [];
key = sprintf('a%d', analysis);
if isfield(V, 'base_fits') && isstruct(V.base_fits) && isfield(V.base_fits, key)
    folder = V.base_fits.(key).run_folder;
    k = V.base_fits.(key).fit_index;
end
if isempty(folder) || ~isfolder(folder)
    why = 'the folder of the base run does not exist';
    return
end
rr = fullfile(folder, 'run_result.json');
if ~isfile(rr)
    why = 'the base run has no run_result.json';
    return
end
Rb = jsondecode(fileread(rr));
fitsb = {};
if isfield(Rb, 'fits')
    fitsb = Rb.fits;
    if ~iscell(fitsb), fitsb = num2cell(fitsb); end
end
gateKey = sprintf('x%d', analysis);
if isempty(k)
    for j = 1:numel(fitsb)
        if ~(isstruct(fitsb{j}) && isfield(fitsb{j}, 'gate') && isstruct(fitsb{j}.gate) && ...
                isfield(fitsb{j}.gate, gateKey))
            continue                       % a fit without a gate record cannot be a base fit
        end
        g = fitsb{j}.gate.(gateKey);
        if isstruct(g) && isfield(g, 'passed') && isequal(g.passed, true) && ~isempty(fitsb{j}.fit_json)
            k = fitsb{j}.fit_index;
            break
        end
    end
end
if isempty(k)
    why = sprintf('the base run has no fit that passed the gate of analysis %d', analysis);
    return
end
% ---- the base fit must be a fit of the PLANNED SOURCE dataset -------------------
% (review 20261126-144350-370318522, finding 5). Checked from the base run's
% own record before anything is loaded or compared, for a fit chosen above
% and for one named in variant.base_fits alike: the base run's dataset ID
% is the specification's source_dataset_id; its data hash, and the data hash
% of the fit itself, are the hash of the dataset this run regenerated (a P5
% run is fitted on the score table of its source, so the two carry the same
% hash; class header, "position"); the fit is bound to those bytes
% (data_binding.bound); and its gate passed for THIS analysis. Anything
% missing is a failure: the entry is then not compared, with the reason.
want = ctx.D.hash;
if ~(isfield(Rb, 'dataset_id') && ischar(Rb.dataset_id) && strcmp(Rb.dataset_id, ctx.spec.source_dataset_id))
    got = '(none)';
    if isfield(Rb, 'dataset_id') && ischar(Rb.dataset_id), got = Rb.dataset_id; end
    why = sprintf('the base run is of the dataset %s, not of the source dataset %s', got, ctx.spec.source_dataset_id);
    return
end
if ~(isfield(Rb, 'data_sha256') && ischar(Rb.data_sha256) && strcmp(Rb.data_sha256, want))
    why = sprintf('the base run''s data_sha256 is not %s, the hash of the source dataset this run regenerated', want);
    return
end
entry = [];
for j = 1:numel(fitsb)
    if isstruct(fitsb{j}) && isfield(fitsb{j}, 'fit_index') && isequal(double(fitsb{j}.fit_index), double(k))
        entry = fitsb{j};
        break
    end
end
if isempty(entry)
    why = sprintf('the base run has no entry for fit %d', k);
    return
end
if ~(isfield(entry, 'gate') && isstruct(entry.gate) && isfield(entry.gate, gateKey) && ...
        isstruct(entry.gate.(gateKey)) && isfield(entry.gate.(gateKey), 'passed') && isequal(entry.gate.(gateKey).passed, true))
    why = sprintf('fit %d of the base run did not pass the gate of analysis %d', k, analysis);
    return
end
if ~(isfield(entry, 'data_sha256') && ischar(entry.data_sha256) && strcmp(entry.data_sha256, want))
    why = sprintf('fit %d of the base run was not fitted to the source dataset (its data_sha256 is not %s)', k, want);
    return
end
if ~(isfield(entry, 'data_binding') && isstruct(entry.data_binding) && isfield(entry.data_binding, 'bound') && ...
        isequal(entry.data_binding.bound, true))
    why = sprintf('fit %d of the base run is not bound to the bytes its sampler read (data_binding)', k);
    return
end
% Nor a base fit whose seed evidence failed, or whose run failed check 3
% (review 20261126-204417-8432331169, finding 4): the base run's
% check3.passed, and the fit's own record of it, must both say passed.
if ~(isfield(entry, 'seed_check') && isstruct(entry.seed_check) && isfield(entry.seed_check, 'agrees') && ...
        isequal(entry.seed_check.agrees, true))
    why = sprintf('fit %d of the base run did not pass the seed check (seed_check)', k);
    return
end
if ~(isfield(Rb, 'check3') && isstruct(Rb.check3) && isfield(Rb.check3, 'passed') && isequal(Rb.check3.passed, true) && ...
        isfield(entry, 'check3_run_passed') && isequal(entry.check3_run_passed, true))
    why = sprintf('the base run''s check 3 did not pass (check3.passed of the run, check3_run_passed of fit %d)', k);
    return
end
F = localLoadRecordedFit(fullfile(folder, 'record'), fullfile(folder, 'result', 'g1516_result.psyrat'), k);
if ~F.found
    why = sprintf('fit %d of the base run is not stored', k);
    return
end
REL = F.REL;
fitId = sprintf('%s.fit%d', Rb.run_id, k);
end

function extra = localP6(ctx, kept, fits, extra) %#ok<INUSL>
% <dataset_id>.p6.json (score_pd.score_p6): observed and replicated variance
% and skewness of every participant's scores, 500 replicated datasets.
% THE REPLICATE, A READING (Spec 6 names the checks and does not define the
% replicate). Replicate r uses one posterior draw of the first fit that
% passed the gate of analysis 16 (500 draws equally spaced in the stored
% order, the midpoint rule of the rank thinning): the coefficients, SDs and
% correlations of that draw, each participant's own four person effects of
% that draw (out.r_id), the two occasions' effects of that draw (out.r_occ),
% and trial, person-by-trial, person-by-occasion and trial-by-occasion
% effects drawn anew from their distribution given that draw, because the
% result does not store them. Scores are Gamma with the row's mean and SD.
% Variance has divisor n - 1; skewness is m3 / m2^1.5 with central moments of
% divisor n. Both are computed per participant over all of that
% participant's scores, the two events pooled.
spec = ctx.spec; D = ctx.D;
% The fit: the first that passed the gate of analysis 16, else the last fit
% whose draws exist. The file is written whatever the gate said, and says
% which it was; score_pd.score_p6 uses it only for a dataset that contributes.
pick = [];
for j = 1:numel(kept)
    if kept(j).gate16 && kept(j).available
        pick = j;
        break
    end
end
if isempty(pick) && ~isempty(kept)
    pick = numel(kept);
end
if isempty(pick)
    extra.notes{end+1} = 'P6: no fit of this run has usable draws; no predictive file is written';
    return
end
REL = kept(pick).REL;
design = D.truth.design;
nrep = PsyRATGamma1516Driver.P6Replicates;
seed = spec.seeds.sampler;
V = ctx.S.variant;
if isfield(V, 'replicator_seed') && ~isempty(V.replicator_seed)
    seed = V.replicator_seed;
end
% The replicator's own two streams; the global stream is not used.
effectStream = RandStream.create('mrg32k3a', 'NumStreams', 2, 'StreamIndices', 1, 'Seed', seed);
dataStream = RandStream.create('mrg32k3a', 'NumStreams', 2, 'StreamIndices', 2, 'Seed', seed);
fetch = @(f) cell2mat(REL.out.(f){1});
b = fetch('b'); bs = fetch('b_sigma'); bd = fetch('b_dim'); bsd = fetch('b_sigma_dim');
sdid = fetch('sd_id'); corid = fetch('cor_id'); sdtrl = fetch('sd_trl'); sdocc = fetch('sd_occ');
sdtid = fetch('sd_tid'); sdoid = fetch('sd_oid'); sdto = fetch('sd_to');
cort = fetch('cor_t'); coro = fetch('cor_o'); corpt = fetch('cor_pt'); corpo = fetch('cor_po'); corot = fetch('cor_ot');
rid = fetch('r_id');
rocc = REL.out.r_occ{1};
n = size(b, 1);
k = 1:nrep;
draws = floor((2 * k - 1) * n / (2 * nrep)) + 1;
idx = D.index;
obs = localParticipantMoments(D.meas, idx.p, design.nsub);
repVar = zeros(nrep, design.nsub);
repSkew = zeros(nrep, design.nsub);
two = @(r) [1 r; r 1];
for r = 1:nrep
    d = draws(r);
    hyper = struct('b', b(d, :), 'b_sigma', bs(d, :), 'b_dim', bd(d, :), 'b_sigma_dim', bsd(d, :), ...
        'sd_id', sdid(d, :), 'cor_id', reshape(corid(d, :, :), 4, 4), 'sd_trl', sdtrl(d, :), ...
        'cor_trl', two(cort(d)), 'sd_occ', sdocc(d, :), 'cor_occ', two(coro(d)), 'sd_tid', sdtid(d, :), ...
        'cor_tid', two(corpt(d)), 'sd_oid', sdoid(d, :), 'cor_oid', two(corpo(d)), 'sd_to', sdto(d, :), ...
        'cor_to', two(corot(d)));
    effects = PsyRATGamma1516Generator.drawEffects(design, hyper, effectStream);
    effects.person = reshape(rid(d, :, :), design.nsub, 4);
    effects.occasion = reshape(rocc(d, :, :), design.nocc, 2);
    rows = PsyRATGamma1516Generator.rowQuantities(design, hyper, effects);
    y = PsyRATGamma1516Prior.gammaUnit(dataStream, rows.shape) ./ rows.rate;
    m = localParticipantMoments(y, idx.p, design.nsub);
    repVar(r, :) = m.variance;
    repSkew(r, :) = m.skewness;
end
labels = arrayfun(@(p) PsyRATGamma1516Driver.participantLabel(p), 1:design.nsub, 'UniformOutput', false);
P6 = struct('dataset_id', spec.dataset_id, 'n_replicates', nrep, 'participants', {labels}, ...
    'observed', struct('variance', obs.variance, 'skewness', obs.skewness), ...
    'replicated', struct('variance', repVar, 'skewness', repSkew), ...
    'fit_id', kept(pick).fit_id, 'fit_index', kept(pick).fit_index, 'gate16_passed', kept(pick).gate16, ...
    'gate15_passed', kept(pick).gate15, 'replicator_seed', seed, 'posterior_draws_used', draws, ...
    'open_for_the_maintainer', ['the specification does not define a replicate. This file redraws the person-by-occasion ' ...
    'effects, although they belong to each participant and are identified with two occasions (reviewer''s objection): ' ...
    'the result stores person and occasion effects only, so conditioning on person-by-occasion effects needs the ' ...
    'chain files'], ...
    'definition', ['variance with divisor n - 1 and skewness m3 / m2^1.5 of each participant''s scores, events pooled; ' ...
    'replicates condition on the draw''s hyperparameters, person effects and occasion effects and redraw the other effects']);
name = [spec.dataset_id '.p6.json'];
localAtomicText(fullfile(ctx.outDir, name), PsyRATGamma1516Driver.toJson(P6));
extra.files{end+1} = name;
extra.records = struct('p6_fit_id', kept(pick).fit_id, 'p6_gate16_passed', kept(pick).gate16);
end

function m = localParticipantMoments(y, p, nsub)
m = struct('variance', zeros(1, nsub), 'skewness', zeros(1, nsub));
for q = 1:nsub
    v = y(p == q);
    c = v - mean(v);
    m2 = mean(c .^ 2);
    m.variance(q) = var(v);
    m.skewness(q) = mean(c .^ 3) / m2 ^ 1.5;
end
end

% ==========================================================================
% Small helpers
% ==========================================================================
function R = localEmptyResult(started, seams)
% run_result.json with every field present; filled as the run proceeds.
R = struct();
R.schema = PsyRATGamma1516Driver.ResultSchema;
R.run_id = [];
R.dataset_id = [];
R.role = [];
R.analysis = [];
R.run_index = [];
R.seed = [];
R.status = 'driver_error';
R.message = 'the run did not reach a status';
R.started_utc = localUtcText(started);
R.ended_utc = [];
R.cap_minutes = [];
R.wall_cap_seconds_set = [];
R.timing_seconds = struct('dataset', [], 'data_write', [], 'toolbox_call', [], 'driver_extraction', [], ...
    'check3', [], 'role_files', [], 'total', [], ...
    'note', ['compile, data-file writing, chain reading and extraction inside psyrat_run are not separable from ' ...
    'outside; each fit entry gives the sampler''s own warmup and sampling seconds per chain, the gate seconds, the ' ...
    'recording''s save seconds, and the remainder as unattributed_seconds']);
R.n_fits = 0;
R.fits = {};
R.data_sha256 = [];
R.refusal = [];
R.prior_identity = [];
R.saved_result = [];
R.check3 = [];
R.role_files = {};
R.role_records = [];
R.check3_failed = false;
R.missing_occasions = [];
R.missing_occasions_configured = [];
R.loadability = [];
R.toolchain = localToolchain([], {});
R.toolchain_evidence = struct('source', 'no_fit', 'missing', {{}}, 'why', [], 'matlabstan_location', [], ...
    'model_binary_sha256', {{}});
R.cmdstan_folder = [];
R.remainder_reading = [];
R.worktree = [];
R.toolbox_head = [];
R.matlab_version = version;
R.cmdstan_version = [];
R.peak_memory_bytes = [];
R.peak_memory_note = ['not obtainable from inside MATLAB on macOS; rss_bytes_after_fit and rss_bytes_at_end are the ' ...
    'resident set size at two moments. For the peak, start MATLAB under /usr/bin/time -l'];
R.rss_bytes_after_fit = [];
R.rss_bytes_at_end = [];
R.disk_bytes = [];
R.warnings = {};
R.test_seams = localSeamNames(seams);
end

function names = localSeamNames(seams)
names = {};
if isstruct(seams)
    f = fieldnames(seams);
    for k = 1:numel(f)
        if ~isempty(seams.(f{k}))
            names{end+1} = f{k}; %#ok<AGROW>
        end
    end
end
end

function [v, why] = localToolValue(sdiag, group, field, unavailable)
% One value of out.sampler_diag{s}.<group>.<field> across strata and, for a
% per-chain cell, across chains; [] with the reason when a stratum or chain
% lacks it, holds one of the marks in UNAVAILABLE, or the values differ.
v = [];
why = '';
values = {};
if isempty(sdiag)
    why = 'the result holds no sampler record (out.sampler_diag)';
    return
end
for s = 1:numel(sdiag)
    x = [];
    present = false;
    try
        x = sdiag{s}.(group).(field);
        present = true;
    catch
    end
    if ~present
        why = sprintf('stratum %d: the result has no %s.%s', s, group, field);
        return
    end
    if ischar(x)
        x = {x};
    end
    if ~iscellstr(x) || isempty(x) %#ok<ISCLSTR>
        why = sprintf('stratum %d: %s.%s holds no text', s, group, field);
        return
    end
    bad = find(ismember(x, unavailable), 1);
    if ~isempty(bad)
        why = sprintf('stratum %d, entry %d: %s.%s is recorded as not available (''%s'')', s, bad, group, field, x{bad});
        return
    end
    values = [values, reshape(x, 1, [])]; %#ok<AGROW>
end
distinct = unique(values);
if numel(distinct) ~= 1
    why = sprintf('%s.%s differs across chains or strata (%s)', group, field, strjoin(distinct, ' | '));
    return
end
v = distinct{1};
end

function [T, E, notes] = localToolchain(saved, fits)
% The "toolchain" object of run_result.json, what it rests on, and one
% warning per key that is null in a run with a fit.
%   saved   the evidence of the saved result (localCountRecordedFits), or []
%   fits    the fit entries (each with toolchain, from its own result)
% Source: the saved result when the run saved one; otherwise the results
% recorded for the fits, which must agree with one another, and which never
% hold the MatlabStan hash. A run without a fit has every key null and no
% warning. No value is ever taken from the installed tree.
keys = PsyRATGamma1516Driver.ToolchainKeys;
T = struct();
why = struct();
for k = 1:numel(keys)
    T.(keys{k}) = [];
    why.(keys{k}) = '';
end
E = struct('source', 'no_fit', 'missing', {{}}, 'why', why, 'matlabstan_location', [], 'model_binary_sha256', {{}});
notes = {};
if isstruct(saved) && saved.available
    T = saved.toolchain;
    E.source = 'saved_result';
    E.why = saved.info.why;
    E.matlabstan_location = saved.info.matlabstan_location;
    E.model_binary_sha256 = saved.info.model_binary_sha256;    % per stratum; never compared
else
    have = {};
    for k = 1:numel(fits)
        if isstruct(fits{k}) && isfield(fits{k}, 'toolchain') && isstruct(fits{k}.toolchain)
            have{end+1} = fits{k}.toolchain; %#ok<AGROW>
        end
    end
    if isempty(have)
        if isempty(fits)
            return                           % no fit: nothing to show
        end
        E.source = 'none';
        for k = 1:numel(keys)
            E.why.(keys{k}) = 'no result of this run could be read';
        end
    else
        E.source = 'fit_recordings';
        for k = 1:numel(keys)
            vals = cellfun(@(t) t.(keys{k}), have, 'UniformOutput', false);
            if strcmp(keys{k}, 'matlabstan_sha256')
                E.why.(keys{k}) = 'the run saved no result, and only a saved result holds the fit certificate';
            elseif any(cellfun(@isempty, vals))
                E.why.(keys{k}) = 'absent in the recorded result of at least one fit';
            elseif numel(unique(vals)) ~= 1
                E.why.(keys{k}) = ['differs between the fits of the run (' strjoin(unique(vals), ' | ') ')'];
            else
                T.(keys{k}) = vals{1};
            end
        end
    end
end
for k = 1:numel(keys)
    if isempty(T.(keys{k}))
        E.missing{end+1} = keys{k};
        notes{end+1} = sprintf('TOOLCHAIN INCOMPLETE: %s is null (%s; source: %s)', keys{k}, E.why.(keys{k}), E.source); %#ok<AGROW>
    end
end
end

function names = localNameList(v)
% A list of names as a 1-by-n cell of text, so that the JSON writer makes a
% list of it whatever n is: a cell is reshaped, one name given as text
% becomes a cell with that one name, anything empty becomes an empty cell.
if ischar(v) && ~isempty(v)
    names = {v};
elseif isstring(v)
    names = reshape(cellstr(v), 1, []);
elseif iscell(v)
    names = reshape(v, 1, []);
else
    names = cell(1, 0);
end
end

function R = localCompactPending(R)
% Mark, in the result that is about to be written, every original that will
% get a compact copy: the saved result and each recording of a whole result
% that the run folder still holds. The mark says that the copy was not yet
% made when run_result.json was written, and where its outcome will be.
pending = struct('status', 'pending', 'verified', false, 'see', 'compact_result.json');
if isstruct(R.saved_result) && isfield(R.saved_result, 'file') && ischar(R.saved_result.file) && ~isempty(R.saved_result.file)
    R.saved_result.compact = pending;
end
for k = 1:numel(R.fits)
    f = R.fits{k};
    if isstruct(f) && isfield(f, 'recording_file') && ischar(f.recording_file) && ~isempty(f.recording_file)
        R.fits{k}.compact = pending;
    end
end
end

function CR = localCompactCopies(R, outDir)
% The compact copies of a run (class header, COMPACT COPIES), made AFTER
% run_result.json was written, and compact_result.json, written atomically
% when all of them are done. Never throws. Returns what the file says, with
% entries as a struct array, and written (whether the file is in place).
% NOTHING IS DELETED HERE except a copy that could not be verified.
CR = struct('file', 'compact_result.json', 'written', false, 'n_originals', 0, 'n_verified', 0, ...
    'seconds', NaN, 'entries', [], 'error', '');
try
    t0 = localNow();
    originals = cell(0, 3);                    % relative path, kind, fit index
    if isstruct(R.saved_result) && isfield(R.saved_result, 'file') && ischar(R.saved_result.file) && ~isempty(R.saved_result.file)
        originals(end+1, :) = {R.saved_result.file, 'saved_result', []};
    end
    for k = 1:numel(R.fits)
        f = R.fits{k};
        if isstruct(f) && isfield(f, 'recording_file') && ischar(f.recording_file) && ~isempty(f.recording_file)
            originals(end+1, :) = {f.recording_file, 'recording', k}; %#ok<AGROW>
        end
    end
    if isempty(originals)
        return                                 % nothing to copy: no file
    end
    entries = cell(1, size(originals, 1));
    for i = 1:size(originals, 1)
        entries{i} = localOneCompactCopy(outDir, originals{i, 1}, originals{i, 2}, originals{i, 3});
    end
    CR.entries = [entries{:}];
    CR.n_originals = numel(entries);
    CR.n_verified = nnz([CR.entries.verified]);
    CR.seconds = localNow() - t0;
    J = struct('schema', 'psyrat-g1516-compact/1', 'run_id', R.run_id, ...
        'run_result_sha256', PsyRATGamma1516Driver.sha256File(fullfile(outDir, 'run_result.json')), ...
        'n_originals', CR.n_originals, 'n_verified', CR.n_verified, 'seconds', CR.seconds, 'entries', {entries});
    localAtomicText(fullfile(outDir, 'compact_result.json'), PsyRATGamma1516Driver.toJson(J));
    CR.written = true;
catch err
    CR.error = localErrorText(err);
end
end

function entry = localOneCompactCopy(outDir, relOriginal, kind, fitIndex)
% One compact copy; never throws. The entry says verified false, with the
% reason, when the copy could not be made or does not rebuild the original.
[~, stem] = fileparts(relOriginal);
relCompact = ['compact/' stem '.compact.mat'];
entry = struct('original', relOriginal, 'kind', kind, 'fit_index', fitIndex, 'file', relCompact, 'sha256', [], ...
    'verified', false, 'original_sha256', [], 'original_bytes', [], 'bytes', [], 'warning', '', 'reason', '', ...
    'n_converted', [], 'n_values', [], 'seconds', []);
try
    info = PsyRATCompactResult.copyFile(fullfile(outDir, relOriginal), fullfile(outDir, 'compact', [stem '.compact.mat']));
    entry.sha256 = info.sha256;
    entry.verified = isequal(info.verified, true);
    entry.original_sha256 = info.original_sha256;
    entry.original_bytes = info.original_bytes;
    entry.bytes = info.bytes;
    entry.warning = info.warning;
    entry.reason = info.reason;
    entry.n_converted = info.n_converted;
    entry.n_values = info.n_values;
    entry.seconds = info.seconds;
catch err
    entry.verified = false;
    entry.reason = ['the compact copy could not be made: ' localErrorText(err)];
end
end

function V = localCmdstanFolderCheck(outDir, seams)
% Where the engine will write the chain files and the data file of this
% run's fits, and whether that folder and the run folder are on one volume.
% psyrat_run gives each run a folder inside the one found here, so the volume
% is the same. This one is resolved as psyrat_computevarcomp resolves it when
% no folder is passed (psyrat_default_cmdstan_
% output_dir and psyrat_resolve_cmdstan_output_dir): HOME (USERPROFILE on
% Windows; the Java user.home when the variable is empty), then
% HOME/Desktop/PsyRAT_CmdStan; PsyRAT_CmdStan in the current folder when
% HOME has no Desktop; a temporary folder when the path holds white space.
%   V.folder, V.resolution ('home_desktop', 'current_folder_fallback',
%   'temporary_folder_fallback', or 'not_applicable:fit_fcn_seam')
%   V.volume_cmdstan, V.volume_run   the file stores, as the Java runtime
%                                    names them, of the folders with their
%                                    symbolic links resolved (localVolumeOf);
%                                    [] when not determined
%   V.same_volume   true, false, or [] when it could not be determined
%   V.note          text for the run's warnings, or ''
% With the test seam fit_fcn the real engine is not run and its folder is
% not used; the check is then made only when the seam volume_fcn is given.
V = struct('folder', '', 'resolution', '', 'volume_cmdstan', [], 'volume_run', [], 'same_volume', [], 'note', '');
hasFit = isfield(seams, 'fit_fcn') && ~isempty(seams.fit_fcn);
hasVolume = isfield(seams, 'volume_fcn') && ~isempty(seams.volume_fcn);
if hasFit && ~hasVolume
    V.resolution = 'not_applicable:fit_fcn_seam';
    return
end
if ispc
    home = getenv('USERPROFILE');
else
    home = getenv('HOME');
end
if isempty(home) && usejava('jvm')
    home = char(java.lang.System.getProperty('user.home'));
end
desktop = fullfile(home, 'Desktop');
if ~isfolder(desktop)
    % The engine then uses PsyRAT_CmdStan in ITS current folder, which is
    % the wrapper's scratch folder inside the run folder: one volume, but
    % the wrapper removes that folder, and the data file with it.
    V.resolution = 'current_folder_fallback';
    V.folder = fullfile(outDir, 'result', 'psyrat_stan_<name>', 'PsyRAT_CmdStan');
    V.same_volume = true;
    V.note = ['HOME has no Desktop folder: the engine writes its CmdStan files into the wrapper''s scratch folder ' ...
        'inside the run folder, which the wrapper removes when the run ends. The chain files are moved before that; ' ...
        'the data file of the last fit will not exist any more when check 3 looks for it'];
    return
end
V.folder = fullfile(desktop, 'PsyRAT_CmdStan');
V.resolution = 'home_desktop';
probe = V.folder;
if any(isspace(V.folder))
    % The engine falls back to a new folder under the temporary directory.
    V.resolution = 'temporary_folder_fallback';
    V.folder = tempdir;
    probe = tempdir;
    V.note = ['the path of HOME/Desktop/PsyRAT_CmdStan holds white space: the engine uses a new folder under the ' ...
        'temporary directory for its CmdStan files, and the volume check was made for that directory'];
end
if hasVolume
    a = seams.volume_fcn(probe);
    b = seams.volume_fcn(outDir);
else
    a = localVolumeOf(probe);
    b = localVolumeOf(outDir);
end
if ischar(a) && ischar(b) && ~isempty(a) && ~isempty(b)
    V.volume_cmdstan = a;
    V.volume_run = b;
    V.same_volume = strcmp(a, b);
else
    V.note = strtrim([V.note ' the volumes of the CmdStan folder and of the run folder could not be determined ' ...
        '(no Java runtime, or a path that cannot be resolved): whether the chain files can be moved is not known ' ...
        'before the fit; each fit entry says whether they were (chain_files, chain_files_reason)']);
end
end

function v = localVolumeOf(folder)
% The file store (volume) of a folder, as the Java runtime names it, taken
% from the nearest existing folder at or above it; '' when it cannot be
% determined. Two folders are on one volume exactly when the names agree.
% SYMBOLIC LINKS. A scratch HOME can hold Desktop/PsyRAT_CmdStan as a link to
% a folder elsewhere, and the chain files then lie on the volume of the
% link's target. The folder is therefore first resolved to its canonical
% path with java.io.File.getCanonicalPath, whose documentation states that
% it resolves symbolic links on UNIX platforms; the file store is asked for
% that resolved path, so the answer does not depend on whether
% Files.getFileStore itself follows a link (its documentation does not say).
% NOT VERIFIED: a link whose target does not exist (the walk upward then
% answers for the folder that holds the link), and Windows junctions and
% links (the documentation of getCanonicalPath speaks of UNIX only).
v = '';
try
    if ~usejava('jvm'), return, end
    p = folder;
    while ~isfolder(p)
        parent = fileparts(p);
        if isempty(parent) || strcmp(parent, p), return, end
        p = parent;
    end
    resolved = char(java.io.File(p).getCanonicalPath());
    store = java.nio.file.Files.getFileStore(java.io.File(resolved).toPath());
    v = char(store.toString());
catch
    v = '';
end
end

function v = localCmdstanVersion(seams)
v = [];
if isfield(seams, 'cmdstan_version') && ~isempty(seams.cmdstan_version)
    v = char(seams.cmdstan_version);
    return
end
try
    v = char(psyrat_detect_cmdstan_version());
catch
    v = [];
end
end

function t = localNow()
% Seconds since 1970 UTC, from the system clock (no tic or toc, so that no
% timer of the caller or of the toolbox is disturbed).
t = posixtime(datetime('now', 'TimeZone', 'UTC'));
end

function s = localUtcText(t)
s = char(datetime(t, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC', 'Format', 'yyyy-MM-dd''T''HH:mm:ss.SSS''Z'''));
end

function s = localSaveRng()
s = [];
try
    s = rng;
catch
end
end

function localRestoreRng(s)
if ~isempty(s)
    try
        rng(s);
    catch
    end
end
end

function localRestoreEnv(pairs)
for k = 1:size(pairs, 1)
    setenv(pairs{k, 1}, pairs{k, 2});
end
end

function txt = localErrorText(err)
id = err.identifier;
if isempty(id), id = 'no identifier'; end
txt = sprintf('%s [%s]', err.message, id);
if ~isempty(err.stack)
    txt = sprintf('%s at %s:%d', txt, err.stack(1).name, err.stack(1).line);
end
end

function folder = localFolderOf(file)
folder = '';
try
    folder = fileparts(char(file));
catch
end
end

function b = localBytes(file)
d = dir(file);
b = d(1).bytes;
end

function total = localFolderBytes(folder)
total = 0;
d = dir(fullfile(folder, '**', '*'));
for k = 1:numel(d)
    if ~d(k).isdir
        total = total + d(k).bytes;
    end
end
end

function b = localRss()
% Resident set size of this MATLAB process in bytes, or [] when it cannot be
% read. A sample, not a peak.
b = [];
try
    if isunix
        [st, out] = system(sprintf('ps -o rss= -p %d', feature('getpid')));
        if st == 0
            kb = sscanf(out, '%f');
            if isscalar(kb), b = 1024 * kb; end
        end
    end
catch
    b = [];
end
end

function v = localFiniteOrNull(x)
% A finite scalar, or [] (written as null): nothing unavailable is a number.
v = [];
if isnumeric(x) && isscalar(x) && isfinite(x)
    v = double(x);
end
end

function localAtomicText(file, text)
% Write text to a temporary name in the same folder and rename it.
tmp = [file '.tmp'];
fid = fopen(tmp, 'w');
if fid < 0
    error('PsyRATGamma1516Driver:write', 'Cannot write %s.', file);
end
closer = onCleanup(@() fclose(fid));
fwrite(fid, text, 'char');
clear closer
localRename(tmp, file);
end

function localRename(from, to)
% rename(2) through Java: atomic within one folder, and it replaces an
% existing file. movefile is the fallback.
ok = false;
try
    ok = java.io.File(from).renameTo(java.io.File(to));
catch
end
if ~ok
    movefile(from, to, 'f');
end
end

function v = localScalarOrNaN(x)
% A numeric scalar as a double; NaN for anything else.
v = NaN;
if isnumeric(x) && isscalar(x)
    v = double(x);
end
end

function text = localEncodeJson(v)
% JSON text of one value (rules in PsyRATGamma1516Driver.toJson).
if isstruct(v) && isscalar(v) && isfield(v, 'JSONMAP__')
    kv = v.JSONMAP__;
    parts = cell(1, size(kv, 1));
    for i = 1:size(kv, 1)
        parts{i} = [localString(kv{i, 1}) ':' localEncodeJson(kv{i, 2})];
    end
    text = ['{' strjoin(parts, ',') '}'];
elseif isstruct(v) && isscalar(v)
    f = fieldnames(v);
    parts = cell(1, numel(f));
    for i = 1:numel(f)
        parts{i} = [localString(f{i}) ':' localEncodeJson(v.(f{i}))];
    end
    text = ['{' strjoin(parts, ',') '}'];
elseif isstruct(v)
    parts = cell(1, numel(v));
    for i = 1:numel(v)
        parts{i} = localEncodeJson(v(i));
    end
    text = ['[' strjoin(parts, ',') ']'];
elseif iscell(v)
    parts = cell(1, numel(v));
    for i = 1:numel(v)
        parts{i} = localEncodeJson(v{i});
    end
    text = ['[' strjoin(parts, ',') ']'];
elseif ischar(v)
    text = localString(v);
elseif isstring(v) && isscalar(v)
    text = localString(char(v));
elseif islogical(v) && isscalar(v)
    if v, text = 'true'; else, text = 'false'; end
elseif (isnumeric(v) || islogical(v)) && isequal(size(v), [0 0])
    text = 'null';
elseif isnumeric(v) && isscalar(v)
    text = localNumber(double(v));
elseif (isnumeric(v) || islogical(v)) && (isvector(v) || isempty(v))
    parts = cell(1, numel(v));
    for i = 1:numel(v)
        if islogical(v)
            parts{i} = localEncodeJson(v(i));
        else
            parts{i} = localNumber(double(v(i)));
        end
    end
    text = ['[' strjoin(parts, ',') ']'];
elseif (isnumeric(v) || islogical(v)) && ismatrix(v)
    parts = cell(1, size(v, 1));
    for i = 1:size(v, 1)
        row = v(i, :);
        cells = cell(1, numel(row));
        for j = 1:numel(row)
            if islogical(row)
                cells{j} = localEncodeJson(row(j));
            else
                cells{j} = localNumber(double(row(j)));
            end
        end
        parts{i} = ['[' strjoin(cells, ',') ']'];
    end
    text = ['[' strjoin(parts, ',') ']'];
else
    error('PsyRATGamma1516Driver:json', 'A value of class %s cannot be written as JSON.', class(v));
end
end

function s = localString(c)
% A JSON string.
c = char(c);
c = reshape(c, 1, []);
c = strrep(c, '\', '\\');
c = strrep(c, '"', '\"');
c = strrep(c, sprintf('\n'), '\n');
c = strrep(c, sprintf('\r'), '\r');
c = strrep(c, sprintf('\t'), '\t');
low = c < 32;
if any(low)
    out = '';
    for k = 1:numel(c)
        if c(k) < 32
            out = [out sprintf('\\u%04x', double(c(k)))]; %#ok<AGROW>
        else
            out = [out c(k)]; %#ok<AGROW>
        end
    end
    c = out;
end
s = ['"' c '"'];
end

function s = localNumber(x)
% A JSON number that reads back to the same double, or null.
if ~isfinite(x)
    s = 'null';
elseif x == round(x) && abs(x) < 2^53
    s = sprintf('%d', x);
else
    s = sprintf('%.17g', x);
end
end
