function [C,timing] = psyrat_gamma_difftrt_certificate(mode,varargin)
%PSYRAT_GAMMA_DIFFTRT_CERTIFICATE Fit and summary certificates of the Gamma analyses 15/16.
%   C = PSYRAT_GAMMA_DIFFTRT_CERTIFICATE('summary')          installed summary side
%   C = PSYRAT_GAMMA_DIFFTRT_CERTIFICATE('fit',REL)          fit side, for result REL
%   C = PSYRAT_GAMMA_DIFFTRT_CERTIFICATE('fit_files')        fit side, files only
%   C = PSYRAT_GAMMA_DIFFTRT_CERTIFICATE('record',REL)       what a fit stores
%   G = PSYRAT_GAMMA_DIFFTRT_CERTIFICATE('gate_inputs',REL)  digest of the gate's
%                                                            non-draw inputs
%   E = PSYRAT_GAMMA_DIFFTRT_CERTIFICATE('lists')            the closure, as data
%   [C,TIMING] = ...  also returns the seconds spent (kept out of C, so
%                     that two certificates of the same code are equal).
%   Every form takes an optional last argument OPTS (a scalar struct); see
%   TEST SEAM below. The function never throws: damage becomes a
%   certificate with status 'unavailable' and its reasons.
%
%   WHAT A CERTIFICATE IS FOR (release specification R4_SPEC_CONSOLIDATED.md,
%   revision of 2026-11-19, section 3.4, "Certificates and the label table";
%   owner Ruling 3 of 2026-11-19). The label table may give analysis 15 or 16
%   a validated label (Supported or Experimental). A RESULT may show that
%   label only if it was produced and is summarized by exactly the code that
%   was validated. Two certificates establish that, and they are kept
%   distinct because the code that made the draws and the code that turns
%   draws into numbers can change separately (adopted instruction of
%   2026-11-18, section 7: "Distinguish fit provenance from later summary
%   provenance"; "A builder-only hash cannot justify unchanged qualification
%   after a calculator or diagnostic change"):
%     FIT CERTIFICATE, computed and stored when a result is fitted: "what
%       determined the draws: the emitted program, the builder, the prior and
%       default policy, the input transformations, the shipped setting and the
%       refit policy as applied, any development-only input, the bundled
%       MatlabStan, and the CmdStan version" (Spec 3.4).
%     SUMMARY CERTIFICATE, computed from the INSTALLED code when a result is
%       viewed, summarized or exported: "the calculators, the per-draw seam,
%       the diagnostic kernels and the gate, and the sensitivity engine"
%       (Spec 3.4).
%   This function computes both. It does not decide a label: that is
%   psyrat_gamma_difftrt_qualification, which compares the digests below
%   with the validated digests of psyrat_gamma_difftrt_label_table.
%
%   WHAT IS HASHED (Ruling 3: "whole-file hashes of every file in the
%   closure, including the large shared files"). Every file of a side is
%   hashed whole with SHA-256, byte for byte, through psyrat_hash_file (the
%   toolbox's existing hashing function, java.security.MessageDigest). The
%   two large shared files are hashed whole as well: psyrat_computevarcomp.m
%   (about 25,600 lines, 1.2 MB) and psyrat_dynrel_summary.m (about 3,200
%   lines). Any edit to a closure file changes the digest, even if the edit
%   only concerns another design. A saved result keeps its historical
%   fit-time record. Reusing its verdict for a current selection requires
%   the exact certificate checks in psyrat_gamma_difftrt_qualification.
%   The renewal battery (tests/integration/TestGammaDifftrtRenewalBattery.m)
%   is the route to re-issue without refitting, for the files it covers.
%   A whole directory (the bundled MatlabStan and the bundled process
%   manager) is hashed as the sorted list of "relative path <TAB> file
%   SHA-256" lines of its regular files; the directory's hash is the SHA-256
%   of that list. Every file counts, documentation included, because the
%   specification hashes "the bundled MatlabStan" as a directory (Spec 3.5),
%   EXCEPT, by explicit rule: names that begin with a period (".gitignore",
%   ".DS_Store"), MATLAB editor backups (names ending in ".asv" or "~"), and
%   the one file the toolbox rewrites on the user's machine,
%   MatlabStan's +mstan/stan_home.m (local_generated says who rewrites it and
%   why its effect, the CmdStan home, is certified by the item cmdstan_build
%   instead). A working checkout with untracked files hashes differently
%   from the exported release, so VALIDATED DIGESTS MUST BE TAKEN FROM AN
%   EXPORTED TREE (git archive), never from a development checkout.
%
%   WHAT IS HASHED IS WHAT RUNS. A file is hashed only if it is the file
%   MATLAB would run: for each listed .m file, which(<name>) must be the
%   installed file (otherwise 'shadowed:<path>', or 'not_on_path:<path>'
%   when nothing of that name is found, and the certificate is
%   unavailable), so a same-named function, P-file or MEX file earlier on
%   the path or in the current folder cannot hide behind the hash of the
%   installed one. which() is read TWICE for every name (local_which_all):
%   from the current folder, which is what runs while the current folder
%   stays where it is, and by the PATH ALONE, with the current folder moved
%   for the duration of the call to the installed bundled_dependents folder,
%   which holds no MATLAB code (local_neutral_folder checks that). The
%   second reading does not depend on the current folder being the toolbox
%   root, and it is what runs once the folder changes (psyrat_run_stan
%   changes into the CmdStan output folder while CmdStan runs). Both
%   readings must be the installed file; a name found from the current
%   folder only (the toolbox root as the current folder without being on
%   the path) is accepted, because a change of folder then makes MATLAB stop
%   with an error, not run other code. Paths are compared as FILES, not as
%   text (local_same_path): equal text is the same file; otherwise
%   java.nio.file.Files.isSameFile, from the Java runtime MATLAB ships,
%   follows symbolic links and compares the file system's identity of the
%   two files (device and inode on macOS and Linux; volume serial number
%   and file index on Windows), so a toolbox root reached through a link,
%   another letter case on a case-insensitive volume, a mapped drive against
%   its UNC path and a Windows 8.3 short name all compare equal. A failed
%   comparison counts as different (fails closed).
%   For each bundled directory, the anchors (StanModel, StanFit, mcmc, stan;
%   processManager, processState) must resolve into one folder, by both
%   readings, and THAT folder is hashed: the bundled folder in a normal
%   installation (psyrat_start puts bundled_dependents on the path,
%   psyrat_start.m:174-176), or a copy in the user's dependents folder when
%   psyrat_installdependents put one first on the path
%   (psyrat_installdependents.m:1749-1770, 808). THE WHOLE RUN-TIME TREE OF
%   THAT COPY MUST BE ONE TREE: every .m file of its run-time folders (the
%   root and +mstan of MatlabStan, the root of the process manager;
%   local_dependency) must resolve, by both readings, to that very file of
%   the copy, so a lone class or a partial +mstan package folder earlier on
%   the path is seen. A copy outside the toolbox is recorded as location
%   'outside_toolbox' (its absolute path is not stored) and certifies only
%   if its bytes equal the validated ones. Anchors or members that resolve
%   elsewhere give 'shadowed:<path>'; an anchor not on the path gives
%   'not_on_path:<path>:<anchor>'.
%   LIMITS OF THE SHADOW RULE, FOR THE FREEZE RECORD. Not seen:
%     - a private/ folder beside a caller in another folder (which() is
%       called from this file; private/ copies resolve only for callers in
%       the parent folder; no private/ folder exists in the toolbox today);
%     - a file placed in the CmdStan output folder that psyrat_run_stan
%       changes into while CmdStan runs (the second reading covers the path,
%       not the content of that folder);
%     - a +mstan package function that the copy does not hold, added in a
%       package folder earlier on the path (only the copy's own files are
%       resolved; MatlabStan calls no function it does not ship);
%     - MatlabStan's Tests, Examples and psis folders (hashed, never
%       resolved: a fit does not call them);
%     - a shadow added and removed, or an edit made and reverted, between
%       the hash prefit takes at the start of a run and the one finalize
%       takes at its end (only those two moments are checked).
%   Cases that make the label UNREACHABLE (certificate unavailable or not
%   validated, never a wrong label):
%     - a stale dependents copy of MatlabStan made by an older release,
%       which psyrat_installdependents does not refresh
%       (psyrat_installdependents.m:1764): its bytes differ from the
%       validated ones until the user removes it;
%     - a path that reaches the same file two ways where the file system
%       reports no file identity (some network file systems): the
%       comparison fails closed;
%     - a toolbox folder whose bundled_dependents folder holds MATLAB code
%       at its top level ('shadow_check_unavailable:...').
%
%   THE CLOSURE (the lists in local_lists below; Spec 3.5, "Source and
%   dependency inventory"). Each entry names one file or directory, the side
%   that covers it ('fit', 'summary' or 'both') and its role. The lists were
%   built by tracing the call graph of a 15/16 fit (from
%   psyrat_computevarcompwarp and cases 15/16 of psyrat_computevarcomp) and
%   of a 15/16 summary (from the 15/16 branches of psyrat_dynrel_summary, the
%   seam psyrat_gamma_difftrt_reported_draws, the gate, the precision
%   kernels and the sensitivity engine); each entry carries its evidence as
%   file:line in a comment. Three rules decide membership:
%     (1) A file is in the closure when its code runs on that path and can
%         change the data or settings sent to CmdStan, the emitted program,
%         the stored draws, a refit decision, a record stored with the result
%         that a later step reads, a reported number, or a qualification.
%     (2) A file that only prints, draws a window, or writes a side file
%         (console notices, GUI progress figures, the run-configuration
%         sidecar) is presentation and outside the closure (Spec 3.4,
%         "Presentation-only files": "Carriers and GUI files that compute no
%         reported number are outside the closure").
%     (3) SIDE 'both' for every file the GATE needs. The gate runs at fit
%         time inside psyrat_gamma_difftrt_postfit
%         (psyrat_gamma_difftrt_postfit.m:292) and its verdict decides whether
%         the fit is repeated with doubled iterations (Spec 3.3). The gate
%         calls the summary, the seam and the calculators
%         (psyrat_gamma_difftrt_gate.m: psyrat_dynrel_summary,
%         psyrat_gamma_difftrt_reported_draws). Those files therefore
%         determine which draws a result ends with: they belong to "the
%         refit policy as applied" of the fit side as well as to the summary
%         side. Spec 3.5 lists the gate and the kernels as "fit and summary"
%         but the calculators as "summary" only; this file reads the call
%         graph and puts the calculators on both sides. (Marked for the
%         maintainer in the unit-9 report.)
%   This file, psyrat_gamma_difftrt_certificate.m, is itself on BOTH sides:
%   it holds the lists, so an edit that shortens a list must change the
%   digest it defines. psyrat_gamma_difftrt_qualification.m (the resolver
%   that applies the label rule) is on the summary side: it computes no
%   number but it decides what a result may claim, and an edit to it must
%   void the validated summary certificate. psyrat_gamma_difftrt_policy.m is
%   on both sides, as Spec 3.5 says. psyrat_gamma_difftrt_label_table.m is
%   outside both (Spec 3.4: "A table outside the hashed code"); filling it
%   is what issues a label, and it changes no number.
%   TWO LABEL HELPERS OF THE SUMMARY (third review, m4), decided by rule (1):
%     psyrat_dod_labels.m is IN, on both sides: psyrat_dynrel_summary calls
%       it on every summary, 15/16 included (SUMM:472,
%       summary.dod_labels = psyrat_dod_labels(REL.out)), and the gate calls
%       the summary; it computes no number, but an edit that makes it throw
%       fails the summary and therefore the gate, which changes a refit
%       decision and a qualification.
%     psyrat_copula_labels.m is OUT: the summary calls it only when
%       REL.out.copula exists (SUMM:465-467), which cases 15/16 never write;
%       out.copula's presence is part of the gate-input digest, so a 15/16
%       result that gained one cannot reuse a stored verdict.
%
%   WHAT IS RECORDED THAT IS NOT A FILE (fit certificate, field items). Read
%   from the result REL, never recomputed:
%     engine            REL.engine; 'cmdstan' for every CmdStan fit
%                       (psyrat_computevarcomp.m:11176-11182)
%     cmdstan_version   'major.minor.patch' that CmdStan echoed into the
%                       header of every chain file (stan_version_major,
%                       _minor, _patch). It is read from
%                       REL.out.sampler_diag{s}.args_echo.stan_version, which
%                       psyrat_gamma_difftrt_capture records only after the
%                       addition given in the unit-9 report. Until that
%                       addition is made the version is unavailable and
%                       every fit certificate is 'unavailable'. Every chain
%                       of every stratum must echo the same version.
%     cmdstan_build     the build of the CmdStan home the fit used (the home
%                       psyrat_computevarcomp injected into stan(),
%                       psyrat_inject_stan_home, and that StanModel keeps as
%                       fit.model.stan_home): stanc_version and (hashed)
%                       stancflags as every chain header echoed them, and the
%                       SHA-256 of the
%                       home's make/local ('absent' when there is none) and
%                       bin/stanc, recorded by the capture addition
%                       (sampler_diag{s}.cmdstan_build). The echoed values
%                       are recorded as echoed; nothing is normalized. On
%                       CmdStan 2.38.0 a chain header carries
%                       stan_version_major/minor/patch, stanc_version
%                       ('stanc3 v2.38.0') and stancflags, present and
%                       normally EMPTY, and the model name under a separate
%                       key (model), so the flags do not vary with
%                       PsyRAT's unique model names (header read by the
%                       orchestrating session on this machine, 2026-11-20).
%                       Anything unreadable makes the certificate
%                       unavailable.
%                       WHAT THE BUILD IDENTITY IDENTIFIES, A LIMIT FOR THE
%                       FREEZE RECORD. It identifies: the CmdStan release
%                       (the echoed version), the stanc release and platform
%                       (the stanc binary's bytes and its echoed version),
%                       the user's build settings in make/local, the
%                       stanc flags the chains echoed, and (unit 9b;
%                       external review u09, finding 3) the C++ BUILD
%                       SETTINGS AS MAKE EVALUATES THEM in that home: the
%                       compiler (CXX), its version (CXX_VERSION), CXXFLAGS,
%                       CPPFLAGS, LDFLAGS, LDLIBS, STAN_THREADS,
%                       STAN_NO_RANGE_CHECKS, STAN_CPP_OPTIMS and O, also
%                       when they are set in the environment rather than in
%                       make/local (psyrat_cmdstan_make_settings; make is
%                       asked in the same MATLAB process environment the
%                       compilation inherited, which is why its answer is
%                       evidence). Each value is printed single-quoted
%                       through a command-line definition (PSYRAT_Q_<NAME>),
%                       not through the shell's word splitting, so values
%                       that differ only in argument boundaries (a quoted
%                       space) hash differently (second review of 999267d,
%                       finding 6; that file's header, BOUNDARIES; settings
%                       text schema 3, which keeps a value's leading and
%                       trailing spaces: second review of 0ca2128, finding
%                       1). If make cannot be asked, the build
%                       identity is unavailable and the fit certificate is
%                       withheld ('make_settings_unavailable'). It does NOT
%                       identify: other make/* files, TBB, a patched Stan
%                       Math library or src tree; two Apple clang builds
%                       with the same major.minor.patch (-dumpfullversion
%                       reports no more); an environment change made inside
%                       MATLAB between compilation and capture; flags given
%                       on the compilation's make command line (a threaded
%                       compile, which a validated label precludes).
%                       CONSEQUENCE: the stanc binary differs between
%                       platforms, so a validated digest holds only for the
%                       platform and CmdStan build it was taken on; a label
%                       table may list one validated digest per validated
%                       platform.
%     draws_fingerprint per stratum, the fingerprint of the stored b draws the
%                       capture recorded with the draw index. Not in the
%                       digest; the resolver recomputes it from the result it
%                       is shown and refuses a certificate whose draws were
%                       replaced (see WHAT THE CERTIFICATE BINDS below).
%     emitted_program   per stratum, the hash of the program CmdStan compiled,
%                       as psyrat_storeconv already records it at fit time:
%                       model_source_hash of the stratum's convergence record
%                       (psyrat_diagnostic_table.m:11, called at
%                       psyrat_computevarcomp.m:24664 with
%                       fit.model.model_code). It is psyrat_hash_struct of
%                       the program lines (SHA-256 of their JSON encoding),
%                       not of the file bytes.
%     stan_data         per stratum, model_data_hash of the same record
%                       (informational; the data are the user's).
%     sampler_args      per stratum, REL.out.sampler_diag{s}.args, the
%                       effective arguments the capture recorded.
%     policy            version of psyrat_gamma_difftrt_policy and the
%                       shipped setting and refit rules as the policy holds
%                       them at fit time (P.sampler, P.refit).
%     refit_as_applied  from out.conv.gamma_difftrt_refit: number of fits,
%                       refits, the counts of every fit, final decision.
%     qualification     from out.conv.gamma_difftrt_qualification:
%                       sampler_matches_shipped, sampler_mismatches,
%                       priors_default, dev_inputs, label_precluded_by.
%     priors_gamma      REL.priors.gamma, the fitted Gamma prior fields.
%     matlabstan        upstream_version and patch_level read from the
%                       bundle's PSYRAT_PATCHLEVEL.txt (the directory hash
%                       covers the file; this is the readable copy).
%     matlab_version, psyrat_version, interactive, nstrata (informational).
%   ONLY engine, cmdstan_version, cmdstan_build and the emitted-program
%   hashes enter the fit DIGEST beside the files. Everything else is recorded for the audit
%   trail but judged elsewhere: sampler arguments, priors and
%   development-only inputs are judged by the run-time record of
%   psyrat_gamma_difftrt_finalize (label_precluded_by), because a refitted
%   shipped run legitimately has other iteration counts than an unrefitted
%   one and must still match; the policy version is covered by the hash of
%   the policy file; the MatlabStan patch level by the directory hash.
%
%   WHAT THE CERTIFICATE BINDS. The fit certificate binds the CODE (every
%   file of the fit side, whole, and the CmdStan items above) and the stored
%   b DRAWS (draws_fingerprint). It protects against code changes and
%   against honest mistakes (b draws trimmed, permuted or taken from another
%   fit). It does NOT protect against deliberate replacement of other stored
%   fields in a saved result: these fields of REL.out decide reported
%   numbers and are NOT bound: the VALUES of b_sigma, b_dim, b_sigma_dim,
%   sd_id, cor_id, sd_trl, sd_occ, sd_tid, sd_oid, sd_to, cor_t, cor_o,
%   cor_pt, cor_po, cor_ot, er_var_ss1, er_var_ss2, joint_log_lik and
%   joint_log_lik_event (the gate reads the last two directly), and of
%   ssinfo, dimz, ntrials_ev, nocc and the target stamp gamma_difftrt_target.
%   (Since unit 9b their VALUES as well, with their presence, class and size
%   and the values of the non-draw fields, enter the gate-input digest, which
%   conditions the REUSE of a stored verdict, not the certificate; THE GATE'S
%   NON-DRAW INPUTS. A replaced value therefore withdraws the stored verdict
%   but not the certificate.) The stored records
%   conv.gamma_difftrt_qualification and gamma_difftrt_certificate are not
%   signed either. A copy with any of them replaced keeps its certificate.
%   Per-field fingerprints are not added (orchestrating session,
%   2026-11-20). The one such copy the toolbox makes, the alternative-prior
%   copy inside psyrat_gamma_difftrt_sensitivity_table (local_replace), has
%   its certificate removed and is never returned or saved.
%
%   THE DIGEST (canonical text, then SHA-256). For each side a manifest is
%   written, one line per entry, entries sorted by path (character codes),
%   fields separated by one TAB, every line ended by one LINE FEED:
%       psyrat_gamma_difftrt_certificate<TAB>schema=1<TAB>side=<fit|summary>
%       file<TAB><relative path><TAB><sha256>
%       directory<TAB><relative path><TAB><sha256 of its member list>
%       item<TAB><name><TAB><value>                  (fit side only)
%   with items in the fixed order engine, cmdstan_version, cmdstan_build,
%   emitted_program (the sorted distinct program hashes joined by commas).
%   files_digest is the SHA-256 of the header and file lines alone; prefit
%   takes it at the START of a run ('fit_files'), and finalize refuses the
%   certificate if the fit side's files changed during the run. Paths use '/' on
%   every platform. The digest is the lowercase hexadecimal SHA-256 of the
%   manifest's bytes (ASCII). A side is 'complete' only when every entry was
%   hashed and, for the fit side, every item is available; otherwise its
%   status is 'unavailable', its digest is '' and reasons names every
%   problem. A missing file never yields a shorter certificate.
%
%   OUTPUT of 'fit' and 'summary': scalar struct C
%     schema       1
%     kind         'fit' or 'summary'
%     status       'complete' or 'unavailable'
%     reasons      cellstr ('file_missing:<path>', 'hash_failed:<path>',
%                  'directory_missing:<path>', 'directory_empty:<path>',
%                  'path_not_ascii:<path>', 'engine_unavailable',
%                  'engine_not_cmdstan:<name>', 'cmdstan_version_unavailable:
%                  stratum<s>', 'cmdstan_version_inconsistent',
%                  'emitted_program_unavailable:stratum<s>',
%                  'cmdstan_build_unavailable:stratum<s>:<why>',
%                  'cmdstan_build_inconsistent',
%                  'draws_fingerprint_unavailable:stratum<s>',
%                  'shadowed:<path>', 'not_on_path:<path>:<anchor>',
%                  'fit_side_changed_during_run',
%                  'fit_side_not_hashed_at_start',
%                  'strata_unavailable', 'not_a_result', 'bad_option:<name>',
%                  'bad_root', 'certificate_error:<identifier>')
%     root_source  'installed' or 'test_override'
%     files        struct array, one element per entry: path, kind ('file'
%                  or 'directory'), side, sha256 ('' when not hashed),
%                  bytes, nfiles (1 for a file), status ('hashed',
%                  'missing', 'error', 'empty', 'shadowed', 'not_running'),
%                  members (directories only: struct array of path and
%                  sha256), location ('toolbox' or 'outside_toolbox')
%     files_digest the SHA-256 of the file lines ('' when unavailable)
%     items        (fit only) see above
%     manifest     the canonical text above ('' when unavailable)
%     digest       its SHA-256 ('' when unavailable)
%   OUTPUT of 'record': what psyrat_gamma_difftrt_finalize stores as
%   REL.out.gamma_difftrt_certificate:
%     schema 1, kind 'psyrat_gamma_difftrt_certificate_record',
%     fit (the fit certificate), summary_at_fit (the summary certificate of
%     the code installed when the result was fitted; the resolver compares it
%     with the installed summary certificate before it reuses the gate
%     verdict stored at fit time), gate_inputs (the 'gate_inputs' record of
%     the result as finalize sees it; see THE GATE'S NON-DRAW INPUTS),
%     errors (cellstr).
%   OUTPUT of 'gate_inputs': scalar struct G with schema 2 (1 before unit 9b), status
%     ('complete' or 'unavailable'), digest ('' when unavailable), reasons
%     (cellstr), and fields (the list of inputs, in the order below).
%   OUTPUT of 'lists': struct array with path, kind, side, role.
%
%   THE GATE'S NON-DRAW INPUTS ('gate_inputs'). The resolver
%   (psyrat_gamma_difftrt_qualification) may reuse the gate verdict stored at
%   fit time only if the gate would read the same inputs now as then. The b
%   draws are bound by draws_fingerprint, the code by the certificates, and
%   the other per-draw arrays are a documented limit (WHAT THE CERTIFICATE
%   BINDS). Everything else the gate reads, directly or through the seam and
%   the summary it calls, is digested here with psyrat_canonical_digest (the
%   one canonical serialization of the toolbox, also the renewal battery's).
%   Finalize stores the digest with the certificate record; the resolver
%   recomputes it and reuses a stored verdict only when the two are equal.
%   This is a PRECONDITION FOR REUSE, not a binding of the draws. The
%   inputs, traced in the code at the commit this was written on (GATE =
%   psyrat_gamma_difftrt_gate.m, SEAM = psyrat_gamma_difftrt_reported_draws.m,
%   SUMM = psyrat_dynrel_summary.m):
%     REL.analysis        GATE:672, 726; SEAM:245, 645; SUMM:293
%     REL.family          GATE:2663-2664; SUMM:293
%     REL.gammascale      GATE:2665; SUMM:293
%     REL.ndim            GATE:1748-1750; SUMM:385
%     REL.dim_names       SUMM:390, 640-642
%     out.labels          GATE:744, 885; SEAM:288; SUMM:386
%     out.sampler_diag    the sampler diagnostics and arguments
%                         (GATE:889, 946 local_sampler; 1122 local_lp)
%     out.draw_index      GATE:888, 905; psyrat_gamma_difftrt_chainorder_field.m:74
%     out.conv.data       the stored convergence tables, with the permitted
%                         constants (and, before 2026-12-25, the proved zeros)
%                         in their metadata (GATE:1060-1075, psyrat_diagnostic_metadata)
%     out.joint_log_lik_reason, out.joint_log_lik_event_reason
%                         the capture's reasons for an absent stored field
%                         (GATE:1238-1241)
%     out.gamma_difftrt_design   the stored design record (GATE:1816-1817)
%     out.nocc            the fitted occasion counts (SUMM:715, 2214-2239)
%     out.ntrials, out.ntrials_ev   the trial counts (SUMM:500-630)
%     out.dimz            participant moderator values (SUMM:518)
%     out.ssinfo          the participant table (SEAM:646; SUMM:1165)
%     out.copula          read by the summary when present (SUMM:466)
%     out.gamma_difftrt_target   the target stamp (SUMM:370; GATE through
%                         the summary's surface_target)
%   PER-DRAW FIELDS (third review, C1; unit 9b, external review u09 finding
%   1): their presence, class and size, those of each stratum's entry, AND
%   THEIR VALUES enter the digest, so that a field removed, reshaped, or
%   changed in a single value (a NaN in a joint log-likelihood draw) since
%   the fit blocks reuse. Each stratum's entry is turned into one numeric
%   array (cell2mat) and hashed as one array (local_draw_values); an entry
%   that cannot be turned into one fails closed with the reason
%   'gate_inputs_values_unconvertible:<field>:stratum<s>'. COST (ESTIMATED,
%   NOT MEASURED): about 30 M doubles for an analysis-16 result with 32,000
%   draws (about 965 values per draw), so roughly 1 to 5 s (cell2mat and
%   SHA-256 of about 250 MB, peak memory of that order), about 0.3 to 1.3 s
%   at 8,000 draws, and well under a second for analysis 15. Every call of
%   'gate_inputs' pays it: finalize (once per fit); the resolver before it
%   reuses a stored verdict (only when the label table names a label), and
%   the resolver once more for a validated label from an evaluated gate, to
%   bind the label to these inputs (second review of 999267d, findings 4
%   and 7); the resolver's 'label_current' service once per call for a
%   carried validated label (psyrat_provenance_lines and the display
%   carriers ask it);
%   and the resolver's 'stored_record_check' service, which
%   psyrat_gamma_difftrt_gate_lines calls when the viewer opens and on each
%   summary the viewer builds, and psyrat_report and
%   psyrat_gamma_difftrt_sensitivity_rows call per report, WHATEVER THE
%   LABEL TABLE SAYS (seconds per viewer open for a large analysis-16
%   result while the table says Development-only). The fields: b, b_sigma, b_dim, b_sigma_dim,
%   sd_id, cor_id, sd_trl, sd_occ, sd_tid, sd_oid, sd_to, cor_t, cor_o,
%   cor_pt, cor_po, cor_ot, er_var_ss1, er_var_ss2 (SEAM:772-776,
%   local_draw_fields, "the per-draw REL.out fields the summary's Gamma 15/16
%   branch reads"; GATE:899 b, 1183 cor_id, 1532 b_dim, 1575 the SD and
%   correlation fields), joint_log_lik and joint_log_lik_event (GATE:1210-1213,
%   1233).
%   Only out.conv.data is taken from out.conv: the records finalize and the
%   wrapper write after the gate ran (out.conv.gamma_difftrt_qualification,
%   gamma_difftrt_refit, ndivergent, converged) are not gate inputs. An
%   absent field is recorded as absent (a marker), so adding or removing one
%   changes the digest. A field of a class the serialization refuses makes
%   the record 'unavailable' (no reuse; fails closed).
%
%   TEST SEAM. OPTS.root, an absolute folder, replaces the installation root
%   (the folder two levels above this file). A test copies the closure
%   there, changes one byte of a copy, and shows that the digest changes,
%   without modifying any file of the repository. Every certificate made
%   with it has root_source 'test_override'. Production code never passes
%   it. The shadow check always compares with the INSTALLED toolbox (the
%   copies are hashed, never run). OPTS.files_at_start ('record' mode) is
%   passed by finalize. Any other field of OPTS is refused
%   ('bad_option:<name>').
%
%   COST. Hashing reads every file once. At the commit this was written on,
%   the fit side is about 2.7 MB in about 110 files (CVC alone is 1.2 MB)
%   and the summary side about 0.8 MB in about 40 files. Java's SHA-256 runs
%   at hundreds of MB per second; the per-file work (dir, fopen, fread) is
%   the larger share. ESTIMATED, NOT MEASURED: 0.1 to 0.5 s for the fit
%   side and 0.05 to 0.2 s for the summary side. TIMING.seconds reports the
%   measured time of a call.
%
%   No random number is drawn, nothing is kept between calls, and no file is
%   written. The current folder is changed only inside local_which_all and
%   is restored there, also on an error.
%
%   See also PSYRAT_GAMMA_DIFFTRT_QUALIFICATION, PSYRAT_GAMMA_DIFFTRT_LABEL_TABLE,
%   PSYRAT_GAMMA_DIFFTRT_FINALIZE, PSYRAT_HASH_FILE.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

started = tic;
timing = struct('seconds',NaN);
if nargin < 1
    mode = '';
end
mode = local_text(mode);
try
    switch mode
        case 'lists'
            C = local_lists();
        case 'summary'
            [opts,bad] = local_opts(varargin,1);
            C = local_side('summary',[],opts,bad);
        case 'fit'
            REL = local_arg(varargin,1);
            [opts,bad] = local_opts(varargin,2);
            C = local_side('fit',REL,opts,bad);
        case 'fit_files'
            [opts,bad] = local_opts(varargin,1);
            C = local_side('fit_files',[],opts,bad);
        case 'record'
            REL = local_arg(varargin,1);
            [opts,bad] = local_opts(varargin,2);
            C = local_record(REL,opts,bad);
        case 'gate_inputs'
            C = local_gate_inputs(local_arg(varargin,1));
        otherwise
            C = local_unavailable('',{['bad_mode:' mode]});
    end
catch err
    C = local_unavailable(mode,{['certificate_error:' local_id(err)]});
end
timing.seconds = toc(started);
end

% =========================================================================
% The closure, as data
% =========================================================================

function E = local_lists()
%Every entry of both sides. Columns: relative path, kind, side, role.
%Evidence for each entry is given as file:line of the caller on the 15/16
%path, read at the commit this file was written on (branch
%gamma1516/u09-certificate, parent d8ae2e0). CVC = psyrat_computevarcomp.m,
%WARP = psyrat_computevarcompwarp.m, SUMM = psyrat_dynrel_summary.m.
L = {
    % ---------------- FIT SIDE ONLY ----------------------------------------
    % Entry points and the estimation core
    'psyrat_run.m', 'file', 'fit', 'headless entry: reads data, builds preferences, calls WARP (psyrat_run.m:686, 697)'
    'subroutines/estimation/psyrat_computevarcompwarp.m', 'file', 'fit', 'wrapper: preferences, prefit/postfit/finalize, refit loop (WARP:280, 506, 757)'
    'subroutines/estimation/psyrat_computevarcomp.m', 'file', 'fit', 'builder and data preparation, cases 15/16 (CVC:7135-7962), run_stan, storeconv'
    % Builder stages and design checks
    'subroutines/estimation/psyrat_gamma_trt_cellcoord.m', 'file', 'fit', 'last stage of the builder (CVC, psyrat_build_stan_diffdynrel_trt_chisq)'
    'subroutines/estimation/psyrat_gamma_difftrt_centers.m', 'file', 'fit', 'data-derived prior centers sent as Stan data (CVC:7358)'
    'subroutines/estimation/psyrat_gamma_difftrt_design_check.m', 'file', 'fit', 'design refusal before sampling (CVC:7247, 7645)'
    % Capture, wait, refit policy
    'subroutines/estimation/psyrat_gamma_difftrt_capture.m', 'file', 'fit', 'draw index, sampler diagnostics and arguments (CVC:7528, 7954)'
    'subroutines/estimation/psyrat_cmdstan_make_settings.m', 'file', 'fit', 'C++ build settings as make evaluates them, in the build identity (capture, local_cmdstan_build)'
    'subroutines/estimation/psyrat_gamma_difftrt_wait.m', 'file', 'fit', 'bounded wait and wall-clock cap (CVC:7406, 7805)'
    'subroutines/estimation/psyrat_gamma_difftrt_selected.m', 'file', 'fit', 'pre-fit predicate (psyrat_gamma_difftrt_prefit.m:111)'
    'subroutines/estimation/psyrat_gamma_difftrt_prefit.m', 'file', 'fit', 'shipped setting substituted (WARP:280)'
    'subroutines/estimation/psyrat_gamma_difftrt_postfit.m', 'file', 'fit', 'refit decision after each fit (WARP:506)'
    'subroutines/estimation/psyrat_gamma_difftrt_finalize.m', 'file', 'fit', 'qualification, certificate and sensitivity record stored'
    'subroutines/estimation/psyrat_apply_sampler_overrides.m', 'file', 'fit', 'user sampler controls merged into the CmdStan call (CVC:23481)'
    'subroutines/estimation/psyrat_checkconv.m', 'file', 'fit', 'early check; its verdict enters the refit decision'
    'subroutines/estimation/psyrat_gamma_ssrho_norerun.m', 'file', 'fit', 'asked before each refit decision; changes only analysis 21'
    'subroutines/estimation/psyrat_reruncheck.m', 'file', 'fit', 'interactive refit dialog (asked by psyrat_gamma_difftrt_postfit)'
    'subroutines/estimation/psyrat_total_divergences.m', 'file', 'fit', 'stored divergence count out.conv.ndivergent'
    % Stored convergence record (read later by the gate)
    'subroutines/estimation/psyrat_diagnostic_table.m', 'file', 'fit', 'convergence record with program and data hashes (CVC:24664)'
    'subroutines/estimation/psyrat_constant_contract.m', 'file', 'fit', 'permitted constants of the record (psyrat_diagnostic_table.m:6)'
    'subroutines/estimation/psyrat_parse_stansummary_csv.m', 'file', 'fit', 'precise summary rows (CVC psyrat_stansummary_csvrows, from 24727)'
    'subroutines/estimation/psyrat_parse_stansummary_text.m', 'file', 'fit', 'fallback summary rows (CVC:24631)'
    'subroutines/estimation/psyrat_stan_expected_names.m', 'file', 'fit', 'monitored-row inventory (CVC:24646)'
    'subroutines/importworkflow/psyrat_hash_struct.m', 'file', 'fit', 'program/data hashes and builder self-check (psyrat_diagnostic_table.m:11-12; psyrat_gamma_trt_cellcoord.m)'
    % Priors, defaults, input transformations
    'subroutines/filefunctions/psyrat_default_priors.m', 'file', 'fit', 'shipped priors (CVC:750-752; psyrat_gamma_difftrt_centers.m:114)'
    'subroutines/filefunctions/psyrat_defaults.m', 'file', 'fit', 'default preferences (psyrat_gamma_difftrt_prefit.m:168)'
    'subroutines/filefunctions/psyrat_findprefsdata.m', 'file', 'fit', 'input parsing (WARP:93; psyrat_loadfile.m:83)'
    'subroutines/filefunctions/psyrat_canonicalize_proc.m', 'file', 'fit', 'sampling preferences normalized (WARP:138)'
    'subroutines/filefunctions/psyrat_loadfile.m', 'file', 'fit', 'data table built from the file (WARP:119; psyrat_run.m:686)'
    'subroutines/filefunctions/psyrat_readtable.m', 'file', 'fit', 'file read (psyrat_loadfile.m:279; psyrat_run.m:446)'
    'subroutines/filefunctions/psyrat_normalize_label_columns.m', 'file', 'fit', 'label columns converted (psyrat_loadfile.m:480, 847; CVC:912)'
    'subroutines/filefunctions/psyrat_preflight_validate.m', 'file', 'fit', 'input acceptance before sampling (CVC:915; WARP:227)'
    'subroutines/filefunctions/psyrat_zscore_subjectlevel.m', 'file', 'fit', 'moderators standardized'
    % Bundled dependencies, whole directories
    'bundled_dependents/MatlabStan-2.15.1.0', 'directory', 'fit', 'StanModel/StanFit/mcmc and +mstan (CVC psyrat_run_stan; capture reads mcmc)'
    'bundled_dependents/MatlabProcessManager-0.5.1', 'directory', 'fit', 'launches the chains (StanModel.m, StanFit.m)'
    % ---------------- BOTH SIDES ---------------------------------------------
    % Policy, certificate and hashing primitive
    'subroutines/estimation/psyrat_gamma_difftrt_policy.m', 'file', 'both', 'thresholds, shipped setting, refit rules, sensitivity lists (Spec 3.5)'
    'subroutines/estimation/psyrat_gamma_difftrt_certificate.m', 'file', 'both', 'this file: the closure lists and the digests'
    'subroutines/importworkflow/psyrat_hash_file.m', 'file', 'both', 'whole-file SHA-256 used here'
    'subroutines/importworkflow/psyrat_canonical_digest.m', 'file', 'both', 'digest of the gate''s non-draw inputs (finalize stores it; the resolver recomputes it before it reuses a stored verdict)'
    % The gate and its kernels (fit: postfit:292; summary: resolver)
    'subroutines/estimation/psyrat_gamma_difftrt_gate.m', 'file', 'both', 'gate (psyrat_gamma_difftrt_postfit.m:292)'
    'subroutines/estimation/psyrat_mcmc_precision.m', 'file', 'both', 'precision kernel (psyrat_gamma_difftrt_gate.m:1498)'
    'subroutines/estimation/psyrat_pareto_khat.m', 'file', 'both', 'tail k (psyrat_mcmc_precision.m:406)'
    'subroutines/estimation/psyrat_nuts_diag.m', 'file', 'both', 'within-chain E-BFMI (psyrat_gamma_difftrt_gate.m:987)'
    'subroutines/estimation/psyrat_gamma_difftrt_chainorder.m', 'file', 'both', 'chain order (psyrat_gamma_difftrt_capture.m:505; psyrat_gamma_difftrt_gate.m:1359)'
    'subroutines/estimation/psyrat_gamma_difftrt_chainorder_field.m', 'file', 'both', 'chain order of a stored field (psyrat_gamma_difftrt_gate.m:899)'
    'subroutines/estimation/psyrat_diagnostic_metadata.m', 'file', 'both', 'reads the stored contract (psyrat_checkconv.m; gate)'
    'subroutines/estimation/psyrat_gamma_difftrt_occ_prior.m', 'file', 'both', 'occasion prior in the builder (CVC:17511) and in the sensitivity priors (psyrat_gamma_difftrt_occ_prior_set.m:80, 117)'
    % The seam, the summary and the calculators on the 15/16 path
    'subroutines/calculation/psyrat_gamma_difftrt_reported_draws.m', 'file', 'both', 'per-draw seam (gate)'
    'subroutines/calculation/psyrat_dynrel_summary.m', 'file', 'both', 'summary; 15/16 branch SUMM:1095-1160'
    'subroutines/calculation/psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls.m', 'file', 'both', 'group surface (SUMM:1118)'
    'subroutines/calculation/psyrat_rel_diffdynrel_trt_gamma_ls.m', 'file', 'both', 'surface calculator, stable path (psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls.m:24, 26)'
    'subroutines/calculation/psyrat_ssrel_diffdynrel_trt_gamma_ls.m', 'file', 'both', 'participant table of analysis 16 (SUMM:1131)'
    'subroutines/calculation/psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls.m', 'file', 'both', 'participant calculator, stable path (psyrat_ssrel_diffdynrel_trt_gamma_ls.m:53, 57)'
    'subroutines/calculation/psyrat_gamma_difftrt_contrast.m', 'file', 'both', 'stable mean contrast (SUMM:2574; psyrat_rel_diffdynrel_trt_gamma_ls.m:538)'
    'subroutines/calculation/psyrat_gamma_difftrt_metrics.m', 'file', 'both', 'coefficients, ICCs and SEMs as posterior means (psyrat_rel_diffdynrel_trt_gamma_ls.m:544-550)'
    'subroutines/calculation/psyrat_gamma_difftrt_validate_args.m', 'file', 'both', 'argument checks (psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls.m:17; psyrat_ssrel_diffdynrel_trt_gamma_ls.m:18)'
    'subroutines/calculation/psyrat_gamma_varcomps_trt_ls.m', 'file', 'both', 'event components (via psyrat_gamma_varcomps_trt_ls_stable.m)'
    'subroutines/calculation/psyrat_gamma_varcomps_trt_ls_stable.m', 'file', 'both', 'stable variance converter (SUMM:2536; psyrat_rel_diffdynrel_trt_gamma_ls.m:245)'
    'subroutines/calculation/psyrat_gamma_crosscov_trt.m', 'file', 'both', 'cross-event covariances (via psyrat_gamma_crosscov_trt_stable.m)'
    'subroutines/calculation/psyrat_gamma_crosscov_trt_stable.m', 'file', 'both', 'stable covariance converter (SUMM:2537; psyrat_rel_diffdynrel_trt_gamma_ls.m:246)'
    'subroutines/calculation/psyrat_gamma_mean_remainder_trt.m', 'file', 'both', 'highest-order mean variance R_e (SUMM:2619-2620)'
    'subroutines/calculation/psyrat_gamma_difftrt_target.m', 'file', 'both', 'versioned scientific target stamp and legacy readback'
    'subroutines/calculation/psyrat_gamma_surface_target.m', 'file', 'both', 'surface target validation (psyrat_gamma_difftrt_target.m:47, 50)'
    'subroutines/calculation/psyrat_dynrel_grid.m', 'file', 'both', 'grid helpers (psyrat_rel_diffdynrel_trt_gamma_ls.m:377)'
    'subroutines/calculation/psyrat_opt.m', 'file', 'both', 'option reader (SUMM:134-161)'
    'subroutines/calculation/psyrat_req.m', 'file', 'both', 'required-argument reader (psyrat_rel_diffdynrel_trt_gamma_ls.m:214)'
    'subroutines/calculation/psyrat_admissibility.m', 'file', 'both', 'admissibility record of each coefficient (psyrat_gamma_difftrt_metrics.m:42)'
    'subroutines/calculation/psyrat_analysis_family.m', 'file', 'both', 'design routing (SUMM:175)'
    'subroutines/calculation/psyrat_dod_labels.m', 'file', 'both', 'called on every summary (SUMM:472); a throw fails the summary and the gate (header, TWO LABEL HELPERS)'
    'subroutines/tables/psyrat_d_occasion_notice.m', 'file', 'both', 'called by the summary used by the gate, including on stored draws'
    % ---------------- SUMMARY SIDE ONLY --------------------------------------
    'subroutines/estimation/psyrat_gamma_difftrt_qualification.m', 'file', 'summary', 'label resolver (decides what a result may claim)'
    'subroutines/calculation/psyrat_gamma_difftrt_sensitivity.m', 'file', 'summary', 'sensitivity record (psyrat_gamma_difftrt_finalize.m)'
    'subroutines/calculation/psyrat_gamma_difftrt_sensitivity_table.m', 'file', 'summary', 'sensitivity rows for a selection'
    'subroutines/calculation/psyrat_gamma_difftrt_occ_marginal.m', 'file', 'summary', 'weights and conditional redraw (sensitivity engine)'
    'subroutines/calculation/psyrat_gamma_difftrt_occ_prior_set.m', 'file', 'summary', 'alternative occasion priors (sensitivity engine)'
    };
E = struct('path',L(:,1)','kind',L(:,2)','side',L(:,3)','role',L(:,4)');
end

% =========================================================================
% One side
% =========================================================================

function C = local_side(kind,REL,opts,bad)
%One certificate. KIND is 'fit', 'summary' or 'fit_files' (the fit side's
%files without the items, for the hash prefit takes at the start of a run).
C = local_unavailable(kind,cell(1,0));
C.reasons = reshape(bad,1,[]);
[root,root_source,why] = local_root(opts);
C.root_source = root_source;
if ~isempty(why)
    C.reasons{end+1} = why;
    C.status = 'unavailable';
    return
end
installed = local_installed_root();
side = kind;
if strcmp(kind,'fit_files')
    side = 'fit';
end
%The folder from which "what the path alone resolves" is read (see WHAT IS
%HASHED IS WHAT RUNS); without one, no file can be shown to be the one that
%runs, and the certificate is unavailable.
[neutral,why] = local_neutral_folder(installed);
if ~isempty(why)
    C.reasons{end+1} = why;
    C.status = 'unavailable';
    return
end

%The entries of this side, sorted by path (character codes), so that the
%manifest does not depend on the order in which the lists are written.
E = local_lists();
keep = strcmp({E.side},side) | strcmp({E.side},'both');
E = E(keep);
[~,order] = sort({E.path});
E = E(order);

%What MATLAB resolves for every listed file's name, from the current folder
%and from the path alone, read once for the whole side.
isfile_entry = strcmp({E.kind},'file');
fnames = cell(1,numel(E));
for k = find(isfile_entry)
    [~,fnames{k}] = fileparts(E(k).path);
end
here = cell(1,numel(E));
bypath = cell(1,numel(E));
[here(isfile_entry),bypath(isfile_entry)] = local_which_all(fnames(isfile_entry),neutral);

files = struct('path',{},'kind',{},'side',{},'sha256',{},'bytes',{}, ...
    'nfiles',{},'status',{},'members',{},'location',{});
lines = {sprintf('psyrat_gamma_difftrt_certificate\tschema=1\tside=%s',side)};
for k = 1:numel(E)
    e = E(k);
    f = struct('path',e.path,'kind',e.kind,'side',e.side,'sha256','', ...
        'bytes',0,'nfiles',0,'status','error','members',[],'location','toolbox');
    if ~local_is_ascii(e.path)
        C.reasons{end+1} = ['path_not_ascii:' e.path];
        files(end+1) = f; %#ok<AGROW>
        continue
    end
    if strcmp(e.kind,'directory')
        %THE COPY THAT RUNS. MATLAB runs the MatlabStan and process-manager
        %classes it finds first on the path, which is not necessarily the
        %bundled folder (psyrat_installdependents can put a copy in the
        %user's dependents folder first on the path). The directory that is
        %hashed is the one the anchors resolve to; see local_running_copy.
        [full,location,why] = local_running_copy(e.path,root,installed,neutral);
        f.location = location;
        if isempty(why)
            [f,why] = local_hash_directory(f,full);
        else
            f.status = 'not_running';
        end
    else
        %THE FILE THAT RUNS. A function of the same name earlier on the path
        %(or in the current folder) would run instead of the installed one;
        %its hash would then certify code that did not run.
        why = local_shadow_check(e.path,installed,here{k},bypath{k});
        if isempty(why)
            [f,why] = local_hash_one(f,fullfile(root,e.path));
        else
            f.status = 'shadowed';
        end
    end
    if ~isempty(why)
        C.reasons{end+1} = why;
    else
        lines{end+1} = sprintf('%s\t%s\t%s',e.kind,e.path,f.sha256); %#ok<AGROW>
    end
    files(end+1) = f; %#ok<AGROW>
end
C.files = files;
%The digest of the file lines alone (with the header line). The fit digest
%below contains these same lines, so two fit certificates with equal digests
%have equal files_digest.
if isempty(C.reasons)
    C.files_digest = local_sha256_text(sprintf('%s\n',lines{:}));
end

if strcmp(kind,'fit')
    [items,why] = local_fit_items(REL,root);
    C.items = items;
    C.reasons = [C.reasons why];
    lines{end+1} = sprintf('item\tengine\t%s',items.engine);
    lines{end+1} = sprintf('item\tcmdstan_version\t%s',items.cmdstan_version);
    lines{end+1} = sprintf('item\tcmdstan_build\t%s',items.cmdstan_build);
    lines{end+1} = sprintf('item\temitted_program\t%s',strjoin(items.emitted_program_set,','));
end

if isempty(C.reasons)
    C.status = 'complete';
    C.manifest = sprintf('%s\n',lines{:});
    C.digest = local_sha256_text(C.manifest);
else
    C.status = 'unavailable';
    C.manifest = '';
    C.digest = '';
    C.files_digest = '';
end
end

function why = local_shadow_check(relpath,installed,here,bypath)
%'' when the file MATLAB runs under this file's name is the installed file
%at RELPATH, both from the current folder (HERE) and by the path alone
%(BYPATH, read from the neutral folder; local_which_all); otherwise
%'shadowed:<relpath>', or 'not_on_path:<relpath>' when MATLAB finds no file
%of that name at all. The comparison is always with the INSTALLED toolbox
%(also under the root test seam, whose copies are hashed but never run).
%A name found from the current folder only (the toolbox root as the current
%folder without being on the path) is accepted: if the folder changes, MATLAB
%finds nothing under that name and stops with an error, it runs no other
%code.
why = '';
target = fullfile(installed,relpath);
if isempty(here)
    why = ['not_on_path:' relpath];
    return
end
ok_here = local_same_path(here,target);
ok_path = local_same_path(bypath,target) || (isempty(bypath) && ok_here);
if ~(ok_here && ok_path)
    why = ['shadowed:' relpath];
end
end

function [full,location,why] = local_running_copy(relpath,root,installed,neutral)
%The folder of the bundled dependency that MATLAB actually runs. Every
%anchor (a class or function of the dependency) must resolve into one and
%the same folder, from the current folder and by the path alone; otherwise
%'shadowed:<relpath>' (a mixture of copies) or 'not_on_path:<relpath>:
%<anchor>'. THE WHOLE TREE IN USE MUST BE ONE TREE: every MATLAB file of the
%copy's run-time folders (local_dependency: the root and +mstan for
%MatlabStan, the root for the process manager), class, function or package
%function, must resolve to that very file of the copy, so that a partial
%copy earlier on the path (a lone class, or a +mstan package folder holding
%some of the package's functions) is seen. Folders that never run during a
%fit (MatlabStan's Tests, Examples and psis) are hashed but not resolved.
%When the copy is the installed toolbox's own bundled folder, the root (test
%seam) copy of it is hashed; when it is elsewhere (a dependents folder),
%that folder is hashed and LOCATION says 'outside_toolbox'. The folder's
%absolute path is not recorded: it names the user's folders.
full = '';
location = '';
why = '';
D = local_dependency(relpath);
if isempty(D.anchors)
    why = ['no_anchor:' relpath];
    return
end
[here,bypath] = local_which_all(D.anchors,neutral);
for k = 1:numel(D.anchors)
    if isempty(here{k}) || exist(here{k},'file') ~= 2
        why = ['not_on_path:' relpath ':' D.anchors{k}];
        return
    end
    if ~local_same_path(bypath{k},here{k})
        why = ['shadowed:' relpath];
        return
    end
end
copy = fileparts(here{1});
for k = 2:numel(D.anchors)
    if ~local_same_path(fileparts(here{k}),copy)
        why = ['shadowed:' relpath];
        return
    end
end
%the whole run-time tree of the copy
[mnames,mrels] = local_runtime_members(copy,D.runtime_folders);
if isempty(mnames)
    why = ['not_on_path:' relpath];
    return
end
[mhere,mbypath] = local_which_all(mnames,neutral);
for k = 1:numel(mnames)
    member = fullfile(copy,mrels{k});
    if ~(local_same_path(mhere{k},member) && local_same_path(mbypath{k},member))
        why = ['shadowed:' relpath];
        return
    end
end
if local_same_path(copy,fullfile(installed,relpath))
    full = fullfile(root,relpath);
    location = 'toolbox';
else
    full = copy;
    location = 'outside_toolbox';
end
end

function D = local_dependency(relpath)
%Anchors (classes and functions whose resolution identifies the running
%copy) and run-time folders (relative to the copy's root; '' is the root) of
%each bundled dependency. The run-time folders are those whose code a fit
%calls: MatlabStan's StanModel, StanFit, mcmc and stan at its root and the
%+mstan package they call (StanModel.m: mstan.stan_home, mstan.stan_params,
%mstan.DataHash, mstan.read_lines, mstan.rdump, mstan.parse_stan_params;
%StanFit.m: mstan.check_ver, mstan.read_stan_csv, mstan.parse_flat_samples),
%and the process manager's two classes (StanModel.m, StanFit.m).
switch relpath
    case 'bundled_dependents/MatlabStan-2.15.1.0'
        D = struct('anchors',{{'StanModel','StanFit','mcmc','stan'}}, ...
            'runtime_folders',{{'','+mstan'}});
    case 'bundled_dependents/MatlabProcessManager-0.5.1'
        D = struct('anchors',{{'processManager','processState'}}, ...
            'runtime_folders',{{''}});
    otherwise
        D = struct('anchors',{{}},'runtime_folders',{{}});
end
end

function [names,rels] = local_runtime_members(copy,folders)
%The MATLAB name and the relative path ('/' separated) of every .m file in
%the run-time folders of a copy. A file in a package folder +pkg is called
%as pkg.<name>. Names that begin with a period are skipped (operating-system
%files such as '._StanFit.m'); the generated +mstan/stan_home.m is NOT
%skipped here (it is excluded from the hash, local_generated, but which copy
%of it runs decides the CmdStan home, so it must belong to the same tree).
names = cell(1,0);
rels = cell(1,0);
for f = 1:numel(folders)
    sub = folders{f};
    listing = dir(fullfile(copy,sub,'*.m'));
    prefix = '';
    if ~isempty(sub) && sub(1) == '+'
        prefix = [sub(2:end) '.'];
    end
    for k = 1:numel(listing)
        n = listing(k).name;
        if listing(k).isdir || isempty(n) || n(1) == '.'
            continue
        end
        [~,base] = fileparts(n);
        names{end+1} = [prefix base]; %#ok<AGROW>
        if isempty(sub)
            rels{end+1} = n; %#ok<AGROW>
        else
            rels{end+1} = [sub '/' n]; %#ok<AGROW>
        end
    end
end
end

function [here,bypath] = local_which_all(names,neutral)
%What which() resolves for each name (1) from the CURRENT folder, which is
%what runs while the current folder stays where it is, and (2) by the PATH
%ALONE, read with the current folder changed for the duration of the call
%to NEUTRAL, a folder that holds no MATLAB code (local_neutral_folder); this
%is what runs once the current folder changes, as it does while CmdStan runs
%(psyrat_run_stan changes into the CmdStan output folder). The current
%folder is restored by onCleanup, also on an error. '' when nothing is found.
%which() is called from this file, so a private/ folder beside another
%caller is not seen (a stated limit, header).
here = cell(1,numel(names));
bypath = cell(1,numel(names));
for k = 1:numel(names)
    here{k} = local_which(names{k});
end
if isempty(names)
    return
end
previous = pwd;
restore = onCleanup(@() cd(previous));
cd(neutral);
for k = 1:numel(names)
    bypath{k} = local_which(names{k});
end
clear restore
end

function w = local_which(name)
%which() with an output argument (the path only, no comment); '' on any
%failure.
try
    w = which(name);
catch
    w = '';
end
if ~ischar(w)
    w = '';
end
%Should a MATLAB release append a display comment to a class constructor
%("<path>  % <name> constructor"), keep the path.
if ~isempty(w) && exist(w,'file') == 0
    c = regexp(w,'^(.*?)\s+%','tokens','once');
    if ~isempty(c) && exist(c{1},'file') == 2
        w = c{1};
    end
end
end

function [folder,why] = local_neutral_folder(installed)
%The folder from which the path alone is read: the installed toolbox's
%bundled_dependents folder, which holds only the two dependency folders.
%It is used only if it holds no MATLAB code that could be found from it as
%the current folder (no .m, .p, .mlx, .mlapp or MEX file, no class, package
%or private folder at its top level); otherwise the certificate is
%unavailable ('shadow_check_unavailable:<why>').
folder = fullfile(installed,'bundled_dependents');
why = '';
if exist(folder,'dir') ~= 7
    why = 'shadow_check_unavailable:no_neutral_folder';
    folder = '';
    return
end
listing = dir(folder);
for k = 1:numel(listing)
    n = listing(k).name;
    if isempty(n) || n(1) == '.'
        continue
    end
    if listing(k).isdir
        bad = any(n(1) == '@+') || strcmp(n,'private');
    else
        [~,~,ext] = fileparts(lower(n));
        bad = any(strcmp(ext,{'.m','.p','.mlx','.mlapp'})) || startsWith(ext,'.mex');
    end
    if bad
        why = 'shadow_check_unavailable:neutral_folder_holds_code';
        folder = '';
        return
    end
end
end

function tf = local_same_path(a,b)
%Two absolute paths name the same file or folder. Equal text (with '' read
%as '/', and without regard to case on Windows) is the same file. Otherwise
%java.nio.file.Files.isSameFile decides: it follows symbolic links and asks
%the file system for the file's identity (device and inode on macOS and
%Linux, volume serial number and file index on Windows), so letter case on a
%case-insensitive volume, a symbolic link, a mapped drive against its UNC
%path and a Windows 8.3 short name all compare equal when they reach the
%same file. It is part of the Java runtime MATLAB ships, the same runtime
%psyrat_hash_file uses. When the call fails (a file that does not exist, a
%file system that reports no identity) the answer is FALSE: the comparison
%fails closed, so the label is lost, never wrongly kept.
tf = false;
if ~(ischar(a) && ischar(b)) || isempty(a) || isempty(b)
    return
end
ta = strrep(a,'\','/');
tb = strrep(b,'\','/');
if ispc
    tf = strcmpi(ta,tb);
else
    tf = strcmp(ta,tb);
end
if tf
    return
end
try
    fa = java.io.File(a);
    fb = java.io.File(b);
    tf = logical(java.nio.file.Files.isSameFile(fa.toPath(),fb.toPath()));
catch
    tf = false;
end
end

function [f,why] = local_hash_one(f,full)
%One file, whole, through the toolbox's psyrat_hash_file.
why = '';
if exist(full,'file') ~= 2
    f.status = 'missing';
    why = ['file_missing:' f.path];
    return
end
try
    [hex,info] = psyrat_hash_file(full);
    f.sha256 = hex;
    f.bytes = info.bytes;
    f.nfiles = 1;
    f.status = 'hashed';
catch err
    f.status = 'error';
    why = ['hash_failed:' f.path ':' local_id(err)];
end
end

function [f,why] = local_hash_directory(f,full)
%A directory: the sorted list of "relative path<TAB>sha256" of its regular
%files, hashed. Skipped by rule (local_walk, local_generated): names that
%begin with a period, editor backups (*.asv, *~), and the files the toolbox
%itself rewrites inside the folder (local_generated).
why = '';
if exist(full,'dir') ~= 7
    f.status = 'missing';
    why = ['directory_missing:' f.path];
    return
end
rels = sort(local_walk(full,''));
rels = rels(~ismember(rels,local_generated(f.path)));
if isempty(rels)
    f.status = 'empty';
    why = ['directory_empty:' f.path];
    return
end
members = struct('path',rels,'sha256','');
lines = cell(1,numel(rels));
total = 0;
for k = 1:numel(rels)
    if ~local_is_ascii(rels{k})
        f.status = 'error';
        why = ['path_not_ascii:' f.path '/' rels{k}];
        return
    end
    try
        [hex,info] = psyrat_hash_file(fullfile(full,rels{k}));
    catch err
        f.status = 'error';
        why = ['hash_failed:' f.path '/' rels{k} ':' local_id(err)];
        return
    end
    members(k).sha256 = hex;
    total = total + info.bytes;
    lines{k} = sprintf('%s\t%s',rels{k},hex);
end
f.members = members;
f.sha256 = local_sha256_text(sprintf('%s\n',lines{:}));
f.bytes = total;
f.nfiles = numel(rels);
f.status = 'hashed';
end

function g = local_generated(relpath)
%Files inside a hashed directory that the toolbox REWRITES on the user's
%machine, so their bytes depend on that machine and could never match a
%validated digest taken elsewhere. Excluded by name, one entry each:
%  +mstan/stan_home.m of MatlabStan. psyrat_installdependents
%    (psyrat_set_stanhome_default, psyrat_installdependents.m:1695-1747)
%    writes the user's CmdStan folder into it, also into the bundled copy
%    when no dependents copy exists (it falls back to which('StanModel.m'));
%    psyrat_computevarcomp rewrites it from a fixed template when it is
%    corrupt or fails to parse (psyrat_repair_mstan_stan_home_file,
%    psyrat_computevarcomp.m:23674 onward; called at 23522 and 23542).
%    What it decides, the CmdStan home, is certified separately by the fit
%    item cmdstan_build (the home's bin/stanc and make/local).
switch relpath
    case 'bundled_dependents/MatlabStan-2.15.1.0'
        g = {'+mstan/stan_home.m'};
    otherwise
        g = {};
end
end

function rels = local_walk(base,rel)
%Relative paths ('/' separated) of every regular file under base/rel.
%Skipped by rule, folder or file: a name that begins with a period (which
%also skips '.' and '..'; operating-system and version-control files), and
%MATLAB editor backups, names ending in '.asv' or '~'. Every other file
%counts. A development checkout with untracked files in these folders hashes
%differently from the exported release; validated digests must therefore be
%taken from an exported tree (git archive), not from a working checkout.
rels = {};
if isempty(rel)
    listing = dir(base);
else
    listing = dir(fullfile(base,rel));
end
for k = 1:numel(listing)
    name = listing(k).name;
    if isempty(name) || name(1) == '.' || name(end) == '~' || ...
            (numel(name) > 4 && strcmpi(name(end-3:end),'.asv'))
        continue
    end
    if isempty(rel)
        child = name;
    else
        child = [rel '/' name];
    end
    if listing(k).isdir
        rels = [rels local_walk(base,child)]; %#ok<AGROW>
    else
        rels{end+1} = child; %#ok<AGROW>
    end
end
end

% =========================================================================
% The fit side: what is not a file
% =========================================================================

function [items,why] = local_fit_items(REL,root)
why = cell(1,0);
items = struct('engine','','cmdstan_version','','cmdstan_version_by_stratum',{{}}, ...
    'cmdstan_build','','cmdstan_build_by_stratum',{cell(1,0)}, ...
    'draws_fingerprint',{cell(1,0)}, ...
    'emitted_program_by_stratum',{cell(1,0)},'emitted_program_set',{cell(1,0)}, ...
    'stan_data_by_stratum',{{}},'sampler_args',{{}},'policy',[], ...
    'refit_as_applied',[],'qualification',[],'priors_gamma',[], ...
    'matlabstan',[],'matlab_version','','psyrat_version','', ...
    'interactive',[],'nstrata',[],'informational_errors',{cell(1,0)});
if ~(isstruct(REL) && isscalar(REL) && isfield(REL,'out') && isstruct(REL.out) && ...
        isscalar(REL.out))
    why{end+1} = 'not_a_result';
    return
end
out = REL.out;

%engine (CVC:11176-11182 stamps 'cmdstan' on every CmdStan fit)
items.engine = local_text(local_get(REL,'engine',''));
if isempty(items.engine)
    why{end+1} = 'engine_unavailable';
elseif ~strcmp(items.engine,'cmdstan')
    why{end+1} = ['engine_not_cmdstan:' items.engine];
end

%number of fitted strata, as the gate counts them (numel(REL.out.labels))
ns = [];
labels = local_get(out,'labels',[]);
if iscell(labels) && ~isempty(labels)
    ns = numel(labels);
end
items.nstrata = ns;
if isempty(ns)
    why{end+1} = 'strata_unavailable';
    ns = 0;
end

%per stratum: CmdStan version from the echo, program and data hashes from
%the stored convergence record, effective sampler arguments
sdiag = local_get(out,'sampler_diag',{});
conv = local_get(out,'conv',struct());
cdata = local_get(conv,'data',{});
items.cmdstan_version_by_stratum = repmat({''},1,ns);
items.emitted_program_by_stratum = repmat({''},1,ns);
items.stan_data_by_stratum = repmat({''},1,ns);
items.sampler_args = cell(1,ns);
items.cmdstan_build_by_stratum = repmat({''},1,ns);
items.draws_fingerprint = cell(1,ns);
%storeconv hashes an empty program when it cannot read the source
%(psyrat_computevarcomp.m, psyrat_storeconv: source = {} before the try);
%that hash is a valid hexadecimal string and must not count as a program.
try
    empty_program = psyrat_hash_struct({});
catch
    empty_program = '';
end
draw_index = local_get(out,'draw_index',{});
for s = 1:ns
    d = [];
    if iscell(sdiag) && numel(sdiag) >= s
        d = sdiag{s};
    end
    items.sampler_args{s} = local_get(d,'args',[]);
    items.cmdstan_version_by_stratum{s} = local_echoed_version(d);
    if isempty(items.cmdstan_version_by_stratum{s})
        why{end+1} = sprintf('cmdstan_version_unavailable:stratum%d',s); %#ok<AGROW>
    end
    [items.cmdstan_build_by_stratum{s},bwhy] = local_build_identity(d);
    if ~isempty(bwhy)
        why{end+1} = sprintf('cmdstan_build_unavailable:stratum%d:%s',s,bwhy); %#ok<AGROW>
    end
    %The fingerprint of the stored b draws that the capture recorded with
    %the draw index (psyrat_gamma_difftrt_capture; psyrat_gamma_difftrt_
    %chainorder, THE FINGERPRINT). The resolver recomputes it from the b
    %draws it is shown, which binds this certificate to those draws.
    fp = [];
    if iscell(draw_index) && numel(draw_index) >= s
        fp = local_get(draw_index{s},'fingerprint',[]);
    end
    if ~(isnumeric(fp) && numel(fp) == 4 && all(isfinite(fp)))
        why{end+1} = sprintf('draws_fingerprint_unavailable:stratum%d',s); %#ok<AGROW>
        fp = [];
    end
    items.draws_fingerprint{s} = fp;
    m = [];
    if iscell(cdata) && numel(cdata) >= s
        try
            m = psyrat_diagnostic_metadata(cdata{s});
        catch
            m = [];
        end
    end
    p = local_text(local_get(m,'model_source_hash',''));
    if isempty(p) || ~local_is_hex64(p) || strcmp(p,empty_program)
        why{end+1} = sprintf('emitted_program_unavailable:stratum%d',s); %#ok<AGROW>
        p = '';
    end
    items.emitted_program_by_stratum{s} = p;
    items.stan_data_by_stratum{s} = local_text(local_get(m,'model_data_hash',''));
end
versions = unique(items.cmdstan_version_by_stratum(~cellfun(@isempty,items.cmdstan_version_by_stratum)));
if isscalar(versions)
    items.cmdstan_version = versions{1};
elseif numel(versions) > 1
    why{end+1} = 'cmdstan_version_inconsistent';
end
builds = unique(items.cmdstan_build_by_stratum(~cellfun(@isempty,items.cmdstan_build_by_stratum)));
if isscalar(builds)
    items.cmdstan_build = builds{1};
elseif numel(builds) > 1
    why{end+1} = 'cmdstan_build_inconsistent';
end
programs = items.emitted_program_by_stratum(~cellfun(@isempty,items.emitted_program_by_stratum));
items.emitted_program_set = reshape(unique(programs),1,[]);

%the policy as it stands at fit time (the policy file is hashed as well)
try
    P = psyrat_gamma_difftrt_policy();
    items.policy = struct('version',P.version,'sampler',P.sampler,'refit',P.refit);
catch err
    items.policy = struct('error',local_id(err));
end

%the refit history and the run-time qualification record of finalize. These
%items are informational (not in the digest), so an error in reading them is
%recorded in items.informational_errors and never makes the certificate
%unavailable.
try
    H = local_get(conv,'gamma_difftrt_refit',[]);
    if isstruct(H) && isscalar(H)
        counts = zeros(0,2);
        A = local_get(H,'attempts',[]);
        if isstruct(A) && isfield(A,'num_warmup') && isfield(A,'num_samples')
            for k = 1:numel(A)
                counts(k,:) = [local_num(A(k).num_warmup) local_num(A(k).num_samples)];
            end
        end
        items.refit_as_applied = struct('n_fits',local_get(H,'n_fits',[]), ...
            'n_refits',local_get(H,'n_refits',[]),'refitted',local_get(H,'refitted',[]), ...
            'counts',counts,'final_decision',local_text(local_get(H,'final_decision','')));
        items.interactive = local_get(H,'interactive',[]);
    end
    Q = local_get(conv,'gamma_difftrt_qualification',[]);
    if isstruct(Q) && isscalar(Q)
        items.qualification = struct( ...
            'sampler_matches_shipped',local_get(Q,'sampler_matches_shipped',[]), ...
            'sampler_mismatches',{local_get(Q,'sampler_mismatches',{})}, ...
            'priors_default',local_get(Q,'priors_default',[]), ...
            'dev_inputs',{local_get(Q,'dev_inputs',[])}, ...
            'label_precluded_by',{local_get(Q,'label_precluded_by',{})});
    end
    priors = local_get(REL,'priors',[]);
    items.priors_gamma = local_get(priors,'gamma',[]);
catch err
    items.informational_errors{end+1} = ['run_record:' local_id(err)];
end

%MatlabStan as the bundle stamps itself; MATLAB and toolbox versions
items.matlabstan = local_patchlevel(root);
try
    items.matlab_version = version;
catch
    items.matlab_version = '';
end
items.psyrat_version = local_text(local_get(REL,'psyratver',''));
end

function v = local_echoed_version(d)
%'major.minor.patch' when every chain of the stratum echoed one version;
%'' otherwise. The field is written by psyrat_gamma_difftrt_capture once the
%unit-9 addition is made (args_echo.stan_version, one char per chain).
v = '';
e = local_get(d,'args_echo',[]);
sv = local_get(e,'stan_version',{});
if ~iscell(sv) || isempty(sv)
    return
end
if ~all(cellfun(@(x) ischar(x) && ~isempty(x),sv))
    return
end
u = unique(sv);
if isscalar(u) && ~isempty(regexp(u{1},'^\d+\.\d+\.\d+$','once'))
    v = u{1};
end
end

function [b,why] = local_build_identity(d)
%The build of the CmdStan home a stratum was fitted with, as one text:
%  stanc_version=<v>;stancflags=<v>;make_local=<sha256|absent>;stanc=<sha256>;
%  make_settings=<sha256>
%stanc_version and stancflags are what CmdStan echoed into every chain's
%header as the capture records them (stancflags as 'sha256:<hex>' of the
%echoed text, because flags can name the user's folders; '<empty>' for an
%echoed empty value, '<not_echoed>' when this CmdStan does not echo the key;
%every chain must agree); make_local and stanc are the SHA-256 of the
%home's make/local (the user's build settings; 'absent' when there is none)
%and of bin/stanc, read by psyrat_gamma_difftrt_capture from the home the fit
%used (fit.model.stan_home) after the unit-9 addition; make_settings (unit
%9b) is the SHA-256 of the C++ build settings as make evaluates them in that
%home (psyrat_cmdstan_make_settings), required.
%'' and a reason when anything is unreadable.
b = '';
why = '';
e = local_get(d,'args_echo',[]);
cb = local_get(d,'cmdstan_build',[]);
if ~(isstruct(cb) && isscalar(cb))
    why = 'not_captured';
    return
end
sv = local_one_echo(local_get(e,'stanc_version',[]));
sf = local_one_echo(local_get(e,'stancflags',[]));
if isempty(sv) || isempty(sf)
    why = 'stanc_echo_unavailable';
    return
end
ml = local_text(local_get(cb,'make_local_sha256',''));
st = local_text(local_get(cb,'stanc_sha256',''));
if ~(strcmp(ml,'absent') || local_is_hex64(ml))
    why = 'make_local_unreadable';
    return
end
if ~local_is_hex64(st)
    why = 'stanc_unreadable';
    return
end
%Unit 9b: the C++ build settings as make evaluates them (compiler, its
%version and the flags; psyrat_cmdstan_make_settings), required.
ms = local_text(local_get(cb,'make_settings_sha256',''));
if ~local_is_hex64(ms)
    why = 'make_settings_unavailable';
    return
end
b = sprintf('stanc_version=%s;stancflags=%s;make_local=%s;stanc=%s;make_settings=%s', ...
    sv,sf,ml,st,ms);
end

function v = local_one_echo(c)
%The one value every chain's header gave for a key, as the capture records
%it: the echoed text, '<empty>' for an echoed empty value, '<not_echoed>' when
%the header has no such key. '' (unavailable) when the record is absent, a
%chain's header was not read (its entry is ''), or the chains disagree.
v = '';
if ~iscell(c) || isempty(c) || ~all(cellfun(@(x) ischar(x) && ~isempty(x),c))
    return
end
u = unique(c);
if isscalar(u)
    v = u{1};
end
end

function M = local_patchlevel(root)
%upstream_version and patch_level of PSYRAT_PATCHLEVEL.txt; '' when absent.
M = struct('upstream_version','','patch_level','');
try
    txt = fileread(fullfile(root,'bundled_dependents','MatlabStan-2.15.1.0', ...
        'PSYRAT_PATCHLEVEL.txt'));
    t = regexp(txt,'upstream_version\s*=\s*(\S+)','tokens','once');
    if ~isempty(t)
        M.upstream_version = t{1};
    end
    t = regexp(txt,'patch_level\s*=\s*(\S+)','tokens','once');
    if ~isempty(t)
        M.patch_level = t{1};
    end
catch
    %absent or unreadable: the directory hash already reports the file
end
end

% =========================================================================
% What a fit stores
% =========================================================================

function R = local_record(REL,opts,bad)
%What finalize stores. OPTS.files_at_start, when present (finalize always
%passes it), is the 'fit_files' certificate prefit took when the run
%started; the fit certificate is refused unless the fit side's files are
%still the same, so that an edit made while a long run was sampling is never
%attributed to the run ('fit_side_changed_during_run'; an absent or
%incomplete start record gives 'fit_side_not_hashed_at_start').
check_start = isfield(opts,'files_at_start');
start = [];
if check_start
    start = opts.files_at_start;
    opts = rmfield(opts,'files_at_start');
end
R = struct('schema',1,'kind','psyrat_gamma_difftrt_certificate_record', ...
    'fit',[],'summary_at_fit',[],'gate_inputs',[],'errors',{reshape(bad,1,[])});
try
    R.fit = local_side('fit',REL,opts,bad);
    if check_start
        why = '';
        if ~(isstruct(start) && isscalar(start) && isfield(start,'status') && ...
                strcmp(start.status,'complete') && isfield(start,'files_digest') && ...
                ~isempty(start.files_digest))
            why = 'fit_side_not_hashed_at_start';
        elseif ~strcmp(local_text(R.fit.files_digest),start.files_digest)
            why = 'fit_side_changed_during_run';
        end
        R.fit.files_digest_at_start = local_text(local_get(start,'files_digest',''));
        if ~isempty(why)
            R.fit.reasons{end+1} = why;
            R.fit.status = 'unavailable';
            R.fit.manifest = '';
            R.fit.digest = '';
        end
    end
catch err
    R.fit = local_unavailable('fit',{['certificate_error:' local_id(err)]});
    R.errors{end+1} = ['fit:' local_id(err)];
end
try
    R.summary_at_fit = local_side('summary',[],opts,bad);
catch err
    R.summary_at_fit = local_unavailable('summary',{['certificate_error:' local_id(err)]});
    R.errors{end+1} = ['summary:' local_id(err)];
end
%The gate's non-draw inputs as finalize sees them: the same fields the gate
%read when it gave the verdict finalize stores (header, THE GATE'S NON-DRAW
%INPUTS; local_gate_inputs never throws).
R.gate_inputs = local_gate_inputs(REL);
end

% =========================================================================
% The gate's non-draw inputs
% =========================================================================

function G = local_gate_inputs(REL)
%The digest of the gate's non-draw inputs (header, THE GATE'S NON-DRAW
%INPUTS). Each input is taken as stored; an absent one is replaced by a
%marker struct, so that adding or removing a field changes the digest.
%'unavailable', with the reason, when REL is not a result or a field cannot
%be serialized. Never throws.
top = {'analysis','family','gammascale','ndim','dim_names'};
outf = {'labels','sampler_diag','draw_index','joint_log_lik_reason', ...
    'joint_log_lik_event_reason','gamma_difftrt_design','nocc','ntrials', ...
    'ntrials_ev','dimz','ssinfo','copula','gamma_difftrt_target'};
%Per-draw fields the gate, the seam or the summary reads (header, PER-DRAW
%FIELDS): their presence, class and size, and (unit 9b) their VALUES.
draws = {'b','b_sigma','b_dim','b_sigma_dim','sd_id','cor_id','sd_trl','sd_occ', ...
    'sd_tid','sd_oid','sd_to','cor_t','cor_o','cor_pt','cor_po','cor_ot', ...
    'er_var_ss1','er_var_ss2','joint_log_lik','joint_log_lik_event'};
fields = [top, strcat('out.',outf), {'out.conv.data'}, strcat('shape:out.',draws), ...
    strcat('values:out.',draws)];
%SCHEMA 2 (unit 9b, round 2): the definition gained the VALUES of the
%per-draw fields. A record of schema 1 was made under the earlier definition
%and is read so by the resolver, never as 'changed'.
G = struct('schema',2,'status','unavailable','digest','','reasons',{cell(1,0)}, ...
    'fields',{fields});
if ~(isstruct(REL) && isscalar(REL) && isfield(REL,'out') && isstruct(REL.out) && ...
        isscalar(REL.out))
    G.reasons = {'not_a_result'};
    return
end
absent = struct('psyrat_gate_input_absent',true);
S = struct();
for k = 1:numel(top)
    S.(top{k}) = local_get(REL,top{k},absent);
end
for k = 1:numel(outf)
    S.(['out_' outf{k}]) = local_get(REL.out,outf{k},absent);
end
S.out_conv_data = local_get(local_get(REL.out,'conv',[]),'data',absent);
%The per-draw fields: their SHAPE and their VALUES (header, PER-DRAW FIELDS).
for k = 1:numel(draws)
    S.(['shape_' draws{k}]) = local_draw_shape(REL.out,draws{k});
    [S.(['values_' draws{k}]),why] = local_draw_values(REL.out,draws{k});
    G.reasons = [G.reasons why];
end
if ~isempty(G.reasons)
    %a per-draw field that is not one numeric array per stratum: no digest,
    %so no stored verdict is reused (fails closed)
    return
end
try
    G.digest = psyrat_canonical_digest(S);
    G.status = 'complete';
catch err
    G.reasons = {['gate_inputs_unserializable:' local_id(err)]};
end
end

function [V,why] = local_draw_values(out,name)
%The VALUES of one per-draw field, one numeric array per stratum (unit 9b;
%external review u09, finding 1). The engine stores most of these fields as
%a cell of strata, each a cell of scalars (num2cell); the capture stores
%joint_log_lik and joint_log_lik_event as a numeric array per stratum
%(psyrat_gamma_difftrt_capture.m, local_capture section G, 'value =
%double(value)'). Each stratum entry is turned into ONE numeric array with
%cell2mat, so that psyrat_canonical_digest hashes it with one header and
%one update instead of one per scalar (minutes for an analysis-16 result).
%Nothing is lost: the class, size and cell layout of the stored field are
%in its SHAPE entry. An entry that is not numeric or logical after that
%conversion gives the reason 'gate_inputs_values_unconvertible:<field>:
%stratum<s>' (or ':<field>' for a field that is not a cell), and the
%digest is withheld (fails closed). An absent field is [] here; its
%absence is recorded by the SHAPE entry. An empty entry stays empty.
V = [];
why = cell(1,0);
if ~isfield(out,name)
    return
end
v = out.(name);
if ~iscell(v)
    if isnumeric(v) || islogical(v)
        V = v;
    else
        why = {['gate_inputs_values_unconvertible:' name]};
    end
    return
end
V = cell(1,numel(v));
for s = 1:numel(v)
    e = v{s};
    try
        if iscell(e)
            e = cell2mat(e);
        end
        if ~(isnumeric(e) || islogical(e))
            error('certificate:notNumeric','not numeric');
        end
    catch
        why{end+1} = sprintf('gate_inputs_values_unconvertible:%s:stratum%d',name,s); %#ok<AGROW>
        e = [];
    end
    V{s} = e;
end
end

function D = local_draw_shape(out,name)
%Presence, class and size of a per-draw field, and of each stratum's entry
%(and of that entry's first element when the entry is a cell, the num2cell
%layout the engine stores). No value enters.
D = struct('present',false,'class','','size',[],'entries',{cell(1,0)});
if ~isfield(out,name)
    return
end
v = out.(name);
D.present = true;
D.class = class(v);
D.size = size(v);
if iscell(v)
    D.entries = cell(1,numel(v));
    for s = 1:numel(v)
        e = v{s};
        inner = '';
        if iscell(e) && ~isempty(e)
            inner = class(e{1});
        end
        D.entries{s} = struct('class',class(e),'size',size(e),'inner_class',inner);
    end
end
end

% =========================================================================
% Small helpers
% =========================================================================

function C = local_unavailable(kind,reasons)
reasons = reshape(reasons,1,[]);
C = struct('schema',1,'kind',kind,'status','unavailable','reasons',{reasons}, ...
    'root_source','installed','files',[],'items',[],'manifest','','digest','', ...
    'files_digest','','files_digest_at_start','');
end

function [root,source,why] = local_root(opts)
%The installation root (two folders above this file), or the test seam.
why = '';
source = 'installed';
root = local_installed_root();
if isfield(opts,'root')
    source = 'test_override';
    root = local_text(opts.root);
    if isempty(root) || exist(root,'dir') ~= 7
        why = 'bad_root';
    end
end
end

function root = local_installed_root()
%The installed toolbox: two folders above this file.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
end

function [opts,bad] = local_opts(args,k)
%OPTS is the k-th argument after MODE when it is a scalar struct. Known:
%'root' (test seam) and 'files_at_start' (finalize, 'record' mode only);
%anything else is refused by name.
opts = struct();
bad = cell(1,0);
if numel(args) >= k && isstruct(args{k}) && isscalar(args{k})
    opts = args{k};
    names = fieldnames(opts);
    for j = 1:numel(names)
        if ~any(strcmp(names{j},{'root','files_at_start'}))
            bad{end+1} = ['bad_option:' names{j}]; %#ok<AGROW>
        end
    end
elseif numel(args) >= k && ~isempty(args{k})
    bad{end+1} = 'bad_option:not_a_struct';
end
end

function v = local_arg(args,k)
v = [];
if numel(args) >= k
    v = args{k};
end
end

function hex = local_sha256_text(txt)
%SHA-256 of a text's UTF-8 bytes (ASCII here), with the same Java call as
%psyrat_hash_file and psyrat_hash_struct.
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(unicode2native(txt,'UTF-8'));
hex = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end

function tf = local_is_ascii(s)
tf = ischar(s) && all(double(s) >= 32 & double(s) <= 126);
end

function tf = local_is_hex64(s)
tf = ischar(s) && numel(s) == 64 && all(ismember(s,'0123456789abcdef'));
end

function v = local_get(s,name,default)
v = default;
if isstruct(s) && isscalar(s) && isfield(s,name)
    v = s.(name);
end
end

function v = local_num(x)
v = NaN;
if (isnumeric(x) || islogical(x)) && isscalar(x) && isreal(x)
    v = double(x);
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
