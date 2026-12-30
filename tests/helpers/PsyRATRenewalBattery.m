classdef PsyRATRenewalBattery
    %PSYRATRENEWALBATTERY The renewal battery of the Gamma 15/16 certificate.
    %
    % WHAT IT IS FOR (owner Ruling 3 of 2026-11-19; release specification
    % R4_SPEC_CONSOLIDATED.md, revision of 2026-11-19, section 3.4, last
    % paragraphs). After a certificate has been issued, any edit to a file of
    % the closure returns analyses 15/16 to Development-only. The certificate
    % may be re-issued WITHOUT REFITTING only when this fixed, deterministic
    % battery passes:
    %   "byte-identical emitted programs and Stan data on the battery's
    %   fixtures; and identical seam, gate, and calculator outputs on the
    %   battery's stored draws. 'Identical' is read as equality with no
    %   tolerance."
    % This class computes the battery. generate_renewal_battery.m (in
    % tests/fixtures/gamma_difftrt_renewal/) writes the stored draws, the
    % pinned digests, the pinned closure and the self-manifest once, at the
    % freeze; tests/integration/TestGammaDifftrtRenewalBattery recomputes
    % everything and requires every digest to equal its pin. The machinery
    % alone (canonical serialization, reissueCheck, the covered list, the
    % manifest) is tested on synthetic inputs in the unit suite,
    % tests/TestGammaDifftrtRenewalMachinery.m, which reads no pin.
    %
    % RENEWAL PASS OR TRIAL (unit 9b; external review u09, finding 7): a
    % renewal pass requires PSYRAT_RENEWAL_MANIFEST_SHA256 (the freeze
    % record's manifest hash) and refuses the pin-folder override; a
    % pre-freeze trial is the explicit mode PSYRAT_RENEWAL_TRIAL=1 and is
    % never a renewal pass (renewalMode). An installed closure file that
    % could not be hashed is never covered (reissueCheck).
    %
    % WHERE THE PINS ARE: pinFolder(), the ONE place. It is the folder named
    % by the environment variable PSYRAT_RENEWAL_PIN_DIR when that is set
    % (an absolute folder: for exercising the generator and the battery
    % before the freeze without leaving pins in the repository), and
    % otherwise tests/fixtures/gamma_difftrt_renewal/pins, where the freeze
    % commits them. Every file the battery reads or the generator writes is
    % in that folder:
    %   input_run.csv, draws_<name>.mat     the fixtures the battery reads
    %   pinned_digests.txt                  one pin per battery entry
    %   pinned_closure.txt                  the closure when pinned
    %   battery_manifest.txt                the SELF-MANIFEST: the SHA-256 of
    %                                       the battery's own code (this
    %                                       helper, the generator, the
    %                                       battery test, the serializer
    %                                       psyrat_canonical_digest) and of every file
    %                                       above. The freeze record carries
    %                                       the manifest's own SHA-256, which
    %                                       the battery test prints and, when
    %                                       PSYRAT_RENEWAL_MANIFEST_SHA256 is
    %                                       set, compares; the battery test
    %                                       compares every file with the
    %                                       manifest, so a weakened helper or
    %                                       a replaced pin re-pinned with
    %                                       'Force' shows as a changed
    %                                       manifest hash.
    %
    % THE TWO HALVES.
    %  EMISSION. For each emission scenario a small deterministic data table
    %   is built here (inputTable), and psyrat_computevarcomp is run with the
    %   development emit hooks PSYRAT_EMIT_MODEL_FILE and
    %   PSYRAT_EMIT_DATA_FILE, the way tests/TestStanModelSnapshots.m and
    %   tests/TestGammaDynamicTwoFacetModel.m emit a program and its Stan
    %   data without sampling: the run stops with PsyRAT:emitModelOnly before
    %   any CmdStan interaction. Pinned: the input table itself (so that an
    %   edit to this helper that changes an input is reported as a changed
    %   fixture, not as a changed program), the emitted program text, and the
    %   Stan data struct. The program is pinned twice: by the canonical digest
    %   of its text and by the SHA-256 of the file bytes the hook wrote (the
    %   bytes of the committed goldens).
    %  EMISSION THROUGH THE ENTRY POINT. For each analysis, psyrat_run is
    %   called on a committed CSV fixture (input_run.csv), so that the input
    %   path (psyrat_readtable, psyrat_loadfile, psyrat_findprefsdata,
    %   psyrat_canonicalize_proc, the wrapper up to the engine call,
    %   psyrat_gamma_difftrt_prefit with the shipped setting) and the
    %   construction of the sampler arguments (the case's control struct,
    %   the initialization radius, the iteration counts, the seed, the user
    %   sampler overrides folded in by psyrat_apply_sampler_overrides) are
    %   pinned: the CSV bytes, the program, the Stan data, and the argument
    %   list the engine would hand to stan(), written by the test-only
    %   sidecar PSYRAT_EMIT_ARGS_FILE (the psyrat_computevarcomp hunk of the
    %   unit-9 diff; without it this half fails with a message saying so).
    %  STORED DRAWS. Two synthetic results built with
    %   tests/helpers/PsyRATGammaGateFixture (real MatlabStan mcmc stores,
    %   the production capture records) are saved once as MAT files and
    %   pinned by the canonical digest of their content. On them the battery
    %   computes the seam (psyrat_gamma_difftrt_reported_draws), the gate
    %   (psyrat_gamma_difftrt_gate), the summary with its calculators
    %   (psyrat_dynrel_summary), and the sensitivity record and table, at
    %   fixed selections, and pins the canonical digest of each output.
    %
    % THE CANONICAL SERIALIZATION (digest; implemented once, in
    % subroutines/importworkflow/psyrat_canonical_digest.m, which this class
    % calls). An output is a nested MATLAB value
    % (struct arrays, cells, tables, numbers, text). It is reduced to a byte
    % stream and the SHA-256 of that stream is the digest. The stream is
    % written depth first; every value starts with an ASCII header that
    % names its class and its size, so that two different values cannot give
    % the same stream:
    %   <class>:<ndims>:<d1>x<d2>x...;   then the payload
    %   double, single    the IEEE 754 bit patterns, little endian, in
    %                     MATLAB's column-major order. Every NaN is written
    %                     as the single pattern 7FF8000000000000 (single:
    %                     7FC00000) and -0 as +0. A complex array writes its
    %                     real then its imaginary parts; a sparse array is
    %                     made full first.
    %   intN, uintN       the integers, little endian
    %   logical           one byte per element (0 or 1); sparse tagged
    %   char              the UTF-16 code units, little endian
    %   string            each element as 'missing' or as its char value
    %   cell              each element in column-major order
    %   struct            the field names SORTED (character codes), each as a
    %                     char value; then, element by element (column-major),
    %                     the value of each field in that sorted order
    %   table             'table:<rows>x<vars>;' then the variable names (in
    %                     their order), the row names, the dimension names,
    %                     description, variable descriptions and units, the
    %                     UserData, and each variable's value in order
    %   categorical       nominal/ordinal, categories, codes
    %   function_handle   refused (func2str omits captured values)
    % (psyrat_canonical_digest's header is the authority.)
    %   anything else     refused with an error, so an unforeseen class
    %                     fails the battery instead of being hashed lossily
    % WHY THESE CHOICES. Bit patterns, not decimal text: decimal formatting
    % rounds (a %.15g print hides a last-bit change) and its rules differ by
    % platform; the bit pattern is exact. NaN and -0 are canonicalized
    % because "identical" is read as MATLAB's value equality (isequaln
    % treats every NaN as equal and isequal treats -0 as 0); a NaN payload or
    % a sign of zero is not a reported value, and different processors may
    % produce different NaN payloads for the same operation. Class and size
    % are part of the stream because a change of class or shape is a change
    % of output (stricter than isequal, which equates double 1 and logical
    % true). Field order is sorted because a struct's field order carries no
    % value (isequal ignores it). Presentation strings that the label
    % resolver or a carrier writes into a summary (design_note,
    % gamma_difftrt_label) are REMOVED before hashing: they are outside the
    % closure (specification 3.4, "Presentation-only files"), and filling the
    % label table must not break the battery.
    %
    % WHAT THE BATTERY DOES NOT COVER.
    %  - It preserves nothing before a certificate has been issued (Spec
    %    3.4: before the label table is filled the frozen-item rules of
    %    section 10 govern).
    %  - It is exact on ONE machine. MATLAB does not promise the same last
    %    bit for exp, log, sums or matrix products across processors, BLAS
    %    builds, operating systems or MATLAB versions. The pins must be
    %    generated and checked on the platform and MATLAB version of the
    %    freeze record; a mismatch on another platform is not evidence of a
    %    code change, and the battery cannot tell the two apart.
    %  - Its fixtures are small: two emission designs per analysis and two
    %    stored-draw results. A change that alters only a path these inputs
    %    do not reach (another number of moderators, a stratum layout not
    %    used here, a threaded program, priors other than the shipped ones)
    %    passes the battery.
    %  - It checks the code, not CmdStan: a new CmdStan or compiler changes
    %    the draws but not one emitted byte, and is covered by the CmdStan
    %    version in the fit certificate instead.
    %  - Presentation (carriers, wording) is excluded by design (above).
    %  - THE FIT-TIME RECORDS AND THE POST-SAMPLING PATH are not exercised:
    %    CmdStan is never run, so the CSV reader of MatlabStan, the
    %    extraction and storeconv in psyrat_computevarcomp, the capture, the
    %    early check, postfit, finalize, the refit rules and the stored
    %    qualification are not compared. Hence the COVERED
    %    LIST below: a re-issue through this battery is REFUSED when any
    %    closure file outside it changed (reissueCheck), whatever the
    %    digests say. psyrat_computevarcomp.m and psyrat_computevarcompwarp.m
    %    are NOT on it (their post-sampling code is not exercised), so any
    %    edit to them requires the validation the edit voids, not this
    %    battery.
    %
    % ORDER OF USE (instruction of the orchestrating session of 2026-11-20,
    % to be confirmed by the maintainer). The pins can only be written once
    % every file they depend on is in place: (1) merge unit 8b (the
    % sensitivity engine), (2) rebase the unit-9 branch, (3) apply the unit-9
    % diffs to existing files (capture, summary, emit-args sidecar, carriers,
    % sensitivity table), (4) at the freeze, run generate_renewal_battery.m,
    % (5) run the battery test. Nothing in this class assumes the pins exist;
    % the battery test fails with the instruction while they do not.
    %
    % No random number generator of MATLAB is used for the data; building the
    % stored draws saves and restores the global stream
    % (PsyRATGammaGateFixture).

    properties (Constant)
        %Schema of the pinned file.
        Schema = 1
        %The environment variable that overrides the pin folder (pinFolder).
        PinDirEnv = 'PSYRAT_RENEWAL_PIN_DIR'
        %The environment variable that must be '1' for the battery test to
        %run (tests/integration/TestGammaDifftrtRenewalBattery).
        RunEnv = 'PSYRAT_RUN_RENEWAL_BATTERY'
        %Optional: the manifest SHA-256 the freeze record carries; when set,
        %the battery test requires the manifest to have it.
        ManifestHashEnv = 'PSYRAT_RENEWAL_MANIFEST_SHA256'
        %Unit 9b (external review u09, finding 7): '1' marks a PRE-FREEZE
        %TRIAL, the only run of the battery test that may pass without the
        %frozen manifest hash or with the pin-folder override; it prints that
        %it is not a renewal pass (renewalMode).
        TrialEnv = 'PSYRAT_RENEWAL_TRIAL'
        %The battery's own code, hashed into the self-manifest (paths from
        %the repository root).
        ManifestCode = {'tests/helpers/PsyRATRenewalBattery.m', ...
            'tests/fixtures/gamma_difftrt_renewal/generate_renewal_battery.m', ...
            'tests/integration/TestGammaDifftrtRenewalBattery.m', ...
            'subroutines/importworkflow/psyrat_canonical_digest.m'}
        %The emission scenarios: name, analysis (15 or 16), moderators,
        %groups. One stratum is emitted per run: the emit hook stops the run
        %at the first CmdStan call, after the first stratum's data are built.
        EmitScenarios = {'emit_a15_1d', 15, 1, 1; ...
                         'emit_a16_1d', 16, 1, 1; ...
                         'emit_a15_2d', 15, 2, 1; ...
                         'emit_a16_2groups', 16, 1, 2}
        %The stored-draw results: name and the options of
        %PsyRATGammaGateFixture.build. Two occasion levels are set after the
        %build (out.nocc), as the sensitivity tests do, so that the
        %sensitivity engine computes rather than refuses.
        StoredDraws = {'draws_a16_1d', {'Subject',true}; ...
                       'draws_a15_2d_2strata', {'Subject',false,'NDim',2,'NStrata',2,'NIter',250}}
        %Fields removed from a summary before hashing (header).
        PresentationFields = {'design_note','gamma_difftrt_label'}
        %Emission through psyrat_run from the committed CSV: name, analysis.
        RunScenarios = {'run_a15_csv', 15; 'run_a16_csv', 16}
        %COVERED BY THE BATTERY: the closure files whose whole relevant
        %effect on a 15/16 result is observed by an output the battery pins.
        %Builder and input path: the emitted program, Stan data and sampler
        %arguments. Summary side: the seam, gate, summary and sensitivity
        %outputs on the stored draws. A re-issue is refused when any OTHER
        %closure file (or directory member) changed (reissueCheck).
        %Deliberately NOT here:
        %  psyrat_computevarcomp.m and psyrat_computevarcompwarp.m (their
        %    post-sampling code is not exercised);
        %  psyrat_gamma_difftrt_prefit.m (the emit hook stops the run inside
        %    psyrat_computevarcomp, so the run state prefit writes for postfit
        %    and finalize, dev_inputs, setting_source, requested and
        %    fit_files_at_start, is never observed);
        %  psyrat_default_priors.m (its use by finalize, priors_default, and
        %    by the wrapper's equality check is not exercised);
        %  psyrat_gamma_difftrt_target.m (the stamp is written after the
        %    model block, psyrat_computevarcomp.m:7439, which the emission
        %    does not reach, and the stored-draw fixtures carry no stamp);
        %  psyrat_preflight_validate.m (the fixtures are valid inputs, so an
        %    edit that relaxes acceptance is not observed);
        %  the policy (its refit rules are not exercised), the capture, wait,
        %    postfit, finalize, checkconv, reruncheck, the stored-convergence
        %    files, the hashing files, the certificate and the resolver, and
        %    the two bundled directories (CmdStan is never run).
        CoveredFiles = { ...
            'psyrat_run.m', ...
            'subroutines/estimation/psyrat_gamma_trt_cellcoord.m', ...
            'subroutines/estimation/psyrat_gamma_difftrt_centers.m', ...
            'subroutines/estimation/psyrat_gamma_difftrt_design_check.m', ...
            'subroutines/estimation/psyrat_gamma_difftrt_occ_prior.m', ...
            'subroutines/estimation/psyrat_gamma_difftrt_selected.m', ...
            'subroutines/estimation/psyrat_apply_sampler_overrides.m', ...
            'subroutines/filefunctions/psyrat_defaults.m', ...
            'subroutines/filefunctions/psyrat_findprefsdata.m', ...
            'subroutines/filefunctions/psyrat_canonicalize_proc.m', ...
            'subroutines/filefunctions/psyrat_loadfile.m', ...
            'subroutines/filefunctions/psyrat_readtable.m', ...
            'subroutines/filefunctions/psyrat_normalize_label_columns.m', ...
            'subroutines/filefunctions/psyrat_zscore_subjectlevel.m', ...
            'subroutines/estimation/psyrat_gamma_difftrt_gate.m', ...
            'subroutines/estimation/psyrat_mcmc_precision.m', ...
            'subroutines/estimation/psyrat_pareto_khat.m', ...
            'subroutines/estimation/psyrat_nuts_diag.m', ...
            'subroutines/estimation/psyrat_gamma_difftrt_chainorder.m', ...
            'subroutines/estimation/psyrat_gamma_difftrt_chainorder_field.m', ...
            'subroutines/estimation/psyrat_diagnostic_metadata.m', ...
            'subroutines/calculation/psyrat_gamma_difftrt_reported_draws.m', ...
            'subroutines/calculation/psyrat_dynrel_summary.m', ...
            'subroutines/calculation/psyrat_rel_diffdynrel_trt_nonconcurrent_gamma_ls.m', ...
            'subroutines/calculation/psyrat_rel_diffdynrel_trt_gamma_ls.m', ...
            'subroutines/calculation/psyrat_ssrel_diffdynrel_trt_gamma_ls.m', ...
            'subroutines/calculation/psyrat_ssrel_diffdynrel_trt_rescor_gamma_ls.m', ...
            'subroutines/calculation/psyrat_gamma_difftrt_contrast.m', ...
            'subroutines/calculation/psyrat_gamma_difftrt_metrics.m', ...
            'subroutines/calculation/psyrat_gamma_difftrt_validate_args.m', ...
            'subroutines/calculation/psyrat_gamma_varcomps_trt_ls.m', ...
            'subroutines/calculation/psyrat_gamma_varcomps_trt_ls_stable.m', ...
            'subroutines/calculation/psyrat_gamma_crosscov_trt.m', ...
            'subroutines/calculation/psyrat_gamma_crosscov_trt_stable.m', ...
            'subroutines/calculation/psyrat_gamma_mean_remainder_trt.m', ...
            'subroutines/calculation/psyrat_gamma_surface_target.m', ...
            'subroutines/calculation/psyrat_dynrel_grid.m', ...
            'subroutines/calculation/psyrat_opt.m', ...
            'subroutines/calculation/psyrat_req.m', ...
            'subroutines/calculation/psyrat_admissibility.m', ...
            'subroutines/calculation/psyrat_analysis_family.m', ...
            'subroutines/calculation/psyrat_dod_labels.m', ...
            'subroutines/calculation/psyrat_gamma_difftrt_sensitivity.m', ...
            'subroutines/calculation/psyrat_gamma_difftrt_sensitivity_table.m', ...
            'subroutines/calculation/psyrat_gamma_difftrt_occ_marginal.m', ...
            'subroutines/calculation/psyrat_gamma_difftrt_occ_prior_set.m'}
    end

    methods (Static)

        % ------------------------------------------------------------ paths

        function root = repoRoot()
            %The repository root (this file is tests/helpers/...).
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
        end

        function folder = fixtureFolder()
            %The folder of the generation script.
            folder = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
                'fixtures','gamma_difftrt_renewal');
        end

        function folder = pinFolder()
            %THE ONE PLACE the pins are read from, and written to by default
            %(header, WHERE THE PINS ARE): PSYRAT_RENEWAL_PIN_DIR when set,
            %otherwise tests/fixtures/gamma_difftrt_renewal/pins.
            folder = getenv(PsyRATRenewalBattery.PinDirEnv);
            if isempty(folder)
                folder = fullfile(PsyRATRenewalBattery.fixtureFolder(),'pins');
            end
        end

        function folder = folderOr(varargin)
            %The folder given as the first argument, or pinFolder().
            if ~isempty(varargin) && ~isempty(varargin{1})
                folder = char(varargin{1});
            else
                folder = PsyRATRenewalBattery.pinFolder();
            end
        end

        function file = pinnedFile(varargin)
            file = fullfile(PsyRATRenewalBattery.folderOr(varargin{:}),'pinned_digests.txt');
        end

        function file = runCsvFile(varargin)
            file = fullfile(PsyRATRenewalBattery.folderOr(varargin{:}),'input_run.csv');
        end

        function file = closureFile(varargin)
            file = fullfile(PsyRATRenewalBattery.folderOr(varargin{:}),'pinned_closure.txt');
        end

        function file = manifestFile(varargin)
            file = fullfile(PsyRATRenewalBattery.folderOr(varargin{:}),'battery_manifest.txt');
        end

        function file = drawsFile(name,varargin)
            file = fullfile(PsyRATRenewalBattery.folderOr(varargin{:}),[name '.mat']);
        end

        function names = pinFileNames()
            %Every file of the pin folder the manifest covers, in a fixed
            %order (the manifest itself excluded).
            names = [{'input_run.csv'}, ...
                reshape(strcat(PsyRATRenewalBattery.StoredDraws(:,1),'.mat'),1,[]), ...
                {'pinned_digests.txt','pinned_closure.txt'}];
        end

        % ------------------------------------------------------------ digest

        function hex = digest(value)
            %Canonical digest of a value. ONE IMPLEMENTATION: the toolbox's
            %psyrat_canonical_digest (subroutines/importworkflow), which also
            %digests the non-draw inputs of the Gamma 15/16 gate; its header
            %defines the stream (the summary in this class's header).
            hex = psyrat_canonical_digest(value);
        end

        function hex = sha256Bytes(bytes)
            md = java.security.MessageDigest.getInstance('SHA-256');
            if ~isempty(bytes)
                md.update(uint8(bytes(:)'));
            end
            hex = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
        end

        function hex = rdumpSha256(stan_data,folder)
            %Unit 9b (external review u09, finding 10): the SHA-256 of the data
            %file written by the SAME serializer StanModel uses to hand the data
            %to CmdStan (mstan.rdump; StanModel.m:727-737). The canonical digest
            %of the struct ignores the field ORDER, which rdump writes. The
            %scratch file is written inside FOLDER, a scratch folder the caller
            %passes (never the pin folder), and removed at once.
            %Second review of 999267d, finding 12: the generator reuses an
            %existing scratch folder (generate_renewal_battery.m), so a fixed
            %name could truncate, and then delete, a file that was already
            %there, and two callers sharing the folder could hash or delete
            %each other's file. Each call therefore writes a name of its own
            %that does not exist yet and deletes only that file. The name
            %comes from a Java UUID, as psyrat_save_result names its temporary
            %file, so MATLAB's random streams are not touched (the battery's
            %draws must not depend on how often this is called). The name
            %keeps the .data.R ending that the fixed name had.
            while true
                u = char(java.util.UUID.randomUUID().toString());
                file = fullfile(folder,['.psyrat_renewal_rdump_' u '.data.R']);
                if ~isfile(file) && ~isfolder(file)
                    break
                end
            end
            remover = onCleanup(@() PsyRATRenewalBattery.deleteIfPresent(file));
            mstan.rdump(file,stan_data);
            hex = PsyRATRenewalBattery.sha256File(file);
            clear remover
        end

        function tf = sameFolder(a,b)
            %Two spellings of one folder (canonical paths compared).
            tf = false;
            try
                fa = java.io.File(char(a));
                fb = java.io.File(char(b));
                tf = strcmp(char(fa.getCanonicalPath()),char(fb.getCanonicalPath()));
            catch
                tf = strcmp(char(a),char(b));
            end
        end

        function [ok,why] = certificatesComplete(Cfit,Csummary)
            %Unit 9b, round 2 (external review u09, finding 5, the reviewer's
            %remedy): pins are generated, and closures compared, only when
            %BOTH certificate sides of the installed code are complete
            %(psyrat_gamma_difftrt_certificate 'fit_files' and 'summary');
            %otherwise WHY names the side and its reasons.
            ok = false;
            why = '';
            sides = {Cfit,'fit'; Csummary,'summary'};
            for k = 1:2
                C = sides{k,1};
                if ~(isstruct(C) && isscalar(C) && isfield(C,'status') && ...
                        strcmp(C.status,'complete'))
                    r = {};
                    if isstruct(C) && isscalar(C) && isfield(C,'reasons') && iscell(C.reasons)
                        r = C.reasons;
                    end
                    why = sprintf('The %s certificate of the installed code is not complete: %s.', ...
                        sides{k,2},strjoin(reshape(r,1,[]),', '));
                    return
                end
            end
            ok = true;
        end

        function deleteIfPresent(file)
            if isfile(file)
                delete(file);
            end
        end

        function [mode,why] = renewalMode(trial,hash,override)
            %Unit 9b (external review u09, finding 7; condition C3 of the
            %unit-9 report). MODE is 'trial' when TRIAL is '1' (a pre-freeze
            %trial: it may use another pin folder and need not name the
            %manifest hash, and it is never a renewal pass); otherwise
            %'renewal' when HASH (the freeze record's manifest SHA-256) is
            %given and no pin-folder OVERRIDE is set, and 'refused' with the
            %reason WHY when either fails. Called with the values of
            %TrialEnv, ManifestHashEnv and PinDirEnv.
            why = '';
            if strcmp(char(trial),'1')
                mode = 'trial';
                return
            end
            mode = 'refused';
            if isempty(hash)
                why = ['A renewal pass requires ' PsyRATRenewalBattery.ManifestHashEnv ...
                    ' (the freeze record''s manifest SHA-256). For a pre-freeze trial set ' ...
                    PsyRATRenewalBattery.TrialEnv ' to 1; a trial run is never a renewal pass.'];
            elseif ~isempty(override)
                why = ['A renewal pass reads the committed pins only: unset ' ...
                    PsyRATRenewalBattery.PinDirEnv ' (or run a trial with ' ...
                    PsyRATRenewalBattery.TrialEnv ' set to 1).'];
            else
                mode = 'renewal';
            end
        end

        function hex = sha256File(file)
            %SHA-256 of a file's bytes; '' when it cannot be read.
            hex = '';
            fid = fopen(file,'r');
            if fid < 0
                return
            end
            closer = onCleanup(@() fclose(fid));
            bytes = fread(fid,Inf,'*uint8')';
            clear closer
            hex = PsyRATRenewalBattery.sha256Bytes(bytes);
        end

        % ------------------------------------------------------------ emission

        function tbl = inputTable(analysis,ndim,ngroups)
            %A deterministic long-format table: 8 participants per group, two
            %occasions, two events, 5 + 2*event trials, strictly positive
            %scores, one or two participant-level moderators. Built from
            %closed-form expressions only.
            id = []; event = {}; time = {}; meas = []; dim1 = []; dim2 = []; group = {};
            for g = 1:ngroups
                for p = 1:8
                    for o = 1:2
                        for e = 1:2
                            for k = 1:(5 + 2*e)
                                id(end+1,1) = p; %#ok<AGROW>
                                event{end+1,1} = char('A' + e - 1); %#ok<AGROW>
                                time{end+1,1} = sprintf('O%d',o); %#ok<AGROW>
                                meas(end+1,1) = exp(0.1*p + 0.05*o + 0.03*k + 0.2*e + 0.07*g); %#ok<AGROW>
                                dim1(end+1,1) = p + 0.5*g; %#ok<AGROW>
                                dim2(end+1,1) = mod(3*p,7) - 0.25*g; %#ok<AGROW>
                                group{end+1,1} = sprintf('G%d',g); %#ok<AGROW>
                            end
                        end
                    end
                end
            end
            tbl = table(id,event,time,meas,dim1);
            if ndim == 2
                tbl.dim2 = dim2;
            end
            if ngroups > 1
                tbl.group = group;
            end
            if ~any(analysis == [15 16])
                error('PsyRATRenewalBattery:analysis','Analysis must be 15 or 16.');
            end
        end

        function args = engineArgs(tbl,analysis)
            %The engine arguments of TestGammaDynamicTwoFacetModel (localArgs):
            %Gamma, dynamic, difference, sserrvar 1 (analysis 15) or 2 (16).
            ss = 1 + (analysis == 16);
            args = {'data',tbl,'family','gamma','dynrel',2,'diffest',2,'sserrvar',ss, ...
                'chains',1,'warmup',1,'sampling',1,'seed',20261113,'showgui',0,'verbose',1};
        end

        function [code,bytes,stan_data,errid] = emit(tbl,analysis)
            %Run the engine with the emit hooks and return the program text,
            %its file bytes, the Stan data and the identifier of the error
            %that stopped the run (PsyRAT:emitModelOnly when all went well).
            file = [tempname '.stan'];
            datafile = [tempname '.mat'];
            previous = getenv('PSYRAT_EMIT_MODEL_FILE');
            previousData = getenv('PSYRAT_EMIT_DATA_FILE');
            cleanup = onCleanup(@() PsyRATRenewalBattery.restoreEmit(previous, ...
                previousData,file,datafile));
            setenv('PSYRAT_EMIT_MODEL_FILE',file);
            setenv('PSYRAT_EMIT_DATA_FILE',datafile);
            args = PsyRATRenewalBattery.engineArgs(tbl,analysis);
            errid = '';
            try
                psyrat_computevarcomp(args{:});
            catch err
                errid = err.identifier;
            end
            code = '';
            bytes = uint8([]);
            stan_data = [];
            if isfile(file)
                code = fileread(file);
                fid = fopen(file,'r');
                bytes = fread(fid,Inf,'*uint8')';
                fclose(fid);
            end
            if isfile(datafile)
                captured = load(datafile,'stan_data');
                stan_data = captured.stan_data;
            end
        end

        function restoreEmit(previous,previousData,file,datafile)
            setenv('PSYRAT_EMIT_MODEL_FILE',previous);
            setenv('PSYRAT_EMIT_DATA_FILE',previousData);
            if isfile(file)
                delete(file);
            end
            if isfile(datafile)
                delete(datafile);
            end
        end

        % ------------------------------------------------------------ entry point

        function writeRunCsv(file)
            %The committed CSV fixture: the one-moderator input table, written
            %once by the generation script.
            writetable(PsyRATRenewalBattery.inputTable(16,1,1),file);
        end

        function [code,stan_data,sampler_args,errid] = emitRun(csvfile,analysis) %#ok<INUSD>
            %psyrat_run on the CSV with the three emit hooks; the run stops
            %with PsyRAT:emitModelOnly before CmdStan. Returns the program
            %text, the Stan data, the sampler arguments (from the
            %PSYRAT_EMIT_ARGS_FILE sidecar; [] when the sidecar was not
            %written, which means the unit-9 psyrat_computevarcomp hunk is not
            %applied) and the stopping error's identifier.
            file = [tempname '.stan'];
            datafile = [tempname '.mat'];
            argsfile = [tempname '.mat'];
            savefolder = tempname;
            mkdir(savefolder);
            names = {'PSYRAT_EMIT_MODEL_FILE','PSYRAT_EMIT_DATA_FILE','PSYRAT_EMIT_ARGS_FILE'};
            previous = cellfun(@getenv,names,'UniformOutput',false);
            here = pwd;
            cleanup = onCleanup(@() PsyRATRenewalBattery.restoreRun(names,previous, ...
                {file,datafile,argsfile},savefolder,here));
            setenv(names{1},file);
            setenv(names{2},datafile);
            setenv(names{3},argsfile);
            %ss and csvfile are read inside the evalc string below.
            ss = 1 + (analysis == 16); %#ok<NASGU>
            errid = '';
            try
                evalc(['psyrat_run(''file'',csvfile,''eventcol'',''event'',''timecol'',''time'',' ...
                    '''dim1col'',''dim1'',''family'',''gamma'',''diffest'',2,''sserrvar'',ss,' ...
                    '''savepath'',savefolder,''savename'',''battery.psyrat'');']);
            catch err
                errid = err.identifier;
            end
            code = '';
            stan_data = [];
            sampler_args = [];
            if isfile(file)
                code = fileread(file);
            end
            if isfile(datafile)
                captured = load(datafile,'stan_data');
                stan_data = captured.stan_data;
            end
            if isfile(argsfile)
                captured = load(argsfile,'sampler_args');
                sampler_args = captured.sampler_args;
            end
        end

        function restoreRun(names,previous,files,savefolder,here)
            for k = 1:numel(names)
                setenv(names{k},previous{k});
            end
            for k = 1:numel(files)
                if isfile(files{k})
                    delete(files{k});
                end
            end
            cd(here);
            if exist(savefolder,'dir') == 7
                rmdir(savefolder,'s');
            end
        end

        % ------------------------------------------------------------ closure and re-issue

        function T = closureTable()
            %The installed closure as rows {side, path, sha256}: every file of
            %the fit and summary sides, and every member of a bundled
            %directory as '<directory>/<member>'. Empty sha256 when a side
            %could not be hashed (its reasons are in the certificate).
            T = cell(0,3);
            sides = {'fit','fit_files'; 'summary','summary'};
            for k = 1:size(sides,1)
                C = psyrat_gamma_difftrt_certificate(sides{k,2});
                if ~isstruct(C.files)
                    continue
                end
                for j = 1:numel(C.files)
                    f = C.files(j);
                    if strcmp(f.kind,'directory') && isstruct(f.members)
                        for m = 1:numel(f.members)
                            T(end+1,:) = {sides{k,1},[f.path '/' f.members(m).path], ...
                                f.members(m).sha256}; %#ok<AGROW>
                        end
                    else
                        T(end+1,:) = {sides{k,1},f.path,f.sha256}; %#ok<AGROW>
                    end
                end
            end
        end

        function writeClosure(T,file)
            fid = fopen(file,'w');
            if fid < 0
                error('PsyRATRenewalBattery:write','Cannot write %s.',file);
            end
            closer = onCleanup(@() fclose(fid));
            fprintf(fid,'# Closure of the Gamma 15/16 certificate when the battery was pinned.\n');
            fprintf(fid,'# Written by generate_renewal_battery.m; do not edit by hand.\n');
            for k = 1:size(T,1)
                fprintf(fid,'%s\t%s\t%s\n',T{k,1},T{k,2},T{k,3});
            end
            clear closer
        end

        function T = readClosure(file)
            T = cell(0,3);
            lines = regexp(fileread(file),'\r?\n','split');
            for k = 1:numel(lines)
                ln = lines{k};
                if isempty(ln) || ln(1) == '#'
                    continue
                end
                parts = regexp(ln,'\t','split');
                if numel(parts) ~= 3
                    error('PsyRATRenewalBattery:closure','Malformed line %d of %s.',k,file);
                end
                T(end+1,:) = parts; %#ok<AGROW>
            end
        end

        function [changed,uncovered] = reissueCheck(pinned,installed,covered)
            %The closure paths whose hash differs, or that exist on one side
            %only, between the pinned and the installed closure, and those of
            %them outside COVERED. A member of a bundled directory is never
            %covered. A re-issue without refitting is allowed only when
            %UNCOVERED is empty (and every battery digest equals its pin).
            if nargin < 3
                covered = PsyRATRenewalBattery.CoveredFiles;
            end
            key = @(T) strcat(T(:,1),'|',T(:,2));
            kp = key(pinned);
            ki = key(installed);
            all_keys = unique([kp; ki]);
            %AN INSTALLED FILE THAT COULD NOT BE HASHED IS NEVER COVERED (unit
            %9b; external review u09, finding 5). Its hash is '' when the
            %certificate refused it (shadowed, not on the path, unreadable):
            %the battery then ran ANOTHER file under that name, so equal
            %digests say nothing about the installed one. Such a path goes to
            %UNCOVERED whatever COVERED says, and the re-issue is refused.
            changed = {};
            unhashed = {};
            for k = 1:numel(all_keys)
                ip = find(strcmp(kp,all_keys{k}),1);
                ii = find(strcmp(ki,all_keys{k}),1);
                if isempty(ip) || isempty(ii) || ~strcmp(pinned{ip,3},installed{ii,3}) || ...
                        isempty(installed{ii,3})
                    parts = strsplit(all_keys{k},'|');
                    changed{end+1} = parts{2}; %#ok<AGROW>
                    if ~isempty(ii) && isempty(installed{ii,3})
                        unhashed{end+1} = parts{2}; %#ok<AGROW>
                    end
                end
            end
            changed = unique(changed);
            uncovered = unique([changed(~ismember(changed,covered)), unhashed]);
        end

        % ------------------------------------------------------------ stored draws

        function REL = buildDraws(name)
            %The stored-draw result NAME, built from the gate fixture. Used
            %ONCE, by the generation script; the test loads the saved file.
            row = strcmp(PsyRATRenewalBattery.StoredDraws(:,1),name);
            if nnz(row) ~= 1
                error('PsyRATRenewalBattery:draws','Unknown stored-draw result %s.',name);
            end
            opts = PsyRATRenewalBattery.StoredDraws{row,2};
            REL = PsyRATGammaGateFixture.build(opts{:});
            REL.out.nocc = 2 * ones(1,numel(REL.out.labels));
            REL.seed = 12345;
            REL.priors = psyrat_default_priors();
        end

        function P = pack(REL)
            %The per-draw fields the engine stores as num2cell are saved as
            %numeric arrays (a cell of scalars costs far more in a MAT file);
            %unpack restores them exactly.
            P = REL;
            for f = PsyRATGammaGateFixture.SummaryFields
                if isfield(P.out,f{1})
                    for s = 1:numel(P.out.(f{1}))
                        c = P.out.(f{1}){s};
                        P.out.(f{1}){s} = reshape([c{:}],size(c));
                    end
                end
            end
        end

        function REL = unpack(P)
            REL = P;
            for f = PsyRATGammaGateFixture.SummaryFields
                if isfield(REL.out,f{1})
                    for s = 1:numel(REL.out.(f{1}))
                        REL.out.(f{1}){s} = num2cell(REL.out.(f{1}){s});
                    end
                end
            end
        end

        function REL = loadDraws(name,varargin)
            file = PsyRATRenewalBattery.drawsFile(name,varargin{:});
            if ~isfile(file)
                error('PsyRATRenewalBattery:missingDraws', ...
                    ['Stored draws %s are absent. Run generate_renewal_battery once ' ...
                    '(see its header) and commit the files it writes.'],file);
            end
            S = load(file,'packed');
            REL = PsyRATRenewalBattery.unpack(S.packed);
        end

        % ------------------------------------------------------------ the battery

        function E = compute(drawsSource,folder,scratch)
            %Every battery entry as rows {name, digest}. DRAWSSOURCE is
            %'saved' (load the stored draws; the test and the generation
            %script, which saves them first) or 'build' (build them). FOLDER
            %is the pin folder ([] for pinFolder()). SCRATCH (unit 9b, round
            %2) is a folder for the serializer's scratch file, never the pin
            %folder: the battery test passes a TemporaryFolderFixture, the
            %generator a scratch folder of its own.
            if nargin < 2
                folder = [];
            end
            folder = PsyRATRenewalBattery.folderOr(folder);
            if nargin < 3 || isempty(scratch) || exist(scratch,'dir') ~= 7 || ...
                    PsyRATRenewalBattery.sameFolder(scratch,folder)
                error('PsyRATRenewalBattery:scratch', ...
                    'compute needs a scratch folder that exists and is not the pin folder.');
            end
            E = cell(0,2);
            %--- emission ---
            S = PsyRATRenewalBattery.EmitScenarios;
            for k = 1:size(S,1)
                [name,analysis,ndim,ngroups] = S{k,:};
                tbl = PsyRATRenewalBattery.inputTable(analysis,ndim,ngroups);
                E(end+1,:) = {[name ':input'],PsyRATRenewalBattery.digest(tbl)}; %#ok<AGROW>
                [code,bytes,stan_data,errid] = PsyRATRenewalBattery.emit(tbl,analysis);
                if ~strcmp(errid,'PsyRAT:emitModelOnly') || isempty(code) || isempty(stan_data)
                    error('PsyRATRenewalBattery:emit', ...
                        'Scenario %s did not emit a program and its data (error %s).',name,errid);
                end
                E(end+1,:) = {[name ':program_text'],PsyRATRenewalBattery.digest(code)}; %#ok<AGROW>
                E(end+1,:) = {[name ':program_file_sha256'],PsyRATRenewalBattery.sha256Bytes(bytes)}; %#ok<AGROW>
                E(end+1,:) = {[name ':stan_data'],PsyRATRenewalBattery.digest(stan_data)}; %#ok<AGROW>
                E(end+1,:) = {[name ':stan_data_file_sha256'], ...
                    PsyRATRenewalBattery.rdumpSha256(stan_data,scratch)}; %#ok<AGROW>
            end
            %--- emission through psyrat_run from the committed CSV ---
            csv = PsyRATRenewalBattery.runCsvFile(folder);
            if ~isfile(csv)
                error('PsyRATRenewalBattery:missingCsv', ...
                    ['The CSV fixture %s is absent. Run generate_renewal_battery once ' ...
                    '(see its header) and commit the files it writes.'],csv);
            end
            fid = fopen(csv,'r');
            csvbytes = fread(fid,Inf,'*uint8')';
            fclose(fid);
            R = PsyRATRenewalBattery.RunScenarios;
            for k = 1:size(R,1)
                [name,analysis] = R{k,:};
                E(end+1,:) = {[name ':csv'],PsyRATRenewalBattery.sha256Bytes(csvbytes)}; %#ok<AGROW>
                [code,stan_data,sargs,errid] = PsyRATRenewalBattery.emitRun(csv,analysis);
                if ~strcmp(errid,'PsyRAT:emitModelOnly') || isempty(code) || isempty(stan_data)
                    error('PsyRATRenewalBattery:emitRun', ...
                        'psyrat_run scenario %s did not emit a program and its data (error %s).', ...
                        name,errid);
                end
                if isempty(sargs)
                    error('PsyRATRenewalBattery:emitArgs', ...
                        ['psyrat_run scenario %s wrote no sampler-argument sidecar. Apply the ' ...
                        'psyrat_computevarcomp hunk of the unit-9 diff (PSYRAT_EMIT_ARGS_FILE).'],name);
                end
                E(end+1,:) = {[name ':program_text'],PsyRATRenewalBattery.digest(code)}; %#ok<AGROW>
                E(end+1,:) = {[name ':stan_data'],PsyRATRenewalBattery.digest(stan_data)}; %#ok<AGROW>
                E(end+1,:) = {[name ':stan_data_file_sha256'], ...
                    PsyRATRenewalBattery.rdumpSha256(stan_data,scratch)}; %#ok<AGROW>
                E(end+1,:) = {[name ':sampler_args'],PsyRATRenewalBattery.digest(sargs)}; %#ok<AGROW>
            end
            %--- stored draws ---
            D = PsyRATRenewalBattery.StoredDraws;
            for k = 1:size(D,1)
                name = D{k,1};
                if strcmp(drawsSource,'build')
                    REL = PsyRATRenewalBattery.buildDraws(name);
                else
                    REL = PsyRATRenewalBattery.loadDraws(name,folder);
                end
                %The stored draws, pinned in their packed form (pack and
                %unpack are exact inverses; digesting the numeric arrays
                %avoids hashing hundreds of thousands of one-element cells).
                E(end+1,:) = {[name ':stored'], ...
                    PsyRATRenewalBattery.digest(PsyRATRenewalBattery.pack(REL))}; %#ok<AGROW>
                E = [E; PsyRATRenewalBattery.outputs(name,REL)]; %#ok<AGROW>
            end
        end

        function E = outputs(name,REL)
            %Seam, gate, summary and sensitivity outputs on stored draws, at
            %fixed selections. Each output is digested whole; the gate's
            %second output (timing) is not part of the record and is not used.
            E = cell(0,2);
            sels = {'default',struct(); ...
                    'ci90_nocc3',struct('CI',0.90,'nocc',3,'reltype',2)};
            for j = 1:size(sels,1)
                tag = sels{j,1};
                sel = sels{j,2};
                %summary with its calculators, at ngrid 3
                sargs = {'ngrid',3};
                for opt = {'CI','nocc','reltype'}
                    if isfield(sel,opt{1})
                        sargs = [sargs {opt{1},sel.(opt{1})}]; %#ok<AGROW>
                    end
                end
                summ = psyrat_dynrel_summary(REL,sargs{:});
                for f = PsyRATRenewalBattery.PresentationFields
                    if isfield(summ,f{1})
                        summ = rmfield(summ,f{1});
                    end
                end
                E(end+1,:) = {sprintf('%s:%s:summary',name,tag),PsyRATRenewalBattery.digest(summ)}; %#ok<AGROW>
                %the per-draw seam, every stratum
                qsel = sel;
                qsel.ngrid = 3;
                Q = psyrat_gamma_difftrt_reported_draws(REL,'all',qsel);
                E(end+1,:) = {sprintf('%s:%s:seam',name,tag),PsyRATRenewalBattery.digest(Q)}; %#ok<AGROW>
                %the gate
                gsel = sel;
                gsel.ngrid = 2;
                G = psyrat_gamma_difftrt_gate(REL,gsel);
                E(end+1,:) = {sprintf('%s:%s:gate',name,tag),PsyRATRenewalBattery.digest(G)}; %#ok<AGROW>
            end
            %Unit 9b (external review u09, finding 6): the gate exactly as fit
            %time calls it, psyrat_gamma_difftrt_gate(RELout,[]) in
            %psyrat_gamma_difftrt_postfit (an empty selection: the policy's
            %defaults and the summary's own grid). Its verdict decides the
            %refit; the two calls above pass struct selections and never
            %reach that path.
            G = psyrat_gamma_difftrt_gate(REL,[]);
            E(end+1,:) = {[name ':fit_call:gate'],PsyRATRenewalBattery.digest(G)};
            %the sensitivity record of every stratum and its table at the
            %default selection
            recs = psyrat_gamma_difftrt_sensitivity(REL,'all');
            E(end+1,:) = {[name ':sensitivity_record'],PsyRATRenewalBattery.digest(recs)};
            for s = 1:numel(recs)
                T = psyrat_gamma_difftrt_sensitivity_table(REL,s,[],recs(s));
                E(end+1,:) = {sprintf('%s:sensitivity_table:stratum%d',name,s), ...
                    PsyRATRenewalBattery.digest(T)}; %#ok<AGROW>
            end
        end

        % ------------------------------------------------------------ self-manifest

        function M = manifestRows(folder)
            %The self-manifest as it stands now: rows {kind, path, sha256},
            %'code' rows for ManifestCode (paths from the repository root),
            %then 'pin' rows for pinFileNames (paths in FOLDER). An unreadable
            %or absent file has sha256 ''.
            root = PsyRATRenewalBattery.repoRoot();
            code = PsyRATRenewalBattery.ManifestCode;
            pins = PsyRATRenewalBattery.pinFileNames();
            M = cell(numel(code) + numel(pins),3);
            for k = 1:numel(code)
                M(k,:) = {'code',code{k}, ...
                    PsyRATRenewalBattery.sha256File(fullfile(root,code{k}))};
            end
            for k = 1:numel(pins)
                M(numel(code) + k,:) = {'pin',pins{k}, ...
                    PsyRATRenewalBattery.sha256File(fullfile(folder,pins{k}))};
            end
        end

        function hex = writeManifest(M,file)
            %Write the self-manifest and return its own SHA-256 (the value
            %the freeze record carries).
            if any(cellfun(@isempty,M(:,3)))
                error('PsyRATRenewalBattery:manifest', ...
                    'A file of the self-manifest could not be read: %s.', ...
                    strjoin(reshape(M(cellfun(@isempty,M(:,3)),2),1,[]),', '));
            end
            fid = fopen(file,'w');
            if fid < 0
                error('PsyRATRenewalBattery:write','Cannot write %s.',file);
            end
            closer = onCleanup(@() fclose(fid));
            fprintf(fid,'# Self-manifest of the renewal battery of the Gamma 15/16 certificate (schema %d).\n', ...
                PsyRATRenewalBattery.Schema);
            fprintf(fid,'# Written by generate_renewal_battery.m; do not edit by hand.\n');
            for k = 1:size(M,1)
                fprintf(fid,'%s\t%s\t%s\n',M{k,1},M{k,2},M{k,3});
            end
            clear closer
            hex = PsyRATRenewalBattery.sha256File(file);
        end

        function M = readManifest(file)
            %Rows {kind, path, sha256} of a self-manifest.
            M = cell(0,3);
            lines = regexp(fileread(file),'\r?\n','split');
            for k = 1:numel(lines)
                ln = lines{k};
                if isempty(ln) || ln(1) == '#'
                    continue
                end
                parts = regexp(ln,'\t','split');
                if numel(parts) ~= 3
                    error('PsyRATRenewalBattery:manifest','Malformed line %d of %s.',k,file);
                end
                M(end+1,:) = parts; %#ok<AGROW>
            end
        end

        function [differ,missing,extra] = compareManifest(recorded,now)
            %Paths whose hash differs (or is unreadable now), paths the
            %recorded manifest lacks, and recorded paths no longer expected.
            key = @(M) strcat(M(:,1),':',M(:,2));
            kr = key(recorded);
            kn = key(now);
            missing = setdiff(kn,kr);
            extra = setdiff(kr,kn);
            differ = {};
            for k = 1:numel(kn)
                j = find(strcmp(kr,kn{k}),1);
                if ~isempty(j) && (isempty(now{k,3}) || ~strcmp(recorded{j,3},now{k,3}))
                    differ{end+1} = kn{k}; %#ok<AGROW>
                end
            end
        end

        % ------------------------------------------------------------ entry names

        function names = definitionEntryNames()
            %The entry names the battery computes, derived from its definition
            %(the sensitivity-table entries, one per stratum, are left out:
            %their number depends on the stored draws).
            names = {};
            R = PsyRATRenewalBattery.RunScenarios;
            for k = 1:size(R,1)
                for kind = {'csv','program_text','stan_data','stan_data_file_sha256','sampler_args'}
                    names{end+1,1} = [R{k,1} ':' kind{1}]; %#ok<AGROW>
                end
            end
            S = PsyRATRenewalBattery.EmitScenarios;
            for k = 1:size(S,1)
                for kind = {'input','program_text','program_file_sha256','stan_data', ...
                        'stan_data_file_sha256'}
                    names{end+1,1} = [S{k,1} ':' kind{1}]; %#ok<AGROW>
                end
            end
            D = PsyRATRenewalBattery.StoredDraws(:,1);
            for k = 1:numel(D)
                names{end+1,1} = [D{k} ':stored']; %#ok<AGROW>
                for tag = {'default','ci90_nocc3'}
                    for kind = {'summary','seam','gate'}
                        names{end+1,1} = sprintf('%s:%s:%s',D{k},tag{1},kind{1}); %#ok<AGROW>
                    end
                end
                names{end+1,1} = [D{k} ':sensitivity_record']; %#ok<AGROW>
                names{end+1,1} = [D{k} ':fit_call:gate']; %#ok<AGROW>
            end
        end

        % ------------------------------------------------------------ pinned file

        function writePinned(E,file)
            fid = fopen(file,'w');
            if fid < 0
                error('PsyRATRenewalBattery:write','Cannot write %s.',file);
            end
            closer = onCleanup(@() fclose(fid));
            fprintf(fid,'# Renewal battery of the Gamma 15/16 certificate (schema %d).\n', ...
                PsyRATRenewalBattery.Schema);
            fprintf(fid,'# Written by generate_renewal_battery.m; do not edit by hand.\n');
            fprintf(fid,'# MATLAB %s on %s.\n',version,computer);
            for k = 1:size(E,1)
                fprintf(fid,'%s\t%s\n',E{k,1},E{k,2});
            end
            clear closer
        end

        function [E,meta] = readPinned(file)
            %Rows {name, digest}; META holds the comment lines.
            E = cell(0,2);
            meta = {};
            content = fileread(file);
            lines = regexp(content,'\r?\n','split');
            for k = 1:numel(lines)
                ln = lines{k};
                if isempty(ln)
                    continue
                end
                if ln(1) == '#'
                    meta{end+1} = ln; %#ok<AGROW>
                    continue
                end
                parts = regexp(ln,'\t','split');
                if numel(parts) ~= 2
                    error('PsyRATRenewalBattery:pinned','Malformed line %d of %s.',k,file);
                end
                E(end+1,:) = parts; %#ok<AGROW>
            end
        end
    end
end
