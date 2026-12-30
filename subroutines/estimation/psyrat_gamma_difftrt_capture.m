function out = psyrat_gamma_difftrt_capture(out,fit,i)
%PSYRAT_GAMMA_DIFFTRT_CAPTURE Record draw order, sampler diagnostics and design counts.
%   OUT = PSYRAT_GAMMA_DIFFTRT_CAPTURE(OUT,FIT,I) is called once per stratum I
%   inside the Gamma 15/16 fit loop of psyrat_computevarcomp, after the
%   existing draws (including b and b_sigma) have been extracted into OUT
%   (REL.out) and before the next stratum's fit overwrites the chain CSV
%   files. It adds per-stratum records that a later convergence-and-precision
%   gate needs and that the existing extraction discards:
%
%     out.draw_index{i}            how stored draws map back to chains
%     out.sampler_diag{i}          iterations-by-chains sampler columns,
%                                  sampler arguments, per-chain elapsed time
%     out.r_occ{i}                 occasion effects, permuted like every
%                                  other stored field (draws-by-NOCC-by-2)
%     out.joint_log_lik{i}         draws-by-1, permuted (when emitted)
%     out.joint_log_lik_event{i}   draws-by-2, permuted (when emitted)
%     out.r_occ_reason{i}, out.joint_log_lik_reason{i},
%     out.joint_log_lik_event_reason{i}
%                                  '' when the companion field was captured,
%                                  otherwise a machine-readable reason
%     out.gamma_difftrt_design{i}  NSUB, NOCC, NOBS, NOID from the Stan data
%     out.gamma_difftrt_record{i}  what the optional recording hook did
%
%   Each field is a 1-by-S cell row, the layout of the existing per-stratum
%   REL.out fields. Entries 1..I-1 already present are preserved; calling for
%   stratum I when entries are missing pads them with explicit unavailable
%   records (reason 'not_captured', data fields []). Calling twice for the
%   same I replaces entry I of these fields only.
%
%   GUARANTEES
%   - Read-only on FIT and on every field of OUT that existed before the
%     call. Only the ten fields above are created or extended. If one of
%     those names already exists and is not a cell, it is left untouched and
%     that record is skipped with a warning (psyrat:gammaDiffTrt:captureFieldConflict).
%   - Never throws. Any failure becomes an explicit unavailable record with a
%     machine-readable reason, because a capture problem must degrade the
%     later qualification, not destroy a completed fit. If even storing fails,
%     OUT is returned exactly as received. A missing, nonpositive or
%     noninteger I returns OUT unchanged with a warning
%     (psyrat:gammaDiffTrt:captureBadIndex).
%   - Restores the global random stream on every exit path, including when
%     an inner call errors: rng is read on entry and rng(saved) is called on
%     exit. That restores what rng reports (generator type, seed and state of
%     the global stream); other properties of a custom global RandStream are
%     not part of it. MatlabStan's permute_index getter does the same
%     save-and-restore on every permuted extract (mcmc.m:74-80).
%   - Stores only plain numeric arrays, logicals, chars, cellstrs and structs:
%     no handles and no num2cell.
%   - Stores no absolute paths and no time of day under REL.out: chain files
%     and the recording file are stored by base name. Error text kept in
%     'detail' fields has the chain-file folders, the current folder, the
%     temporary folder and the home folder replaced by '<chain_dir>',
%     '<pwd>', '<tempdir>' and '~' (case-insensitively, and in both the
%     '/private'-resolved and unresolved macOS forms), and any absolute path
%     still left (POSIX, Windows drive or UNC) reduced to its base name.
%     Elapsed seconds are durations, not clock times.
%
%   THE FIT-OBJECT SURFACE. Every access to FIT is one of these, so a test
%   double that implements exactly this set exercises every path
%   (tests/helpers/PsyRATFakeGammaFit.m). Line numbers refer to the bundled
%   bundled_dependents/MatlabStan-2.15.1.0 sources.
%     F1  sim = fit.sim                       StanFit.m:137-143 (the mcmc handle)
%     F2  sim.names                           mcmc.m:63-69
%     F3  sim.permute_index                   mcmc.m:71-84
%     F4  sim.user_data                       mcmc.m:18-20, set at StanFit.m:265
%                                             from read_stan_csv.m:16-35
%     F5  fit.extract('pars',NAMES)           StanFit.m:145-161 -> mcmc.m:174-193
%     F6  fit.extract('pars',NAMES,'permuted',false)
%                                             StanFit.m:145-161 -> mcmc.m:213
%     F7  fit.output_file                     StanFit.m:26, 78-79 (full CSV paths)
%     F8  fit.model, then .params, .init, .chains, .threads_per_chain, .data
%                                             StanModel.m:148-151, 163 (params is
%                                             Hidden with public get; storeconv in
%                                             psyrat_computevarcomp already reads
%                                             fit.model.params.data.file),
%                                             contents per +mstan/stan_params.m:15-23, 68-81
%   Capture also reads OUT.b{I} and OUT.b_sigma{I} (read-only). Nothing else
%   is read, and no method that changes FIT is called.
%
%   DRAW INDEX (out.draw_index{i}). Fields: schema (2), stratum (I), nchains,
%   niter (scalar when every chain has the same length, else the per-chain
%   vector), niter_expected (ceil(num_samples/thin), the count MatlabStan
%   expects, StanFit.m:254; NaN when unknown), perm (uint32 column),
%   verified, source ('mcmc.permute_index'), order_fields ({'b','b_sigma'}),
%   order_tied_rows ([b b_sigma combined]), order_distinct_rows, fingerprint,
%   fingerprint_source ('out.b'), available, reason, detail.
%     perm satisfies stored(k,:) = concat(perm(k),:), where concat stacks
%     chain 1, then chain 2, and so on, each in iteration order. That is
%     MatlabStan's permuted extract (mcmc.m:178-192).
%     VERIFICATION (not circular). perm is read from sim.permute_index; the
%     check compares it with draws the estimation code had ALREADY STORED
%     before capture ran: for b and b_sigma, OUT.{b,b_sigma}{I} (num2cell of
%     the permuted extract) must equal concat(perm,:) built from the
%     non-permuted per-chain extract, exactly (isequaln). The stored arrays
%     are not recomputed through permute_index, so a stored order that
%     differs from perm fails the check.
%     TIES. NUTS can return the same position on consecutive iterations, so
%     stored parameter rows can repeat; a permutation that only swaps
%     identical rows cannot be detected by any comparison of values (and
%     reorders nothing that depends on the position alone). order_tied_rows
%     counts rows whose value occurs more than once, for b, for b_sigma and
%     for the two together; order_distinct_rows is the number of rows whose
%     combined [b b_sigma] value is unique. With zero distinct rows the check
%     carries no information about order and verified is false
%     ('stored_order_uninformative').
%     BINDING. stratum and fingerprint (computed by
%     psyrat_gamma_difftrt_chainorder from OUT.b{I}) tie the record to the
%     b draws of stratum I it was verified against: chainorder refuses the
%     record with any other stratum number or any other b. They do not tie
%     the record to the array being reordered; the low-level chainorder
%     accepts another stratum's array if the caller passes it with this
%     record and this b. psyrat_gamma_difftrt_chainorder_field is the only
%     route that fetches the array, the record and b from the same stratum.
%     AVAILABLE is true only when verified is true AND the chains have equal
%     lengths AND every chain has niter_expected draws (a run truncated to
%     equal lengths, for example by SIGTERM, exit 143, must not qualify:
%     'truncated_chains'; an unknown niter_expected gives
%     'niter_expected_unknown') AND nothing else went wrong. When available
%     is false nothing downstream may treat chain order as known; use
%     psyrat_gamma_difftrt_chainorder_field, which enforces that.
%
%   SAMPLER DIAGNOSTICS (out.sampler_diag{i}). Iterations-by-chains doubles
%   divergent, treedepth, energy, n_leapfrog, stepsize, accept_stat, lp
%   (from the columns divergent__, treedepth__, energy__, n_leapfrog__,
%   stepsize__, accept_stat__, lp__, taken non-permuted so each column is
%   one chain in iteration order; lp is the log density, for a descriptive
%   run-length check of repeated positions); stepsize_adapted (1-by-C, the constant value of each
%   chain's stepsize__ column, NaN if not constant); nchains; niter;
%   args, the sampler arguments MatlabStan passed (adapt_delta,
%   max_treedepth, num_warmup, num_samples, thin, seed, init, nchains,
%   num_threads, threads_per_chain_requested, metric), each [] when it could
%   not be read and then listed in args_missing; args_echo, a cross-check of
%   args against the argument echo CmdStan wrote into each chain's header
%   (see below; it also records, per chain, the echoed stan_version,
%   stanc_version and stancflags for the fit certificate); cmdstan_build, the
%   SHA-256 of make/local and bin/stanc of the CmdStan home the fit used
%   (fit.model.stan_home; the path itself is not stored); warmup_seconds and
%   sampling_seconds (1-by-number of chain
%   files), NaN when not trustworthy, with the reason in timing_reasons;
%   chain_files (base names only); chain_file_bytes; available; reasons;
%   detail.
%     available is true when all seven columns are present with equal chain
%     lengths and the chains are not truncated. Missing arguments, echo
%     disagreements and timing problems are listed in reasons but do not
%     change available.
%     ARGUMENT ECHO. MatlabStan builds the command line with num2str and
%     drops any branch it cannot format without a message
%     (+mstan/parse_stan_params.m:42-52), so the arguments it holds are not
%     proof of what CmdStan used. CmdStan echoes its arguments as
%     '# key = value' comment lines at the top of each CSV, which MatlabStan
%     keeps in sim.user_data{c}. args_echo.chain_id holds each chain's echoed
%     id, args_echo.mismatches lists '<arg>:chain<c>' wherever the echoed
%     value differs from args (reason 'sampler_args_echo_mismatch'), and
%     args_echo.absent lists arguments the echo did not contain.
%     TIMING. The timing block is written by Stan's
%     mcmc_writer::write_timing (CmdStan 2.38.0:
%     stan/src/stan/services/util/mcmc_writer.hpp:198-216, called from
%     stan/src/stan/services/util/run_adaptive_sampler.hpp:102) through a
%     writer whose comment prefix is '# ' (src/cmdstan/command.hpp:231-232).
%     It reads, at the end of the file:
%         #
%         #  Elapsed Time: <w> seconds (Warm-up)
%         #                <s> seconds (Sampling)
%         #                <t> seconds (Total)
%         #
%     with each number printed by a default std::stringstream (six
%     significant digits, scientific notation for large values; the draws
%     themselves use sig_figs, default 8 in 2.38.0). Before the tail is
%     trusted, the head of the file is compared with sim.user_data{c}, the
%     header MatlabStan read when it loaded the chain; the chain files share
%     fixed names (output-<k>.csv) in a folder other runs may use, so a
%     different header means the file was replaced ('chain_file_replaced').
%     No header to compare against gives 'chain_header_unavailable'. Only
%     the last 4096 bytes are read for the timing block (fseek from the
%     end); a chain file can be hundreds of megabytes. The block must be the
%     three consecutive lines above, appear once, be followed only by
%     comment or blank lines, and satisfy w + s = t within the six-digit
%     rounding of the three numbers.
%
%   r_occ AND joint_log_lik. Taken with the permuted extract, so row k is
%   the same draw as row k of every other stored field. r_occ is declared
%   matrix[NOCC,2] in the program, so it is draws-by-NOCC-by-2. The joint
%   log-likelihood quantities do not exist in programs emitted before they
%   were added; their absence is the recorded reason 'absent_in_program'.
%
%   DESIGN COUNTS (out.gamma_difftrt_design{i}). NSUB (persons), NOCC
%   (occasions), NOBS (observations) and NOID (observed person-by-occasion
%   cells), read from fit.model.data, the struct MatlabStan wrote to the
%   CmdStan data file. Data-block names as in
%   tests/golden/stan/dynrel_gamma_ls_diff_sserr_trt_onefacet.stan.
%
%   RECORDING HOOK (development only). When the environment variable
%   PSYRAT_GAMMA_DIFFTRT_RECORD_DIR names an existing directory, a MAT-file
%   per call is written there holding stan_data (fit.model.data),
%   sampler_args, sampler_args_missing, cmdstan_params (fit.model.params,
%   which includes any sampler overrides already merged into the control
%   struct) and record_info (which, being outside REL.out, keeps full chain
%   file paths and a creation time). The name is
%   gamma_difftrt_record_stratum<III>_<NNNN>.mat with the first free counter,
%   so strata and refits never overwrite one another. The run is never
%   stopped or altered. A set but nonexistent directory gives reason
%   'directory_missing' and the run goes on.
%
%   See also PSYRAT_GAMMA_DIFFTRT_CHAINORDER_FIELD, PSYRAT_GAMMA_DIFFTRT_WAIT.

% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

%Guard short calls so the function still never throws.
if nargin < 1
    out = [];
end
if nargin < 2
    fit = [];
end
if nargin < 3
    i = [];
end
out_in = out;   %the exact input, returned if anything goes wrong while storing

%Save the caller's random stream before anything else runs.
saved_rng = [];
try
    saved_rng = rng;
catch
    %rng unavailable is not expected; then there is nothing to restore.
end

try
    if ~(isnumeric(i) && isscalar(i) && isreal(i) && isfinite(i) && ...
            i >= 1 && i == round(i))
        out = out_in;
        local_warn('psyrat:gammaDiffTrt:captureBadIndex', ...
            'Gamma 15/16 capture was called with an invalid stratum index; nothing was recorded.');
    else
        rec = local_capture(out_in,fit,i);
        out = local_store(out_in,rec,i);
    end
catch err
    %local_capture is itself fail-soft, so this is a last line of defense:
    %record the failure if storing still works, else return OUT untouched.
    try
        rec = local_unavailable_all(['error:' local_id(err)],local_sanitize(err.message,{}));
        out = local_store(out_in,rec,i);
    catch
        out = out_in;
    end
end

%Restore the random stream on every path (normal, error, bad index).
if ~isempty(saved_rng)
    try
        rng(saved_rng);
    catch
    end
end
end

% =========================================================================
% Capture of one stratum
% =========================================================================

function rec = local_capture(out,fit,i)
%Build the ten per-stratum records. Each block has its own try/catch, so a
%failure in one leaves the others intact.

DIAG = {'divergent','divergent__'; 'treedepth','treedepth__'; ...
    'energy','energy__'; 'n_leapfrog','n_leapfrog__'; ...
    'stepsize','stepsize__'; 'accept_stat','accept_stat__'; 'lp','lp__'};
ORDER = {'b','b_sigma'};   %stored before capture runs; the order check uses them

rec = local_unavailable_all('','');

%--- A. The mcmc object, its stored names and chain headers (F1, F2, F4). --
sim = [];
names = {};
names_reason = '';
names_detail = '';
try
    sim = fit.sim;
    if isempty(sim)
        %StanFit.get.sim returns [] unless every chain exited cleanly.
        names_reason = 'sim_unavailable';
    else
        names = sim.names;
        if ~iscellstr(names) %#ok<ISCLSTR>
            names = {};
            names_reason = 'sim_names_unavailable';
        else
            names = names(:)';
        end
    end
catch err
    names_reason = ['sim_unavailable:' local_id(err)];
    names_detail = err.message;
end
have_names = isempty(names_reason);
%Chain file paths (F7), read here so that their folders (the CmdStan
%working folder, wherever it is) can be removed from every 'detail' text.
files = {};
files_reason = '';
files_detail = '';
try
    files = fit.output_file;
    if ischar(files) || (isstring(files) && isscalar(files))
        files = cellstr(files);
    end
    if ~iscell(files)
        files = {};
        files_reason = 'output_file_unavailable';
    end
catch err
    files = {};
    files_reason = ['output_file_unavailable:' local_id(err)];
    files_detail = err.message;
end
files = files(:)';
roots = local_file_dirs(files);
headers = {};   %headers{c}: the header text MatlabStan read for chain c
if have_names
    try
        headers = sim.user_data;
        if ~iscell(headers)
            headers = {};
        end
    catch
        headers = {};
    end
end

%--- B. One non-permuted extract of the order fields and sampler columns. --
%Each element chains(c) holds chain c in iteration order (mcmc.m:213), F6.
want = [ORDER,DIAG(:,2)'];   %lp__ is among the DIAG columns
present = want(ismember(want,names));
chains = [];
chains_reason = '';
chains_detail = '';
if have_names && ~isempty(present)
    try
        chains = fit.extract('pars',present,'permuted',false);
        if ~isstruct(chains) || isempty(chains)
            chains = [];
            chains_reason = 'nonpermuted_extract_empty';
        end
    catch err
        chains = [];
        chains_reason = ['nonpermuted_extract_failed:' local_id(err)];
        chains_detail = err.message;
    end
end

%Per-chain lengths, required to agree across every extracted column.
nchains = NaN;
niter_c = [];
lengths_reason = '';
if ~isempty(chains)
    nchains = numel(chains);
    try
        L = zeros(numel(present),nchains);
        for k = 1:numel(present)
            for c = 1:nchains
                L(k,c) = size(chains(c).(present{k}),1);
            end
        end
        if any(any(L ~= L(1,:)))
            lengths_reason = 'inconsistent_chain_lengths';
        end
        niter_c = L(1,:);
    catch err
        lengths_reason = ['chain_lengths_unreadable:' local_id(err)];
        chains_detail = err.message;
    end
end
equal_lengths = ~isempty(niter_c) && all(niter_c == niter_c(1));
ntotal = NaN;
if ~isempty(niter_c)
    ntotal = sum(niter_c);
end

%--- C. Sampler arguments from the model object (F8). --------------------
model = [];
model_reason = '';
model_detail = '';
try
    model = fit.model;
catch err
    model_reason = ['model_unavailable:' local_id(err)];
    model_detail = err.message;
end
[args,args_missing,params,params_ok] = local_args(model);
niter_expected = NaN;
if isnumeric(args.num_samples) && isscalar(args.num_samples) && ...
        isnumeric(args.thin) && isscalar(args.thin) && args.thin > 0
    niter_expected = ceil(double(args.num_samples)/double(args.thin));
end
%A run cut short with equal lengths (all chains stopped together) is not
%a complete run, whatever its chain order.
truncated = ~isempty(niter_c) && isfinite(niter_expected) && ...
    any(niter_c ~= niter_expected);

%--- D. Draw index (F3, plus the stored b and b_sigma). -------------------
di = rec.draw_index;
di.stratum = i;
di.niter_expected = niter_expected;
reasons = {};
details = {};
if ~have_names
    reasons{end+1} = names_reason;
    details{end+1} = names_detail;
else
    for f = ORDER
        if ~ismember(f{1},names)
            reasons{end+1} = ['missing_order_field:' f{1}]; %#ok<AGROW>
        end
    end
end
if ~isempty(chains_reason)
    reasons{end+1} = chains_reason;
    details{end+1} = chains_detail;
end
if ~isempty(lengths_reason)
    reasons{end+1} = lengths_reason;
end
%The draws the estimation code stored before this call.
stored = struct();
stored_ok = true;
for f = ORDER
    [A,why] = local_stored(out,f{1},i);
    stored.(f{1}) = A;
    if ~isempty(why)
        reasons{end+1} = why; %#ok<AGROW>
        stored_ok = false;
    end
end
perm = [];
if ~isempty(niter_c)
    di.nchains = nchains;
    if equal_lengths
        di.niter = niter_c(1);
    else
        di.niter = niter_c;
        reasons{end+1} = 'unequal_chain_lengths';
    end
    if ntotal == 0
        reasons{end+1} = 'no_draws';
    end
    if ~isfinite(niter_expected)
        reasons{end+1} = 'niter_expected_unknown';
    elseif truncated
        reasons{end+1} = 'truncated_chains';
    end
    %Read the permutation MatlabStan applied in every permuted extract.
    try
        p = sim.permute_index;
        p = double(p(:));
        if numel(p) ~= ntotal
            reasons{end+1} = 'perm_length_mismatch';
        elseif ~isequal(sort(p),(1:ntotal)')
            reasons{end+1} = 'perm_not_a_permutation';
        else
            perm = p;
            di.perm = uint32(p);
        end
    catch err
        reasons{end+1} = ['permute_index_unavailable:' local_id(err)];
        details{end+1} = err.message;
    end
end
%Verification against the stored draws: stored == concat(perm,:), exactly.
if ~isempty(perm) && stored_ok && all(ismember(ORDER,present)) && ...
        isempty(lengths_reason)
    try
        verified = true;
        for f = ORDER
            concat = cat(1,chains.(f{1}));
            concat = reshape(concat,size(concat,1),[]);
            if ~isequal(size(stored.(f{1})),size(concat))
                verified = false;
                reasons{end+1} = ['stored_field_malformed:' f{1}]; %#ok<AGROW>
            elseif ~isequaln(stored.(f{1}),concat(perm,:))
                verified = false;
                reasons{end+1} = ['stored_order_mismatch:' f{1}]; %#ok<AGROW>
            end
        end
        if verified
            tb = local_tied_rows(stored.b);
            ts = local_tied_rows(stored.b_sigma);
            tc = local_tied_rows([stored.b stored.b_sigma]);
            di.order_tied_rows = [tb ts tc];
            di.order_distinct_rows = ntotal - tc;
            if di.order_distinct_rows == 0
                verified = false;
                reasons{end+1} = 'stored_order_uninformative';
            end
        end
        di.verified = verified;
    catch err
        di.verified = false;
        reasons{end+1} = ['order_check_failed:' local_id(err)];
        details{end+1} = err.message;
    end
end
%Fingerprint of the stored b draws, from the same implementation the
%reader uses (chainorder computes it from the binding before any check).
if stored_ok
    try
        binding = struct('stratum',i);
        binding.order_source = out.b{i};
        [~,~,~,fp] = psyrat_gamma_difftrt_chainorder([],[],binding);
        if isempty(fp)
            reasons{end+1} = 'fingerprint_unavailable';
        else
            di.fingerprint = fp;
        end
    catch err
        reasons{end+1} = ['fingerprint_unavailable:' local_id(err)];
    end
end
di.available = logical(di.verified) && isempty(reasons);
di.reason = local_join(reasons,';');
di.detail = local_sanitize(local_join(details(~cellfun(@isempty,details)),' | '),roots);
if ~di.available && isempty(di.reason)
    di.reason = 'index_unverified';   %e.g. no perm could be formed at all
end
rec.draw_index = di;

%--- E. Sampler diagnostics (non-permuted columns, args, echo, timing). ----
%Two reason lists: creasons concern the seven iteration-by-chain columns and
%decide availability; ireasons are informational (arguments, echo, timing,
%files) and are reported without changing availability.
sd = rec.sampler_diag;
creasons = {};
ireasons = {};
sdetails = {names_detail,chains_detail,model_detail};
if ~have_names
    creasons{end+1} = names_reason;
else
    for k = 1:size(DIAG,1)
        if ~ismember(DIAG{k,2},names)
            creasons{end+1} = ['missing_column:' DIAG{k,2}]; %#ok<AGROW>
        end
    end
end
if ~isempty(chains_reason)
    creasons{end+1} = chains_reason;
end
if ~isempty(lengths_reason)
    creasons{end+1} = lengths_reason;
end
sd.nchains = nchains;
if ~isempty(niter_c)
    if equal_lengths
        sd.niter = niter_c(1);
    else
        sd.niter = niter_c;
        creasons{end+1} = 'unequal_chain_lengths';
    end
    if ntotal == 0
        creasons{end+1} = 'no_draws';
    end
    if truncated
        creasons{end+1} = 'truncated_chains';
    elseif ~isfinite(niter_expected)
        ireasons{end+1} = 'niter_expected_unknown';
    end
end
if ~isempty(chains) && equal_lengths && isempty(lengths_reason)
    n = niter_c(1);
    for k = 1:size(DIAG,1)
        col = DIAG{k,2};
        if ~ismember(col,present)
            continue;
        end
        try
            A = zeros(n,nchains);
            for c = 1:nchains
                v = chains(c).(col);
                if size(v,2) ~= 1 || ~ismatrix(v)
                    error('psyrat:gammaDiffTrt:unexpectedShape', ...
                        'Sampler column %s is not one value per iteration.',col);
                end
                A(:,c) = double(v);
            end
            sd.(DIAG{k,1}) = A;
        catch err
            creasons{end+1} = ['column_unreadable:' col ':' local_id(err)]; %#ok<AGROW>
        end
    end
    %Adapted step size: stepsize__ is constant within a chain after warmup
    %(stepsize_jitter is 0 by default, stan_params.m:81).
    if ~isempty(sd.stepsize)
        sd.stepsize_adapted = nan(1,nchains);
        for c = 1:nchains
            v = sd.stepsize(:,c);
            if ~isempty(v) && all(v == v(1))
                sd.stepsize_adapted(c) = v(1);
            end
        end
        if any(isnan(sd.stepsize_adapted))
            ireasons{end+1} = 'stepsize_not_constant';
        end
    end
end
sd.args = args;
sd.args_missing = args_missing;
if ~isempty(model_reason)
    ireasons{end+1} = model_reason;
end
%Argument echo cross-check, from the headers MatlabStan read.
necho = numel(headers);
if isfinite(nchains)
    necho = nchains;
end
sd.args_echo = local_echo_check(args,headers,necho);
%Unit 9: the build of the CmdStan home that compiled and ran this stratum.
sd.cmdstan_build = local_cmdstan_build(fit);
if ~isempty(sd.args_echo.mismatches)
    ireasons{end+1} = 'sampler_args_echo_mismatch';
end
if ~any(sd.args_echo.checked)
    ireasons{end+1} = 'sampler_args_echo_unavailable';
end
%Availability rests on the seven columns only (see the header): every one
%must have been filled, and no column-level reason may be on record.
cols_ok = true;
for k = 1:size(DIAG,1)
    if isempty(sd.(DIAG{k,1}))
        cols_ok = false;
    end
end
%Per-chain elapsed time from the end of each chain CSV (F7), after the
%head of the file has been matched to the header MatlabStan read. FILES
%was read in section A.
if ~isempty(files_reason)
    ireasons{end+1} = files_reason;
end
if ~isempty(files_detail)
    sdetails{end+1} = files_detail;
end
nf = numel(files);
if nf == 0
    nt = 0;
    if isfinite(nchains)
        nt = nchains;
    end
    sd.warmup_seconds = nan(1,nt);
    sd.sampling_seconds = nan(1,nt);
    sd.timing_reasons = repmat({'no_chain_files'},1,nt);
    sd.chain_file_bytes = nan(1,nt);
else
    if isfinite(nchains) && nf ~= nchains
        ireasons{end+1} = 'chain_file_count_mismatch';
    end
    sd.warmup_seconds = nan(1,nf);
    sd.sampling_seconds = nan(1,nf);
    sd.timing_reasons = cell(1,nf);
    sd.chain_file_bytes = nan(1,nf);
    sd.chain_files = cell(1,nf);
    for c = 1:nf
        hdr = [];
        if c <= numel(headers) && ischar(headers{c})
            hdr = headers{c};
        end
        [w,s,why,nb] = local_parse_timing(files{c},hdr);
        sd.warmup_seconds(c) = w;
        sd.sampling_seconds(c) = s;
        sd.timing_reasons{c} = why;
        sd.chain_file_bytes(c) = nb;
        sd.chain_files{c} = local_basename(files{c});
    end
end
sd.available = cols_ok && isempty(creasons);
sd.reasons = [creasons ireasons];
sd.detail = local_sanitize(local_join(sdetails(~cellfun(@isempty,sdetails)),' | '),roots);
rec.sampler_diag = sd;

%--- F. Design counts from the Stan data (F8). ---------------------------
dz = rec.gamma_difftrt_design;
data = [];
data_ok = false;
if isempty(model_reason)
    [data,data_ok] = local_path(model,{'data'});
end
if ~isempty(model_reason)
    dz.reason = model_reason;
elseif ~data_ok
    dz.reason = 'model_data_unavailable';
elseif ~isstruct(data) || ~isscalar(data)
    %MatlabStan stores the string 'from file' when given a data file name.
    dz.reason = 'data_not_in_memory';
else
    dmissing = {};
    for f = {'NSUB','NOCC','NOBS','NOID'}
        if isfield(data,f{1}) && isnumeric(data.(f{1})) && isscalar(data.(f{1})) ...
                && isreal(data.(f{1})) && isfinite(data.(f{1}))
            dz.(f{1}) = double(data.(f{1}));
        else
            dmissing{end+1} = f{1}; %#ok<AGROW>
        end
    end
    dz.missing = dmissing;
    dz.available = isempty(dmissing);
    if dz.available
        dz.reason = '';
    else
        dz.reason = local_join(strcat('missing:',dmissing),';');
    end
end
rec.gamma_difftrt_design = dz;

%--- G. r_occ and the joint log-likelihood quantities (F5). ---------------
%Expected trailing sizes after the draw dimension: r_occ is matrix[NOCC,2],
%joint_log_lik a scalar, joint_log_lik_event a vector[2].
nocc = dz.NOCC;   %NaN when unknown; then only the draw count and the 2 are checked
extra = {'r_occ','joint_log_lik','joint_log_lik_event'};
for k = 1:numel(extra)
    name = extra{k};
    value = [];
    why = '';
    if ~have_names
        why = 'names_unavailable';
    elseif ~ismember(name,names)
        why = 'absent_in_program';
    else
        try
            got = fit.extract('pars',name);
            value = got.(name);
            if ~isnumeric(value)
                why = 'unexpected_type';
            elseif isfinite(ntotal) && size(value,1) ~= ntotal
                why = 'draw_count_mismatch';
            else
                switch name
                    case 'r_occ'
                        shape_ok = ndims(value) == 3 && size(value,3) == 2 && ...
                            (isnan(nocc) || size(value,2) == nocc);
                    case 'joint_log_lik'
                        shape_ok = ismatrix(value) && size(value,2) == 1;
                    otherwise
                        shape_ok = ismatrix(value) && size(value,2) == 2;
                end
                if ~shape_ok
                    why = 'unexpected_shape';
                end
            end
            if ~isempty(why)
                value = [];
            else
                value = double(value);
            end
        catch err
            value = [];
            why = ['extract_failed:' local_id(err)];
        end
    end
    rec.(name) = value;
    rec.([name '_reason']) = why;
end

%--- H. Optional recording hook (development only). ------------------------
rec.gamma_difftrt_record = local_record(i,data,data_ok,args,args_missing, ...
    params,params_ok,files);
end

% =========================================================================
% Stored draws used by the order check
% =========================================================================

function [A,why] = local_stored(out,f,i)
%OUT.(f){i} as a numeric draws-by-K matrix, or [] with a reason.
A = [];
why = '';
if ~isstruct(out) || ~isscalar(out) || ~isfield(out,f) || ~iscell(out.(f)) ...
        || numel(out.(f)) < i
    why = ['stored_field_absent:' f];
    return;
end
v = out.(f){i};
try
    if iscell(v)
        v = cell2mat(v);   %the num2cell form psyrat_computevarcomp stores
    end
catch
    why = ['stored_field_malformed:' f];
    return;
end
if ~isnumeric(v) || ~isreal(v) || ~ismatrix(v) || isempty(v)
    why = ['stored_field_malformed:' f];
    return;
end
A = double(v);
end

function n = local_tied_rows(M)
%Number of rows of M whose value occurs in at least one other row.
n = 0;
if isempty(M)
    return;
end
[~,~,g] = unique(M,'rows');
counts = accumarray(g(:),1);
n = sum(counts(g) > 1);
end

% =========================================================================
% Sampler arguments and their CmdStan echo
% =========================================================================

function [args,missing,params,params_ok] = local_args(model)
%Read the sampler arguments MatlabStan passed. fit.model is the StanModel
%copy made when sampling started (StanModel.m:795), after psyrat_run_stan
%merged any user overrides into 'control' (psyrat_apply_sampler_overrides),
%so its params are what parse_stan_params turned into the command line.
%num_threads is present in params only when within-chain threading set more
%than one thread on CmdStan >= 2.28 (configure_threading_params,
%StanModel.m:1035-1048); otherwise it is reported missing, and
%threads_per_chain_requested shows what was asked for.
spec = { ...
    'adapt_delta',                 {'params','sample','adapt','delta'}; ...
    'max_treedepth',               {'params','sample','hmc','nuts','max_depth'}; ...
    'num_warmup',                  {'params','sample','num_warmup'}; ...
    'num_samples',                 {'params','sample','num_samples'}; ...
    'thin',                        {'params','sample','thin'}; ...
    'seed',                        {'params','random','seed'}; ...
    'init',                        {'init'}; ...
    'nchains',                     {'chains'}; ...
    'num_threads',                 {'params','num_threads'}; ...
    'threads_per_chain_requested', {'threads_per_chain'}; ...
    'metric',                      {'params','sample','hmc','metric'}};
args = struct();
missing = {};
for k = 1:size(spec,1)
    [v,ok] = local_path(model,spec{k,2});
    if ok && local_is_plain(v)
        args.(spec{k,1}) = v;
    else
        args.(spec{k,1}) = [];
        missing{end+1} = spec{k,1}; %#ok<AGROW>
    end
end
[params,params_ok] = local_path(model,{'params'});
if params_ok && ~isstruct(params)
    params_ok = false;
end
if ~params_ok
    params = struct();
end
end

function e = local_echo_check(args,headers,nchains)
%Compare args with CmdStan's '# key = value' argument echo in each chain
%header (format as in CmdStan's example output, e.g. CmdStan 2.38.0
%src/test/interface/example_output/div_output_1.csv). Only scalar numeric
%and char arguments are compared; values are compared exactly (numbers via
%str2double), so a value MatlabStan rounded with num2str shows as a mismatch.
MAP = {'adapt_delta','delta'; 'max_treedepth','max_depth'; ...
    'num_warmup','num_warmup'; 'num_samples','num_samples'; 'thin','thin'; ...
    'seed','seed'; 'init','init'; 'metric','metric'; 'num_threads','num_threads'};
e = struct('checked',false(1,nchains),'chain_id',nan(1,nchains), ...
    'mismatches',{{}},'absent',{{}},'stan_version',{repmat({''},1,nchains)}, ...
    'stanc_version',{repmat({''},1,nchains)},'stancflags',{repmat({''},1,nchains)});
for c = 1:nchains
    try
        if c > numel(headers) || ~ischar(headers{c}) || isempty(headers{c})
            continue;
        end
        kv = local_echo_parse(headers{c});
        e.checked(c) = true;
        if isfield(kv,'id')
            e.chain_id(c) = str2double(kv.id);
        end
        %Unit 9 (fit certificate, items cmdstan_version and cmdstan_build):
        %what CmdStan echoed into this chain's header about itself. A chain
        %whose header was read records every key: the version as
        %'major.minor.patch' ('' when not echoed: the certificate is then
        %unavailable), stanc_version as echoed, and stancflags as the
        %'sha256:<hex>' of the echoed text (flags can name the user's folders,
        %and this record stores no path); '<empty>' for an echoed empty value
        %and '<not_echoed>' when the key is absent, for both.
        if all(isfield(kv,{'stan_version_major','stan_version_minor','stan_version_patch'}))
            e.stan_version{c} = sprintf('%s.%s.%s',kv.stan_version_major, ...
                kv.stan_version_minor,kv.stan_version_patch);
        end
        e.stanc_version{c} = local_echo_value(kv,'stanc_version');
        flags = local_echo_value(kv,'stancflags');
        if ~any(strcmp(flags,{'<empty>','<not_echoed>'}))
            flags = ['sha256:' psyrat_hash_struct(flags)];
        end
        e.stancflags{c} = flags;
        for k = 1:size(MAP,1)
            a = args.(MAP{k,1});
            if isempty(a)
                continue;   %nothing recorded to compare
            end
            if ~isfield(kv,MAP{k,2})
                e.absent{end+1} = sprintf('%s:chain%d',MAP{k,1},c);
                continue;
            end
            echoed = kv.(MAP{k,2});
            if (isnumeric(a) || islogical(a)) && isscalar(a)
                same = str2double(echoed) == double(a);
            elseif ischar(a)
                same = strcmp(echoed,a);
            else
                continue;   %e.g. an init struct: not echoed as a value
            end
            if ~same
                e.mismatches{end+1} = sprintf('%s:chain%d',MAP{k,1},c);
            end
        end
    catch
        e.checked(c) = false;
    end
end
end

function v = local_echo_value(kv,key)
%An echoed value as the certificate reads it: the text, '<empty>' for an
%echoed empty value, '<not_echoed>' when the header has no such key.
if ~isfield(kv,key)
    v = '<not_echoed>';
elseif isempty(kv.(key))
    v = '<empty>';
else
    v = kv.(key);
end
end

function b = local_cmdstan_build(fit)
%Unit 9 (fit certificate, item cmdstan_build): the SHA-256 of make/local
%('absent' when there is none) and of bin/stanc (bin/stanc.exe on Windows)
%of the CmdStan home this fit used, fit.model.stan_home (the home
%psyrat_computevarcomp injected into stan(), psyrat_inject_stan_home). The
%home's path is NOT stored: it names the user's folders. Never throws;
%anything unreadable leaves '' and a reason.
b = struct('make_local_sha256','','stanc_sha256','','make_settings_sha256','', ...
    'model_binary_sha256','','reasons',{cell(1,0)});
home = '';
try
    home = fit.model.stan_home;
catch
    home = '';
end
if ~(ischar(home) && ~isempty(home) && exist(home,'dir') == 7)
    b.reasons{end+1} = 'stan_home_unavailable';
    return
end
ml = fullfile(home,'make','local');
if exist(ml,'file') == 2
    try
        b.make_local_sha256 = psyrat_hash_file(ml);
    catch
        b.reasons{end+1} = 'make_local_unreadable';
    end
else
    b.make_local_sha256 = 'absent';
end
st = fullfile(home,'bin','stanc');
if ispc
    st = [st '.exe'];
end
if exist(st,'file') == 2
    try
        b.stanc_sha256 = psyrat_hash_file(st);
    catch
        b.reasons{end+1} = 'stanc_unreadable';
    end
else
    b.reasons{end+1} = 'stanc_missing';
end
%Unit 9b (external review u09, finding 3): the C++ build settings as make
%evaluates them in this home (psyrat_cmdstan_make_settings: compiler,
%compiler version, flags), hashed with the home's path replaced. '' and a
%reason when make cannot be asked; the fit certificate is then withheld.
%It never fails the fit and costs one bounded make call.
try
    %the binary that ran and the program StanModel wrote before compiling it
    %(round 2: the settings count only for a binary compiled in this run)
    model = struct('binary','','program','');
    try
        model.binary = fit.model.model_binary_path;
        model.program = fit.model.model_path;
    catch
        %left empty: the build identity is then unavailable, with a reason
    end
    ms = psyrat_cmdstan_make_settings(home,model);
    b.make_settings_sha256 = ms.sha256;
    b.model_binary_sha256 = ms.binary_sha256;   %informational, not in the digest
    for k = 1:numel(ms.reasons)
        b.reasons{end+1} = ['make_settings:' ms.reasons{k}];
    end
catch err
    b.reasons{end+1} = ['make_settings:make_settings_error:' local_id(err)];
end
end

function kv = local_echo_parse(hdr)
%First occurrence of each '# key = value' line; ' (Default)' is dropped.
kv = struct();
lines = regexp(hdr,'\r?\n','split');
for j = 1:numel(lines)
    tok = regexp(lines{j},'^#\s+([A-Za-z]\w*)\s*=\s*(.*?)\s*$','tokens','once');
    if isempty(tok) || isfield(kv,tok{1})
        continue;
    end
    kv.(tok{1}) = strtrim(regexprep(tok{2},'\s*\(Default\)$',''));
end
end

function [v,ok] = local_path(root,path)
%Follow a chain of property/field names. Works for structs and objects
%alike; any failure (absent name, empty root) means "not found".
v = root;
ok = false;
try
    if isempty(root)
        return;
    end
    for k = 1:numel(path)
        v = v.(path{k});
    end
    ok = true;
catch
    v = [];
    ok = false;
end
end

function tf = local_is_plain(v)
%Plain data that can be stored in a result without carrying handles.
tf = (isnumeric(v) || islogical(v) || ischar(v) || iscellstr(v) || isstruct(v)) ... %#ok<ISCLSTR>
    && ~isobject(v);
end

% =========================================================================
% Chain-file header check and timing block
% =========================================================================

function [w,s,reason,nbytes] = local_parse_timing(file,hdr)
%Parse CmdStan's elapsed-time block from the end of one chain CSV (format
%and source cited in the header), after checking that the file still has
%the header MatlabStan read. Never guesses: any doubt is NaN + reason.
TAIL_BYTES = 4096;
w = NaN;
s = NaN;
reason = '';
nbytes = NaN;
try
    if isstring(file) && isscalar(file)
        file = char(file);
    end
    if ~ischar(file) || isempty(file)
        reason = 'chain_file_name_invalid';
        return;
    end
    if ~isfile(file)
        reason = 'chain_file_missing';
        return;
    end
    if ~ischar(hdr)
        reason = 'chain_header_unavailable';
        return;
    end
    [same,why] = local_header_matches(file,hdr);
    if ~isempty(why)
        reason = why;
        return;
    end
    if ~same
        reason = 'chain_file_replaced';
        return;
    end
    fid = fopen(file,'r');
    if fid < 0
        reason = 'chain_file_unreadable';
        return;
    end
    closer = onCleanup(@() fclose(fid));
    %Seek to the end, step back at most TAIL_BYTES, and read only that.
    fseek(fid,0,'eof');
    nbytes = ftell(fid);
    start = max(0,nbytes - TAIL_BYTES);
    fseek(fid,start,'bof');
    raw = char(fread(fid,[1 Inf],'uint8=>uint8'));   %bytes, no decoding
    clear closer;   %closes the file now
catch err
    reason = ['chain_file_unreadable:' local_id(err)];
    return;
end
lines = regexp(raw,'\r?\n','split');
if start > 0 && ~isempty(lines)
    lines(1) = [];   %the first line of a mid-file window is partial
end
hit = find(~cellfun(@isempty,regexp(lines,'^#\s*Elapsed Time:','once')));
if isempty(hit)
    reason = 'timing_block_absent';
    return;
end
if numel(hit) > 1
    reason = 'timing_block_repeated';
    return;
end
k = hit;
if k + 2 > numel(lines)
    reason = 'timing_block_incomplete';
    return;
end
tw = regexp(lines{k},  '^#\s*Elapsed Time:\s*(\S+)\s+seconds\s+\(Warm-up\)\s*$','tokens','once');
ts = regexp(lines{k+1},'^#\s+(\S+)\s+seconds\s+\(Sampling\)\s*$','tokens','once');
tt = regexp(lines{k+2},'^#\s+(\S+)\s+seconds\s+\(Total\)\s*$','tokens','once');
if isempty(tw) || isempty(ts) || isempty(tt)
    reason = 'timing_block_incomplete';
    return;
end
%Only comment or blank lines may follow the block.
after = lines(k+3:end);
for j = 1:numel(after)
    line = strtrim(after{j});
    if ~isempty(line) && line(1) ~= '#'
        reason = 'content_after_timing_block';
        return;
    end
end
vals = str2double([tw ts tt]);
if ~isreal(vals) || any(~isfinite(vals)) || any(vals < 0)
    reason = 'timing_values_invalid';
    return;
end
%Each number carries at most half a unit in its sixth significant digit.
half_ulp = zeros(1,3);
for j = 1:3
    if vals(j) > 0
        half_ulp(j) = 0.5 * 10^(floor(log10(vals(j))) - 5);
    end
end
if abs(vals(1) + vals(2) - vals(3)) > sum(half_ulp) + 1e-12
    reason = 'timing_total_mismatch';
    return;
end
w = vals(1);
s = vals(2);
end

function [same,why] = local_header_matches(file,hdr)
%Rebuild the header the way read_stan_csv does (read_stan_csv.m:16-35):
%every leading '#' line, and, when warmup was not saved, the four lines
%after the column-name row (the adaptation block), each terminated by a
%newline, read with fgetl as MatlabStan does. The file matches when
%either form equals hdr exactly (the four-line form covers the default
%save_warmup = false; the comment-only form covers save_warmup = true).
same = false;
why = '';
fid = fopen(file,'r');
if fid < 0
    why = 'chain_file_unreadable';
    return;
end
closer = onCleanup(@() fclose(fid));
comments = {};
l = fgetl(fid);
while ischar(l) && ~isempty(l) && l(1) == '#'
    comments{end+1} = l; %#ok<AGROW>
    l = fgetl(fid);
end
if isequal(hdr,sprintf('%s\n',comments{:}))
    same = true;
    return;
end
if ischar(l)   %l is the column-name row
    post = cell(1,4);
    for k = 1:4
        post{k} = fgetl(fid);
        if ~ischar(post{k})
            return;
        end
    end
    same = isequal(hdr,sprintf('%s\n',comments{:},post{:}));
end
clear closer;
end

% =========================================================================
% Recording hook
% =========================================================================

function r = local_record(i,data,data_ok,args,args_missing,params,params_ok,files)
%Write the Stan data and sampler arguments for this stratum when asked.
%Only the base name of the written file goes into REL.out.
r = local_record_template('not_requested');
try
    dirname = strtrim(getenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR'));
    if isempty(dirname)
        return;
    end
    r.requested = true;
    if ~isfolder(dirname)
        r.reason = 'directory_missing';
        return;
    end
    S = struct();
    if data_ok && local_is_plain(data)
        S.stan_data = data;
    else
        S.stan_data = [];
    end
    S.sampler_args = args;
    S.sampler_args_missing = args_missing;
    if params_ok
        S.cmdstan_params = params;
    else
        S.cmdstan_params = [];
    end
    %record_info lives only in the development file, so full paths and a
    %creation time are allowed here (never under REL.out).
    S.record_info = struct('schema',1,'stratum',i, ...
        'created',char(datetime('now','Format','yyyy-MM-dd''T''HH:mm:ss.SSS')), ...
        'chain_files',{files},'matlab_version',version, ...
        'stan_data_available',data_ok && ~isempty(S.stan_data), ...
        'cmdstan_params_available',params_ok);
    %Stratum + first free counter: distinct for every call, no clock time.
    n = 1;
    base = sprintf('gamma_difftrt_record_stratum%03d_%04d.mat',i,n);
    while isfile(fullfile(dirname,base))
        n = n + 1;
        base = sprintf('gamma_difftrt_record_stratum%03d_%04d.mat',i,n);
    end
    save(fullfile(dirname,base),'-struct','S','-v7.3');
    r.written = true;
    r.file = base;
    r.reason = '';
catch err
    r.written = false;
    r.reason = ['write_failed:' local_id(err)];
end
end

% =========================================================================
% Storing into OUT
% =========================================================================

function out = local_store(out,rec,i)
%Append rec's ten records at stratum i, padding any missing earlier strata.
pad = local_unavailable_all('not_captured','');
fields = fieldnames(rec);
for k = 1:numel(fields)
    f = fields{k};
    if isstruct(out) && isfield(out,f)
        cur = out.(f);
        if ~iscell(cur)
            local_warn('psyrat:gammaDiffTrt:captureFieldConflict', ...
                sprintf(['REL.out.%s already exists and is not a cell; it was left ' ...
                'unchanged and this stratum''s %s record was not stored.'],f,f));
            continue;
        end
        cur = reshape(cur,1,[]);
    else
        cur = {};
    end
    for k2 = numel(cur)+1:i-1
        pk = pad.(f);
        if strcmp(f,'draw_index')
            pk.stratum = k2;   %a pad still says which stratum it stands for
        end
        cur{1,k2} = pk;
    end
    cur{1,i} = rec.(f);
    out.(f) = cur;
end
end

function rec = local_unavailable_all(reason,detail)
%One unavailable record per field, all carrying the same reason.
rec = struct();
di = struct('schema',2,'stratum',NaN,'nchains',NaN,'niter',NaN, ...
    'niter_expected',NaN,'perm',zeros(0,1,'uint32'),'verified',false, ...
    'source','mcmc.permute_index','order_fields',{{'b','b_sigma'}}, ...
    'order_tied_rows',nan(1,3),'order_distinct_rows',NaN, ...
    'fingerprint',[],'fingerprint_source','out.b', ...
    'available',false,'reason',reason,'detail',detail);
rec.draw_index = di;

sd = struct();
sd.schema = 1;
sd.available = false;
if isempty(reason)
    sd.reasons = {};
else
    sd.reasons = {reason};
end
sd.detail = detail;
sd.nchains = NaN;
sd.niter = NaN;
sd.divergent = [];
sd.treedepth = [];
sd.energy = [];
sd.n_leapfrog = [];
sd.stepsize = [];
sd.accept_stat = [];
sd.lp = [];
sd.stepsize_adapted = [];
argnames = {'adapt_delta','max_treedepth','num_warmup','num_samples','thin', ...
    'seed','init','nchains','num_threads','threads_per_chain_requested','metric'};
sd.args = cell2struct(cell(numel(argnames),1),argnames,1);
sd.args_missing = argnames;
sd.args_echo = struct('checked',false(1,0),'chain_id',zeros(1,0), ...
    'mismatches',{{}},'absent',{{}},'stan_version',{cell(1,0)}, ...
    'stanc_version',{cell(1,0)},'stancflags',{cell(1,0)});
sd.cmdstan_build = struct('make_local_sha256','','stanc_sha256','', ...
    'make_settings_sha256','','model_binary_sha256','','reasons',{{'not_captured'}});
sd.warmup_seconds = [];
sd.sampling_seconds = [];
sd.timing_reasons = {};
sd.chain_files = {};
sd.chain_file_bytes = [];
sd.source = 'fit.extract(permuted=false); fit.model; sim.user_data; chain CSV head and tail';
rec.sampler_diag = sd;

rec.r_occ = [];
rec.r_occ_reason = reason;
rec.joint_log_lik = [];
rec.joint_log_lik_reason = reason;
rec.joint_log_lik_event = [];
rec.joint_log_lik_event_reason = reason;

rec.gamma_difftrt_design = struct('schema',1,'available',false, ...
    'NSUB',NaN,'NOCC',NaN,'NOBS',NaN,'NOID',NaN, ...
    'missing',{{'NSUB','NOCC','NOBS','NOID'}},'reason',reason, ...
    'source','fit.model.data');

rec.gamma_difftrt_record = local_record_template(reason);
end

function r = local_record_template(reason)
r = struct('schema',1,'requested',false,'written',false,'file','','reason',reason);
end

% =========================================================================
% Small utilities
% =========================================================================

function name = local_basename(file)
%File name and extension only: no directory goes into REL.out.
try
    [~,stem,ext] = fileparts(char(file));
    name = [stem ext];
catch
    name = '';
end
end

function dirs = local_file_dirs(files)
%The distinct folders of the chain files: the CmdStan working folder,
%which may be a run's folder in ~/Desktop/PsyRAT_CmdStan, a user-chosen folder
%anywhere, or the pwd/PsyRAT_CmdStan fallback.
dirs = {};
try
    for k = 1:numel(files)
        d = fileparts(char(files{k}));
        if ~isempty(d)
            dirs{end+1} = d; %#ok<AGROW>
        end
    end
    dirs = unique(dirs);
catch
    dirs = {};
end
end

function msg = local_sanitize(msg,dirs)
%Keep error text for diagnosis, but no local absolute path. Two passes:
% 1. Known roots become labels: the chain-file folders (<chain_dir>), the
%    current folder (<pwd>), the temporary folder (<tempdir>) and the home
%    folder (~). Each root is also tried in its macOS resolved form
%    ('/private' + path, as for /var and /tmp) and its unresolved form, and
%    matching ignores case, because Windows paths and the default macOS
%    file system are case-insensitive. Longer roots are replaced first so a
%    folder inside the home folder keeps its own label.
% 2. Any absolute path still left (POSIX '/a/b/c', a Windows drive path
%    'C:\a\b' or 'C:/a/b', or a UNC path '\\server\share\x') is reduced to
%    its last component, the base name. A path containing spaces is cut at
%    the first space, so only relative fragments of it can remain.
try
    if ~ischar(msg) || isempty(msg)
        msg = '';
        return;
    end
    if nargin < 2 || ~iscell(dirs)
        dirs = {};
    end
    pairs = cell(0,2);
    for k = 1:numel(dirs)
        pairs(end+1,:) = {dirs{k},'<chain_dir>'}; %#ok<AGROW>
    end
    pairs(end+1,:) = {pwd,'<pwd>'};
    pairs(end+1,:) = {tempdir,'<tempdir>'};
    pairs(end+1,:) = {getenv('HOME'),'~'};
    pairs(end+1,:) = {getenv('USERPROFILE'),'~'};
    %Normalize (no trailing separator) and add the /private variants.
    roots = cell(0,2);
    for k = 1:size(pairs,1)
        p = strtrim(char(pairs{k,1}));
        while numel(p) > 1 && any(p(end) == '/\')
            p(end) = [];
        end
        if numel(p) < 2
            continue;
        end
        roots(end+1,:) = {p,pairs{k,2}}; %#ok<AGROW>
        if p(1) == '/' && ~startsWith(p,'/private/')
            roots(end+1,:) = {['/private' p],pairs{k,2}}; %#ok<AGROW>
        elseif startsWith(p,'/private/')
            roots(end+1,:) = {p(9:end),pairs{k,2}}; %#ok<AGROW>
        end
    end
    [~,order] = sort(cellfun(@numel,roots(:,1)),'descend');
    roots = roots(order,:);
    for k = 1:size(roots,1)
        msg = regexprep(msg,regexptranslate('escape',roots{k,1}),roots{k,2},'ignorecase');
    end
    %Pass 2: reduce any remaining absolute path to its base name.
    msg = regexprep(msg,'(?<![\w.~<>\-])/(?:[^\s/''"]+/)+([^\s/''"]*)','$1');
    msg = regexprep(msg,'(?<![\w])[A-Za-z]:[\\/](?:[^\s\\/''"]+[\\/])*([^\s\\/''"]*)','$1');
    msg = regexprep(msg,'(?<![\w\\])\\\\(?:[^\s\\/''"]+\\)+([^\s\\/''"]*)','$1');
catch
    msg = '';
end
end

function s = local_join(c,sep)
%strjoin that returns exactly '' (0-by-0 char) for an empty list, so a
%"no reason" value always compares equal to ''.
if isempty(c)
    s = '';
else
    s = strjoin(reshape(c,1,[]),sep);
end
end

function id = local_id(err)
%Machine-readable error identifier; never empty.
id = err.identifier;
if isempty(id)
    id = 'unidentified';
end
end

function local_warn(id,msg)
%A warning that cannot itself throw (warnings may be set to errors).
try
    warning(id,'%s',msg);
catch
end
end
