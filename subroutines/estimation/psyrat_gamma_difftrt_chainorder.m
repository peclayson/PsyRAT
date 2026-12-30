function [x,ok,reason,fp] = psyrat_gamma_difftrt_chainorder(stored,draw_index,binding)
%PSYRAT_GAMMA_DIFFTRT_CHAINORDER Put stored (permuted) draws back in chain order.
%   Most callers should use PSYRAT_GAMMA_DIFFTRT_CHAINORDER_FIELD(OUT,FIELD,S),
%   which fetches the array, the index record and the binding from the same
%   stratum of a result. This is the low-level form it calls.
%
%   [X,OK,REASON] = PSYRAT_GAMMA_DIFFTRT_CHAINORDER(STORED,DRAW_INDEX,BINDING)
%   takes a draws-by-K array STORED, exactly as a Gamma 15/16 result stores
%   it (the permuted MatlabStan extract), the per-stratum record DRAW_INDEX
%   written by psyrat_gamma_difftrt_capture, and BINDING, a struct with
%     stratum       the stratum number S the caller took STORED from;
%     order_source  REL.out.b{S} from the same result (cell or numeric).
%   It returns X, an iterations-by-chains-by-K array in which X(t,c,:) is
%   iteration t of chain c. For a stored array with more than one trailing
%   dimension (for example r_occ, draws-by-NOCC-by-2), X is
%   iterations-by-chains-by-NOCC-by-2.
%
%   This is the only sanctioned route from stored draws to chain-aware
%   diagnostics (split R-hat, per-chain ESS, E-BFMI pairing, and so on), so it
%   is deliberately strict. It refuses (X = [], OK = false, REASON set) when:
%     - DRAW_INDEX is not a scalar struct with the schema-2 fields;
%     - the index is not available, or not verified by the capture-time
%       check against the stored draws of b and b_sigma;
%     - BINDING is missing or malformed, its stratum differs from the
%       record's stratum, or the fingerprint of BINDING.order_source differs
%       from the fingerprint the record holds. This ties the record to the
%       b draws of the stratum it was made for: it cannot be used with
%       another stratum's b, or with b from another result. It does NOT tie
%       the record to STORED. This function cannot tell where STORED came
%       from, so stratum 2's array passed with stratum 1's record and
%       stratum 1's b is accepted (OK = true) and reordered with the wrong
%       permutation. The caller of this low-level form is responsible for
%       taking STORED from the same stratum as the record and the binding;
%       psyrat_gamma_difftrt_chainorder_field is the only route that fetches
%       the array, the record and b from the same stratum;
%     - the chains have unequal lengths (NITER is not a scalar);
%     - PERM is not a permutation of 1..NCHAINS*NITER;
%     - STORED is not numeric or logical, or its first dimension does not
%       equal NCHAINS*NITER.
%   It never throws; an unexpected internal error is also a refusal, with
%   REASON 'error:<identifier>'.
%
%   [X,OK,REASON,FP] also returns FP, the fingerprint of
%   BINDING.order_source. FP is computed first, from BINDING alone, before
%   any other check, so psyrat_gamma_difftrt_capture can call this function
%   with empty STORED and DRAW_INDEX to obtain the fingerprint it stores;
%   one implementation then serves both the writer and the reader. FP is []
%   when BINDING.order_source is absent, empty or not numeric.
%
%   THE FINGERPRINT. FP = [numel rows h1 h2], where h1 and h2 are two
%   polynomial hashes (moduli 2^31-1 and 1e9+7) of the 16-bit words of the
%   IEEE double representation of the values in column-major order, so both
%   values and row order enter. It is base-MATLAB integer arithmetic carried
%   in doubles (every intermediate stays below 2^53, so it is exact) and
%   needs no Java. typecast uses the native byte order; every platform
%   current MATLAB supports is little-endian, so the value is the same on
%   all of them. It detects an accidental change of a value or of the row
%   order with overwhelming probability; it is not a cryptographic hash and
%   does not resist deliberate forgery.
%
%   THE RELATION BEING INVERTED. MatlabStan's permuted extract (mcmc.m,
%   lines 174-193 of the bundled copy) forms CONCAT = cat(1,chain1,chain2,...),
%   each chain in iteration order, and returns STORED(k,:) = CONCAT(PERM(k),:).
%   Inverting it is therefore CONCAT(PERM,:) = STORED, after which CONCAT is
%   cut into consecutive blocks of NITER rows, one block per chain. Note the
%   direction: CONCAT = STORED(INVPERM,:); using STORED(PERM,:) instead is the
%   classic inverse-permutation mistake. tests/TestGammaDifftrtCapture.m pins
%   the direction by round-tripping synthetic per-chain arrays through the
%   real bundled mcmc extract code (installed with append_helper, so
%   read_stan_csv and parse_flat_samples are not exercised).
%
%   No random numbers are used and no state is kept.
%
%   See also PSYRAT_GAMMA_DIFFTRT_CHAINORDER_FIELD, PSYRAT_GAMMA_DIFFTRT_CAPTURE.

% Copyright (C) 2016-2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

%Start from the refusal state; only a fully checked path sets ok = true.
x = [];
ok = false;
reason = '';
fp = [];

try
    %--- 0. Fingerprint of the binding's order source (always first). -----
    if nargin >= 3 && isstruct(binding) && isscalar(binding) && ...
            isfield(binding,'order_source')
        fp = local_fingerprint(binding.order_source);
    end

    %--- 1. The index record must be the documented schema-2 struct. ------
    if nargin < 2 || ~isstruct(draw_index) || ~isscalar(draw_index)
        reason = 'index_not_struct';
        return;
    end
    required = {'schema','stratum','nchains','niter','perm','verified', ...
        'available','fingerprint'};
    missing = required(~isfield(draw_index,required));
    if ~isempty(missing)
        reason = ['index_missing_field:' missing{1}];
        return;
    end
    if ~isequal(draw_index.schema,2)
        reason = 'index_unknown_schema';
        return;
    end

    %--- 2. Availability and verification are separate gates. -------------
    %available is false whenever capture found anything wrong (unequal or
    %truncated chains, a missing or mismatched stored field). verified
    %records whether the stored-field check itself passed. Both must be
    %true; a record hand-edited to available = true is still refused.
    if ~local_is_true(draw_index.available)
        reason = 'index_unavailable';
        return;
    end
    if ~local_is_true(draw_index.verified)
        reason = 'index_unverified';
        return;
    end

    %--- 3. The record must belong to the stored draws being reordered. ---
    if nargin < 3 || ~isstruct(binding) || ~isscalar(binding) || ...
            ~all(isfield(binding,{'stratum','order_source'}))
        reason = 'binding_missing';
        return;
    end
    if ~(isnumeric(binding.stratum) && isscalar(binding.stratum)) || ...
            ~isequal(double(binding.stratum),double(draw_index.stratum))
        reason = 'stratum_mismatch';
        return;
    end
    if isempty(fp) || ~isequal(fp,draw_index.fingerprint)
        reason = 'fingerprint_mismatch';
        return;
    end

    %--- 4. Shape of the chain grid. ---------------------------------------
    nchains = draw_index.nchains;
    niter = draw_index.niter;
    if ~local_is_count(nchains)
        reason = 'index_bad_nchains';
        return;
    end
    if ~isscalar(niter)
        %capture stores a per-chain vector only when lengths differ, and a
        %rectangular iterations-by-chains array cannot hold unequal chains.
        reason = 'unequal_chain_lengths';
        return;
    end
    if ~local_is_count(niter)
        reason = 'index_bad_niter';
        return;
    end
    ntotal = double(nchains) * double(niter);

    %--- 5. PERM must be an exact permutation of 1..ntotal. ----------------
    perm = draw_index.perm;
    if ~(isnumeric(perm) && isreal(perm)) || numel(perm) ~= ntotal
        reason = 'perm_length_mismatch';
        return;
    end
    perm = double(perm(:));
    %sort-and-compare tests "every index 1..ntotal appears exactly once",
    %which also excludes non-integers, zeros, and out-of-range values.
    if ~isequal(sort(perm),(1:ntotal)')
        reason = 'perm_not_a_permutation';
        return;
    end

    %--- 6. STORED must be a numeric draw array of the indexed length. -----
    %A num2cell'd stored field (the existing REL.out convention) must be
    %converted with cell2mat first; psyrat_gamma_difftrt_chainorder_field
    %does that. Refusing cells here keeps this function from guessing.
    if ~(isnumeric(stored) || islogical(stored))
        reason = 'stored_not_numeric';
        return;
    end
    sz = size(stored);
    if sz(1) ~= ntotal
        reason = 'stored_length_mismatch';
        return;
    end

    %--- 7. Invert the permutation and cut the rows into chains. -----------
    %Flatten every trailing dimension into columns so one row is one draw.
    flat = reshape(stored,ntotal,[]);
    %Preallocate as a copy of flat so the class (double, single, logical)
    %is preserved; every row is overwritten by the assignment below.
    concat = flat;
    concat(perm,:) = flat;          %CONCAT(PERM(k),:) = STORED(k,:)
    %concat rows are chain 1 iterations 1..niter, then chain 2, ...; MATLAB
    %reshapes column-major, so the first index runs fastest: iteration, then
    %chain, then the original trailing dimensions in their original order.
    x = reshape(concat,[double(niter) double(nchains) sz(2:end)]);
    ok = true;
    reason = '';
catch err
    %Never throw: an unexpected failure is a refusal, not a crash.
    x = [];
    ok = false;
    id = err.identifier;
    if isempty(id)
        id = 'unidentified';
    end
    reason = ['error:' id];
end
end

% =========================================================================
% Local functions
% =========================================================================

function fp = local_fingerprint(src)
%[numel rows h1 h2] of a numeric array, or of a cell of numeric scalars
%(the num2cell form REL.out uses). [] when the source is not usable.
fp = [];
try
    if iscell(src)
        src = cell2mat(src);
    end
    if ~(isnumeric(src) || islogical(src)) || ~isreal(src) || isempty(src)
        return;
    end
    v = double(src(:));                       %column-major: values and row order
    w = double(typecast(v,'uint16'));         %4 words per double, each < 2^16
    h1 = local_polyhash(w,2147483647,48271);  %2^31 - 1 (prime), MINSTD multiplier
    h2 = local_polyhash(w,1000000007,65599);  %1e9 + 7 (prime)
    fp = [numel(src) size(src,1) h1 h2];
catch
    fp = [];
end
end

function h = local_polyhash(w,p,r)
%sum_k w(k) * r^(k-1) mod p, exactly, in double arithmetic.
%w(k) < 2^16 and every power is reduced below p < 2^31, so each product is
%below 2^47; partial sums are reduced every 2^20 terms (2^20 * 2^31 = 2^51),
%so no intermediate reaches 2^53 and every operation is exact.
n = numel(w);
pw = zeros(n,1);
if n > 0
    pw(1) = 1;
end
for k = 2:n
    pw(k) = mod(pw(k-1) * r,p);
end
terms = mod(w(:) .* pw,p);
h = 0;
block = 2^20;
for s = 1:block:n
    e = min(n,s + block - 1);
    h = mod(h + sum(terms(s:e)),p);
end
end

function tf = local_is_true(v)
%True only for a real scalar logical or numeric value that is exactly true/1.
tf = (islogical(v) || isnumeric(v)) && isscalar(v) && isreal(v) && v == 1;
end

function tf = local_is_count(v)
%True for a positive, finite, integer-valued real scalar.
tf = isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && ...
    v >= 1 && v == round(v);
end
