classdef NonconcurrentDodReference
    %NONCONCURRENTDODREFERENCE Expected values of analyses 28 and 29, from the
    % frozen output of the reference implementation (tests/baselines/
    % nonconcurrent_dod).
    %
    % The reference keeps the covariance that the log link adds between the
    % error terms of two events: columns cov_*_pi_e in the one-facet design,
    % cov_*_pio_e in the two-facet design. By the owner's ruling of 2026-11-09
    % (S14), the error covariance of events that were not measured together is
    % zero in the coefficient, so PsyRAT leaves this term out. The frozen files
    % stay as the reference wrote them, and the columns that depend on the term
    % are worked out here from the other columns.
    %
    %   T = NonconcurrentDodReference.expected(T, cvec)
    %
    % T holds rows of a *_stage3_expected.csv file. The columns are first worked
    % out WITH the term and must then equal the frozen ones, which shows that
    % these formulas are the reference's. The result leaves the term out. The
    % columns cov_*_pi_e and cov_*_pio_e keep the frozen values.

    methods (Static)
        function T = expected(T, cvec)
            again = rebuild(T, cvec, 1);
            names = again.Properties.VariableNames;
            for k = 1:numel(names)
                x = T.(names{k});
                if isnumeric(x) && ~all(isnan(x))
                    assert(max(abs(again.(names{k}) - x) ./ max(abs(x), 1e-300)) < 1e-9, ...
                        'NonconcurrentDodReference: %s is not reproduced.', names{k});
                end
            end
            %no frozen draw is flagged, and an error variance without its
            %covariances is a sum of positive terms, so none can become flagged
            assert(~any(T.posterior_invalid_primary_any));
            T = rebuild(T, cvec, 0);
        end
    end
end

function T = rebuild(T, cvec, keep)
%KEEP is 1 with the error covariance and 0 without it.
ni = [T.n_i_error T.n_i_correct T.n_i_error T.n_i_correct];
if ~ismember('var_dod_pio_e', T.Properties.VariableNames)
    % p x i
    T.var_dod_pi_e = composite(T, cvec, 'pi_e', ones(size(ni)), keep);
    T.pi_error_term_dod = composite(T, cvec, 'pi_e', ni, keep);
    T.relative_error_dod = T.pi_error_term_dod;
    T.absolute_error_dod = T.relative_error_dod + T.i_error_term_dod;
    T.G_dod = T.universe_dod ./ (T.universe_dod + T.relative_error_dod);
    T.D_dod = T.universe_dod ./ (T.universe_dod + T.absolute_error_dod);
    T.ICC_relative_matched_facet_dod = T.universe_dod ./ (T.universe_dod + T.var_dod_pi_e);
    T.ICC_absolute_matched_facet_dod = T.universe_dod ./ ...
        (T.universe_dod + T.var_dod_pi_e + T.var_dod_i);
    return;
end
% p x i x o
no = [T.n_o_error T.n_o_correct T.n_o_error T.n_o_correct];
T.var_dod_pio_e = composite(T, cvec, 'pio_e', ones(size(ni)), keep);
T.pio_error_term_dod = composite(T, cvec, 'pio_e', ni .* no, keep);
% coefficient; terms that join p in the universe score; relative error; absolute error only
parts = {'CES', {},     {'pi', 'po'}, {'i', 'o', 'io'}
         'CE',  {'po'}, {'pi'},       {'i', 'io'}
         'CS',  {'pi'}, {'po'},       {'o', 'io'}};
for k = 1:3
    name = parts{k, 1};
    % design = with the counts; single = one trial and one occasion
    design = {T.var_dod_p, T.pio_error_term_dod, 0};
    single = {T.var_dod_p, T.var_dod_pio_e, 0};
    for s = 1:3
        for f = parts{k, s + 1}
            design{s} = design{s} + T.([f{1} '_error_term_dod']);
            single{s} = single{s} + T.(['var_dod_' f{1}]);
        end
    end
    T.(['relative_error_' name '_dod']) = design{2};
    T.(['absolute_error_' name '_dod']) = design{2} + design{3};
    T.(['G_' name '_dod']) = design{1} ./ (design{1} + design{2});
    T.(['D_' name '_dod']) = design{1} ./ (design{1} + design{2} + design{3});
    T.(['ICC_relative_' name '_matched_facet_dod']) = single{1} ./ (single{1} + single{2});
    T.(['ICC_absolute_' name '_matched_facet_dod']) = single{1} ./ ...
        (single{1} + single{2} + single{3});
end
end

function v = composite(T, cvec, key, n, keep)
%Variance of the contrast: each event's variance over its own count, and twice
%each signed covariance over the harmonic mean of the two counts.
labels = {'error_theta', 'correct_theta', 'error_alpha', 'correct_alpha'};
v = zeros(height(T), 1);
for a = 1:4
    v = v + cvec(a)^2 .* T.(['var_' labels{a} '_' key]) ./ n(:, a);
    for b = (a + 1):4
        v = v + keep * 2 * cvec(a) * cvec(b) .* T.(['cov_' labels{a} '__' labels{b} '_' key]) ...
            .* (1 ./ n(:, a) + 1 ./ n(:, b)) ./ 2;
    end
end
end
