function rel = psyrat_assume_converged(testCase, rel, label)
%Skip (assumption) a recovery test whose fit did not converge, after printing the
%largest R-hat. Replaces the inline assumeEqual(rel.out.conv.converged, 1) blocks.
%
%rel = psyrat_assume_converged(testCase, rel, label)
%
%Inputs:
% testCase - the running matlab.unittest.TestCase.
% rel      - REL structure from psyrat_computevarcomp. Needs rel.out.conv.data and
%            rel.nchains (psyrat_checkconv reads both).
% label    - short text for the printed line and the skip message (default: class
%            name of testCase).
%
%Output:
% rel - the input with psyrat_checkconv applied (out.conv.converged and the fields
%       it sets), so a caller that used to write rel = psyrat_checkconv(rel) keeps
%       exactly that effect. Callers that do not need it may ignore the output.
%
%Behavior: a result without a convergence table fails the test. Otherwise it prints
%the largest R-hat over the finite rows (psyrat_conv_maxrhat; Inf means no usable
%row), then calls assumeTrue on converged == 1, the same early
%R-hat < 1.1 / ESS >= 10 x nchains rule that production uses (psyrat_checkconv). The
%skip message always starts with the fixed prefix [PsyRAT:nonconverged], which
%runAllUnitTests reads to print a separate list of such skips. A skip is Incomplete,
%not Failed, so the verdict does not change. converged == 1 implies at least one
%assessed parameter with a finite R-hat, so no separate "table empty" assumption is
%needed.
prefix = '[PsyRAT:nonconverged]';
if nargin < 3 || isempty(label)
    label = class(testCase);
end
hasTable = isstruct(rel) && isfield(rel,'out') && isstruct(rel.out) && ...
    isfield(rel.out,'conv') && isstruct(rel.out.conv) && isfield(rel.out.conv,'data');
testCase.assertTrue(hasTable, [label ': the result has no convergence table (REL.out.conv.data).']);
[maxRhat, nFinite] = psyrat_conv_maxrhat(rel.out.conv.data);
rel = psyrat_checkconv(rel);
converged = isequal(rel.out.conv.converged, 1);
fprintf('\n[PsyRAT convergence] %s: largest R-hat %.4f over %d parameters (converged = %d)\n', ...
    label, maxRhat, nFinite, converged);
testCase.assumeTrue(converged, sprintf(['%s %s: the fit did not converge ' ...
    '(largest R-hat %.4f over %d parameters). Recovery is not interpretable, ' ...
    'so the test is skipped, not failed.'], prefix, label, maxRhat, nFinite));
end
