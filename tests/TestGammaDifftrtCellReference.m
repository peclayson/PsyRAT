classdef TestGammaDifftrtCellReference < PsyRATTestBase
    % Self-checks of the cell-coordinate mode of the dense reference for Gamma
    % analyses 15/16 (PsyRATGammaDifftrtDensityReference). They need no CmdStan.
    %
    % The program of the recorded fits samples, for every participant, the vector of
    % that participant's person-by-occasion cell totals through a per-person
    % linear map, and the trial-side blocks through a symmetric partial
    % noncentering. The reference rebuilds the program's kept coordinates from
    % the sampled ones with its own dense algebra. These tests check that
    % algebra against itself:
    %   predictor  the linear predictor rebuilt from the kept coordinates of the
    %              full-grid layout equals the plain model's predictor;
    %   roundtrip  kept coordinates, mapped to sampled coordinates and back,
    %              return unchanged (the forward maps against their inverses);
    %   root       the symmetric root S satisfies S*S = inv(inv(Sigma) + diag(c));
    %   person     with zero information the per-person map whitens, so that
    %              its implied covariance is the nominal prior covariance.
    % Whether the reference agrees with a Stan program is the job of the
    % integration class TestGammaDynamicTwoFacetDensityIdentity.

    properties (TestParameter)
        Design = {'complete', 'one_missing', 'holes'};
        Moderators = {1, 2};
    end

    methods (Test)
        function testCellAlgebraIsSelfConsistent(testCase, Design, Moderators)
            d = localDesign(testCase, Design, Moderators);
            prior = PsyRATGammaDifftrtDensityReference.cellPrototypePrior();
            r = PsyRATGammaDifftrtDensityReference.cellAlgebra(d, prior, 20261116);
            testCase.verifyLessThan(r.predictor, 1e-12, 'Predictor identity of the full-grid layout.');
            testCase.verifyLessThan(r.roundtrip, 1e-9, 'Kept coordinates do not survive the round trip.');
            testCase.verifyLessThan(r.root, 1e-10, 'Symmetric root.');
            testCase.verifyLessThan(r.personMarginal, 1e-12, 'QR root of the person-total covariance.');
            testCase.verifyLessThan(r.personCross, 1e-12, 'Centered facet contrasts are orthogonal to person totals.');
            testCase.verifyLessThan(r.person, 1e-10, 'Per-person map without information.');
            % The checks must have exercised every block of the design.
            testCase.verifyEqual(r.ncoordinates, 4 * d.nsub + 2 * ((d.ntrl - 1) + (d.nocc - 1) + (d.ntid - 1) ...
                + (d.nsub - 1) * (d.nocc - 1) + (d.ntrl - 1) * (d.nocc - 1)));
        end

        function testSampleOriginIsTheLogEventMeanAndLogEventSD(testCase)
            % The prototype places its sampled coordinates at the log of each
            % event's sample mean and at the log of each event's sample SD
            % (variance with divisor n). Stated here independently.
            d = localDesign(testCase, 'one_missing', 1);
            prior = PsyRATGammaDifftrtDensityReference.cellPrototypePrior();
            r = PsyRATGammaDifftrtDensityReference.cellAlgebra(d, prior, 1);
            y1 = d.meas(d.e == 1); y2 = d.meas(d.e == 2);
            expected = [log(mean(y1)), log(mean(y2)), 0.5 * log(mean((y1 - mean(y1)).^2)), 0.5 * log(mean((y2 - mean(y2)).^2))];
            testCase.verifyEqual(r.origin, expected, 'AbsTol', 1e-13);
        end

        function testCenterOriginUsesTheInterceptPriorCenters(testCase)
            d = localDesign(testCase, 'complete', 1);
            prior = PsyRATGammaDifftrtDensityReference.cellPrototypePrior();
            prior.cell_origin = 'centers';
            r = PsyRATGammaDifftrtDensityReference.cellAlgebra(d, prior, 1);
            testCase.verifyEqual(r.origin, prior.center);
        end

        function testSavingTheRandomNumbersOnlyAddsLines(testCase)
            % The comparison on the same random numbers
            % (TestGammaDifftrtRegenerationMap) runs a program that also saves
            % the numbers it draws. That program must be the original one apart
            % from marked lines, and a program that draws a number elsewhere
            % must be refused.
            code = PsyRATGammaDifftrtDensityReference.recordedProgram();
            text = PsyRATGammaDifftrtDensityReference.recordInnovations(code);
            lines = strsplit(text, newline, 'CollapseDelimiters', false);
            added = endsWith(lines, '// recorded for the test');
            testCase.verifyEqual(nnz(added), 4);
            testCase.verifyEqual(strjoin(lines(~added), newline), code);
            testCase.verifyEqual(nnz(contains(lines(added), '_rng(')), 0);
            other = strrep(code, 'gap=random_part[p]''-effect;', 'gap=random_part[p]''-effect+normal_rng(0,1);');
            testCase.assertNotEqual(other, code);
            testCase.verifyError(@() PsyRATGammaDifftrtDensityReference.recordInnovations(other), 'densityReference:innovations');
        end
    end
end

function d = localDesign(testCase, design, nmod)
% The small unbalanced design of the density-identity integration test (6
% participants, 3 occasions, up to 5 trials, unequal counts), written as the R
% dump CmdStan would read and parsed by the reference's own reader.
stream = RandStream('mt19937ar', 'Seed', 20261116);
nsub = 6; nocc = 3;
keep = true(nsub, nocc);
switch design
    case 'complete'
    case 'one_missing', keep(2, 3) = false;
    case 'holes',       keep(1, 2:3) = false; keep(4, 1) = false; keep(2, 3) = false;
end
z1 = linspace(-1, 1, nsub); z2 = cos(1:nsub);
p = []; o = []; t = []; e = []; meas = [];
for person = 1:nsub
    for occasion = 1:nocc
        if ~keep(person, occasion), continue; end
        for event = 1:2
            n = 2 + mod(person + occasion + event, 3) + (event == 2);
            if strcmp(design, 'holes') && occasion == 3, n = min(n, 3); end
            p = [p; repmat(person, n, 1)]; o = [o; repmat(occasion, n, 1)]; %#ok<AGROW>
            t = [t; (1:n)']; e = [e; repmat(event, n, 1)]; %#ok<AGROW>
            meas = [meas; 4 * exp(0.1 * person - 0.05 * occasion + 0.2 * event) * (-log(rand(stream, n, 1)) - log(rand(stream, n, 1))) / 2]; %#ok<AGROW>
        end
    end
end
nobs = numel(p);
[~, ~, tid] = unique([p t], 'rows', 'stable');
[~, ~, oid] = unique([p o], 'rows', 'stable');
[~, ~, to] = unique([t o], 'rows', 'stable');
m1 = double(e == 1); m2 = double(e == 2);
kdim = 2 + 4 * (nmod == 2);
xp = [z1(:), z2(:), z1(:) .* z2(:)];
xdim = zeros(nobs, kdim);
for j = 1:(kdim / 2)
    xdim(:, 2 * j - 1) = xp(p, j) .* m1;
    xdim(:, 2 * j) = xp(p, j) .* m2;
end
file = [tempname '.R'];
testCase.addTeardown(@() delete(file));
fid = fopen(file, 'w');
scalar = @(name, v) fprintf(fid, '%s <- %d\n', name, v);
vector = @(name, v) fprintf(fid, '%s <- c(%s)\n', name, strjoin(arrayfun(@(a) sprintf('%.17g', a), v(:)', 'UniformOutput', false), ','));
scalar('NOBS', nobs); scalar('KDIM', kdim); scalar('NSUB', nsub); scalar('NTRL', max(t)); scalar('NOCC', nocc);
scalar('NTID', max(tid)); scalar('NOID', max(oid)); scalar('NTO', max(to));
vector('meas', meas); vector('ID', p); vector('OCC', o); vector('TRL', t);
vector('TID', tid); vector('OID', oid); vector('TO', to);
vector('meas1', m1); vector('meas2', m2); vector('Xdim_vec', xdim(:));
fclose(fid);
d = PsyRATGammaDifftrtDensityReference.readDesign(file);
end
