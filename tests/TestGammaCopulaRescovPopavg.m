classdef TestGammaCopulaRescovPopavg < matlab.unittest.TestCase
    %Offline checks for the POPULATION-AVERAGE copula residual covariance of the
    %concurrent gamma location-scale difference designs (G150):
    %psyrat_gamma_copula_rescov_popavg, and its use as the default of
    %psyrat_rel_diffdynrel_gamma_ls (analysis 19) and
    %psyrat_rel_diffdynrel_trt_gamma_ls (analysis 20).
    %
    %No CmdStan is required. What each group of tests can and cannot establish:
    %
    %  EXTERNAL ANCHOR. testMatchesDirectSimulation compares the helper with
    %  frozen values from a direct simulation of the generative model written
    %  in R, which used no quadrature and no toolbox code (independent cells,
    %  two replicate score pairs per cell, 8 x 1e6 cells per case, 16 x 1e6 for
    %  the stress case). This is the
    %  only test here that does not restate toolbox arithmetic. Its tolerance is
    %  four simulation standard errors, so it detects errors of about 0.3 to
    %  0.5 percent of the covariance or more, not smaller ones (two planted
    %  errors in the tilt and in Cov(d_a, d_b) were too small for it and were
    %  caught by the brute-force test instead). The R script and its seeds were
    %  not kept (G238): the four simulated values in localSimulationCases can
    %  be compared against but not regenerated.
    %
    %  INDEPENDENT ALGEBRA. testMatchesBruteForceUnderTheOtherWeighting rebuilds
    %  the same expectation with the mu_a*mu_b weighting (a different
    %  exponential tilt from the sigma_a*sigma_b one the helper uses) and with
    %  the shipped one-point kernel at every outer node, so no table and no
    %  interpolant. It checks the tilt algebra and the table to high precision,
    %  but shares the outer Gauss-Hermite rule and the one-point kernel.
    %
    %  REDUCTIONS AND ROUTING. The remaining tests pin limits whose value is
    %  known exactly, the kernels' default and diagnostic routing, and input
    %  validation.

    methods (Test)

        %% -- the helper ----------------------------------------------------

        function testMatchesDirectSimulation(testCase)
            %Frozen simulation values and their standard errors (see the class
            %header). Case 1 has every person correlation nonzero, including the
            %cross-event mean-to-scale ones; case 2 is the two-facet design with
            %five non-person location facets; case 3 has a negative copula
            %correlation; case 4 is a stress case with very large spread
            %(16 x 1e6 cells).
            c = localSimulationCases();
            for i = 1:numel(c)
                o = psyrat_gamma_copula_rescov_popavg(c(i).alpha(1), c(i).alpha(2), ...
                    c(i).lambda(1), c(i).lambda(2), c(i).vloc, c(i).cloc, ...
                    c(i).clv, c(i).ssd, c(i).cv, c(i).rho);
                testCase.verifyTrue(o.converged);
                testCase.verifyEqual(o.value, c(i).sim, 'AbsTol', 4*c(i).se, ...
                    sprintf('case %d (%s): helper against direct simulation', i, c(i).name));
            end
        end

        function testSimulationSeparatesItFromTheOnePointValue(testCase)
            %The anchor is only useful if it can tell the two estimands apart.
            %The one-point (typical-person) value must sit far outside the
            %simulation's tolerance in every frozen case.
            c = localSimulationCases();
            for i = 1:numel(c)
                one = localOnePoint(c(i));
                testCase.verifyGreaterThan(abs(one - c(i).sim), 20*c(i).se, ...
                    sprintf('case %d (%s)', i, c(i).name));
                %In these four cases (person log residual-SD SDs of .21 or
                %more) the population average is the larger in magnitude.
                %That is a property of the cases, not a general rule; see
                %testDirectionReversesWithoutScaleHeterogeneity.
                testCase.verifyGreaterThan(abs(c(i).sim), abs(one));
            end
        end

        function testMatchesBruteForceUnderTheOtherWeighting(testCase)
            %E[mu_a*mu_b*q(nu_a, nu_b, rho)] with the tilt taken on the LOCATION
            %sum s' = L_a + L_b instead of the scale sum: prefactor
            %exp(alpha_a + alpha_b + Var(s')/2), shift Cov(s', d_k). Algebraically
            %the same expectation as the helper's; numerically a different
            %integrand, evaluated with the shipped one-point kernel.
            %Cases 1 to 3 only: at the spread of case 4 the one-point kernel
            %does not converge at many outer nodes.
            c = localSimulationCases(); c = c(1:3);
            K = 12;
            [x, w] = psyrat_gauss_hermite(K);
            for i = 1:numel(c)
                var_d = [c(i).vloc(1) + c(i).ssd(1)^2 - 2*c(i).clv(1,1), ...
                         c(i).vloc(2) + c(i).ssd(2)^2 - 2*c(i).clv(2,2)];
                cov_d = c(i).cloc - c(i).clv(1,2) - c(i).clv(2,1) + c(i).cv;
                sd = sqrt(var_d); r = cov_d / prod(sd);
                %Cov(L_a + L_b, d_k), d_k = L_k - v_k
                gp = [c(i).vloc(1) + c(i).cloc - c(i).clv(1,1) - c(i).clv(2,1), ...
                      c(i).vloc(2) + c(i).cloc - c(i).clv(1,2) - c(i).clv(2,2)];
                var_sp = sum(c(i).vloc) + 2*c(i).cloc;
                acc = 0;
                for a = 1:K
                    for b = 1:K
                        d1 = sd(1)*x(a) + gp(1);
                        d2 = sd(2)*(r*x(a) + sqrt(1 - r^2)*x(b)) + gp(2);
                        nu_a = 2*exp(2*(c(i).alpha(1) - c(i).lambda(1) + d1));
                        nu_b = 2*exp(2*(c(i).alpha(2) - c(i).lambda(2) + d2));
                        q = psyrat_gamma_copula_rescov(nu_a, nu_b, c(i).rho, [], [], false);
                        acc = acc + w(a)*w(b)*q.value;
                    end
                end
                brute = exp(sum(c(i).alpha) + 0.5*var_sp) * acc;
                o = psyrat_gamma_copula_rescov_popavg(c(i).alpha(1), c(i).alpha(2), ...
                    c(i).lambda(1), c(i).lambda(2), c(i).vloc, c(i).cloc, ...
                    c(i).clv, c(i).ssd, c(i).cv, c(i).rho);
                testCase.verifyEqual(o.value, brute, 'RelTol', 2e-5, ...
                    sprintf('case %d (%s)', i, c(i).name));
            end
        end

        function testReducesToTheOnePointValueWithoutRandomEffects(testCase)
            %With no location and no scale variance every cell is the same cell,
            %so the average IS the one-point value of the shipped kernel.
            al = [1.75 1.60]; la = [-0.25 -0.10]; rho = 0.55;
            o = psyrat_gamma_copula_rescov_popavg(al(1), al(2), la(1), la(2), ...
                [0 0], 0, zeros(2), [0 0], 0, rho);
            q = psyrat_gamma_copula_rescov(2*exp(2*(al(1)-la(1))), ...
                2*exp(2*(al(2)-la(2))), rho);
            testCase.verifyEqual(o.value, exp(sum(al)) * q.value, 'RelTol', 1e-6);
        end

        function testScaleHeterogeneityAloneActsThroughThePrefactorAndTheShapes(testCase)
            %Independent, equal-variance scale effects with no location variance:
            %the prefactor is exp(lsig_a + lsig_b + ssd^2) exactly, and the
            %averaged correlation stays inside (0, rho).
            la = [-0.25 -0.10]; ssd = [0.30 0.30]; rho = 0.5;
            o = psyrat_gamma_copula_rescov_popavg(1.75, 1.60, la(1), la(2), ...
                [0 0], 0, zeros(2), ssd, 0, rho);
            testCase.verifyEqual(o.prefactor, exp(sum(la) + ssd(1)^2), 'RelTol', 1e-12);
            testCase.verifyGreaterThan(o.kappa_bar, 0);
            testCase.verifyLessThan(o.kappa_bar, rho);
            testCase.verifyEqual(o.value, o.prefactor * o.kappa_bar, 'RelTol', 1e-12);
        end

        function testDirectionReversesWithoutScaleHeterogeneity(testCase)
            %With no person residual-SD heterogeneity the two prefactors are
            %equal, and averaging the within-cell correlation over the
            %location effects lowers it, so the population average is the
            %SMALLER value. Pinned so that no comment or document can claim
            %the population average is always the larger.
            c = localSimulationCases(); c = c(1);
            c.ssd = [0 0]; c.clv = zeros(2); c.cv = 0;
            o = psyrat_gamma_copula_rescov_popavg(c.alpha(1), c.alpha(2), ...
                c.lambda(1), c.lambda(2), c.vloc, c.cloc, c.clv, c.ssd, c.cv, c.rho);
            one = localOnePoint(c);
            testCase.verifyLessThan(o.value, one);
            testCase.verifyEqual(o.value, one, 'RelTol', 5e-3, ...
                'the reversal is small in this cell');
        end

        function testLargeSpreadConvergesAndAgreesWithAFinerLevel(testCase)
            %Stress case (simulation case 4): log-shape SDs near 2, shapes
            %below 1 common, strong scale heterogeneity, rho = .8. The default
            %call must converge under the strict rule, and must agree with a
            %much finer table and rule. The one-point kernel is not used as the
            %reference here: applied node by node it does not converge at many
            %of these shapes, and its sum drifts with the outer order.
            c = localSimulationCases(); c = c(4);
            args = {c.alpha(1), c.alpha(2), c.lambda(1), c.lambda(2), c.vloc, ...
                c.cloc, c.clv, c.ssd, c.cv, c.rho};
            o = psyrat_gamma_copula_rescov_popavg(args{:});
            testCase.verifyTrue(o.converged);
            fine = psyrat_gamma_copula_rescov_popavg(args{:}, 1, [97 24 32; 129 24 48], false);
            testCase.verifyEqual(o.kappa_bar, fine.kappa_bar, 'AbsTol', 2e-5);
            %the bound corrects table entries here; the count is reported
            testCase.verifyGreaterThan(o.nclamped, 0);
        end

        function testZeroCorrelationIsExactlyZero(testCase)
            c = localSimulationCases(); c = c(1);
            o = psyrat_gamma_copula_rescov_popavg([1.7 1.8], [1.6 1.5], [-0.2 -0.3], ...
                [-0.1 0], c.vloc, c.cloc, c.clv, c.ssd, c.cv, 0);
            testCase.verifyEqual(o.value, [0 0]);
            testCase.verifyTrue(o.converged);
            testCase.verifyEqual(o.error, 0);
        end

        function testVectorCallMatchesPointwiseCallsAndKeepsShape(testCase)
            %One table serves every grid point of a draw. The vector call must
            %agree with separate calls (whose tables span different ranges) to
            %the stated tolerance, and return the input shape.
            c = localSimulationCases(); c = c(1);
            z = linspace(-2, 2, 6);
            al_a = c.alpha(1) + 0.20*z; al_b = c.alpha(2) + 0.05*z;
            la_a = c.lambda(1) + 0.15*z; la_b = c.lambda(2) - 0.05*z;
            all = psyrat_gamma_copula_rescov_popavg(al_a, al_b, la_a, la_b, ...
                c.vloc, c.cloc, c.clv, c.ssd, c.cv, c.rho);
            testCase.verifySize(all.value, size(z));
            for k = 1:numel(z)
                one = psyrat_gamma_copula_rescov_popavg(al_a(k), al_b(k), la_a(k), ...
                    la_b(k), c.vloc, c.cloc, c.clv, c.ssd, c.cv, c.rho);
                testCase.verifyEqual(all.kappa_bar(k), one.kappa_bar, 'AbsTol', 5e-6, ...
                    sprintf('grid point %d', k));
            end
            col = psyrat_gamma_copula_rescov_popavg(al_a', al_b', la_a', la_b', ...
                c.vloc, c.cloc, c.clv, c.ssd, c.cv, c.rho);
            testCase.verifySize(col.value, size(z'));
            testCase.verifyEqual(col.value', all.value, 'RelTol', 1e-12);
        end

        function testEscalatesAndThenFailsLoudly(testCase)
            %An unreachable tolerance exhausts the levels: an error when strict,
            %a marked value otherwise. Never a silent approximation.
            c = localSimulationCases(); c = c(1);
            args = {c.alpha(1), c.alpha(2), c.lambda(1), c.lambda(2), c.vloc, ...
                c.cloc, c.clv, c.ssd, c.cv, c.rho};
            lv = [9 4 6; 13 6 8];
            testCase.verifyError(@() psyrat_gamma_copula_rescov_popavg(args{:}, 0, lv), ...
                'psyrat_gamma_copula_rescov_popavg:convergence');
            o = psyrat_gamma_copula_rescov_popavg(args{:}, 0, lv, false);
            testCase.verifyFalse(o.converged);
            testCase.verifyGreaterThan(o.error, 0);
            testCase.verifyEqual(o.level, lv(end,:));
        end

        function testRejectsInvalidArguments(testCase)
            c = localSimulationCases(); c = c(1);
            ok = {c.alpha(1), c.alpha(2), c.lambda(1), c.lambda(2), c.vloc, ...
                c.cloc, c.clv, c.ssd, c.cv, c.rho};
            bad = ok; bad{10} = 1;
            testCase.verifyError(@() psyrat_gamma_copula_rescov_popavg(bad{:}), ...
                'psyrat_gamma_copula_rescov_popavg:rho');
            bad = ok; bad{2} = [1 2];
            testCase.verifyError(@() psyrat_gamma_copula_rescov_popavg(bad{:}), ...
                'psyrat_gamma_copula_rescov_popavg:size');
            bad = ok; bad{5} = [-0.1 0.2];
            testCase.verifyError(@() psyrat_gamma_copula_rescov_popavg(bad{:}), ...
                'psyrat_gamma_copula_rescov_popavg:input');
            %a location-to-scale covariance larger than the variances allow
            bad = ok; bad{7} = [5 0; 0 5];
            testCase.verifyError(@() psyrat_gamma_copula_rescov_popavg(bad{:}), ...
                'psyrat_gamma_copula_rescov_popavg:moments');
        end

        %% -- analysis 19 kernel -------------------------------------------

        function testOneFacetKernelDefaultsToThePopulationAverage(testCase)
            %The default surface equals an assembly rebuilt outside the kernel
            %from the component converters with the helper's covariance; the
            %diagnostic equals the same assembly with the one-point covariance.
            [args, p] = localOneFacetArgs();
            rho = p.rho * ones(p.nd, 1);
            def = psyrat_rel_diffdynrel_gamma_ls(args{:}, 'rho', rho);
            dia = psyrat_rel_diffdynrel_gamma_ls(args{:}, 'rho', rho, ...
                'rescov', 'meanmatched');
            testCase.verifyEqual(def.rescov, 'popavg');
            testCase.verifyEqual(dia.rescov, 'meanmatched');

            %The helper is called ONCE for all grid points, as the kernel calls
            %it, so both use the same table and agree to rounding. A looser
            %tolerance would hide small errors in the moments handed to the
            %helper (two planted ones survived a 1e-6 tolerance).
            [cov_pop, cov_one] = localOneFacetCovariances(p, p.z);
            for k = 1:numel(p.z)
                Gpop = localOneFacetRebuild(p, p.z(k), cov_pop(k));
                Gone = localOneFacetRebuild(p, p.z(k), cov_one(k));
                testCase.verifyEqual(def.G.pt(k), Gpop, 'RelTol', 1e-10, ...
                    sprintf('default surface, grid point %d', k));
                testCase.verifyEqual(dia.G.pt(k), Gone, 'RelTol', 1e-10, ...
                    sprintf('mean-matched diagnostic, grid point %d', k));
            end
            %In THIS fixture (positive copula correlation, person log
            %residual-SD SDs of .30 and more) the population-average
            %covariance is the larger one, so the difference error is smaller
            %and the coefficient higher. Not a general rule.
            testCase.verifyTrue(all(def.G.pt > dia.G.pt));
            testCase.verifyTrue(all(def.sige_pt < dia.sige_pt));
        end

        function testOneFacetKernelNowReadsThePersonScaleCorrelations(testCase)
            %The mean-to-scale and scale-to-scale person correlations enter the
            %population average and nothing else: changing them moves the
            %default surface, leaves the diagnostic unchanged, and leaves the
            %non-concurrent path unchanged.
            [args, p] = localOneFacetArgs();
            rho = p.rho * ones(p.nd, 1);
            alt = args;
            k = find(strcmp(alt, 'cor_id')) + 1;
            R = alt{k};
            R(:,1,3) = -0.2; R(:,3,1) = -0.2; R(:,3,4) = 0.6; R(:,4,3) = 0.6;
            alt{k} = R;

            a = psyrat_rel_diffdynrel_gamma_ls(args{:}, 'rho', rho);
            b = psyrat_rel_diffdynrel_gamma_ls(alt{:}, 'rho', rho);
            testCase.verifyGreaterThan(max(abs(a.G.pt - b.G.pt)), 1e-4);

            a = psyrat_rel_diffdynrel_gamma_ls(args{:}, 'rho', rho, 'rescov', 'meanmatched');
            b = psyrat_rel_diffdynrel_gamma_ls(alt{:}, 'rho', rho, 'rescov', 'meanmatched');
            testCase.verifyEqual(a.G.pt, b.G.pt);

            a = psyrat_rel_diffdynrel_gamma_ls(args{:});
            b = psyrat_rel_diffdynrel_gamma_ls(alt{:});
            testCase.verifyEqual(a.G.pt, b.G.pt);
        end

        function testUnsettledDrawsAreCountedAndWarnedAboutNotFatal(testCase)
            %Owner ruling of 2026-11-13: a draw whose quadrature does not meet
            %its tolerance by the finest level is COUNTED AND REPORTED, not
            %fatal. A very wide person location spread (log-scale SDs of about
            %2, so a location variance near 4) reaches that state at the
            %default tolerance, and both kernels must then still return a
            %finite surface, count every affected draw, and warn ONCE for the
            %whole surface rather than once per grid point.
            [a1, p1] = localOneFacetArgs();
            [a2, p2] = localTwoFacetArgs();
            sets = {a1, p1, @psyrat_rel_diffdynrel_gamma_ls; ...
                    a2, p2, @psyrat_rel_diffdynrel_trt_gamma_ls};
            for s = 1:size(sets,1)
                args = sets{s,1}; p = sets{s,2}; fn = sets{s,3};
                k = find(strcmp(args,'sd_id')) + 1;
                args{k}(:,1:2) = repmat([2.0 1.9], p.nd, 1);
                args = [args, {'rho', 0.70*ones(p.nd,1)}];  %#ok<AGROW>

                %verbose mode makes MATLAB print the warning IDENTIFIER with
                %the text, so one capture pins both without a second run.
                ws = warning('on','psyrat:rescovunconverged');
                wv = warning('query','verbose'); warning('on','verbose');
                txt = evalc('res = fn(args{:});');
                warning(wv.state,'verbose'); warning(ws);

                %one warning for the surface, not one per grid point
                nwarn = numel(strfind(txt, ...
                    'did not meet its convergence tolerance'));
                testCase.verifyEqual(nwarn, 1, ...
                    sprintf('kernel %d: expected exactly one warning', s));
                testCase.verifyTrue(contains(txt, 'psyrat:rescovunconverged'), ...
                    sprintf('kernel %d: wrong warning identifier', s));
                testCase.verifyTrue(contains(txt, ...
                    sprintf('for %d of %d posterior', p.nd, p.nd)), ...
                    sprintf('kernel %d: the warning must name the count', s));

                %the surface is still reported, and the count is returned
                testCase.verifyEqual(res.rescov_unconverged_n, p.nd);
                testCase.verifyEqual(res.rescov_unconverged_frac, 1);
                testCase.verifyGreaterThan(res.rescov_err_max, 0);
                testCase.verifyTrue(all(isfinite(res.G.pt)));
                testCase.verifyTrue(all(isfinite(res.sige_pt)));

                %the unsettled draws KEEP their covariance. Substituting zero
                %would pass every check above, so compare with the surface
                %that has no copula coupling at all.
                %Dropping rho zeroes the copula part and nothing else, so any
                %difference beyond round-off shows the covariance survived.
                %The margin is small in these wide-spread fixtures, where the
                %residual variance dwarfs the covariance, but it is nine
                %orders above the arithmetic's noise.
                noc = args(1:end-2);   %drop the trailing 'rho' pair
                zero_cov = fn(noc{:});
                testCase.verifyGreaterThan( ...
                    max(abs(res.G.pt - zero_cov.G.pt)), 1e-10, ...
                    sprintf('kernel %d: unsettled draws lost their covariance', s));
            end
        end

        function testSettledSurfacesReportNoUnconvergedDraws(testCase)
            %The counter is not always on: the ordinary fixtures settle, report
            %zero, and print no convergence warning. Without this the test
            %above would pass against a kernel that counted every draw.
            [a1, p1] = localOneFacetArgs();
            [a2, p2] = localTwoFacetArgs();
            sets = {a1, p1, @psyrat_rel_diffdynrel_gamma_ls; ...
                    a2, p2, @psyrat_rel_diffdynrel_trt_gamma_ls};
            for s = 1:size(sets,1)
                args = [sets{s,1}, {'rho', sets{s,2}.rho*ones(sets{s,2}.nd,1)}];
                fn = sets{s,3};
                ws = warning('on','psyrat:rescovunconverged');
                txt = evalc('res = fn(args{:});');
                warning(ws);
                testCase.verifyFalse(contains(txt, ...
                    'did not meet its convergence tolerance'));
                testCase.verifyEqual(res.rescov_unconverged_n, 0);
                testCase.verifyEqual(res.rescov_unconverged_frac, 0);
            end
        end

        function testCountFieldsBelongToThePopulationAverageRouteOnly(testCase)
            %The counter describes one quadrature. The mean-matched diagnostic
            %runs a different one and the non-concurrent path runs none, so
            %neither may carry a count that would read as "nothing went wrong".
            [a1, p1] = localOneFacetArgs();
            [a2, p2] = localTwoFacetArgs();
            sets = {a1, p1, @psyrat_rel_diffdynrel_gamma_ls; ...
                    a2, p2, @psyrat_rel_diffdynrel_trt_gamma_ls};
            for s = 1:size(sets,1)
                args = sets{s,1}; p = sets{s,2}; fn = sets{s,3};
                rho = p.rho * ones(p.nd,1);
                dia = fn(args{:}, 'rho', rho, 'rescov', 'meanmatched');
                non = fn(args{:});
                for f = {'rescov_unconverged_n','rescov_unconverged_frac', ...
                        'rescov_err_max'}
                    testCase.verifyFalse(isfield(dia, f{1}), ...
                        sprintf('kernel %d: %s on the diagnostic route', s, f{1}));
                    testCase.verifyFalse(isfield(non, f{1}), ...
                        sprintf('kernel %d: %s on the non-concurrent route', s, f{1}));
                end
            end
        end

        function testKernelsPairEachDrawWithItsOwnParameters(testCase)
            %The population-average block indexes every argument by draw. With
            %two DIFFERENT draws, exchanging the rows must leave the surface
            %unchanged; reading any argument from row 1 for every draw would
            %not. The constant-row fixtures above cannot see that.
            [args, p] = localOneFacetArgs();
            [args2, p2] = localTwoFacetArgs();
            sets = {args, @psyrat_rel_diffdynrel_gamma_ls, p.rho; ...
                    args2, @psyrat_rel_diffdynrel_trt_gamma_ls, p2.rho};
            for s = 1:size(sets, 1)
                a = sets{s,1}; fn = sets{s,2};
                rho = sets{s,3} * [1; 0.5; 0.8];
                %make the three draws differ in every per-draw argument
                for k = 2:2:numel(a)
                    v = a{k};
                    if isnumeric(v) && size(v,1) == 3 && ~any(strcmp(a{k-1}, {'z1'}))
                        if ndims(v) == 3      %cor_id: shrink the off-diagonals per draw
                            f = reshape([1; 0.6; 0.3], [3 1 1]);
                            v = v .* f + (1 - f) .* repmat(reshape(eye(4), [1 4 4]), [3 1 1]);
                        else
                            v = v .* (1 + [0; 0.15; -0.10]);
                        end
                        a{k} = v;
                    end
                end
                fwd = fn(a{:}, 'rho', rho);
                b = a; perm = [3 1 2];
                for k = 2:2:numel(b)
                    v = b{k};
                    if isnumeric(v) && size(v,1) == 3 && ~any(strcmp(b{k-1}, {'z1'}))
                        if ndims(v) == 3, b{k} = v(perm,:,:); else, b{k} = v(perm,:); end
                    end
                end
                rev = fn(b{:}, 'rho', rho(perm));
                testCase.verifyEqual(rev.G.pt, fwd.G.pt, 'RelTol', 1e-10, ...
                    sprintf('kernel %d: surface changed when the draws were reordered', s));
                %and the three draws really do give different surfaces
                one = fn(a{:}, 'rho', rho(1) * ones(3,1));
                testCase.verifyGreaterThan(max(abs(one.G.pt - fwd.G.pt)), 1e-4);
            end
        end

        function testNonConcurrentPathIgnoresTheOption(testCase)
            %Analyses 12 and 13 never pass rho. Their numbers must not depend on
            %the option, and no rescov field is reported for them.
            args = localOneFacetArgs();
            a = psyrat_rel_diffdynrel_gamma_ls(args{:});
            b = psyrat_rel_diffdynrel_gamma_ls(args{:}, 'rescov', 'meanmatched');
            testCase.verifyEqual(a.G.pt, b.G.pt);
            testCase.verifyEqual(a.D.pt, b.D.pt);
            testCase.verifyFalse(isfield(a, 'rescov'));
        end

        function testZeroCopulaCorrelationMakesBothRoutesAgree(testCase)
            [args, p] = localOneFacetArgs();
            rho = zeros(p.nd, 1);
            a = psyrat_rel_diffdynrel_gamma_ls(args{:}, 'rho', rho);
            b = psyrat_rel_diffdynrel_gamma_ls(args{:}, 'rho', rho, 'rescov', 'meanmatched');
            testCase.verifyEqual(a.G.pt, b.G.pt, 'RelTol', 1e-12);
            testCase.verifyEqual(a.D.pt, b.D.pt, 'RelTol', 1e-12);
        end

        function testTwoDimensionGridFollowsTheLoopOrder(testCase)
            %The population-average block lays the grid out before the loop.
            %A two-dimension surface must equal the one-dimension surfaces taken
            %along each row and column at matching slopes, which fails if rows
            %and columns were exchanged.
            [args, p] = localOneFacetArgs();
            rho = p.rho * ones(p.nd, 1);
            a2 = args;
            a2{find(strcmp(a2,'ndim')) + 1} = 2;
            %KDIM = 6 layout [e1.z1 e2.z1 e1.z2 e2.z2 e1.z1z2 e2.z1z2]; the z2
            %and interaction slopes are nonzero and differ by event, so every
            %row of the dimension-term matrix matters
            o = ones(p.nd, 1);
            xm = [0.12 -0.08]; xs = [-0.06 0.09];     %z1*z2 slopes, mean and scale
            a2{find(strcmp(a2,'b_dim')) + 1} = o * [p.bd, 0.30 -0.10, xm];
            a2{find(strcmp(a2,'b_sigma_dim')) + 1} = o * [p.bsd, -0.20 0.10, xs];
            z1 = [-1 0.5]; z2 = [-0.5 0 1];
            a2{find(strcmp(a2,'z1')) + 1} = z1;
            two = psyrat_rel_diffdynrel_gamma_ls(a2{:}, 'z2', z2, 'rho', rho);
            testCase.verifySize(two.G.pt, [numel(z1) numel(z2)]);
            for c = 1:numel(z2)
                %fold the z2 contribution into the intercepts and the z1*z2
                %contribution into the z1 slopes, and run one dimension
                a1 = args;
                a1{find(strcmp(a1,'z1')) + 1} = z1;
                a1{find(strcmp(a1,'b')) + 1} = o * (p.b + [0.30 -0.10] * z2(c));
                a1{find(strcmp(a1,'b_sigma')) + 1} = o * (p.bs + [-0.20 0.10] * z2(c));
                a1{find(strcmp(a1,'b_dim')) + 1} = o * (p.bd + xm * z2(c));
                a1{find(strcmp(a1,'b_sigma_dim')) + 1} = o * (p.bsd + xs * z2(c));
                one = psyrat_rel_diffdynrel_gamma_ls(a1{:}, 'rho', rho);
                testCase.verifyEqual(two.G.pt(:,c)', one.G.pt, 'RelTol', 1e-5, ...
                    sprintf('column %d of the two-dimension surface', c));
            end
        end

        function testKernelsRejectAnUnknownRoute(testCase)
            args = localOneFacetArgs();
            testCase.verifyError(@() psyrat_rel_diffdynrel_gamma_ls(args{:}, ...
                'rescov', 'typical'), 'varargin:rescov');
            args2 = localTwoFacetArgs();
            testCase.verifyError(@() psyrat_rel_diffdynrel_trt_gamma_ls(args2{:}, ...
                'rescov', 'typical'), 'varargin:rescov');
        end

        %% -- analysis 20 kernel -------------------------------------------

        function testTwoFacetKernelDefaultsToThePopulationAverage(testCase)
            %Same statement as the one-facet test, with the helper fed the six
            %location facets. The assembly is rebuilt from the two-facet
            %component converters.
            [args, p] = localTwoFacetArgs();
            rho = p.rho * ones(p.nd, 1);
            def = psyrat_rel_diffdynrel_trt_gamma_ls(args{:}, 'rho', rho);
            dia = psyrat_rel_diffdynrel_trt_gamma_ls(args{:}, 'rho', rho, ...
                'rescov', 'meanmatched');
            testCase.verifyEqual(def.rescov, 'popavg');
            testCase.verifyEqual(dia.rescov, 'meanmatched');
            %one helper call for all grid points, as in the one-facet test
            [cov_pop, cov_one] = localTwoFacetCovariances(p, p.z);
            for k = 1:numel(p.z)
                testCase.verifyEqual(def.G.pt(k), localTwoFacetRebuild(p, p.z(k), cov_pop(k)), ...
                    'RelTol', 1e-10, sprintf('default surface, grid point %d', k));
                testCase.verifyEqual(dia.G.pt(k), localTwoFacetRebuild(p, p.z(k), cov_one(k)), ...
                    'RelTol', 1e-10, sprintf('mean-matched diagnostic, grid point %d', k));
            end
            testCase.verifyTrue(all(def.G.pt > dia.G.pt));
        end

    end
end

% ---------------------------------------------------------------------------
% Fixtures
% ---------------------------------------------------------------------------

function c = localSimulationCases()
%LOCALSIMULATIONCASES Planted values of the four simulated cells with the
%simulated E[Cov(Y_a, Y_b | effects)] and its standard error. R is the person
%correlation of (u_a, u_b, v_a, v_b); fs/fr are the non-person location facets'
%per-event SDs and cross-event correlations.
Rm = @(r) [1 r(1) r(2) r(3); r(1) 1 r(4) r(5); r(2) r(4) 1 r(6); r(3) r(5) r(6) 1];
c = struct('name', {}, 'alpha', {}, 'lambda', {}, 'sp', {}, 'ssd', {}, 'R', {}, ...
    'fs', {}, 'fr', {}, 'rho', {}, 'sim', {}, 'se', {});
c(1) = struct('name', 'one-facet, full person correlation', ...
    'alpha', [1.75 1.60], 'lambda', [-0.25 -0.10], 'sp', [0.32 0.29], ...
    'ssd', [0.48 0.42], 'R', Rm([0.45 0.30 0.20 -0.15 0.25 0.35]), ...
    'fs', [0.11 0.13], 'fr', 0.20, 'rho', 0.70, 'sim', 0.645084, 'se', 0.000525);
c(2) = struct('name', 'two-facet', ...
    'alpha', [1.62 1.44], 'lambda', [-0.50 -0.62], 'sp', [0.301 0.283], ...
    'ssd', [0.48 0.42], 'R', Rm([0.45 0.30 0.20 -0.15 0.25 0.35]), ...
    'fs', [0.121 0.113; 0.104 0.096; 0.093 0.086; 0.082 0.074; 0.061 0.052], ...
    'fr', [0.31 0.24 0.19 -0.14 0.27]', 'rho', 0.60, 'sim', 0.256346, 'se', 0.000219);
c(3) = struct('name', 'one-facet, negative copula correlation', ...
    'alpha', [1.75 1.60], 'lambda', [-0.25 -0.10], 'sp', [0.32 0.29], ...
    'ssd', [0.24 0.21], 'R', Rm([0.45 0.30 0 0 0.25 0.35]), ...
    'fs', [0.11 0.13], 'fr', 0.20, 'rho', -0.50, 'sim', -0.372748, 'se', 0.000435);
c(4) = struct('name', 'one-facet, very large spread', ...
    'alpha', [1.2 2.1], 'lambda', [0.4 -0.6], 'sp', [0.6 0.5], ...
    'ssd', [0.60 0.55], 'R', Rm([0.5 0.14 -0.09 0.07 0.29 0.30]), ...
    'fs', [0.374 0.387], 'fr', 0.345, 'rho', 0.80, 'sim', 0.920453, 'se', 0.000839);
for i = 1:numel(c)
    R = c(i).R; sp = c(i).sp; ssd = c(i).ssd;
    c(i).vloc = sp.^2 + sum(c(i).fs.^2, 1);
    c(i).cloc = R(1,2)*prod(sp) + sum(c(i).fr .* prod(c(i).fs, 2));
    c(i).clv = [R(1,3)*sp(1)*ssd(1), R(1,4)*sp(1)*ssd(2); ...
                R(2,3)*sp(2)*ssd(1), R(2,4)*sp(2)*ssd(2)];
    c(i).cv = R(3,4)*prod(ssd);
end
end

function v = localOnePoint(c)
%LOCALONEPOINT The typical-person value: expected means with the person effect
%at zero and the non-person facets averaged, residual SD at exp(lambda).
E = exp(c.alpha + 0.5*sum(c.fs.^2, 1));
q = psyrat_gamma_copula_rescov(2*(E(1)/exp(c.lambda(1)))^2, ...
    2*(E(2)/exp(c.lambda(2)))^2, c.rho);
v = prod(E) * q.value;
end

function [args, p] = localOneFacetArgs()
%LOCALONEFACETARGS Constant-row draws (so a surface point estimate equals the
%value at the planted parameters) for the analysis 19 kernel.
p = struct('nd', 3, 'b', [1.75 1.60], 'bs', [-0.25 -0.10], 'bd', [0.20 0.05], ...
    'bsd', [0.15 -0.05], 'sp', [0.32 0.29], 'ssd', [0.36 0.30], 'si', [0.11 0.13], ...
    'cor_i', 0.20, 'rho', 0.60, 'z', [-1 0 1.5], 'obs', [6 6]);
p.R = [1 0.45 0.30 0.10; 0.45 1 -0.05 0.25; 0.30 -0.05 1 0.35; 0.10 0.25 0.35 1];
o = ones(p.nd, 1);
args = {'b', o*p.b, 'b_sigma', o*p.bs, 'b_dim', o*p.bd, 'b_sigma_dim', o*p.bsd, ...
    'sd_id', o*[p.sp p.ssd], 'sd_trl', o*p.si, ...
    'cor_id', repmat(reshape(p.R, [1 4 4]), [p.nd 1 1]), 'cor_i', p.cor_i*o, ...
    'ndim', 1, 'z1', p.z, 'obs', p.obs, 'CI', .95};
end

function [cov_pop, cov_one] = localOneFacetCovariances(p, z)
%LOCALONEFACETCOVARIANCES The two copula covariances at every grid point in z
%(row vectors). The population average comes from ONE helper call.
z = z(:)';
al = p.b' + p.bd'*z; la = p.bs' + p.bsd'*z; R = p.R;      % 2 x nz, rows = events
clv = [R(1,3)*p.sp(1)*p.ssd(1), R(1,4)*p.sp(1)*p.ssd(2); ...
       R(2,3)*p.sp(2)*p.ssd(1), R(2,4)*p.sp(2)*p.ssd(2)];
o = psyrat_gamma_copula_rescov_popavg(al(1,:), al(2,:), la(1,:), la(2,:), ...
    p.sp.^2 + p.si.^2, R(1,2)*prod(p.sp) + p.cor_i*prod(p.si), clv, p.ssd, ...
    R(3,4)*prod(p.ssd), p.rho);
cov_pop = o.value;
E = exp(al + 0.5*p.si'.^2);
cov_one = zeros(1, numel(z));
for k = 1:numel(z)
    q = psyrat_gamma_copula_rescov(2*(E(1,k)/exp(la(1,k)))^2, ...
        2*(E(2,k)/exp(la(2,k)))^2, p.rho);
    cov_one(k) = E(1,k) * E(2,k) * q.value;
end
end

function G = localOneFacetRebuild(p, z, cov_e)
%LOCALONEFACETREBUILD The one-facet difference assembly from the component
%converters, with the copula covariance supplied by the caller.
o = ones(p.nd, 1); al = p.b + p.bd*z; la = p.bs + p.bsd*z; cor_p = p.R(1,2);
vc_a = psyrat_gamma_varcomps_ls(al(1)*o, p.sp(1)*o, p.si(1)*o, la(1)*o, p.ssd(1)*o);
vc_b = psyrat_gamma_varcomps_ls(al(2)*o, p.sp(2)*o, p.si(2)*o, la(2)*o, p.ssd(2)*o);
cc = psyrat_gamma_crosscov(al(1)*o, p.sp(1)*o, p.si(1)*o, ...
    al(2)*o, p.sp(2)*o, p.si(2)*o, cor_p*o, p.cor_i*o);
idv = zeros(p.nd,2,2); trv = zeros(p.nd,2,2);
idv(:,1,1) = vc_a.sigma_p2; idv(:,2,2) = vc_b.sigma_p2;
idv(:,1,2) = cc.cov_p_obs;  idv(:,2,1) = cc.cov_p_obs;
trv(:,1,1) = vc_a.sigma_i2; trv(:,2,2) = vc_b.sigma_i2;
trv(:,1,2) = cc.cov_i_obs;  trv(:,2,1) = cc.cov_i_obs;
er = [0.5*log(vc_a.sigma_pi_e2(:)), 0.5*log(vc_b.sigma_pi_e2(:))];
ccr = psyrat_gamma_crosscov_rescor(al(1)*o, p.sp(1)*o, p.si(1)*o, ...
    al(2)*o, p.sp(2)*o, p.si(2)*o, cor_p*o, p.cor_i*o, cov_e*o);
g = psyrat_diffrel('bp',idv,'bt',trv,'er_var',er,'obs',p.obs,'CI',.95, ...
    'est','gen','wp_cov',ccr.cov_pi_e_obs);
G = g.pt;
end

function [args, p] = localTwoFacetArgs()
%LOCALTWOFACETARGS Constant-row draws for the analysis 20 kernel.
p = struct('nd', 3, 'b', [1.62 1.44], 'bs', [-0.50 -0.62], 'bd', [0.10 0.08], ...
    'bsd', [-0.05 -0.04], 'sp', [0.301 0.283], 'ssd', [0.36 0.30], ...
    'st', [0.121 0.113], 'so', [0.104 0.096], 'spt', [0.093 0.086], ...
    'spo', [0.082 0.074], 'sot', [0.061 0.052], 'cor_t', 0.31, 'cor_o', 0.24, ...
    'cor_pt', 0.19, 'cor_po', -0.14, 'cor_ot', 0.27, 'rho', 0.60, ...
    'z', [-1 0.5], 'obs', 6, 'nocc', 2);
p.R = [1 0.45 0.30 0.10; 0.45 1 -0.05 0.25; 0.30 -0.05 1 0.35; 0.10 0.25 0.35 1];
o = ones(p.nd, 1);
args = {'b', o*p.b, 'b_sigma', o*p.bs, 'b_dim', o*p.bd, 'b_sigma_dim', o*p.bsd, ...
    'sd_id', o*[p.sp p.ssd], 'sd_trl', o*p.st, 'sd_occ', o*p.so, ...
    'sd_tid', o*p.spt, 'sd_oid', o*p.spo, 'sd_to', o*p.sot, ...
    'cor_id', repmat(reshape(p.R, [1 4 4]), [p.nd 1 1]), ...
    'cor_t', o*p.cor_t, 'cor_o', o*p.cor_o, 'cor_pt', o*p.cor_pt, ...
    'cor_po', o*p.cor_po, 'cor_ot', o*p.cor_ot, ...
    'ndim', 1, 'z1', p.z, 'obs', p.obs, 'nocc', p.nocc, 'reltype', 3, 'CI', .95};
end

function [cov_pop, cov_one] = localTwoFacetCovariances(p, z)
%LOCALTWOFACETCOVARIANCES The two copula covariances at every grid point in z,
%with all six location facets of each event in the population average, which
%comes from ONE helper call.
z = z(:)';
al = p.b' + p.bd'*z; la = p.bs' + p.bsd'*z; R = p.R;      % 2 x nz, rows = events
v_other = p.st.^2 + p.so.^2 + p.spt.^2 + p.spo.^2 + p.sot.^2;
cloc = R(1,2)*prod(p.sp) + p.cor_t*prod(p.st) + p.cor_o*prod(p.so) + ...
    p.cor_pt*prod(p.spt) + p.cor_po*prod(p.spo) + p.cor_ot*prod(p.sot);
clv = [R(1,3)*p.sp(1)*p.ssd(1), R(1,4)*p.sp(1)*p.ssd(2); ...
       R(2,3)*p.sp(2)*p.ssd(1), R(2,4)*p.sp(2)*p.ssd(2)];
o = psyrat_gamma_copula_rescov_popavg(al(1,:), al(2,:), la(1,:), la(2,:), ...
    p.sp.^2 + v_other, cloc, clv, p.ssd, R(3,4)*prod(p.ssd), p.rho);
cov_pop = o.value;
E = exp(al + 0.5*v_other');
cov_one = zeros(1, numel(z));
for k = 1:numel(z)
    q = psyrat_gamma_copula_rescov(2*(E(1,k)/exp(la(1,k)))^2, ...
        2*(E(2,k)/exp(la(2,k)))^2, p.rho);
    cov_one(k) = E(1,k) * E(2,k) * q.value;
end
end

function G = localTwoFacetRebuild(p, z, cov_e)
%LOCALTWOFACETREBUILD The two-facet difference assembly from the component
%converters, with the copula covariance supplied by the caller. Slot order of
%the converters: p, o, t, po, pt, ot.
o = ones(p.nd, 1); al = p.b + p.bd*z; la = p.bs + p.bsd*z;
vc_a = psyrat_gamma_varcomps_trt_ls(al(1)*o, p.sp(1)*o, p.so(1)*o, p.st(1)*o, ...
    p.spo(1)*o, p.spt(1)*o, p.sot(1)*o, la(1)*o, p.ssd(1)*o);
vc_b = psyrat_gamma_varcomps_trt_ls(al(2)*o, p.sp(2)*o, p.so(2)*o, p.st(2)*o, ...
    p.spo(2)*o, p.spt(2)*o, p.sot(2)*o, la(2)*o, p.ssd(2)*o);
cc = psyrat_gamma_crosscov_trt_rescor( ...
    al(1)*o, p.sp(1)*o, p.so(1)*o, p.st(1)*o, p.spo(1)*o, p.spt(1)*o, p.sot(1)*o, ...
    al(2)*o, p.sp(2)*o, p.so(2)*o, p.st(2)*o, p.spo(2)*o, p.spt(2)*o, p.sot(2)*o, ...
    p.R(1,2)*o, p.cor_o*o, p.cor_t*o, p.cor_po*o, p.cor_pt*o, p.cor_ot*o, cov_e*o);
mk = @(va, vb, c) cat(3, [va c], [c vb]);   % nd x 2 x 2
g = psyrat_diffrel_trt('bp', mk(vc_a.sigma_p2, vc_b.sigma_p2, cc.cov_p), ...
    'bpi', mk(vc_a.sigma_pt2, vc_b.sigma_pt2, cc.cov_pt), ...
    'bpo', mk(vc_a.sigma_po2, vc_b.sigma_po2, cc.cov_po), ...
    'bt', mk(vc_a.sigma_t2, vc_b.sigma_t2, cc.cov_t), ...
    'bo', mk(vc_a.sigma_o2, vc_b.sigma_o2, cc.cov_o), ...
    'boi', mk(vc_a.sigma_ot2, vc_b.sigma_ot2, cc.cov_ot), ...
    'er_var', [0.5*log(vc_a.sigma_res2(:)), 0.5*log(vc_b.sigma_res2(:))], ...
    'obs', [p.obs p.obs], 'nocc', [p.nocc p.nocc], 'reltype', 3, 'est', 'gen', ...
    'er_cov', cc.cov_res_e_obs, 'CI', .95);
G = g.pt;
end
