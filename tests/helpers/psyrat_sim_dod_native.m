function [T, truth] = psyrat_sim_dod_native(varargin)
%Simulate the balanced four-cell design that analysis 9 (diffest = 3) fits.
%
%[T, truth] = psyrat_sim_dod_native(name, value, ...)
%
%Model fitted by analysis 9: ONE set of trial effects, shared by all participants (trial
%position is a facet crossed with persons), plus person effects. This generator draws
%the 8 x ntrl trial-effect matrix once, before the loop over participants. Rows 1-4 of
%the person and trial matrices are location effects of the four cells; rows 5-8 are
%effects on the log residual SD of the four cells.
%
%Name-value inputs:
% 'Seed' (20260628), 'NSub' (30), 'NTrial' (8),
% 'TrialEffectsPerParticipant' (false). true reproduces the legacy generator (a new set
%  of trial effects for each participant, which the model does not fit) and exists only
%  as the control of TestRecoveryGenerators.
%
%Outputs:
% T     - table id, meas, event (one row per trial score).
% truth - struct with the planted values and the SIMULATED effects: events, cellMu,
%         cellLogResid, sdLoc, sdSc, sdTl, sdTs, personEffects (8 x nsub),
%         trialEffects (8 x ntrl, or 8 x ntrl x nsub for the legacy control), z (the
%         standard normal residual draws), pidx, eidx, tidx (row indices).
ip = inputParser;
ip.addParameter('Seed', 20260628);
ip.addParameter('NSub', 30);
ip.addParameter('NTrial', 8);
ip.addParameter('TrialEffectsPerParticipant', false, @islogical);
ip.parse(varargin{:});
o = ip.Results;
nsub = o.NSub; ntrl = o.NTrial;

events = {'e1','e2','e3','e4'};
cellMu = [5 3 4 2];
cellLogResid = [log(2) log(2) log(1.8) log(1.8)];
sdLoc = [3 2.5 2 2.5];        % person-cell LOCATION SDs (independent cells)
sdSc  = [0.3 0.3 0.3 0.3];    % person-cell scale SDs (small)
sdTl  = [1 1 0.9 0.9];        % trial-cell LOCATION SDs
sdTs  = [0.2 0.2 0.2 0.2];    % trial-cell scale SDs
sdPerson = [sdLoc sdSc]';     % 8 x 1
sdTrial  = [sdTl sdTs]';      % 8 x 1

rng(o.Seed, 'twister');
if o.TrialEffectsPerParticipant
    aT = zeros(8, ntrl, nsub);
else
    aT = sdTrial .* randn(8, ntrl);   % drawn once; shared by every participant
end
aP = zeros(8, nsub);

nrow = nsub * 4 * ntrl;
ids = cell(nrow, 1); ev = cell(nrow, 1); meas = zeros(nrow, 1);
pidx = zeros(nrow, 1); eidx = zeros(nrow, 1); tidx = zeros(nrow, 1);
z = zeros(nrow, 1);
r = 0;
for s = 1:nsub
    aP(:, s) = sdPerson .* randn(8, 1);          % person 8-D effects
    if o.TrialEffectsPerParticipant
        aT(:, :, s) = sdTrial .* randn(8, ntrl); % legacy: new trial effects per person
        aTs = aT(:, :, s);
    else
        aTs = aT;
    end
    for e = 1:4
        for t = 1:ntrl
            r = r + 1;
            mu  = cellMu(e) + aP(e, s) + aTs(e, t);
            lsg = cellLogResid(e) + aP(4+e, s) + aTs(4+e, t);
            z(r) = randn;
            ids{r} = sprintf('S%02d', s);
            ev{r} = events{e};
            meas(r) = mu + exp(lsg) * z(r);
            pidx(r) = s; eidx(r) = e; tidx(r) = t;
        end
    end
end
T = table(ids, meas, ev, 'VariableNames', {'id', 'meas', 'event'});
truth = struct('events', {events}, 'cellMu', cellMu, 'cellLogResid', cellLogResid, ...
    'sdLoc', sdLoc, 'sdSc', sdSc, 'sdTl', sdTl, 'sdTs', sdTs, ...
    'personEffects', aP, 'trialEffects', aT, 'z', z, ...
    'pidx', pidx, 'eidx', eidx, 'tidx', tidx);
end
