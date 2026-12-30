function out = psyrat_rel_diffdynrel(varargin)
%Dynamic/conditional reliability of a two-event difference score as a function
%of the standardized dimension predictors (Rast & Clayson, group-level /
%fixed-per-event residual; non-concurrent).
%
% out = psyrat_rel_diffdynrel('id_varcov',id_varcov,'trl_varcov',trl_varcov,...
%   'b_sigma',b_sigma,'b_sigma_dim',b_sigma_dim,'ndim',ndim,'z1',z1axis,...
%   'obs',nprime,'CI',.95)
%
%The group-level dynamic difference model estimates per-event log-residual SDs
%that depend on the standardized dimensions:
%
%   log sigma_e,event(z) = b_sigma[event] + b_sigma_dim[event] . z-terms
%
%so the gain-minus-loss difference reliability varies with z. This is computed
%by reusing the validated psyrat_diffrel with the z-conditioned per-event
%residual er_var(z) = [log sigma_e,1(z), log sigma_e,2(z)] (psyrat_diffrel
%exponentiates and squares internally):
%
%   sigma^2_p_delta = bp1 + bp2 - 2*bp_cov                         (from id_varcov)
%   G_delta(z) = sigma^2_p_delta / (sigma^2_p_delta + (sigma^2_e,1(z)+sigma^2_e,2(z))/n')
%   D_delta(z) = G_delta with the trial difference variance added (from trl_varcov)
%
%The person/trial event variance-covariances are NOT z-dependent (the mean
%dimension slopes make sigma^2_p_delta conditional on the dimensions), so the
%surface varies through the residual only. For the CONCURRENT variant (analysis
%17) an estimated residual correlation rescor is supplied, and the z-conditioned
%residual covariance sigma_e,12(z) = rescor * sigma_e,1(z) * sigma_e,2(z) is fed to
%psyrat_diffrel as wp_cov; when rescor is absent the residual covariance is 0
%(non-concurrent).
%
%Inputs (name-value)
% id_varcov  - person event variance-covariance draws (draws x 2 x 2).
% trl_varcov - trial event variance-covariance draws (draws x 2 x 2).
% b_sigma    - per-event log-residual SD draws at z = 0 (draws x 2).
% b_sigma_dim- event-specific log-residual dimension-slope draws (draws x KDIM;
%              KDIM = 2 for one dimension, 6 for two). Odd columns are event 1,
%              even columns event 2, matching the case-12 Xdim design.
% ndim       - number of dimensions: 1 or 2.
% z1         - grid axis for dimension 1.
% obs        - n' (trial count) for the surface. A scalar is the same count
%              for both events. A 2-element vector [n1 n2] gives each event
%              its own count, for unbalanced non-concurrent designs (for
%              example error versus correct trials); it is passed to
%              psyrat_diffrel unchanged. A pair is refused when rescor is
%              supplied (see rescor).
% CI         - credible-interval width in (0,1].
%
%Optional Inputs
% z2         - grid axis for dimension 2 (required if ndim = 2).
% rescor     - estimated residual-correlation draws (draws x 1) for the concurrent
%              variant. When supplied, the z-conditioned residual covariance
%              rescor .* sigma_e,1(z) .* sigma_e,2(z) is used as wp_cov; when empty
%              (default) the residual covariance is 0 (non-concurrent).
%              Concurrent events are paired trial by trial, so one count
%              applies to both events; obs must then be a scalar.
%
%Output (struct)
% out.ndim, out.obs, out.ci - out.obs is obs as given (scalar or [n1 n2])
% out.z1 (, out.z2)        - grid axes
% out.G, out.D             - difference-score surfaces (ll/pt/ul); ndim=1 ->
%                            1 x nz1; ndim=2 -> nz1 x nz2 (rows z1, cols z2).
% out.ICCg, out.ICCd       - relative/absolute single-observation difference ICC.

% Copyright (C) 2016-2026 Peter E. Clayson
%
%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     any later version.
%
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
%     GNU General Public License for more details.
%
%     You should have received a copy of the GNU General Public License
%     along with this program (gpl.txt). If not, see
%     <http://www.gnu.org/licenses/>.

if mod(length(varargin),2)
    error('varargin:incomplete',...
        strcat('WARNING: Inputs are incomplete \n\n',...
        'Make sure each variable input is paired with a value \n',...
        'See help psyrat_rel_diffdynrel for more information about inputs'));
end

id_varcov  = psyrat_req(varargin,'id_varcov','Please input id_varcov.');
trl_varcov = psyrat_req(varargin,'trl_varcov','Please input trl_varcov.');
b_sigma    = psyrat_req(varargin,'b_sigma','Please input b_sigma (per-event log-residual SD).');
b_sig_dim  = psyrat_req(varargin,'b_sigma_dim','Please input b_sigma_dim (scale dimension slopes).');
ndim       = psyrat_req(varargin,'ndim','Please input ndim (1 or 2).');
z1         = psyrat_req(varargin,'z1','Please input z1.');
obs        = psyrat_req(varargin,'obs','Please input obs (n'').');
ciperc     = psyrat_req(varargin,'CI','Please input CI.');
z2         = psyrat_opt(varargin,'z2',[]);
rescor     = psyrat_opt(varargin,'rescor',[]);
if ~isempty(rescor); rescor = rescor(:); end

if ~any(ndim == [1 2])
    error('varargin:ndim','WARNING: ndim must be 1 or 2.\n');
end
if ndim == 2 && isempty(z2)
    error('varargin:z2','WARNING: z2 is required when ndim = 2.\n');
end
%obs is a scalar (one count for both events) or a per-event pair [n1 n2].
%Check finiteness explicitly: NaN < 1 is false, so a NaN count would pass
%the range test alone.
if ~isnumeric(obs) || ~any(numel(obs) == [1 2]) || ...
        any(~isfinite(obs(:))) || any(obs(:) < 1)
    error('varargin:obs',...
        ['WARNING: obs (n'') must be a finite scalar of at least 1, or a '...
        '2-element per-event vector [n1 n2] of such counts.\n']);
end
%obs_ev is the per-event pair handed to psyrat_diffrel; obs itself is kept as
%given so out.obs reports what the caller asked for.
if isscalar(obs)
    obs_ev = [obs obs];
else
    obs_ev = obs(:)';
end
%The concurrent variants (rescor supplied) pair the two events trial by trial,
%so both events have the same count by construction. psyrat_diffrel would
%scale the residual covariance by the harmonic mean of an unequal pair, a
%scaling this surface has never been used or checked with. A pair is
%therefore refused by name alongside rescor, equal or not: obs stays a
%scalar on the concurrent path, as it always was, and so does out.obs, which
%the summary, the figure label and the export read as one number.
if ~isempty(rescor) && ~isscalar(obs)
    error('varargin:obsrescor',...
        ['WARNING: a per-event obs ([%g %g]) cannot be combined with '...
        'rescor.\nThe concurrent designs pair the two events trial by '...
        'trial, so one n'' applies to both.\nHow to fix: pass a scalar '...
        'obs.\n'],obs_ev(1),obs_ev(2));
end

%expected number of scale slope columns: 2 events x (1 or 3 dimension terms)
expectedk = (ndim == 1) * 2 + (ndim == 2) * 6;
if size(b_sig_dim,2) ~= expectedk
    error('varargin:bsigmadim',...
        'WARNING: b_sigma_dim has %d columns but ndim=%d expects %d.\n',...
        size(b_sig_dim,2),ndim,expectedk);
end

%event-specific scale slopes: odd columns -> event 1, even columns -> event 2
ev1 = b_sig_dim(:,1:2:end); %draws x (KDIM/2)
ev2 = b_sig_dim(:,2:2:end);

z1 = z1(:)'; nz1 = numel(z1);
if ndim == 2; z2 = z2(:)'; nz2 = numel(z2); else; nz2 = 1; end

gridops = psyrat_dynrel_grid();  %shared grid-shaping helpers (empty/squeeze)
G = gridops.empty(nz1,nz2);  D = gridops.empty(nz1,nz2);
ICCg = gridops.empty(nz1,nz2);  ICCd = gridops.empty(nz1,nz2);

%One warning per surface, not one per grid point: the kernel warns on every
%call and this loop calls it nz1*nz2 times. Suppress here, aggregate, report
%once. The gamma difference variant deliberately passes UNEQUAL per-event trial
%counts at every point, so without this a single surface would emit hundreds of
%identical blocks. (Since G148 the Gaussian non-concurrent designs can pass
%unequal counts here as well.)
adm_ws = warning('off','psyrat:negerrvar');
restoreWarning = onCleanup(@() warning(adm_ws)); %also after an error (G234)
adm_all = [];

for a = 1:nz1
    for c = 1:nz2
        %dimension-term vector matching the case-12 design
        if ndim == 1
            zterms = z1(a);
        else
            zterms = [z1(a); z2(c); z1(a)*z2(c)];
        end

        %z-conditioned per-event log-residual SD (draws x 2)
        er1 = b_sigma(:,1) + ev1 * zterms(:);
        er2 = b_sigma(:,2) + ev2 * zterms(:);
        er_var_z = [er1 er2];

        %concurrent variant: z-conditioned residual covariance from the estimated
        %residual correlation; 0 when non-concurrent (rescor empty)
        if isempty(rescor)
            wp_cov_z = 0;
        else
            wp_cov_z = rescor .* exp(er1) .* exp(er2);
        end

        g = psyrat_diffrel('bp',id_varcov,'bt',trl_varcov,'er_var',er_var_z,...
            'obs',obs_ev,'CI',ciperc,'est','gen','wp_cov',wp_cov_z);
        d = psyrat_diffrel('bp',id_varcov,'bt',trl_varcov,'er_var',er_var_z,...
            'obs',obs_ev,'CI',ciperc,'est','dep','wp_cov',wp_cov_z);

        G.ll(a,c) = g.ll; G.pt(a,c) = g.pt; G.ul(a,c) = g.ul;
        D.ll(a,c) = d.ll; D.pt(a,c) = d.pt; D.ul(a,c) = d.ul;
        ICCg.ll(a,c) = g.icc_ll; ICCg.pt(a,c) = g.icc_pt; ICCg.ul(a,c) = g.icc_ul;
        ICCd.ll(a,c) = d.icc_ll; ICCd.pt(a,c) = d.icc_pt; ICCd.ul(a,c) = d.icc_ul;

        if isfield(g,'admissibility')
            adm_all = [adm_all, g.admissibility, d.admissibility]; %#ok<AGROW>
        end
    end
end

clear restoreWarning
psyrat_admissibility_warn(adm_all);

out = struct();
out.ndim = ndim; out.obs = obs; out.ci = ciperc;
out.z1 = z1;
if ndim == 2; out.z2 = z2; end
out.G = gridops.squeeze(G,ndim);
out.D = gridops.squeeze(D,ndim);
out.ICCg = gridops.squeeze(ICCg,ndim);
out.ICCd = gridops.squeeze(ICCd,ndim);

end
