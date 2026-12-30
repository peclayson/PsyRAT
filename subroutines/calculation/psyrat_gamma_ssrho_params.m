function par = psyrat_gamma_ssrho_params(names, rows, data)
%PSYRAT_GAMMA_SSRHO_PARAMS Model parameters of retained Gamma 21 marginal draws.
%
%   par = psyrat_gamma_ssrho_params(names, rows, data)
%
%Stages 2 and 3 of Gamma design 21 work from the raw saved draws of the
%Gamma location-scale marginal model (the same Stan program as the
%common-correlation design 19). This function picks the columns those stages
%need out of the raw rows, by name, and adds the three participant-level
%quantities both stages share.
%
%Inputs
% names - 1-by-K cell array of CmdStan column names (psyrat_gamma_ssrho_csvrows).
% rows  - D-by-K matrix; each row is one retained saved draw.
% data  - the Stan data struct of the fit: NSUB, NTRL, ID, Xdim_vec,
%         mu_offset, log_sigma_offset (the other fields are not read here).
%
%Output: struct par, with D retained draws, N participants, T trial levels
% b            - D-by-2  per-event log-mean intercept (deviation from mu_offset)
% b_sigma      - D-by-2  per-event log residual-SD intercept (deviation from
%                        log_sigma_offset)
% b_dim        - D-by-2  per-event slope of the log mean on the moderator
% b_sigma_dim  - D-by-2  per-event slope of the log residual SD on the moderator
% sd_id        - D-by-4  person SDs [mean 1, mean 2, log SD 1, log SD 2]
% sd_trl       - D-by-2  per-event trial SDs on the log-mean scale
% cor_p        - D-by-1  cross-event correlation of the person mean effects
% cor_i        - D-by-1  cross-event correlation of the trial effects
% r_id         - D-by-N-by-4 person effects, in the order of sd_id
% r_trl        - D-by-T-by-2 trial effects
% z            - N-by-1  each participant's moderator value
% alpha        - D-by-N-by-2 population log mean at the participant's
%                        moderator value: mu_offset + b + z * b_dim
% own          - D-by-N-by-2 the participant's own log mean: alpha + person
%                        mean effect
% sd           - D-by-N-by-2 the participant's own residual SD:
%                        exp(log_sigma_offset + b_sigma + z * b_sigma_dim +
%                        person log-SD effect)
%
%The additions are made in the order written above. That is the order the
%reference implementation uses, so the two agree to the last bit wherever
%the inputs do.
%
%Scope: one moderator (KDIM = 1). The moderator must be constant within a
%participant, because the method conditions on it at the participant level.

% SPDX-License-Identifier: GPL-3.0-or-later

N = double(data.NSUB);
T = double(data.NTRL);
D = size(rows, 1);
if size(rows, 2) ~= numel(names)
    error('psyrat_gamma_ssrho:paramsInput', ...
        'The draw matrix has %d columns but %d column names were given.', ...
        size(rows, 2), numel(names));
end

%Name-to-column lookup. A missing name means the rows did not come from the
%Gamma location-scale difference model this design uses.
map = containers.Map(names, 1:numel(names));
    function c = col(name)
        if ~isKey(map, name)
            error('psyrat_gamma_ssrho:paramsColumn', ...
                'The marginal draws have no column named %s.', name);
        end
        c = map(name);
    end

par = struct();
par.b = rows(:, [col('b.1'), col('b.2')]);
par.b_sigma = rows(:, [col('b_sigma.1'), col('b_sigma.2')]);
par.b_dim = rows(:, [col('b_dim1.1'), col('b_dim2.1')]);
par.b_sigma_dim = rows(:, [col('b_sigma_dim1.1'), col('b_sigma_dim2.1')]);
par.sd_id = rows(:, arrayfun(@(k) col(sprintf('sd_id.%d', k)), 1:4));
par.sd_trl = rows(:, [col('sd_trl.1'), col('sd_trl.2')]);
par.cor_p = rows(:, col('cor_p'));
par.cor_i = rows(:, col('cor_i'));

par.r_id = zeros(D, N, 4);
for e = 1:4
    cols = arrayfun(@(p) col(sprintf('r_id.%d.%d', p, e)), 1:N);
    par.r_id(:, :, e) = rows(:, cols);
end
par.r_trl = zeros(D, T, 2);
for e = 1:2
    cols = arrayfun(@(t) col(sprintf('r_trl.%d.%d', t, e)), 1:T);
    par.r_trl(:, :, e) = rows(:, cols);
end

%Each participant's moderator value, checked to be constant within person.
id = double(data.ID(:));
zobs = double(data.Xdim_vec(:));
if numel(zobs) ~= numel(id)
    error('psyrat_gamma_ssrho:paramsScope', ...
        'Gamma design 21 supports one moderator; the data hold %d values for %d observations.', ...
        numel(zobs), numel(id));
end
z = nan(N, 1);
for p = 1:N
    zp = zobs(id == p);
    if isempty(zp) || any(zp ~= zp(1))
        error('psyrat_gamma_ssrho:paramsModerator', ...
            'The moderator must be present and constant within participant (index %d).', p);
    end
    z(p) = zp(1);
end
par.z = z;

mu_offset = reshape(double(data.mu_offset), 1, 2);
ls_offset = reshape(double(data.log_sigma_offset), 1, 2);
par.alpha = zeros(D, N, 2);
par.own = zeros(D, N, 2);
par.sd = zeros(D, N, 2);
for d = 1:D
    alpha = mu_offset + par.b(d, :) + z * par.b_dim(d, :);          % N-by-2
    effects = reshape(par.r_id(d, :, :), N, 4);
    par.alpha(d, :, :) = alpha;
    par.own(d, :, :) = alpha + effects(:, 1:2);
    par.sd(d, :, :) = exp(ls_offset + par.b_sigma(d, :) + z * par.b_sigma_dim(d, :) + effects(:, 3:4));
end
end
