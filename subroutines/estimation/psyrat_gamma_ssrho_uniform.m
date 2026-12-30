function u = psyrat_gamma_ssrho_uniform(prefix, pairs, chain, draw, persons)
%PSYRAT_GAMMA_SSRHO_UNIFORM Deterministic uniforms for the Gamma 21 stage-2 draws.
%
%   u = psyrat_gamma_ssrho_uniform(prefix, pairs, chain, draw, persons)
%
%Stage 2 of Gamma design 21 makes one joint draw of the population
%parameters and of every participant's correlation for each retained
%marginal draw. The frozen specification requires those draws to use
%deterministic uniforms that are specific to the analysis, the fitted count,
%the chain and the saved iteration, so that a result can be reproduced from
%the saved chains alone and does not depend on the state of a random number
%generator.
%
%Each uniform is built from the SHA-256 of the text key
%
%   <prefix>/<pairs>/<chain>/<draw>/<person>
%
%The first six bytes of the digest are read as a 48-bit unsigned integer b
%(most significant byte first), and the uniform is (b + 0.5) / 2^48. The
%value lies strictly inside (0, 1) and is exact in double precision. This is
%the construction the pilot study used; with the pilot's prefix it returns
%the pilot's uniforms bit for bit, which is what allows a draw-for-draw
%replay of the archived pilot.
%
%Inputs
% prefix  - char vector that names the stream. The toolbox passes a prefix
%           that contains the analysis seed (see psyrat_gamma_ssrho_fit).
% pairs   - fitted number of trial levels (integer).
% chain   - chain number (integer, 1-based).
% draw    - saved iteration within the chain (integer, 1-based).
% persons - vector of integer person indices. Index 0 is the uniform that
%           selects the population (location, spread) cell; indices 1..N are
%           the participants.
%
%Output
% u - row vector, one uniform per element of persons.

% SPDX-License-Identifier: GPL-3.0-or-later

u = zeros(1, numel(persons));
%Powers of 256 for the six leading digest bytes, most significant first.
place = 256 .^ (5:-1:0);
for k = 1:numel(persons)
    key = sprintf('%s/%d/%d/%d/%d', prefix, pairs, chain, draw, persons(k));
    [~, digest] = psyrat_gamma_ssrho_sha256(key);
    bits = sum(double(digest(1:6)) .* place);
    u(k) = (bits + 0.5) / 2^48;
end
end
