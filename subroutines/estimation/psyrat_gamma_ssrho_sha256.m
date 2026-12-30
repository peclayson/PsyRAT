function [hex, digest] = psyrat_gamma_ssrho_sha256(bytes)
%PSYRAT_GAMMA_SSRHO_SHA256 SHA-256 of a byte sequence held in memory.
%
%   [hex, digest] = psyrat_gamma_ssrho_sha256(bytes)
%
%Gamma design 21 identifies every retained marginal draw by the SHA-256 of
%its raw output line, identifies the fitted input by the SHA-256 of the
%fitted values held in memory (psyrat_gamma_ssrho_fit lists them and their
%order), and derives its deterministic uniforms from SHA-256 of a text key.
%This helper is the one place those hashes are computed.
%
%Input
% bytes  - uint8 vector, or a char vector whose characters are all below 256
%          (each character is taken as one byte).
%
%Outputs
% hex    - 64 lowercase hexadecimal characters.
% digest - the 32 digest bytes as a 1-by-32 uint8 row.
%
%The hash is computed by the Java runtime that ships with MATLAB, as in
%psyrat_hash_file. A MATLAB session started without Java cannot run it and
%receives an error that says so.

% SPDX-License-Identifier: GPL-3.0-or-later

if ischar(bytes)
    if any(double(bytes) > 255)
        error('psyrat_gamma_ssrho:sha256Input', ...
            'Text passed to the SHA-256 helper must contain single-byte characters only.');
    end
    bytes = uint8(bytes);
end
if ~isa(bytes, 'uint8')
    error('psyrat_gamma_ssrho:sha256Input', ...
        'The SHA-256 helper takes a uint8 vector or a char vector.');
end
if ~usejava('jvm')
    error('psyrat_gamma_ssrho:noJava', ...
        ['Gamma design 21 needs the Java runtime that ships with MATLAB to compute '...
        'SHA-256 fingerprints. How to fix: start MATLAB without the -nojvm option.']);
end
md = java.security.MessageDigest.getInstance('SHA-256');
if ~isempty(bytes)
    md.update(bytes(:));
end
%Java returns signed bytes; reinterpret them as unsigned without changing bits.
digest = reshape(typecast(md.digest(), 'uint8'), 1, []);
hex = sprintf('%02x', digest);
end
