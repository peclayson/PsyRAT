function R = psyrat_gamma_ssrho_csvrows(file)
%PSYRAT_GAMMA_SSRHO_CSVROWS Read one CmdStan output file with draw identities.
%
%   R = psyrat_gamma_ssrho_csvrows(file)
%
%Gamma design 21 needs three things that the usual draw extraction does not
%give: the saved draws of each chain in sampling order, the exact bytes of
%each saved line (its SHA-256 is the draw's identity), and the sampler
%settings recorded in the file header. This function reads one chain's CSV
%file directly and returns all three. It must be called right after the fit,
%because the next fit in the same working folder writes over the file.
%
%Reading rules. They follow the reference implementation of the frozen
%method where it reads a complete file of saved draws, and are stricter
%where a file is damaged or also holds warmup draws:
% - A line that starts with "#" is a comment. Before the column header,
%   comments of the form "# name = value" supply the sampler settings.
% - Blank lines are skipped.
% - The first remaining line is the column header.
% - Every later remaining line is one saved draw, in sampling order. If the
%   file also holds warmup draws (save_warmup), only the lines after
%   "# Adaptation terminated" count.
% - A complete file ends with CmdStan's timing footer. A file without it is
%   returned with complete = false, and the caller must not use it.
% - A draw found after the footer, a draw whose value count differs from
%   the header, a field that is not a number, and an empty or repeated
%   column name are errors.
%
%Input
% file - path to a CmdStan output CSV.
%
%Output: struct R
% file      - the path read.
% sha256    - SHA-256 of the whole file.
% names     - 1-by-K cell array of column names, in file order.
% draws     - N-by-K matrix of saved draws, rows in sampling order.
% linehash  - N-by-1 cell array; SHA-256 of each saved line's raw bytes,
%             including its line feed.
% meta      - struct of header settings as text (id, seed, num_samples,
%             num_warmup, save_warmup, thin, delta, max_depth, sig_figs,
%             init, model and the three stan_version fields). A setting that
%             the file does not record is absent.
% complete  - true when the timing footer was found.
% nrows     - N.
%
%See also PSYRAT_GAMMA_SSRHO_FIT, PSYRAT_GAMMA_SSRHO_SHA256.

% SPDX-License-Identifier: GPL-3.0-or-later

fid = fopen(file, 'r');
if fid < 0
    error('psyrat_gamma_ssrho:csvOpen', 'Could not open the CmdStan output file %s.', file);
end
closer = onCleanup(@() fclose(fid));
bytes = fread(fid, inf, '*uint8')';
clear closer

wanted = {'id', 'seed', 'model', 'stan_version_major', 'stan_version_minor', ...
    'stan_version_patch', 'num_samples', 'num_warmup', 'save_warmup', 'thin', ...
    'delta', 'max_depth', 'sig_figs', 'init'};

R = struct('file', file, 'sha256', psyrat_gamma_ssrho_sha256(bytes), 'names', {{}}, ...
    'draws', zeros(0, 0), 'linehash', {cell(0, 1)}, 'meta', struct(), ...
    'complete', false, 'nrows', 0);

%Line boundaries. Each line keeps its line feed, because the line feed is
%part of the bytes that identify a draw. A last line without a line feed is
%still a line.
feed = find(bytes == 10);
first = [1, feed + 1];
last = [feed, numel(bytes)];
keep = first <= last;
first = first(keep); last = last(keep);

header_seen = false; adapted = false; footer = false;
rows = cell(numel(first), 1); hashes = cell(numel(first), 1); n = 0;
for k = 1:numel(first)
    raw = bytes(first(k):last(k));
    if raw(1) == uint8('#')
        txt = char(raw);
        if ~header_seen
            tok = regexp(txt, '^#\s*(\w+)\s*=\s*([^\r\n]+)', 'tokens', 'once');
            if ~isempty(tok) && any(strcmp(tok{1}, wanted))
                value = regexprep(tok{2}, ' \(Default\)$', '');
                R.meta.(tok{1}) = strtrim(value);
            end
        end
        adapted = adapted || strncmp(txt, '# Adaptation terminated', 23);
        footer = footer || (strncmp(txt, '# ', 2) && contains(txt, '(Total)'));
        continue
    end
    txt = strtrim(char(raw));
    if isempty(txt)
        continue
    end
    if ~header_seen
        %Adjacent commas are kept as an empty name, so that a damaged
        %header cannot lose a column without being noticed.
        R.names = strsplit(txt, ',', 'CollapseDelimiters', false);
        if any(cellfun(@isempty, R.names))
            error('psyrat_gamma_ssrho:csvHeader', ...
                'An empty column name in the header of %s.', file);
        end
        if numel(unique(R.names)) ~= numel(R.names)
            error('psyrat_gamma_ssrho:csvHeader', ...
                'Duplicate column names in the header of %s.', file);
        end
        header_seen = true;
        continue
    end
    warm = isfield(R.meta, 'save_warmup') && any(strcmp(R.meta.save_warmup, {'true', '1'}));
    if warm && ~adapted
        continue
    end
    %Every field must be a number and the whole line must be consumed. The
    %comma count guards against a line that stops being numeric part way.
    [values, ~, ~, next] = sscanf(txt, '%f,');
    values = values';
    if numel(values) ~= numel(R.names) || footer || next ~= numel(txt) + 1 || ...
            nnz(txt == ',') ~= numel(R.names) - 1
        error('psyrat_gamma_ssrho:csvRow', ...
            'Malformed saved draw %d in %s.', n + 1, file);
    end
    n = n + 1;
    rows{n} = values;
    hashes{n} = psyrat_gamma_ssrho_sha256(raw);
end
if ~header_seen
    error('psyrat_gamma_ssrho:csvHeader', 'No column header was found in %s.', file);
end
R.draws = vertcat(rows{1:n});
if n == 0
    R.draws = zeros(0, numel(R.names));
end
R.linehash = hashes(1:n);
R.complete = footer;
R.nrows = n;
end
