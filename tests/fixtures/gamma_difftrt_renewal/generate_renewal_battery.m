function generate_renewal_battery(varargin)
%GENERATE_RENEWAL_BATTERY Write the fixtures, the pins and the self-manifest of the renewal battery.
%   GENERATE_RENEWAL_BATTERY() writes into the pin folder,
%   PsyRATRenewalBattery.pinFolder() (tests/fixtures/gamma_difftrt_renewal/
%   pins, or the folder named by PSYRAT_RENEWAL_PIN_DIR when that is set):
%     input_run.csv
%         the CSV fixture psyrat_run reads in the entry-point emission
%         (PsyRATRenewalBattery.writeRunCsv: the one-moderator input table);
%     draws_a16_1d.mat, draws_a15_2d_2strata.mat
%         the battery's stored draws: two synthetic Gamma 15/16 results built
%         with tests/helpers/PsyRATGammaGateFixture (real MatlabStan mcmc
%         stores, the production capture records), with two fitted occasion
%         levels, seed 12345 and the shipped priors, saved in packed form
%         (PsyRATRenewalBattery.pack) under the variable 'packed';
%     pinned_digests.txt
%         one line per battery entry, "<name><TAB><sha256>", after three
%         comment lines that name the schema, this script, the MATLAB version
%         and the platform. The entries and the canonical serialization are
%         defined in tests/helpers/PsyRATRenewalBattery.m;
%     pinned_closure.txt
%         the closure of the certificate as installed now, one line per file
%         and per member of a bundled directory, "<side><TAB><path><TAB>
%         <sha256>". A later re-issue compares the installed closure with
%         this one and is refused when a file outside the battery's covered
%         list changed (PsyRATRenewalBattery.reissueCheck);
%     battery_manifest.txt
%         the SELF-MANIFEST: the SHA-256 of the battery's own code (the
%         helper, this script, the battery test, psyrat_canonical_digest)
%         and of each file above,
%         written last. Its own SHA-256 is printed at the end; the freeze
%         record carries it, and the battery test compares itself with the
%         manifest.
%   GENERATE_RENEWAL_BATTERY('OutputFolder',F) writes into the absolute
%   folder F instead (created if absent), so that the generator can be
%   exercised without leaving pins in the repository; run the battery
%   against F by setting PSYRAT_RENEWAL_PIN_DIR to F.
%   It refuses to overwrite any of these files. GENERATE_RENEWAL_BATTERY(
%   ...,'Force',true) overwrites them; do that only to re-pin deliberately,
%   and never to make a failing battery pass (Spec 3.4, after owner Ruling
%   3, requires "a fixed deterministic battery"). A re-pin changes the
%   manifest's SHA-256, so it shows against the freeze record.
%
%   WHEN (instruction of the orchestrating session of 2026-11-20, to be
%   confirmed by the maintainer). The pins are generated and committed AT
%   THE FREEZE, not before; earlier runs go to an OutputFolder outside the
%   repository. Run it only after:
%     1. unit 8b is merged (the sensitivity engine is on the summary side
%        and its outputs are pinned),
%     2. the unit-9 branch is rebased onto it,
%     3. the unit-9 diffs to existing files are applied
%        (unit09_existing_files.diff: the capture records the CmdStan
%        version and build and so changes the stored draws' capture records;
%        the summary carries the label; the psyrat_computevarcomp hunk writes
%        the sampler-argument sidecar this script pins).
%   Pins written earlier are stale. Validated pins must be taken from the
%   tree the freeze record names, on the platform and MATLAB version it
%   names (the pins are exact on one machine only; PsyRATRenewalBattery
%   header).
%
%   HOW TO RUN IT, in MATLAB, from the repository root:
%       addpath(pwd); addpath(genpath(fullfile(pwd,'subroutines')));
%       addpath(genpath(fullfile(pwd,'tests','helpers')));
%       addpath(fullfile(pwd,'bundled_dependents','MatlabStan-2.15.1.0'));
%       addpath(fullfile(pwd,'bundled_dependents','MatlabProcessManager-0.5.1'));
%       addpath(fullfile(pwd,'tests','fixtures','gamma_difftrt_renewal'));
%       generate_renewal_battery('OutputFolder','/absolute/folder')   % a trial
%       generate_renewal_battery()                                   % at the freeze
%   No CmdStan is needed: both emission halves stop before CmdStan through
%   the emit hooks. Expect a few minutes (gate and sensitivity calls; not
%   measured). Then run the battery (tests/integration/
%   TestGammaDifftrtRenewalBattery.m; its header gives the command) and, at
%   the freeze, commit the six files and record the manifest's SHA-256 in
%   the freeze record.
%
%   ORDER INSIDE THE SCRIPT. The closure is hashed FIRST, so that a closure
%   that cannot be hashed stops the script before anything is written. Then
%   the CSV and the stored draws are written and SAVED, the battery is
%   computed from the SAVED files (the same route the test takes), so the
%   pins are of what the test will load, the closure is written, and the
%   manifest last.
%
%   The global random stream is saved and restored around the build
%   (PsyRATGammaGateFixture does so itself as well).

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

p = inputParser;
p.addParameter('Force',false);
p.addParameter('OutputFolder','');
p.parse(varargin{:});
force = isequal(p.Results.Force,true);
folder = PsyRATRenewalBattery.folderOr(p.Results.OutputFolder);
if ~isempty(p.Results.OutputFolder) && ~startsWith(char(p.Results.OutputFolder),filesep) && ...
        isempty(regexp(char(p.Results.OutputFolder),'^[A-Za-z]:[\\/]','once'))
    error('generate_renewal_battery:folder','OutputFolder must be an absolute folder.');
end
if exist(folder,'dir') ~= 7
    mkdir(folder);
end

pinned = PsyRATRenewalBattery.pinnedFile(folder);
closure = PsyRATRenewalBattery.closureFile(folder);
csv = PsyRATRenewalBattery.runCsvFile(folder);
manifest = PsyRATRenewalBattery.manifestFile(folder);
names = PsyRATRenewalBattery.StoredDraws(:,1);
targets = [cellfun(@(n) PsyRATRenewalBattery.drawsFile(n,folder),names,'UniformOutput',false); ...
    {pinned; closure; csv; manifest}];
existing = targets(cellfun(@isfile,targets));
if ~isempty(existing) && ~force
    error('generate_renewal_battery:exists', ...
        ['%s already exists. The battery is pinned once; pass ''Force'',true only to ' ...
        're-pin deliberately.'],existing{1});
end
%The sensitivity engine must be present (unit 8b merged; step 1 above).
if exist('psyrat_gamma_difftrt_sensitivity','file') ~= 2 || ...
        exist('psyrat_gamma_difftrt_sensitivity_table','file') ~= 2
    error('generate_renewal_battery:order', ...
        ['The unit-8b sensitivity engine is not on the path. Merge unit 8b, rebase, ' ...
        'apply the unit-9 diffs, and only then pin the battery.']);
end

%0. Both certificate sides of the installed code must be complete (unit 9b,
%round 2), then the closure is hashed (written in step 4).
[cok,cwhy] = PsyRATRenewalBattery.certificatesComplete( ...
    psyrat_gamma_difftrt_certificate('fit_files'),psyrat_gamma_difftrt_certificate('summary'));
if ~cok
    error('generate_renewal_battery:certificate','%s No pins are written.',cwhy);
end
T = PsyRATRenewalBattery.closureTable();
if isempty(T) || any(cellfun(@isempty,T(:,3)))
    error('generate_renewal_battery:closure', ...
        ['Some closure file could not be hashed (a missing file, a shadowed function, ' ...
        'or a bundled dependency not on the path); see psyrat_gamma_difftrt_certificate.']);
end

%The recording hook of the capture must not write files while the fixtures
%are built.
oldRecord = getenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR');
restoreRecord = onCleanup(@() setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR',oldRecord));
setenv('PSYRAT_GAMMA_DIFFTRT_RECORD_DIR','');
saved = rng;
restoreRng = onCleanup(@() rng(saved));

%1. The CSV fixture of the entry-point emission.
PsyRATRenewalBattery.writeRunCsv(csv);
fprintf('Wrote %s\n',csv);

%2. The stored draws.
for k = 1:numel(names)
    REL = PsyRATRenewalBattery.buildDraws(names{k});
    packed = PsyRATRenewalBattery.pack(REL);
    save(PsyRATRenewalBattery.drawsFile(names{k},folder),'packed','-v7');
    fprintf('Wrote %s\n',PsyRATRenewalBattery.drawsFile(names{k},folder));
end

%3. The battery, from the saved files.
%The serializer's scratch file goes to a scratch folder beside the output
%folder, never into it (unit 9b, round 2); removed afterwards.
%Removed by onCleanup, also when compute fails (unit 9b, round 4); a folder
%that existed before is left as it was.
scratch = [folder '_scratch'];
if exist(scratch,'dir') ~= 7
    mkdir(scratch);
    removeScratch = onCleanup(@() rmdir(scratch,'s'));
end
E = PsyRATRenewalBattery.compute('saved',folder,scratch);
clear removeScratch
PsyRATRenewalBattery.writePinned(E,pinned);
fprintf('Wrote %s (%d entries)\n',pinned,size(E,1));

%4. The closure hashed in step 0, after checking that nothing changed while
%the battery ran.
if ~isequal(PsyRATRenewalBattery.closureTable(),T)
    error('generate_renewal_battery:closureChanged', ...
        'The closure changed while the battery was computed; nothing is valid. Re-run.');
end
PsyRATRenewalBattery.writeClosure(T,closure);
fprintf('Wrote %s (%d files)\n',closure,size(T,1));

%5. The self-manifest, last.
hex = PsyRATRenewalBattery.writeManifest(PsyRATRenewalBattery.manifestRows(folder),manifest);
fprintf('Wrote %s\nSelf-manifest SHA-256 (for the freeze record): %s\n',manifest,hex);
clear restoreRng restoreRecord
end
