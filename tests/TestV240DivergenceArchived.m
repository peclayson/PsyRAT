classdef TestV240DivergenceArchived < PsyRATTestBase
    % Optional component replay against authenticated synthetic A09 files.
    methods (Test)
        function gamma05(t)
            checkSavedFit(t,'g05', ...
                'a77b093f46cd90983283e82a623a0173518b91414aab6cbb019bf018a14006c6', ...
                {'ef2a2add458231d6ebf275b7c6fc3e94549ff1a24b926cb8d6f117b18649f986', ...
                 '225658175bda350531f7323f39a28b06d5c2c0ca844f00e42753ccda10735cb0'}, [0 0], 0);
        end

        function gamma29(t)
            % The archived exports are older than the ruling that events not
            % measured together have no error covariance (S14, in analysis 29
            % since 2026-12-22). It moved 366 numbers in these exports, each by
            % less than 0.1%, so that much is allowed here. Numbers that are
            % whole in the archive, text, withheld cells and the counts of
            % rows and columns must still match exactly.
            checkSavedFit(t,'g29', ...
                'b432d7f440791cf8ebc643d57f894176132b1c4a98dca9a3c1a82580a13d7bdc', ...
                {'4bba3afdab261466ff48058c708ece24544801632b58435c4aeac8a0ee852474', ...
                 'cc98b77c13fd21bfab6a8869c0c002b49cf21174a451cee91c127c02a117077c'}, [8 3], 0.001);
        end
    end
end

function checkSavedFit(t,key,matHash,chainHashes,byChain,tolerance)
root = getenv('PSYRAT_V240_DIVERGENCE_FIXTURES');
t.assumeNotEmpty(root,'Authenticated A09 fixture packet is supplied by the release coordinator.');
input = fullfile(root,key);
filename = [key '.psyrat'];
source = fullfile(input,filename);
t.assertEqual(psyrat_hash_file(source),matHash);
reference = sum(byChain);
for chain = 1:numel(byChain)
    raw = fullfile(input,sprintf('output-%d.csv',chain));
    t.assertEqual(psyrat_hash_file(raw),chainHashes{chain});
    t.verifyEqual(countRaw(t,raw),byChain(chain));
end
archived = load(source,'-mat');
original = archived.psyrat_data;
t.assertEqual(original.rel.nchains,2);
t.assertFalse(isfield(original.rel.out.conv,'ndivergent'));
t.verifyEqual(original.rel.out.conv.converged,1);
t.verifyEqual(original.rel.out.conv.final_inference,'unassessed');

fixture = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
folder = fixture.Folder;
copy = original;
copy.proc.savepath = folder;
copy.proc.savename = filename;
[freshNotice, freshAck] = psyrat_convergence_notice(copy.rel);
if reference > 0
    t.verifyTrue(freshAck);
    t.verifySubstring(freshNotice,sprintf('Sampling produced %d divergent transition(s).',reference));
else
    t.verifyFalse(contains(freshNotice,'divergent transition(s)'));
end

target = fullfile(folder,filename);
psyrat_save_result(target,copy);
stored = load(target,'-mat');
reopened = stored.psyrat_data;
t.verifyTrue(isequaln(reopened,copy));
t.verifyTrue(isequaln(reopened.rel,original.rel));
[notice, ack] = psyrat_convergence_notice(reopened.rel);
t.verifyEqual(notice,freshNotice);
t.verifyEqual(ack,freshAck);

cfg = jsondecode(fileread(psyrat_write_runconfig(reopened,psyrat_defaults())));
t.verifyTrue(cfg.diagnostics.ndivergent_complete);
t.verifyFalse(cfg.diagnostics.ndivergent_conflict);
t.verifyEqual(cfg.diagnostics.ndivergent,reference);
t.verifyEqual(cfg.diagnostics.ndivergent_known,reference);
t.verifyEqual(cfg.diagnostics.converged,1);
t.verifyEqual(cfg.diagnostics.final_inference,'unassessed');

for pass = {'fresh','reopen'}
    stage = pass{1};
    dst = fullfile(folder,stage);
    mkdir(dst);
    item = copy;
    if strcmp(stage,'reopen')
        item = reopened;
    end
    if strcmp(key,'g05')
        item = psyrat_relsummary('psyrat_data',item,'analysis','trt','gcoeff',1,'reltype',3, ...
            'relcutoff',.1,'meascutoff',2,'relcentmeas',1,'CI',.95,'interactive',false);
    end
    report = psyrat_report(item,'outdir',dst,'format','csv');
    countLine = sprintf('Divergent transitions: %d',reference);
    t.verifyEqual(report.provenance(startsWith(report.provenance,'Divergent transitions:')),{countLine});
    t.assertNumElements(report.files,3);
    for k = 1:numel(report.files)
        [~,name,ext] = fileparts(report.files{k});
        actual = fileread(report.files{k});
        expected = fileread(fullfile(input,stage,[name ext]));
        t.verifySubstring(actual,['"' countLine '"']);
        t.verifySubstring(actual,'Early-workflow Rhat/ESS check: passed');
        t.verifySubstring(actual,'Final-inference readiness: unassessed');
        compareBody(t,csvBody(t,actual),csvBody(t,expected),tolerance,[stage ' ' name]);
    end
end
t.verifyEqual(psyrat_hash_file(source),matHash);
end

function compareBody(t,actual,expected,tolerance,label)
% With tolerance 0 every line must match exactly. Otherwise a number that is
% not whole in EXPECTED may differ by that fraction, and how it is written is
% not checked.
if tolerance == 0
    t.verifyEqual(actual,expected,label);
    return
end
t.assertNumElements(actual,numel(expected),label);
for k = 1:numel(expected)
    a = split(actual(k),',');
    b = split(expected(k),',');
    t.assertNumElements(a,numel(b),label);
    x = str2double(a);
    y = str2double(b);
    near = isfinite(y) & mod(y,1) ~= 0 & abs(x-y) <= tolerance*abs(y);
    t.verifyEqual(a(~near),b(~near),sprintf('%s, line %d',label,k));
end
end

function total = countRaw(t,filename)
lines = splitlines(string(fileread(filename)));
t.assertTrue(any(contains(lines,'save_warmup = false')));
t.assertTrue(any(endsWith(strtrim(lines),'(Total)')));
content = lines(~startsWith(lines,"#") & strlength(lines)>0);
t.assertNumElements(content,251);
names = split(content(1),',');
col = find(names == "divergent__");
t.assertNumElements(col,1);
total = 0;
for j = 2:numel(content)
    tokens = split(content(j),',');
    t.assertNumElements(tokens,numel(names));
    t.assertTrue(tokens(col) == "0" || tokens(col) == "1");
    total = total + double(tokens(col) == "1");
end
end

function data = csvBody(t,csv)
lines = splitlines(string(csv));
separator = find(lines == '""',1);
t.assertNotEmpty(separator);
data = lines(separator+1:end);
end
