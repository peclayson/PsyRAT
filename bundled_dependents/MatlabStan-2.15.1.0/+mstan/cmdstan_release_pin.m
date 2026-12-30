function pin = cmdstan_release_pin()
% Byte identities from the official generic CmdStan release tarball.

pin.version = '2.40.0';
pin.archive_sha256 = '26d21c9737b35728e926f9b7a5d7362b38dc23e2e7d5e166c890e1fa74dac90c';
pin.sources = { ...
    fullfile('makefile'), 'e851da7df04e0c0229bc1851eb24e28fa00b99cec2cf4cb29325418f1d81a1dc'; ...
    fullfile('make','stanc'), '87602c21500d547c6152e59199cc5fb62e21287dda744635eda0326ffcea4bea'; ...
    fullfile('make','program'), 'e177977d067020c062960a90e33f4203b56305820586769557b07c89e76d2b99'; ...
    fullfile('stan','src','stan','version.hpp'), 'ec306f312f73493af5e722a2f2316b68081b11346a84a5396def4af15d3aa376'};
if ismac
    asset = 'mac-stanc';
    digest = 'f096b89c513e75493885cabd720975943f1a99da2d5d2e24cfa64fcb20e72844';
elseif ispc
    asset = 'windows-stanc';
    digest = 'ae112bf8c8a2e3834decc0fc942c910b2976db46b8519596999ed0c97947719d';
else
    asset = 'linux-stanc';
    digest = '29306a35092c7f6c1aa20df903ddb9dcd83af5995ba37630324a2e019d05e6f4';
end
pin.asset = fullfile('bin',asset);
pin.stanc_sha256 = digest;
if ispc
    pin.stanc = fullfile('bin','stanc.exe');
else
    pin.stanc = fullfile('bin','stanc');
end
end
