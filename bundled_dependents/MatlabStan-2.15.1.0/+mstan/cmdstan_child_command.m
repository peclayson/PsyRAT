function command = cmdstan_child_command(command,linuxArgs)
%CMDSTAN_CHILD_COMMAND Clear inherited loader overrides for Linux CmdStan.
% A char command retains its original shell or Java tokenization. A cell
% vector retains one text value per argument. An optional Linux-only cell
% vector can replace a legacy char command when argument boundaries are known.
if ~strncmpi(computer('arch'),'glnx',4)
    return
end
if nargin == 2
    command = linuxArgs;
end
prefix = {'/usr/bin/env','-u','LD_LIBRARY_PATH','-u','LD_PRELOAD'};
if iscell(command)
    command = cellfun(@char,command,'UniformOutput',false);
    if iscolumn(command) && ~isrow(command)
        command = [prefix(:); command];
    else
        command = [prefix command];
    end
else
    command = [strjoin(prefix,' ') ' ' command];
end
end
