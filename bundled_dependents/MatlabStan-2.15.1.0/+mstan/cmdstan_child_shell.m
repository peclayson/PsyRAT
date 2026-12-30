function command = cmdstan_child_shell(command,args)
%CMDSTAN_CHILD_SHELL Quote Linux CmdStan arguments for a system() invocation.
% The legacy command is retained on macOS and Windows. Linux arguments are
% passed literally, including whitespace, quotes and shell metacharacters.
if ~strncmpi(computer('arch'),'glnx',4)
    return
end
args = mstan.cmdstan_child_command(args);
quote = char(39);
literalQuote = [quote '"' quote '"' quote];
for k = 1:numel(args)
    args{k} = [quote strrep(args{k},quote,literalQuote) quote];
end
command = strjoin(args,' ');
end
