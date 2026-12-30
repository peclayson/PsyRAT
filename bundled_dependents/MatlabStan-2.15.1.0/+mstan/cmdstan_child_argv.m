function argv = cmdstan_child_argv(args)
%CMDSTAN_CHILD_ARGV Build the Java ProcessBuilder vector for one invocation.
args = mstan.cmdstan_child_command(args);
argv = javaArray('java.lang.String',numel(args));
for k = 1:numel(args)
    argv(k) = java.lang.String(char(args{k}));
end
end
