function printed = psyrat_gaussian9_console_summary(printed)
%PSYRAT_GAUSSIAN9_CONSOLE_SUMMARY Screen generated variance rows for display.
%CmdStan summaries render an array entry as err_var_Cell[index], or with
%dotted indices in older formats. Retain the original parser input and files.
row = '(?m)^[ \t]*err_var_Cell(?=[\[. \t])[^\r\n]*(\r\n|\n|$)';
replacement = regexprep(printed,row,'');
if ~strcmp(printed,replacement)
    printed = [replacement sprintf(['\nGaussian DoD residual variance means and MCSE ' ...
        'are withheld because the required posterior moments do not exist.\n'])];
end
end
