classdef PsyRATSessionGuard
    %PSYRATSESSIONGUARD Record and compare the session state a test class must leave unchanged.
    %
    % A test class that changes the MATLAB path, the current folder, the
    % default figure visibility or the set of open figures undoes each change
    % in its own test teardown. This guard checks that it did:
    % the class records the state in its TestClassSetup (snapshot) and, in
    % its TestClassTeardown, compares (compare), FAILS LOUDLY when anything
    % survived, and restores the recorded state (restore) so that the later
    % classes of the same MATLAB session do not run under a leaked path.
    %
    % Usage in a class:
    %   properties
    %       SessionAtSetup
    %   end
    %   methods (TestClassSetup)
    %       function recordSession(t)
    %           t.SessionAtSetup = PsyRATSessionGuard.snapshot();
    %       end
    %   end
    %   methods (TestClassTeardown)
    %       function sessionIsAsAtSetup(t)
    %           [leaked,msg] = PsyRATSessionGuard.compare(t.SessionAtSetup);
    %           if leaked
    %               PsyRATSessionGuard.restore(t.SessionAtSetup);
    %           end
    %           t.verifyFalse(leaked,['The class left the session changed: ' msg]);
    %       end
    %   end
    %
    % FIGURES. A figure opened since the snapshot and still open is a leak. A
    % figure open at the snapshot and closed since is NOT reported:
    % PsyRATTestBase closes every figure after each test (close all force),
    % so a figure that was open before a class started is always closed by
    % its end, and reporting it was a false failure (third review, m2).
    %
    % WHAT IS NOT COMPARED: environment variables, the warning state, loaded
    % class definitions and cleared functions, open files, temporary files and
    % folders, global variables, and the random stream (PsyRATTestBase
    % restores the stream after each test). Each test class restores what it
    % changes of these in its own teardowns; this guard does not check it.
    %
    % Written for the unit-9 test classes (TestGammaDifftrtCertificate,
    % TestGammaDifftrtRenewalMachinery, TestGammaDifftrtRenewalBattery). No
    % state is kept in this class; the snapshot is a plain struct.

    methods (Static)

        function S = snapshot()
            %The MATLAB path, the current folder, the root's
            %DefaultFigureVisible and the open figures, as they are now.
            S = struct('path',path,'folder',pwd, ...
                'default_figure_visible',get(groot,'DefaultFigureVisible'), ...
                'figures',findall(groot,'Type','figure'));
        end

        function [leaked,msg] = compare(S)
            %LEAKED is true when the path or the current folder differs from
            %the snapshot S; MSG names the path entries added and removed (or
            %a change of order only) and the folders.
            leaked = false;
            msg = '';
            cur = strsplit(path,pathsep);
            was = strsplit(S.path,pathsep);
            if ~isequal(cur,was)
                leaked = true;
                added = setdiff(cur,was,'stable');
                removed = setdiff(was,cur,'stable');
                if isempty(added) && isempty(removed)
                    msg = 'the order of the path entries changed. ';
                else
                    msg = sprintf('path entries added: {%s}; removed: {%s}. ', ...
                        strjoin(added,', '),strjoin(removed,', '));
                end
            end
            if ~strcmp(pwd,S.folder)
                leaked = true;
                msg = [msg sprintf('The current folder is %s; it was %s. ',pwd,S.folder)];
            end
            vis = get(groot,'DefaultFigureVisible');
            if ~isequal(char(vis),char(S.default_figure_visible))
                leaked = true;
                msg = [msg sprintf('DefaultFigureVisible is %s; it was %s. ',char(vis), ...
                    char(S.default_figure_visible))];
            end
            figs = findall(groot,'Type','figure');
            alive = S.figures(isvalid(S.figures));
            opened = setdiff(figs,alive);
            if ~isempty(opened)
                leaked = true;
                names = arrayfun(@(f) char(string(get(f,'Name'))),opened,'UniformOutput',false);
                msg = [msg sprintf('%d figure(s) left open: {%s}. ',numel(opened), ...
                    strjoin(reshape(names,1,[]),', '))];
            end
        end

        function restore(S)
            %Put the path, the current folder and DefaultFigureVisible back as
            %recorded, and close (force) every figure opened since.
            path(S.path);
            if exist(S.folder,'dir') == 7
                cd(S.folder);
            end
            set(groot,'DefaultFigureVisible',S.default_figure_visible);
            opened = setdiff(findall(groot,'Type','figure'),S.figures(isvalid(S.figures)));
            if ~isempty(opened)
                close(opened,'force');
            end
        end
    end
end
