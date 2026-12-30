function assert_fresh_target(source,writing)
% Reject collisions before creating a .stan file or starting Make.
% Check directory entries including broken links. Never clear a prior target.
[parent,name,ext] = fileparts(source);
directory = java.io.File(parent);
if ~strcmp(ext,'.stan') || ~directory.isAbsolute() || ~directory.isDirectory() || ...
        isempty(regexp(name,'^[a-zA-Z0-9_][a-zA-Z0-9_-]*$','once')) || ...
        ~isempty(regexp(source,'[\s#$%*?=\[\]]','once'))
    error('StanModel:unsafeTarget','Use a simple model name in an absolute path without spaces or Make syntax.');
end
entries = directory.list();
if isempty(entries) && ~directory.canRead()
    error('StanModel:unsafeTarget','Cannot inspect target directory.');
end
suffixes = {'','.exe','.hpp','.d','.o','.obj','.cpp','.hpp.gch','.hpp.pch'};
if writing
    suffixes{end+1} = '.stan';
else
    f = java.io.File(source);
    if ~f.isFile() || java.nio.file.Files.isSymbolicLink(f.toPath())
        error('StanModel:unsafeTarget','Model source must be a regular file.');
    end
end
names = cell(1,numel(entries));
for j = 1:numel(entries)
    names{j} = char(entries(j));
end
for k = 1:numel(suffixes)
    target = [name suffixes{k}];
    if any(strcmpi(target,names))
        error('StanModel:staleTarget','Existing target %s. Use a new model name or an empty directory.',target);
    end
end
end
