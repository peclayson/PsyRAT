function receipt = model_fingerprint(source,binary)
% A dispatch receipt belongs to one exact set of build outputs.
[parent,name] = fileparts(source);
paths = {source,fullfile(parent,[name '.hpp']),binary};
receipt.paths = paths;
receipt.sha256 = cell(1,3);
for i = 1:3
    f = java.io.File(paths{i});
    if ~f.isFile() || f.length() <= 0 || java.nio.file.Files.isSymbolicLink(f.toPath())
        error('StanModel:missingArtifact','Missing, empty or linked model artifact %s.',paths{i});
    end
    receipt.sha256{i} = psyrat_hash_file(paths{i});
end
end
