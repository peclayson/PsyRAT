function psyrat_verify_cmdstan_archive(pathname)
% Refuse an installer archive with any identity other than the pinned release.
pin = mstan.cmdstan_release_pin();
if ~isfile(pathname) || ~strcmp(psyrat_hash_file(pathname),pin.archive_sha256)
    error('CmdStan:archivePin','The download is not the official CmdStan %s release archive.',pin.version);
end
end
