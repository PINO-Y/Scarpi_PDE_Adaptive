function manifest = experiment_source_manifest(project_root)
% Hash sources, never load previously generated numerical data.
files = [dir(fullfile(project_root, 'src', '*.m')); ...
    dir(fullfile(project_root, 'experiments', '*.m'))];
[~, order] = sort({files.name});
files = files(order);
manifest = repmat(struct('path', '', 'sha256', ''), numel(files), 1);
for k = 1:numel(files)
    file = fullfile(files(k).folder, files(k).name);
    fid = fopen(file, 'rb');
    assert(fid >= 0, 'Cannot read source file %s.', file);
    cleanup = onCleanup(@() fclose(fid));
    bytes = fread(fid, Inf, '*uint8');
    clear cleanup;
    digest = java.security.MessageDigest.getInstance('SHA-256');
    digest.update(bytes);
    hash = typecast(digest.digest(), 'uint8');
    manifest(k).path = strrep(file(numel(project_root)+2:end), '\', '/');
    manifest(k).sha256 = lower(reshape(dec2hex(hash, 2).', 1, []));
end
end
