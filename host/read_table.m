function a = read_table(fname, ncol)
% READ_TABLE  Read a whitespace-separated numeric table of NCOL columns.
%   read_numeric.m is hard-wired to three columns, which is right for a
%   capture file but not for the golden model's probe record (seven).
%   Skips '#' and '%' comment lines.
    fid = fopen(fname, "r");
    if fid < 0, error("cannot open %s", fname); end
    a = [];
    try
        fmt = repmat("%f ", 1, ncol);
        c = textscan(fid, fmt, "CommentStyle", "#");
        if ~isempty(c) && ~isempty(c{1})
            a = zeros(numel(c{1}), ncol);
            for k = 1:ncol, a(:,k) = c{k}; end
        end
    catch
        a = [];
    end
    fclose(fid);
    if isempty(a)
        error(["%s has no readable numeric rows of %d columns"], fname, ncol);
    end
end
