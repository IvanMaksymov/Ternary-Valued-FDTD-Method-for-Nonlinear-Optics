function p = read_params(fname)
% READ_PARAMS  Read build/params.vh, which the C golden model writes.
%
%   The physical parameters must come from ONE place.  Duplicating
%   MC_LOG in this script and in the build silently analyses a capture
%   with the wrong Courant number: every frequency, the transient
%   estimate and the whole spectrum scale by the ratio of the two, and
%   nothing in the output looks wrong.  In the 2D project five of the
%   seven bugs that cost real time were one number written twice.
%
%   Returns a struct with every integer `define in the file (NX, XI,
%   M_LOG, MC_LOG, W, NL_BITS, LUT_LOG, PRESCALE_LOG, SPP_LOG, SRC_X,
%   PROBE_V, PROBE_D, NSTEP, LAMBDA, ...) plus the derived fields:
%
%     S        Courant number, 2^(MC_LOG-M_LOG)
%     M        2^M_LOG
%     WAVELEN  source period in PHYSICAL time units = LAMBDA
%     SPP      steps per source period = 2^SPP_LOG, EXACTLY
%
%   SPP is exact here, not a rounded ratio, because the source index is
%   a prescaled counter rather than a truncated phase accumulator.  That
%   is the whole reason LAMBDA is constrained to a power of two.
    if nargin < 1, fname = "build/params.vh"; end
    fid = fopen(fname, "r");
    if fid < 0
        error(["cannot open %s -- run 'make params' so the golden " ...
               "model regenerates it"], fname);
    end
    p = struct();
    while true
        l = fgetl(fid);
        if ~ischar(l), break; end
        t = regexp(strtrim(l), '^`define\s+FDTD_(\w+)\s+(-?\d+)\s*$', "tokens");
        if ~isempty(t)
            p.(t{1}{1}) = str2double(t{1}{2});
        end
    end
    fclose(fid);

    need = {"NX","XI","M_LOG","MC_LOG","SPP_LOG","LAMBDA","PROBE_D","NSTEP"};
    for k = 1:numel(need)
        if ~isfield(p, need{k})
            error("%s does not define FDTD_%s", fname, need{k});
        end
    end

    p.S       = 2^(p.MC_LOG - p.M_LOG);
    p.M       = 2^p.M_LOG;
    p.SPP     = 2^p.SPP_LOG;             % steps per source period, exact
    p.WAVELEN = p.LAMBDA;                % physical period = LAMBDA (c = 1)

    % Consistency check that costs nothing and catches a mis-set LAMBDA:
    % steps/period must equal LAMBDA/S.
    if abs(p.SPP - p.LAMBDA / p.S) > 0.5
        error(["params.vh is inconsistent: 2^SPP_LOG = %g but LAMBDA/S " ...
               "= %g.  LAMBDA must be a power of two."], p.SPP, p.LAMBDA/p.S);
    end
end
