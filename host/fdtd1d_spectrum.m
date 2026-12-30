% ====================================================================
% fdtd1d_spectrum.m -- OFFLINE harmonic analysis of a captured probe
% stream.  No serial port is involved; re-run it as often as you like.
%
% WHAT IS BEING MEASURED.  The grid is vacuum for x < XI and a Kerr
% dielectric for x >= XI, driven at f0 = 1/LAMBDA.  A centrosymmetric
% chi(3) medium converts the pump to its THIRD harmonic -- degenerate
% four-wave mixing, f0 + f0 + f0 -> 3f0 -- and, by cascade, to 5f0.  It
% cannot produce EVEN harmonics at all: three-field mixing of {f0, 3f0}
% reaches 3f0 and 5f0 but never 2f0 or 4f0.
%
% That makes the even bins a FREE CORRECTNESS CHECK on the whole
% nonlinear path, and this script reports them as such.  In the float
% reference they sit ~95 dB below the pump.  In the ternary run they are
% the quantisation floor, and the figure that matters is how far the
% real third harmonic stands above them.
%
% FOUR THINGS THIS SCRIPT DOES THAT A BARE fft() DOES NOT.
%
% 1.  It discards the turn-on transient properly.  The wave needs
%     |probe - source| * n / S steps to arrive, and the broadband
%     transient from switching the source on then needs a further
%     DOMAIN TRANSIT to leave through the absorbing boundaries.  Cutting
%     only to the arrival time leaves that transient inside the window,
%     where it fills the even bins and makes the nonlinearity look
%     wrong: measured at 400,000 steps the apparent 2f0 suppression was
%     42 dB, and at 800,000 steps, with the same build, 92 dB.
%
% 2.  It checks the record is long enough to separate the harmonics.
%     Resolution is 1/(N*S) and the harmonics are spaced 1/LAMBDA apart,
%     so a record of P source periods puts them P bins apart.
%
% 3.  It reads the Courant number from build/params.vh rather than
%     holding its own copy.  Analysing a capture with another build's S
%     rescales every frequency in the result and nothing looks wrong.
%
% 4.  It reports harmonic RATIOS, not absolute bin heights.  The
%     conversion efficiency a3/a1 is the physical quantity, and it is
%     what converges to the floating-point reference as S falls.
% ====================================================================

clear; close all;
if exist("host", "dir"), addpath("host"); end

% ----------------------------------------------------------------
% which capture, and which reference
% ----------------------------------------------------------------
INFILE  = getenv("FDTD_IN");
if isempty(INFILE), INFILE = "fpga1d_state.txt"; end
PARFILE = getenv("FDTD_PAR");
if isempty(PARFILE), PARFILE = "build/params.vh"; end
REFFILE = getenv("FDTD_REF");
if isempty(REFFILE), REFFILE = "build/ref_probe.txt"; end

if ~exist(INFILE, "file")
    error(["no capture at %s.  Run `make capture` first, or set " ...
           "FDTD_IN to point at one."], INFILE);
end
printf("capture %s   parameters %s\n", INFILE, PARFILE);

PAR     = read_params(PARFILE);
NX      = PAR.NX;    XI = PAR.XI;
S       = PAR.S;     M  = PAR.M;
LAMBDA  = PAR.LAMBDA;
SRC_X   = PAR.SRC_X;
PROBE   = PAR.PROBE_D;
f0      = 1 / LAMBDA;

NHARM        = 6;        % harmonics to report
SETTLE_TRANS = 1.0;      % domain transits to discard after arrival
USE_WINDOW   = true;

% ----------------------------------------------------------------
% load
% ----------------------------------------------------------------
raw = read_numeric(INFILE);
if isempty(raw), error("no data in %s", INFILE); end
step  = raw(:,1)';
sym   = raw(:,2)';
state = raw(:,3)' / M;                 % field units of A
Ntot  = numel(state);

% ----------------------------------------------------------------
% transient
%
% Two distinct timescales, and only using both gives a clean spectrum:
%   arrival   = optical path from the source to the probe, in cells,
%               divided by S.  The path crosses the interface, so the
%               dielectric part counts n = sqrt(eps_r) times.
%   transit   = the whole domain at the slower of the two speeds, which
%               is how long the switch-on transient takes to reach a
%               boundary and be absorbed.
% ----------------------------------------------------------------
n_r      = sqrt(2.25);                             % index of the dielectric
path     = (XI - SRC_X) + n_r * max(PROBE - XI, 0);
arrive   = ceil(path / S);
transit  = ceil((XI + n_r*(NX - XI)) / S);

nz = find(state ~= 0, 1);
if isempty(nz), nz = arrive; end

skip_want = nz + round(SETTLE_TRANS * transit);
MINSAMP   = round(8 * LAMBDA / S);                 % refuse under 8 periods

short_record = false;
if skip_want + MINSAMP <= Ntot
    skip = skip_want;
elseif nz + MINSAMP <= Ntot
    skip = nz;
    printf("  note: record too short to discard a full domain transit;\n");
    printf("        the even-harmonic bins below will read HIGH.\n");
else
    skip = nz;
    short_record = true;
end

N = Ntot - skip;
if N < 64
    error(["the record is %d samples and the wave only reaches the probe " ...
           "at step %d, so there is nothing to analyse."], Ntot, nz);
end
% Snap the analysis window to a whole number of source periods, so the
% harmonic lines land exactly on FFT bins.  Without this the
% nearest-bin reading loses a different amount of amplitude at each
% harmonic and the reported conversion efficiency depends on the window
% length: measured here at S = 1/256, 32.328 periods gave 18.25 % and
% 32.270 periods gave 17.43 % for the same data, against 17.02 % when
% snapped.  LAMBDA/S is an exact integer because LAMBDA is a power of
% two.
spp  = round(LAMBDA / S);
nwin = floor((Ntot - skip) / spp) * spp;
if nwin >= spp
    N = nwin;
end
x = state(skip+1:skip+N);
y = sym(skip+1:skip+N);
periods = N * S / LAMBDA;

printf("------------------------------------------------\n");
printf("grid                    %d cells, interface at %d\n", NX, XI);
printf("Courant number S        %.6g  (1/%d), OSR ~ %.0f\n", ...
       S, round(1/S), 1.11/S);
printf("samples in file         %d\n", Ntot);
printf("wave arrives at step    %d  (predicted %d from %.1f optical cells)\n", ...
       nz, arrive, path);
printf("domain transit          %d steps\n", transit);
printf("transient discarded     %d steps\n", skip);
printf("record analysed         %d steps = %.4g time units = %.1f periods\n", ...
       N, N*S, periods);
printf("FFT resolution          %.6g   (f0 is bin %d, 3f0 bin %d)\n", ...
       1/(N*S), round(f0*N*S), round(3*f0*N*S));
printf("Nyquist                 %.6g\n", 1/(2*S));
if short_record
    printf("\n  *** RECORD TOO SHORT.  Everything below is dominated by\n");
    printf("      the turn-on step.\n");
end
if periods < 20
    printf("\n  *** only %.1f source periods: the harmonics are only %d\n", ...
           periods, round(f0*N*S));
    printf("      bins apart and the window leaks between them.\n");
end
printf("------------------------------------------------\n");

% ----------------------------------------------------------------
% spectra.  Two different quantities, kept apart deliberately:
%   state/M   the state field a*A/M, which converges to the reference
%   sym       the raw emitted symbols, no reconstruction filter at all
% ----------------------------------------------------------------
if USE_WINDOW
    w = 0.5 * (1 - cos(2*pi*(0:N-1)/(N-1)));       % Hann, written out
else
    w = ones(1, N);
end
cg = mean(w);
nf = floor(N/2) + 1;
f  = (0:nf-1) / (N * S);

Ps = fft((x - mean(x)) .* w);  Ps = abs(Ps(1:nf)) / (N*cg/2);
Py = fft((y - mean(y)) .* w);  Py = abs(Py(1:nf)) / (N*cg/2);

amp = zeros(1, NHARM);
for k = 1:NHARM
    [~, i] = min(abs(f - k*f0));
    amp(k) = Ps(i);
end

% ----------------------------------------------------------------
% the float reference, if the golden model wrote one
% ----------------------------------------------------------------
have_ref = false;
if exist(REFFILE, "file")
    R = read_table(REFFILE, 7);
    % columns: step symV aV fV symD aD fD
    if size(R,2) >= 7 && size(R,1) > skip + 64
        fr = R(skip+1:min(end, skip+N), 7)';
        Nr = numel(fr);
        wr = 0.5 * (1 - cos(2*pi*(0:Nr-1)/(Nr-1)));
        Pr = fft((fr - mean(fr)) .* wr); Pr = abs(Pr(1:floor(Nr/2)+1)) ...
             / (Nr*mean(wr)/2);
        fref = (0:numel(Pr)-1) / (Nr * S);
        ampr = zeros(1, NHARM);
        for k = 1:NHARM
            [~, i] = min(abs(fref - k*f0));
            ampr(k) = Pr(i);
        end
        have_ref = true;
    end
end

% ----------------------------------------------------------------
% report
% ----------------------------------------------------------------
printf("\nharmonic content at the dielectric probe (cell %d)\n", PROBE);
if have_ref
    printf("  k   f_k       ternary      dB below f0   float ref    dB      parity\n");
    for k = 1:NHARM
        printf("  %d   %.5f   %.4e   %7.1f      %.4e  %6.1f   %s\n", ...
               k, k*f0, amp(k), -20*log10(amp(k)/amp(1)), ...
               ampr(k), -20*log10(max(ampr(k),eps)/ampr(1)), ...
               harm_parity(k));
    end
    % NOTE: two adjacent strings joined by a line continuation are only
    % concatenated INSIDE brackets.  Bare "a" ... "b" is a parse error,
    % and Octave reports it as nothing more informative than
    %     error: source: error sourcing file
    % with no line number -- so keep long formats on one line, or wrap
    % them in [ ].
    printf("\n  third-harmonic conversion  ternary %.3f %%   float %.3f %%   ratio %.4f\n", ...
           100*amp(3)/amp(1), 100*ampr(3)/ampr(1), ...
           (amp(3)/amp(1)) / (ampr(3)/ampr(1)));
    printf("  pump amplitude             ternary %.5f   float %.5f   error %+.2f %%\n", ...
           amp(1), ampr(1), 100*(amp(1)-ampr(1))/ampr(1));
else
    printf("  k   f_k       ternary      dB below f0   parity\n");
    for k = 1:NHARM
        printf("  %d   %.5f   %.4e   %7.1f      %s\n", ...
               k, k*f0, amp(k), -20*log10(amp(k)/amp(1)), harm_parity(k));
    end
    printf("\n  third-harmonic conversion  %.3f %%\n", 100*amp(3)/amp(1));
    printf("  (no float reference at %s; run `make ref` for the\n", REFFILE);
    printf("   side-by-side comparison)\n");
end

% The even-harmonic verdict.  This is the check the physics gives free.
%
% A SINGLE BIN IS THE WRONG MEASURE OF A NOISE FLOOR.  In the coherent
% normalisation used above, a broadband component's per-bin amplitude
% falls as 1/sqrt(N), so a longer record reports a quieter floor for no
% physical reason; holding the number of PERIODS fixed across an S sweep
% does not hold N fixed, and reading single bins has already inverted a
% conclusion once in this project.  Summing |X|^2 over a band of FIXED
% PHYSICAL WIDTH removes the artefact: the bin count in the band is
% B*N*S = B*T, constant when T is.  This matches band_noise() in
% host/plot_thg.py, so the two analysers report the same margin.
BAND_W = 0.5;                       % band width, in units of f0
even_floor = 0;
for k = [2 4 6]
    lo = (k - BAND_W/2) * f0;
    hi = (k + BAND_W/2) * f0;
    m  = (f > lo) & (f < hi);
    even_floor = max(even_floor, sqrt(sum(Ps(m).^2)));
end
if even_floor <= 0
    % no bins fell in the band -- only possible for a record of under a
    % few periods.  Fall back to the single-bin reading rather than
    % taking log10(0) and printing -Inf.
    even_floor = max([amp(2), amp(4), amp(6)]);
    printf("    (record too short for a band integral; single bins used)\n");
end
printf("\n  EVEN-HARMONIC CHECK -- chi(3) is centrosymmetric and the\n");
printf("  ROM address is |a|, so these bins carry no signal; what is\n");
printf("  in them measures the residual departure from odd symmetry\n");
printf("  -- the quantisation floor together with the small DC offset\n");
printf("  held by the undrained accumulator -- integrated over a band\n");
printf("  of fixed physical width.\n");
printf("    worst even band     %.4e  = %.1f dB below the pump\n", ...
       even_floor, -20*log10(even_floor/amp(1)));
printf("    third harmonic      %.4e  = %.1f dB ABOVE that floor\n", ...
       amp(3), 20*log10(amp(3)/even_floor));
if amp(3) < 4 * even_floor
    printf("    VERDICT: MARGINAL -- the third harmonic is less than 12 dB\n");
    printf("             above the floor.  Lower S (raise the OSR) or\n");
    printf("             lengthen the record before quoting a conversion\n");
    printf("             efficiency from this capture.\n");
else
    printf("    VERDICT: OK -- the third harmonic stands clear of the floor.\n");
end
printf("------------------------------------------------\n");

% ----------------------------------------------------------------
% plots.  Zeros are floored before the log axis: semilogy silently drops
% non-positive points and warns once for every one of them.
% ----------------------------------------------------------------
flo = max(Ps, eps);
fly = max(Py, eps);
t   = (0:N-1) * S;
figs = {};

h1 = figure("name", "state field at the probe");
plot(t, x, "-");
xlabel("physical time"); ylabel("a^{E} A / M   (units of A)");
title(sprintf("ternary state field in the Kerr medium, S = 1/%d", round(1/S)));
grid on;
figs{end+1} = {h1, "waveform"};

h2 = figure("name", "harmonics");
semilogy(f, flo, "-", "linewidth", 1.2); hold on;
yl = ylim();
for k = 1:NHARM
    if mod(k,2) == 1
        plot([k*f0 k*f0], yl, "k--", "linewidth", 1.0);
    else
        plot([k*f0 k*f0], yl, "-", "color", [0.75 0.4 0.4]);
    end
end
if have_ref, semilogy(fref, max(Pr,eps), "-", "linewidth", 1.0); end
hold off;
xlim([0 (NHARM+1)*f0]); ylim(yl);
xlabel("frequency (physical units)"); ylabel("amplitude");
if have_ref
    legend("ternary state field", "odd harmonics (allowed)", ...
           "even harmonics (forbidden)", "float reference", ...
           "location", "southwest");
else
    legend("ternary state field", "odd harmonics (allowed)", ...
           "even harmonics (forbidden)", "location", "southwest");
end
title("third-harmonic generation; even bins are the quantisation floor");
grid on;
figs{end+1} = {h2, "harmonics"};

h3 = figure("name", "full band");
semilogy(f, flo, "-"); hold on;
semilogy(f, fly, "-"); hold off;
xlabel("frequency (physical units)"); ylabel("amplitude");
legend("state field", "raw symbols", "location", "southwest");
title("full band to Nyquist: the shaped quantisation error rises with f");
grid on;
figs{end+1} = {h3, "fullband"};

% ----------------------------------------------------------------
% Save the figures.  Octave exits when a script ends and takes its
% windows with it, so a figure that is only displayed is lost the moment
% the script returns.  Saving is also what makes the result
% reproducible: the PNGs go in the repository, the screen does not.
% `make spectrum` runs octave --persist so the windows stay open too.
% ----------------------------------------------------------------
for k = 1:numel(figs)
    if ishandle(figs{k}{1})
        fn = sprintf("fig1d_%s.png", figs{k}{2});
        try
            print(figs{k}{1}, fn, "-dpng", "-r150");
            printf("saved %s\n", fn);
        catch err
            printf("could not save %s (%s)\n", fn, err.message);
        end
    end
end
