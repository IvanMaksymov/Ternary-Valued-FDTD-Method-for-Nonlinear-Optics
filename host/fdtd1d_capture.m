% ====================================================================
% fdtd1d_capture.m -- capture the 1D ternary FDTD probe stream from the
%                     Tang Nano 20K and write it to disk.
%
% THE SAMPLING RATE.  One received frame is one completed FDTD step,
% because the solver stalls until its frame has gone out.  So the sample
% interval in PHYSICAL time is exactly the Courant number
% S = 2^(MC_LOG - M_LOG), and every frequency reported downstream is in
% physical units, not Hz of wall clock.  A transmitter on a free-running
% timer would send every Nth step instead, and the spectrum of that
% decimated stream is aliased beyond recovery however well the solver is
% running.  This script therefore CHECKS the step byte rather than
% trusting it.
%
% Frame format, SIX bytes:
%     [0] 0xA5          sync
%     [1] symbol as int8, one of -1, 0, +1
%     [2] state[23:16]  int24 big-endian
%     [3] state[15:8]
%     [4] state[7:0]
%     [5] step_count[7:0], which MUST advance by exactly one per frame
%
% Six, not five: max|a| here is 88064, which does not fit the 16-bit
% field the 2D core used, and truncating it would end the bit-exactness
% claim the project exists to make.
%
% Commands: 'R' reset, 'G' run, 'S' stop, 'D' diagnostic (report the
% source sample), 'F' field, 'V' probe the vacuum cell, 'E' probe the
% dielectric cell.
%
% CAST TO DOUBLE ON EVERY READ.  fread returns uint8, and integer
% arithmetic in Octave saturates within its class instead of promoting:
% payload(2)*65536 evaluates to 255 and v-256 to 0.  Every negative
% field sample then reads back as +255 and every -1 symbol as 0.  In the
% 2D project this was misdiagnosed as a hardware fault for hours.
%
% Requires the instrument-control package:
%     pkg install -forge instrument-control
% ====================================================================

clear; close all;

% safe_close lives in its own file: a script-local function goes out of
% scope before onCleanup runs, the cleanup throws, and the port is left
% OPEN -- after which the next opener reads nothing for ever while every
% other layer looks healthy.
if exist("host", "dir"), addpath("host"); end
pkg load instrument-control;

SERIAL_PORT = getenv("FDTD_PORT");
if isempty(SERIAL_PORT)
    SERIAL_PORT = ["/dev/serial/by-id/" ...
                   "usb-SIPEED_USB_Debugger_2025030317-if01-port0"];
end
BAUD_RATE = 115200;

% Everything physical comes from build/params.vh, written by the golden
% model, so the host cannot disagree with the bitstream about S.
PAR     = read_params("build/params.vh");
M_LOG   = PAR.M_LOG;
MC_LOG  = PAR.MC_LOG;
M       = PAR.M;
S       = PAR.S;
WAVELEN = PAR.WAVELEN;
NSAMP   = PAR.NSTEP;          % same length as the reference run

% Diagnostic mode: the board reports the RAW SOURCE ROM SAMPLE in the
% state field -- before the turn-on envelope, deliberately.  The envelope
% is a staircase of octaves that takes ENV_SHIFT0 whole source periods to
% reach full amplitude, so a capture short enough to be practical sees a
% source of amplitude SRC>>8 and would declare a working board faulty.
% What this check is actually asking is whether the ROM initialised in
% the bitstream, and the raw sample answers exactly that.
%
% The captured column must be a sine of amplitude 2^(MC_LOG-1) repeating
% every 2^SPP_LOG steps.  If it is constant or zero, a ROM did not
% initialise and nothing downstream means anything.  Run this ONCE after
% any change to the build.
DIAG_SOURCE = ~isempty(getenv("FDTD_DIAG"));
PROBE_VAC   = ~isempty(getenv("FDTD_VAC"));
SRC_AMP     = 2^(MC_LOG - 1);          % SRC_AMP_NUM/DEN = 1/2

if DIAG_SOURCE
    % One full source period plus a margin: enough to see both halves of
    % the sine and to measure its period, and about 10 s on the link.
    NSAMP = PAR.SPP + round(PAR.SPP/8);
end

FIELD_FILE = "fpga1d_state.txt";
if PROBE_VAC, FIELD_FILE = "fpga1d_state_vac.txt"; end
if DIAG_SOURCE, FIELD_FILE = "fpga1d_diag.txt"; end

printf("------------------------------------------------\n");
printf("grid                    %d cells, interface at %d\n", PAR.NX, PAR.XI);
printf("Courant number S        %.6g   (1/%d)\n", S, round(1/S));
printf("steps per period        %d  (exact)\n", PAR.SPP);
printf("source period           %g time units -> f0 = %.6g\n", ...
       WAVELEN, 1/WAVELEN);
if PROBE_VAC
    probe_cell = PAR.PROBE_V;  probe_name = "vacuum";      probe_cmd = "V";
else
    probe_cell = PAR.PROBE_D;  probe_name = "dielectric";  probe_cmd = "E";
end
printf("probe cell              %d (%s)\n", probe_cell, probe_name);
printf("record length           %d steps = %.4g time units = %.1f periods\n", ...
       NSAMP, NSAMP*S, NSAMP*S/WAVELEN);
printf("FFT resolution          %.6g   (f0 is bin %d)\n", ...
       1/(NSAMP*S), round(NSAMP*S/WAVELEN));
printf("Nyquist                 %.6g\n", 1/(2*S));
printf("estimated wall time     %.1f min at 6 bytes/frame, %d baud\n", ...
       NSAMP*6*10/BAUD_RATE/60, BAUD_RATE);
printf("------------------------------------------------\n");

% ----------------------------------------------------------------
% open the port and start the solver
% ----------------------------------------------------------------

s = serial(SERIAL_PORT, BAUD_RATE);
set(s, "timeout", 10);
fopen(s);
cleanup_obj = onCleanup(@() safe_close(s));

pause(0.3);
srl_flush(s);

fwrite(s, uint8("R"), "uint8");                      % reset
pause(0.1);
if DIAG_SOURCE
    fwrite(s, uint8("D"), "uint8");
    printf("DIAGNOSTIC MODE: the state column is the SOURCE sample.\n");
else
    fwrite(s, uint8("F"), "uint8");
end
pause(0.1);
fwrite(s, uint8(probe_cmd), "uint8");                 % probe select
pause(0.1);
fwrite(s, uint8("G"), "uint8");                      % run
printf("reset and run sent; collecting %d frames...\n", NSAMP);

% ----------------------------------------------------------------
% collect frames, in BLOCKS.
%
% READING ONE BYTE AT A TIME LOSES BYTES.  The earlier version called
% fread(s,1) to hunt for the sync marker and fread(s,5) for the payload,
% i.e. two calls per frame, ~3800 calls per second at this frame rate.
% Octave's per-call overhead is then comparable to the time it takes the
% driver buffer to fill, and under any hiccup -- a progress printf, the
% garbage collector -- the kernel buffer overruns and bytes are dropped.
%
% The symptom is NOT a clean failure.  The reader resynchronises, so the
% capture still completes and still looks like a field; only ~9 % of the
% frames are quietly corrupt, and they dominate the min, the max and any
% period estimated from zero crossings.  That is exactly what made a
% working board report "VERDICT: FAIL -- wrong amplitude": the amplitude
% was measured on the corrupted samples.
%
% The 2D core got away with it at 5 bytes per frame; 6 bytes is 19 %
% more line rate and it does not.
%
% So: pull whole blocks off the port and parse them in memory.  One
% fread per ~1000 frames instead of two per frame.
% ----------------------------------------------------------------

sym   = zeros(1, NSAMP);
state = zeros(1, NSAMP);
stepb = zeros(1, NSAMP);
n = 0; nresync = 0; ndup = 0; ndrop = 0; prev = -1; ntimeout = 0;
PROGRESS_EVERY = max(1000, round(NSAMP/40));   % ~40 progress lines
CHUNK   = 6144;                                % 1024 frames per read
buf     = zeros(0, 1);
t_start = time();
aborted = false;

while n < NSAMP

    % ---- top up the buffer ----
    if numel(buf) < 6
        blk = double(fread(s, CHUNK, "uint8"));   % double(): see the header
        if isempty(blk)
            ntimeout = ntimeout + 1;
            if ntimeout > 20
                printf("\n  *** the board stopped sending after %d frames.\n", n);
                printf("      Check led1 is blinking; if led0 blinks and led1\n");
                printf("      is dark, the core or the frame sender stalled.\n");
                aborted = true;
                break;
            end
            continue;
        end
        ntimeout = 0;
        buf = [buf; blk(:)];
    end

    % ---- parse every whole frame in the buffer ----
    i = 1;
    L = numel(buf);
    while (i + 5 <= L) && (n < NSAMP)
        if buf(i) != 165                         % 0xA5
            i = i + 1;
            nresync = nresync + 1;
            continue;
        end

        v = buf(i+1);
        if v >= 128, v = v - 256; end            % int8

        a = buf(i+2)*65536 + buf(i+3)*256 + buf(i+4);
        if a >= 8388608, a = a - 16777216; end   % int24 big-endian

        sb = buf(i+5);

        % Continuity of the step byte.  A duplicated or dropped frame
        % still decodes and still looks like a field; only the sample
        % rate is wrong, by an integer factor, which silently rescales
        % every frequency in the result.
        if prev >= 0
            d = mod(sb - prev, 256);
            if d == 0
                ndup = ndup + 1;
                prev = sb;
                i = i + 6;
                continue;
            elseif d > 1
                ndrop = ndrop + (d - 1);
            end
        end
        prev = sb;

        n = n + 1;
        sym(n)   = v;
        state(n) = a;
        stepb(n) = sb;
        i = i + 6;

        if mod(n, PROGRESS_EVERY) == 0
            el = time() - t_start;
            printf("  %d / %d   (%.0f%%, %.1f min elapsed, %.1f min left)\n", ...
                   n, NSAMP, 100*n/NSAMP, el/60, el/60*(NSAMP-n)/n);
        end
    end
    buf = buf(i:end);

    % ---- early abort on a stream that is already worthless ----
    %
    % A corrupt record takes just as long to collect as a good one, and
    % every frequency derived from it is wrong by the corresponding
    % factor.  There is no point spending seven minutes proving that.
    if ~aborted && n >= 2000 && (ndup + ndrop) > 0.01 * n
        printf("\n  *** ABORTING at %d frames: %d duplicates and %d drops\n", ...
               n, ndup, ndrop);
        printf("      is %.1f %% of the record, so the sample rate is not\n", ...
               100*(ndup+ndrop)/n);
        printf("      one frame per step and every frequency below would\n");
        printf("      be wrong.  Run `make raw` to see the true frame\n");
        printf("      length on the wire before capturing again.\n");
        aborted = true;
        break;
    end
end

if aborted
    NSAMP = n;
    sym = sym(1:n);  state = state(1:n);  stepb = stepb(1:n);
end


fwrite(s, uint8("S"), "uint8");              % stop
printf("done in %.1f min.  %d resync bytes discarded.\n", ...
       (time()-t_start)/60, nresync);
printf("duplicate frames discarded: %d\n", ndup);
printf("dropped samples detected:   %d\n", ndrop);
% Report the loss as a RATE, not a raw count.  A handful of glitches in
% 800,000 frames is a lost byte on the link and does not move any
% spectrum; a few per cent means the sample rate is not one frame per
% step and every frequency is wrong by that factor.  Printing the same
% alarming paragraph for both teaches the reader to ignore it.
loss = (ndup + ndrop) / max(n, 1);
printf("frame loss                  %.4f %% of the record\n", 100*loss);
if loss > 0.01
    printf("\n  *** THE STREAM IS NOT ONE FRAME PER STEP.\n");
    printf("      Every frequency in the analysis is wrong by the\n");
    printf("      corresponding factor.  Run `make raw` to see the true\n");
    printf("      frame length on the wire.\n\n");
elseif loss > 0
    printf("  (a few lost frames at this rate do not move the spectrum;\n");
    printf("   the step byte caught them and they were discarded)\n");
end

% ----------------------------------------------------------------
% save
% ----------------------------------------------------------------

fid = fopen(FIELD_FILE, "w");
fprintf(fid, "# step symbol state   (field = state/%d in units of A)\n", M);
for k = 1:NSAMP
    fprintf(fid, "%d %d %d\n", k-1, sym(k), state(k));
end
fclose(fid);
printf("stream saved to %s\n", FIELD_FILE);

% ----------------------------------------------------------------
% diagnostic verdict
% ----------------------------------------------------------------

if DIAG_SOURCE
    printf("------------------------------------------------\n");
    printf("source ROM check\n");
    printf("  expected amplitude   %d\n", SRC_AMP);
    printf("  observed min / max   %d / %d\n", min(state), max(state));
    printf("  distinct values      %d\n", numel(unique(state)));
    printf("  expected period      %d steps\n", PAR.SPP);
    % Period from the zero crossings, which is independent of amplitude
    % and is what distinguishes a correct ROM from a plausible one.
    zc = find(state(1:end-1) < 0 & state(2:end) >= 0);
    if numel(zc) >= 2
        printf("  measured period      %.0f steps\n", mean(diff(zc)));
    else
        printf("  measured period      (fewer than two rising zero crossings)\n");
    end
    if max(state) == min(state)
        printf("  VERDICT: FAIL -- the source is CONSTANT.  The ROM did\n");
        printf("           not initialise.  Check that build/sine_lut.hex\n");
        printf("           exists when yosys runs and that $readmemh is\n");
        printf("           given a macro or literal, never a parameter.\n");
    elseif abs(max(state) - SRC_AMP) > 0.05*SRC_AMP || min(state) >= 0
        printf("  VERDICT: FAIL -- wrong amplitude, or no negative half.\n");
        printf("           Expected +/-%d from the raw ROM.  Note this is\n", SRC_AMP);
        printf("           BEFORE the turn-on envelope, so the ramp is not\n");
        printf("           the explanation.\n");
    else
        printf("  VERDICT: PASS -- the source ROM is correct.\n");
    end
    printf("------------------------------------------------\n");
    figure("name", "source sample");
    plot(state(1:min(end, 2*PAR.SPP)), "-");
    xlabel("step"); ylabel("source sample (state units)");
    title("source ROM as the hardware sees it"); grid on;
    print(gcf, "fig1d_diag.png", "-dpng", "-r150");

    % Close the port EXPLICITLY before returning.  A bare return leaves
    % onCleanup to fire after the script's locals have gone out of
    % scope, the cleanup throws, and the port is never closed.
    % safe_close prints its own confirmation; clearing the cleanup
    % object here runs it exactly once.
    clear cleanup_obj;
    return;
end

printf("\nnow run:  make spectrum\n");

clear cleanup_obj;
