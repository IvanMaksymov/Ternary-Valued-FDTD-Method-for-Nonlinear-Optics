function s = harm_parity(k)
% HARM_PARITY  Label a harmonic index as allowed or forbidden.
%   A centrosymmetric chi(3) medium mixes three fields, so from {f0, 3f0}
%   it can reach 3f0 and 5f0 but never 2f0 or 4f0.  Whatever appears in
%   an even bin is therefore not physics; it is the quantisation floor,
%   and that is what makes these bins a free correctness check.
%   Its own file because Octave requires one function per file unless
%   the caller is forced into script mode.
    if mod(k, 2) == 1
        s = "odd  (allowed)";
    else
        s = "EVEN (forbidden -> floor)";
    end
end
