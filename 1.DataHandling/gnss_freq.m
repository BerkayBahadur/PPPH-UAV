function [freq,wavl] = gnss_freq(sys,prn,fno,glok)
% GNSS_FREQ  Carrier frequency (Hz) and wavelength (m) of a RINEX band.
%   sys  : 'G','R','E','C','J','S'
%   prn  : satellite number (used for GLONASS FDMA channels)
%   fno  : RINEX band number (1,2,5,6,7,8 ...)
%   glok : optional GLONASS frequency channel numbers indexed by slot,
%          normally read from the RINEX header (GLONASS SLOT / FRQ #).
% Unknown combinations return NaN.

c = 299792458;
f0 = 10.23e6;
freq = NaN;

switch sys
    case {'G','J'}
        switch fno
            case 1, freq = f0*154;
            case 2, freq = f0*120;
            case 5, freq = f0*115;
            case 6, freq = f0*125;
        end
    case 'R'
        switch fno
            case {1,2}
                k = glo_channel(prn,nargin>3 && ~isempty(glok),glok);
                if fno==1
                    freq = (1602 + 9/16*k)*1e6;
                else
                    freq = (1246 + 7/16*k)*1e6;
                end
            case 3, freq = f0*117.5;
            case 4, freq = f0*156.5;
            case 6, freq = f0*122;
        end
    case 'E'
        switch fno
            case 1, freq = f0*154;
            case 5, freq = f0*115;
            case 6, freq = f0*125;
            case 7, freq = f0*118;
            case 8, freq = f0*116.5;
        end
    case 'C'
        switch fno
            case 1, freq = f0*154;
            case 2, freq = f0*152.6;
            case 5, freq = f0*115;
            case 6, freq = f0*124;
            case 7, freq = f0*118;
            case 8, freq = f0*116.5;
        end
    case 'S'
        switch fno
            case 1, freq = f0*154;
            case 5, freq = f0*115;
        end
end
wavl = c/freq;
end

function k = glo_channel(prn,useHeader,glok)
% Channels from the RINEX header if available, otherwise a built-in table
% (slots 1-24 valid 2022-2024, slots 25-26 from IGS RINEX headers of 2024;
% may change when satellites are replaced).
persistent warned
tab = [1 -4 5 6 1 -4 5 6 -2 -7 0 -1 -2 -7 0 -1 4 -3 3 2 4 -3 3 2 -5 -6];
k = NaN;
hasHeader = useHeader && any(~isnan(glok));
if hasHeader && prn<=numel(glok) && ~isnan(glok(prn))
    k = glok(prn);
elseif prn<=numel(tab)
    k = tab(prn);
    % warn only if the header gives no channels at all (slots that are not
    % listed in the header are simply not observed)
    if ~hasHeader && isempty(warned)
        warning('PPPH:glonass', ['GLONASS frequency channels not found in the ' ...
            'RINEX header; a built-in table is used.']);
        warned = true;
    end
end
end
