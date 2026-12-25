function otl = r_blq(fname, marker)
% R_BLQ  Read the ocean tide loading coefficients of one station from a
% BLQ file (Onsala Space Observatory format, 11 constituents
% M2 S2 N2 K2 K1 O1 P1 Q1 Mf Mm Ssa).
%   otl.amp(3,11)  amplitudes (m): radial (up), tangential west, south
%   otl.pha(3,11)  Greenwich phase lags (deg), same order
%   otl.name       station name found in the file
% The station is matched on the first 4 characters of the marker name
% (case-insensitive). otl is empty if the file or the station is missing.

otl = [];
if nargin<2 || isempty(fname) || isempty(marker), return, end
fid = fopen(fname,'r');
if fid<0
    warning('PPPH:blq','BLQ file %s not found: no ocean tide loading applied.', fname);
    return
end
key = upper(strtrim(marker));
key = key(1:min(4,numel(key)));
vals = [];
while true
    t = fgetl(fid);
    if ~ischar(t), break, end
    if startsWith(strtrim(t),'$$') || isempty(strtrim(t)), continue, end
    nm = upper(strtrim(t));
    if numel(nm)>=4 && strcmp(nm(1:4),key) && isempty(sscanf(nm,'%f'))
        vals = NaN(6,11); r = 0;
        while r<6
            t = fgetl(fid);
            if ~ischar(t), break, end
            if startsWith(strtrim(t),'$$'), continue, end
            v = sscanf(t,'%f')';
            if numel(v)==11, r = r + 1; vals(r,:) = v; end
        end
        if r==6, otl.name = strtrim(nm); break, end
        vals = [];
    end
end
fclose(fid);
if isempty(vals)
    warning('PPPH:blq','Station %s not found in %s: no ocean tide loading applied.', key, fname);
    otl = []; return
end
otl.amp = vals(1:3,:);
otl.pha = vals(4:6,:);
end
