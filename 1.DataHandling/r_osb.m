function [data] = r_osb(fname,data)
% R_OSB  Read satellite observable-specific biases (Bias-SINEX OSB).
%
% Every satellite OSB record in the file is read, whatever its signal.
%   data.osb.val.(sys).(code)(prn)  bias in seconds, NaN if not given
%   data.osb.std.(sys).(code)(prn)  formal error in seconds
%   data.osb.info                   product information:
%       .ac      analysis centre (first 3 characters of the file name)
%       .pcc_mw  true if satellite antenna PCO/PCV were applied when the
%                Melbourne-Wubbena (wide-lane) biases were estimated
% If a signal has several records, the one valid at the first
% observation epoch is used.

nsat = struct('G',32,'R',26,'E',36,'C',62);
osb.val = struct('G',struct(),'R',struct(),'E',struct(),'C',struct());
osb.std = osb.val;

[~,nm,ext] = fileparts(fname);
info.ac     = upper(nm(1:min(3,length(nm))));
info.file   = [nm ext];
info.pcc_mw = [];

% reference epoch: first observation
tf = data.rnx.head.time.first;
tref = datenum(tf(1),tf(2),tf(3),tf(4),tf(5),0);

try
    txt = fileread(fname);
catch ME
    data.err.cod = 1;
    data.err.msg = {['Error message:',ME.message]};
    return
end
lines = regexp(txt,'\r?\n','split');

covered = struct('G',struct(),'R',struct(),'E',struct(),'C',struct());
ncyc = 0;
for i=1:numel(lines)
    line = lines{i};
    if length(line)<92
        % header keywords / comments
        if contains(line,'SATELLITE_ANTENNA_PCC_APPLIED_TO_MW_LC')
            info.pcc_mw = contains(upper(line),'YES');
        elseif contains(upper(line),'WITHOUT APPLYING ANTENNA PCO')
            info.pcc_mw = false;
        end
        continue
    end
    if ~strcmp(line(2:4),'OSB') || ~isempty(strtrim(line(16:24)))
        if contains(line,'SATELLITE_ANTENNA_PCC_APPLIED_TO_MW_LC')
            info.pcc_mw = contains(upper(line),'YES');
        end
        continue   % not a satellite OSB record
    end
    sys = line(12);
    if ~isfield(nsat,sys), continue, end
    prn = sscanf(line(13:14),'%d');
    if isempty(prn) || prn<1 || prn>nsat.(sys), continue, end
    sgn = strtrim(line(26:29));
    if length(sgn)~=3 || ~isletter(sgn(1)), continue, end
    unit = strtrim(line(66:69));
    val  = sscanf(line(71:91),'%f');
    sd   = sscanf(line(93:min(103,length(line))),'%f');
    if isempty(val), continue, end
    if strcmpi(unit,'ns')
        val = val*1e-9;
        if ~isempty(sd), sd = sd*1e-9; end
    else
        ncyc = ncyc + 1;   % cycle units are not supported
        continue
    end
    if isempty(sd), sd = NaN; end

    t1 = sinex_time(line(36:49));
    t2 = sinex_time(line(51:64));
    inside = (tref>=t1) && (tref<=t2 || t2<=t1);

    if ~isfield(osb.val.(sys),sgn)
        osb.val.(sys).(sgn) = NaN(nsat.(sys),1);
        osb.std.(sys).(sgn) = NaN(nsat.(sys),1);
        covered.(sys).(sgn) = false(nsat.(sys),1);
    end
    % a record valid at the reference epoch overrides any other record
    if inside || (isnan(osb.val.(sys).(sgn)(prn)) && ~covered.(sys).(sgn)(prn))
        osb.val.(sys).(sgn)(prn) = val;
        osb.std.(sys).(sgn)(prn) = sd;
        covered.(sys).(sgn)(prn) = covered.(sys).(sgn)(prn) || inside;
    end
end

if isempty(info.pcc_mw)
    info.pcc_mw = true;   % convention of most analysis centres
end
if ncyc>0
    warning('PPPH:osb','%d OSB records given in cycles were ignored.',ncyc);
end

osb.info  = info;
data.osb  = osb;
end

function t = sinex_time(s)
% 'YYYY:DDD:SSSSS' -> datenum
v = sscanf(strrep(s,':',' '),'%d');
if numel(v)<3
    t = NaN; return
end
yy = v(1);
if yy<100, yy = yy + 2000; end
t = datenum(yy,1,1) + v(2) - 1 + v(3)/86400;
end
