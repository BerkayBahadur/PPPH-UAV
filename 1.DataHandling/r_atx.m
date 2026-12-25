function [data] = r_atx(fname,data,uatx,anttype)
% R_ATX  Read satellite and receiver antenna corrections (ANTEX 1.4).
%
%   uatx    : optional user ANTEX file with receiver antennas that are not
%             in the IGS file (e.g. embedded UAV antennas); searched only
%             for the receiver antenna, after fname
%   anttype : optional receiver antenna type ('MODEL RADOME'); overrides
%             the RINEX header (needed when the header field is empty)
% Antenna types are compared with repeated blanks collapsed, so
% 'TALHC882E NONE' matches 'TALHC882E       NONE'.
%
% PCO/PCV are stored per RINEX band number (1..9):
%   atx.gps/glo/gal/bds.neu(prn,:,band)   PCO north/east/up (mm)
%                      .nad{prn,band}     non-azimuth-dependent PCV (mm)
%                      .adp{prn,band}     azimuth-dependent PCV (mm), 1st column azimuth
%                      .daz(prn,:)        [dazi zen1 zen2 dzen]
%                      .sys               system character
%   atx.rcv.neu(s,:,band), .nad{s,band}, .adp{s,band}, .daz
%       with s = 1 GPS, 2 GLONASS, 3 Galileo, 4 BeiDou
%   atx.rcv.found  true if the RINEX antenna type was found
% Satellite entries are used only if they are valid at the first
% observation epoch (VALID FROM / VALID UNTIL).

if data.err.cod == 1
    return
end

nb = 9;
fld  = {'gps','glo','gal','bds'};
sysl = 'GREC';
nsat = [32 26 36 62];
for s=1:4
    atx.(fld{s}).neu = zeros(nsat(s),3,nb);
    atx.(fld{s}).nad = cell(nsat(s),nb);
    atx.(fld{s}).adp = cell(nsat(s),nb);
    atx.(fld{s}).daz = zeros(nsat(s),4);
    atx.(fld{s}).sys = sysl(s);
end
atx.rcv.neu = zeros(4,3,nb);
atx.rcv.nad = cell(4,nb);
atx.rcv.adp = cell(4,nb);
atx.rcv.daz = zeros(1,4);
atx.rcv.found = false;

if nargin < 3, uatx = ''; end
if nargin < 4, anttype = ''; end
type = '';
if ~isempty(anttype)
    type = anttype;
elseif isfield(data.rnx.head,'ant') && isfield(data.rnx.head.ant,'type')
    type = data.rnx.head.ant.type;
end
type = normtype(type);
atx.rcv.type = type;

tf = data.rnx.head.time.first;
tref = datenum(tf(1),tf(2),tf(3),tf(4),tf(5),0);

try
    txt = fileread(fname);
catch ME
    data.err.cod = 1;
    data.err.msg = {['Error message:',ME.message]};
    return
end
L = regexp(txt,'\r?\n','split');
nl = numel(L);

i = 0;
while i < nl
    i = i + 1;
    if ~strcmp(label(L{i}),'START OF ANTENNA'), continue, end
    % collect the antenna block
    j = i;
    while j < nl && ~strcmp(label(L{j}),'END OF ANTENNA')
        j = j + 1;
    end
    blk = L(i+1:j-1);
    i = j;

    hdr = blk{1};
    if ~strcmp(label(hdr),'TYPE / SERIAL NO'), continue, end
    sname = strtrim(pad60(hdr,21,40));
    issat = length(sname)==3 && any(sname(1)==sysl) && all(isstrprop(sname(2:3),'digit'));

    if issat
        s = find(sysl==sname(1));
        prn = str2double(sname(2:3));
        if prn<1 || prn>nsat(s), continue, end
        [ok,ant] = parse_block(blk,tref,true);
        if ~ok, continue, end
        f = fld{s};
        atx.(f).daz(prn,:) = ant.daz;
        for b=1:nb
            if ~isempty(ant.nad{s,b})
                atx.(f).neu(prn,:,b) = ant.neu(s,:,b);
                atx.(f).nad{prn,b}   = ant.nad{s,b};
                atx.(f).adp{prn,b}   = ant.adp{s,b};
            end
        end
    elseif ~isempty(type) && strcmp(normtype(pad60(hdr,1,20)),type) && ~atx.rcv.found
        [ok,ant] = parse_block(blk,tref,false);
        if ~ok, continue, end
        atx.rcv = set_rcv(atx.rcv,ant);
    end
end

% user antenna file (receiver antennas only)
if ~isempty(type) && ~atx.rcv.found && ~isempty(uatx)
    try
        U = regexp(fileread(uatx),'\r?\n','split');
    catch ME
        data.err.cod = 1;
        data.err.msg = {['Error message:',ME.message]};
        return
    end
    i = 0;
    while i < numel(U) && ~atx.rcv.found
        i = i + 1;
        if ~strcmp(label(U{i}),'START OF ANTENNA'), continue, end
        j = i;
        while j < numel(U) && ~strcmp(label(U{j}),'END OF ANTENNA'), j = j + 1; end
        blk = U(i+1:j-1);
        i = j;
        if isempty(blk) || ~strcmp(label(blk{1}),'TYPE / SERIAL NO'), continue, end
        if strcmp(normtype(pad60(blk{1},1,20)),type)
            [ok,ant] = parse_block(blk,tref,false);
            if ok
                atx.rcv = set_rcv(atx.rcv,ant);
                fprintf('Receiver antenna "%s" read from the user antenna file %s\n',type,uatx);
            end
        end
    end
end

if ~isempty(type) && ~atx.rcv.found
    warning('PPPH:atx','Receiver antenna "%s" not found in %s: no receiver PCO/PCV applied.',type,fname);
elseif isempty(type)
    warning('PPPH:atx','No antenna type in the RINEX header: no receiver PCO/PCV applied.');
end

data.atx = atx;
end

% -------------------------------------------------------------------------
function [ok,ant] = parse_block(blk,tref,checkValidity)
sysl = 'GREC';
nb = 9;
ant.neu = zeros(4,3,nb);
ant.nad = cell(4,nb);
ant.adp = cell(4,nb);
ant.daz = zeros(1,4);
ok = true;
dazi = 0; nzen = 0; t1 = -Inf; t2 = Inf;

k = 1;
while k <= numel(blk)
    tl = blk{k};
    lab = label(tl);
    switch lab
        case 'DAZI'
            dazi = sscanf(tl(3:8),'%f');
            ant.daz(1) = dazi;
        case 'ZEN1 / ZEN2 / DZEN'
            dz = sscanf(tl(3:20),'%f');
            ant.daz(2:4) = dz';
            nzen = round((dz(2)-dz(1))/dz(3)) + 1;
        case 'VALID FROM'
            t1 = antex_time(tl);
        case 'VALID UNTIL'
            t2 = antex_time(tl);
        case 'START OF FREQUENCY'
            s = find(sysl==tl(4),1);
            b = str2double(tl(5:6));
            k = k + 1;
            if isempty(s) || isnan(b) || b<1 || b>nb
                % skip this frequency
                while k<=numel(blk) && ~strcmp(label(blk{k}),'END OF FREQUENCY'), k = k + 1; end
                continue
            end
            ant.neu(s,:,b) = sscanf(blk{k},'%f',[1,3]);
            k = k + 1;
            ant.nad{s,b} = sscanf(blk{k}(9:end),'%f',[1,nzen]);
            if dazi>0
                na = round(360/dazi) + 1;
                adp = NaN(na,nzen+1);
                for a=1:na
                    k = k + 1;
                    adp(a,:) = sscanf(blk{k},'%f',[1,nzen+1]);
                end
                ant.adp{s,b} = adp;
            end
    end
    k = k + 1;
end

if checkValidity && (tref<t1 || tref>t2)
    ok = false;
end
end

function rcv = set_rcv(rcv,ant)
rcv.neu = ant.neu; rcv.nad = ant.nad; rcv.adp = ant.adp;
rcv.daz = ant.daz;
rcv.found = true;
end

function t = normtype(t)
% antenna type and radome, single-blank separated; a missing radome is NONE
% (IGS convention; some RINEX headers put the radome outside columns 21-40)
t = regexprep(strtrim(t),'\s+',' ');
if ~isempty(t) && ~contains(t,' '), t = [t ' NONE']; end
end

function lab = label(tl)
if length(tl)>60
    lab = strtrim(tl(61:end));
else
    lab = '';
end
end

function s = pad60(tl,a,b)
tl = [tl blanks(max(0,b-length(tl)))];
s = tl(a:b);
end

function t = antex_time(tl)
v = sscanf(tl(1:43),'%f');
if numel(v)<6
    t = NaN; return
end
t = datenum(v(1),v(2),v(3),v(4),v(5),v(6));
end
