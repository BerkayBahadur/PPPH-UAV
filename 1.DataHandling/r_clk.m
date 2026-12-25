function [data] = r_clk(fname,data,clkint)
% R_CLK  Read satellite clocks (RINEX clock, AS records).
% clkint: interval of the clock file (s); 0 or empty = detected from the
% file (interval of the first satellite's records).

if data.err.cod == 1
    return
end
if nargin < 3 || isempty(clkint) || clkint <= 0
    clkint = clk_interval(fname);
end

try
    [fid,~] = fopen(fname);

    tn = 86400/clkint;
    clk.gps = NaN(tn,32);
    clk.glo = NaN(tn,26);
    clk.gal = NaN(tn,36);
    clk.bds = NaN(tn,62);
    clk.clkint = clkint;

    while ~feof(fid)
        tline = fgetl(fid);
        % FOR GPS
        if strcmp(tline(1:4),'AS G')
            new = sscanf(tline(5:end),'%f',[1,10]);
            sat_no = new(1);
            if sat_no>size(clk.gps,2)
                continue
            else
                if ~isempty(new(9)) && new(9)~=999999.999999
                    epoch  = (new(5)*3600 + new(6)*60 + new(7))/clkint + 1;
                    if abs(epoch - round(epoch)) > 1e-6, continue, end   % off the clkint grid
                    epoch  = round(epoch);
                    clk.gps(epoch,sat_no) = new(9);
                end
            end
        % FOR GLONASS
        elseif strcmp(tline(1:4),'AS R')
            new = sscanf(tline(5:end),'%f',[1,10]);
            sat_no = new(1);
            if sat_no>size(clk.glo,2)
                continue
            else
                if ~isempty(new(9)) && new(9)~=999999.999999
                    epoch  = (new(5)*3600 + new(6)*60 + new(7))/clkint + 1;
                    if abs(epoch - round(epoch)) > 1e-6, continue, end   % off the clkint grid
                    epoch  = round(epoch);
                    clk.glo(epoch,sat_no) = new(9);
                end
            end
        % FOR GALILEO
        elseif strcmp(tline(1:4),'AS E')
            new = sscanf(tline(5:end),'%f',[1,10]);
            sat_no = new(1);
            if sat_no>size(clk.gal,2)
                continue
            else
                if ~isempty(new(9)) && new(9)~=999999.999999
                    epoch  = (new(5)*3600 + new(6)*60 + new(7))/clkint + 1;
                    if abs(epoch - round(epoch)) > 1e-6, continue, end   % off the clkint grid
                    epoch  = round(epoch);
                    clk.gal(epoch,sat_no) = new(9);
                end
            end
        % FOR BEIDOU
        elseif strcmp(tline(1:4),'AS C')
            new = sscanf(tline(5:end),'%f',[1,10]);
            sat_no = new(1);
            if sat_no>size(clk.bds,2)
                continue
            else
                if ~isempty(new(9)) && new(9)~=999999.999999
                    epoch  = (new(5)*3600 + new(6)*60 + new(7))/clkint + 1;
                    if abs(epoch - round(epoch)) > 1e-6, continue, end   % off the clkint grid
                    epoch  = round(epoch);
                    clk.bds(epoch,sat_no) = new(9);
                end
            end
        end 
    end
    data.clk = clk;
    fclose(fid);
catch ME
    data.err.cod = 1;
    msg{1} = ['Error message:',ME.message];
    data.err.msg = msg;
    return
end

end

function dt = clk_interval(fname)
% interval (s) between the first two records of the first satellite
fid = fopen(fname);
if fid < 0, error('r_clk: cannot open %s', fname); end
sat = ''; t0 = NaN; dt = NaN;
while ~feof(fid)
    l = fgetl(fid);
    if ~ischar(l) || numel(l) < 40 || ~strcmp(l(1:3),'AS '), continue, end
    s = strtrim(l(4:8));
    v = sscanf(l(9:end),'%f',[1,6]);
    if numel(v) < 6, continue, end
    t = v(4)*3600 + v(5)*60 + v(6);
    if isempty(sat), sat = s; t0 = t; continue, end
    if strcmp(s,sat) && t > t0
        dt = t - t0; break
    end
end
fclose(fid);
if ~isfinite(dt) || dt <= 0
    error('r_clk: the clock interval of %s could not be detected; set options.clkint.', fname);
end
end