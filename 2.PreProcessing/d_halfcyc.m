function [data] = d_halfcyc(data,options)
% D_HALFCYC  Find arcs whose carrier phase carries a constant half-cycle
% offset that the receiver did not flag, and shift them by 0.5 cycle.
%
% Some receivers (e.g. low-cost receivers on GPS L1C) lock the phase of a whole
% arc with a 180 deg offset without setting LLI bit 1. The float PPP
% solution absorbs it in the ambiguity, but the WL ambiguity of that
% satellite is then n + 0.5 for the whole arc, so the satellite never
% passes the WL test and is lost for ambiguity resolution; a fixed WL near
% 0.5 would be wrong.
%
% Only systems whose selected signal carries a receiver half-cycle status
% (LLI bit 1 set somewhere) are tested; see below.
% Test, per system and per arc of an AR-eligible satellite (data.rnx.fob):
%   - the Melbourne-Wubbena (MW) combination of the bias-corrected
%     observations (data.rnx.sob) is averaged in 60 s bins;
%   - the receiver WL bias of the system, which is common to all its
%     satellites, is removed: its fractional part is the circular mean of
%     2*MW over all arcs (insensitive to half cycles), and of its two
%     values (b, b+0.5) the one that most arc means are closer to;
%   - an arc is shifted if it lasts at least HalfCycMinT s, the mean of its
%     bin fractions is within 0.10 cycle of 0.5, and at least 80 % of its
%     bins are within 0.25 cycle of 0.5 (a constant offset, not a drift
%     caused by code multipath or antenna group delay).
% The phase of frequency HalfCycFreq (default 1: L1/E1/B1; it carries the
% data-modulated signal with the half-cycle ambiguity) is shifted by
% 0.5 cycle for the whole arc. GPS L1 +0.5 and L2 +0.5 both make the WL an
% integer, but only the right one makes the NL ambiguity an integer too.
%
%   options.HalfCycFix  : 1 on (default), 0 off
%   options.HalfCycMinT : minimum arc length (s), default 600
%   options.HalfCycFreq : 1 (default) or 2
%   options.Verbose     : 2 prints the bin fractions of every tested arc

if nargin<2, options = struct; end
vb = 1; if isfield(options,'Verbose') && ~isempty(options.Verbose), vb = options.Verbose; end
on = 1; if isfield(options,'HalfCycFix') && ~isempty(options.HalfCycFix), on = options.HalfCycFix; end
if ~on, return, end
minT = 600; if isfield(options,'HalfCycMinT') && ~isempty(options.HalfCycMinT), minT = options.HalfCycMinT; end
fq = 1; if isfield(options,'HalfCycFreq') && ~isempty(options.HalfCycFreq), fq = options.HalfCycFreq; end

c   = 299792458;
ep  = data.rnx.obs.ep(:,1);
arc = d_arcs(data);
sn  = size(data.rnx.pob,2);
sysk = 1 + ((1:sn)>32) + ((1:sn)>58) + ((1:sn)>94);
names = 'GREC'; offs = [0 32 58 94];

% satellite antenna offsets differ between the frequencies and change the
% MW of a satellite by up to ~0.2 cycle; they are removed as in
% f_ambiguity3 (only if the bias product applied them to MW)
pccmw = ~isfield(data,'osb') || ~isfield(data.osb,'info') || data.osb.info.pcc_mw;
useApc = pccmw && isfield(data,'atx') && isfield(data,'sat') && isfield(data.sat,'crt');
if useApc
    r_xyz = data.rnx.head.rec.pos(:)';
    y = data.rnx.head.time.first(1); mo = data.rnx.head.time.first(2); dy = data.rnx.head.time.first(3);
    sapcs = {data.atx.gps, data.atx.glo, data.atx.gal, data.atx.bds};
end

% arcs (satellite, start, end, bin fractions) of AR-eligible satellites
A = struct('k',{},'s',{},'e',{},'fb',{});
for k=1:sn
    if isempty(arc{k}) || data.rnx.fob(k)~=1, continue, end
    f1 = data.freq(k,1); f2 = data.freq(k,2);
    lwl = (data.rnx.sob(:,k,2)*f1 - data.rnx.sob(:,k,4)*f2)/(f1-f2);
    pnl = (data.rnx.sob(:,k,1)*f1 + data.rnx.sob(:,k,3)*f2)/(f1+f2);
    mw  = (lwl - pnl)/(c/(f1-f2));
    for a=1:size(arc{k},1)
        s = arc{k}(a,1); e = arc{k}(a,2);
        dt = ep(s:e) - ep(s); dt(dt<-43200) = dt(dt<-43200) + 86400;
        if dt(end) < minT, continue, end
        bi = floor(dt/60) + 1;
        m  = accumarray(bi, mw(s:e), [], @(v) mean(v,'omitnan'), NaN);
        n  = accumarray(bi, 1);
        if useApc                                % antenna offsets at the bin centres
            q = sysk(k); sno = k - offs(q); bnd = data.rnx.band(k,:);
            for b=1:numel(m)
                ii = s - 1 + find(bi==b, 1) + floor(n(b)/2);
                if isnan(m(b)) || ii>e, continue, end
                [~,mjd_tt] = cal2jul(y,mo,dy,ep(ii)+51.184);
                sun = c_sunpos(mjd_tt);
                a1 = c_satapc(data.sat.crt(ii,1:3,k),r_xyz,sun,sapcs{q},sno,bnd(1));
                a2 = c_satapc(data.sat.crt(ii,1:3,k),r_xyz,sun,sapcs{q},sno,bnd(2));
                if isnan(a1) || isnan(a2), continue, end
                % MW with the offsets removed from code and phase
                m(b) = m(b) - ((a1*f1 - a2*f2)/(f1-f2) - (a1*f1 + a2*f2)/(f1+f2))/(c/(f1-f2));
            end
        end
        m  = m(n >= 0.5*max(n));                 % skip short tail bins
        A(end+1) = struct('k',k,'s',s,'e',e,'fb',m(:)'); %#ok<AGROW>
    end
end
if isempty(A), return, end

% Only signals for which the receiver reports a half-cycle status (LLI bit
% 1 set at least once for some satellite of the system) are tested.
% Receivers that never set it (e.g. geodetic receivers that output only
% resolved phase) do not have this problem; on such receivers a slowly
% drifting MW (code multipath) could be taken for a half-cycle offset and
% the shift would cause wrong fixes.
hasH = false(1,4);
if isfield(data.rnx,'lli')
    fld = {'gps','glo','gal','bds'};
    for q=1:4
        if ~isfield(data.rnx.lli,fld{q}), continue, end
        L = data.rnx.lli.(fld{q}); sq = data.rnx.head.seq.(fld{q});
        ks = find(sysk==q & data.rnx.fob(:)'==1);
        for k = ks
            lc = data.rnx.sig{k,2*fq}; ix = find(strcmp(sq,lc),1);
            prn = k - offs(q);
            if ~isempty(ix) && ix<=size(L,3) && prn<=size(L,2) && any(bitand(L(:,prn,ix),2)>0)
                hasH(q) = true; break
            end
        end
    end
end

nsh = 0; txt = '';
for q=1:4
    if ~hasH(q), continue, end
    iq = find(sysk([A.k])==q);
    if numel(iq) < 3, continue, end           % too few arcs for the receiver bias
    % fractional receiver WL bias, modulo 0.5 (circular mean of 2*MW)
    am = arrayfun(@(x) angle(mean(exp(2i*pi*x.fb)))/(2*pi), A(iq));   % arc means
    wt = arrayfun(@(x) numel(x.fb), A(iq));                          % arc lengths (bins)
    b  = angle(sum(wt.*exp(4i*pi*am)))/(4*pi);
    % b or b+0.5: the one that most of the observed time is close to
    d0 = abs(wrapc(am - b)); d1 = abs(wrapc(am - b - 0.5));
    if sum(wt(d1 < d0)) > sum(wt(d0 < d1)), b = b + 0.5; end
    for j = iq
        g = wrapc(A(j).fb - b - 0.5);         % near 0 if the arc is offset by 0.5
        if vb >= 2
            fprintf('  %s%02d %5.1f-%5.1f min: mean frac %+.2f, bins %s\n', names(q), A(j).k-offs(q), ...
                (ep(A(j).s)-ep(1))/60, (ep(A(j).e)-ep(1))/60, wrapc(am(iq==j)-b), sprintf('%+.2f ', wrapc(A(j).fb(1:min(end,12))-b)));
        end
        if numel(g) >= 3 && abs(angle(mean(exp(2i*pi*g)))/(2*pi)) < 0.10 && mean(abs(g) < 0.25) >= 0.8
            k = A(j).k; s = A(j).s; e = A(j).e;
            data.rnx.sob(s:e,k,2*fq) = data.rnx.sob(s:e,k,2*fq) + 0.5*data.wavl(k,fq);
            nsh = nsh + 1;
            txt = [txt sprintf(' %s%02d(%.0f-%.0f min)', names(q), k-offs(q), ...
                (ep(s)-ep(1))/60, (ep(e)-ep(1))/60)]; %#ok<AGROW>
        end
    end
end
if vb > 0
    fprintf('Half-cycle offset (unflagged): %d arcs shifted by 0.5 cycle on frequency %d%s\n', nsh, fq, txt);
end
end

function y = wrapc(x)
% fractional part in [-0.5, 0.5)
y = x - round(x);
end
