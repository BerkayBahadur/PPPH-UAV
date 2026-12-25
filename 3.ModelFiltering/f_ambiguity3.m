function [refs,stes,sdwl,fxwl,fxll,fpos,ars] = f_ambiguity3(refs,meas,data,stes,epn,sdwl,bp,sls,amb,ars,options)
% Ambiguity resolution: single-differenced (SD) wide-lane (WL) from the
% HMW combination, then SD narrow-lane (NL) with LAMBDA, with validation.
% All options and their defaults: see default_options.
% options.ARMinSat : minimum number of SD NL ambiguities to fix (default 6)
% options.ARWLWin  : [min max] length (s) of the HMW averaging window: the
%                    WL of a satellite is tested after min s of continuous
%                    data, over the last max s (default [120 240])
% options.ARWLCorr : correlation time of the HMW (s, default 30): one
%                    independent sample per ARWLCorr s for the precision
%                    of the WL mean
% options.ARRefElev: the reference satellite of a system is kept while it
%                    is above this elevation (deg, default 30)
% options.ARWLStd  : maximum std of the SD HMW over the averaging window
%                    (default 0.35 cycle)
% options.ARWLSig  : the WL fractional part must be < ARWLSig*sigma(mean)
%                    + ARWLSigAdd (default 3 and 0.15 cycle), besides < ARWLFrac.
%                    The additive term admits satellites whose MW carries a
%                    slowly varying code bias (antenna group delay, multipath)
%                    of 0.1-0.25 cycle, for which the WL integer is still
%                    the nearest one; a wrong WL integer moves the GPS NL
%                    ambiguity by ~0.5 cycle and fails the NL validation
% options.ARWLFrac : maximum WL fractional part (default 0.30 cycle)
% options.ARRatio  : ratio test threshold, ||a-a2||/||a-a1|| of the two
%                    best integer candidates (default 3). If the full set
%                    fails, one SD ambiguity is dropped per step until the
%                    test passes or fewer than ARMinSat remain (partial AR;
%                    see options.ARPartial)
% options.ARPartial: partial AR selection. 2 (default) drop the ambiguity
%                    that agrees worst with its integer in the best candidate
%                    (a biased ambiguity); 1 drop the one with the largest
%                    variance (with a few biased but precise ambiguities it
%                    keeps them and may never fix)
% options.ARPosTest: chi-square probability for the fixed-minus-float
%                    position test (default 0.999); a fixed solution
%                    outside it is rejected
% options.ARPosFloor: floor (m) added to the float position std in that
%                    test (default 0.10). During convergence the formal float
%                    sigmas (a few cm) are far too optimistic compared with
%                    the actual float errors (one to a few dm); a small floor
%                    then rejects correct fixes and delays the first fix.
%                    With 0.1 m the test catches gross (decimetre)
%                    inconsistencies only
% options.ARElev   : elevation (deg) below which satellites are not used in
%                    NL resolution (default 0 = elevation mask only)
% options.ARHold   : 1 (default) persistent fixed set: an NL integer is
%                    accepted after it was obtained consistently in
%                    ARConsTime seconds (at least 3 validated solutions),
%                    then kept (with its WL integer) until the arc breaks,
%                    a validated solution contradicts it or the position
%                    test fails. The reference satellite is preferably a
%                    held one, and on a reference change the HMW history
%                    and the integers are re-referenced instead of
%                    restarted. 0: every epoch is resolved independently.
% options.ARConsTime: time (s) of consistent NL solutions before an
%                    integer is accepted (default 60)
% The fixed position is the float position conditioned on the fixed SD
% ambiguities: x_fix = x - Q_xa*Q_aa^-1*(a_float - a_fixed).
% ars carries the AR state between epochs (see modelandfiltering).
if nargin<11, options = struct; end
global ARDBG %#ok<GVMIS>   % diagnostics (options.ARDebug)
minAR = optdef(options,'ARMinSat',6);
thrR  = optdef(options,'ARRatio',3);
pPos  = optdef(options,'ARPosTest',0.999);
pFlr  = optdef(options,'ARPosFloor',0.10);
useHold = optdef(options,'ARHold',1) == 1;
consT = optdef(options,'ARConsTime',60);

c   = 299792458;% m/s
freq = data.freq;
ars.D = []; ars.nif = [];   % fixed SD constraints of this epoch (for fix-and-hold)

fxwl = NaN(1,156);
fxll = NaN(1,156);
%%
als = unique(meas(:,4));
gls = als(als<33);
rls = als(als>32 & als<59);
els = als(als>58 & als<95);
c2ls = als(als>94 & als<111);
c3ls = als(als>110);

% Reference satellite per system (GPS, GLONASS, Galileo, BDS-2, BDS-3): kept
% while it is observed above ca degrees, otherwise the highest satellite
% (with ARHold, preferably one with a held integer, so that the fixed set
% can be re-referenced).
ca = optdef(options,'ARRefElev',30);
rng = {1:32, 33:58, 59:94, 95:110, 111:156};
sysl = {gls, rls, els, c2ls, c3ls};
elvOf = @(s) meas(find(meas(:,4)==s,1),26);
for q=1:5
    ss = sysl{q};
    if isempty(ss), continue, end
    r = refs(q);
    if ~isnan(r) && any(meas(:,4)==r) && elvOf(r)>=ca, continue, end
    ev = arrayfun(elvOf, ss(:));
    if useHold && ~isnan(r)
        hd = ars.hold(ss); hd = hd(:);
        ev2 = ev; ev2(isnan(hd) | ev<ca) = -Inf;
        if any(isfinite(ev2)), ev = ev2; end
    end
    [~,ix] = max(ev);
    nr = ss(ix);
    if nr==r, continue, end
    if useHold && ~isnan(r)
        % re-reference: SD(nr,s) = SD(r,s) - SD(r,nr) for the HMW history
        % and for the integers; the old reference starts a new arc
        cl = rng{q};
        sdwl(1:epn-1,cl) = sdwl(1:epn-1,cl) - sdwl(1:epn-1,nr);
        if isnan(ars.hold(nr)) || isnan(ars.hwl(nr))
            ars.hold(cl) = NaN;
        else
            ars.hold(cl) = ars.hold(cl) - ars.hold(nr);
        end
        if isnan(ars.cand(nr)) || isnan(ars.hwl(nr))
            ars.cand(cl) = NaN; ars.cnt(cl) = 0;
        else
            ars.cand(cl) = ars.cand(cl) - ars.cand(nr);
        end
        if isnan(ars.hwl(nr))
            ars.hwl(cl) = NaN; ars.hold(cl) = NaN; ars.cand(cl) = NaN; ars.cnt(cl) = 0;
        else
            ars.hwl(cl) = ars.hwl(cl) - ars.hwl(nr);
        end
        ars.hold([r nr]) = NaN; ars.cand([r nr]) = NaN; ars.cnt([r nr]) = 0; ars.hwl([r nr]) = NaN;
    else
        stes(q) = epn;
    end
    refs(q) = nr;
end
%%
hmw = NaN(1,156);
% Satellite antenna corrections are applied to the HMW combination only if
% the bias product was estimated that way (Bias-SINEX keyword
% SATELLITE_ANTENNA_PCC_APPLIED_TO_MW_LC).
pccmw = ~isfield(data,'osb') || ~isfield(data.osb,'info') || data.osb.info.pcc_mw;
for i=1:length(als)
    whl = meas(meas(:,4)==als(i),:);
    f1 = freq(als(i),1); f2 = freq(als(i),2);
    if pccmw
        apc = whl(1:4,16);
    else
        apc = zeros(4,1);
    end
    p1 = whl(1,6) - apc(1); p2 = whl(2,6) - apc(2);
    l1 = whl(3,6) - apc(3); l2 = whl(4,6) - apc(4);

    lwl = (l1*f1 - l2*f2)/(f1-f2);
    pnl = (p1*f1 + p2*f2)/(f1+f2);
    lamwl = c/(f1-f2);
    hmw(als(i)) = (lwl - pnl)/(lamwl);
end

sd_hmw = NaN(1,156);
if ~isempty(gls)
    sd_hmw(gls)  = hmw(refs(1)) - hmw(gls);
end
if ~isempty(rls)
    sd_hmw(rls)  = hmw(refs(2)) - hmw(rls);
end
if ~isempty(els)
    sd_hmw(els)  = hmw(refs(3)) - hmw(els);
end
if ~isempty(c2ls)
    sd_hmw(c2ls) = hmw(refs(4)) - hmw(c2ls);
end
if ~isempty(c3ls)
    sd_hmw(c3ls) = hmw(refs(5)) - hmw(c3ls);
end
sdwl(epn,:) = sd_hmw;

%
wlWin = optdef(options,'ARWLWin',[120 240]);   % HMW window [min max] (s)
cen0 = (wlWin(1)/data.rnx.head.time.int) - 1;
cen1 = (wlWin(end)/data.rnx.head.time.int) - 1;
%
cfc  = optdef(options,'ARWLFrac',0.30);   % maximum WL fractional part (cycles)
tint = data.rnx.head.time.int;
tcor = optdef(options,'ARWLCorr',30);     % HMW correlation time (s)
wlStd = optdef(options,'ARWLStd',0.35);   % maximum std of the SD HMW (cycles)
wlK   = optdef(options,'ARWLSig',3);      % fractional part < wlK*sigma(mean) + wlA
wlA   = optdef(options,'ARWLSigAdd',0.15);
for i=1:length(als)
    snn = als(i);
    if snn<33
        rs = stes(1);
    elseif snn<59
        rs = stes(2);
    elseif snn<95
        rs = stes(3);
    elseif snn<111
        rs = stes(4);
    else
        rs = stes(5);
    end
    % 
    if any(isnan(sdwl(1:epn,snn)))
        as = find(isnan(sdwl(1:epn,snn)),1,"last") + 1;
    else
        as = 1;
    end
    % 
    aln = length(as:epn);
    if aln>cen0
        % 
        if as<rs
            ds = sdwl(rs:epn,snn);
        else
            ds = sdwl(as:epn,snn);
        end
    
        if length(ds)>cen1
            ds = ds(end-cen1:end);
        end
        fwl = mean(ds,'omitmissing');

        % WL test: the fractional part must be below cfc AND not
        % significant with respect to the precision of the mean (the HMW
        % samples are time-correlated: one independent sample per tcor s)
        nv  = sum(~isnan(ds));
        sdv = std(ds,'omitmissing');
        sgm = sdv/sqrt(max(1, nv*tint/tcor));
        frc = abs(fwl - round(fwl));
        if frc<cfc && sdv<wlStd && frc<wlK*sgm + wlA
            fxwl(snn) = round(fwl);
        end
    end
end

% ARHold: the state of a satellite that is not observed (arc break) is
% cleared; a WL integer that changes clears it too; a held WL integer is
% kept while the WL test fails temporarily
if useHold
    gone = true(1,156); gone(als) = false;
    chg  = ~isnan(fxwl) & ~isnan(ars.hwl) & fxwl~=ars.hwl;
    clr  = gone | chg;
    ars.hold(clr) = NaN; ars.cand(clr) = NaN; ars.cnt(clr) = 0; ars.hwl(clr) = NaN;
    kp = isnan(fxwl) & ~isnan(ars.hold) & ~isnan(ars.hwl);
    fxwl(kp) = ars.hwl(kp);
end

% satellites with a fixed WL ambiguity, excluding the reference satellites
% (a fixed WL value of 0 is a valid integer and is kept)
lls = find(~isnan(fxwl));
lls(ismember(lls,refs)) = [];
lls(data.rnx.fob(lls)==0) = [];
% options.ARElev: elevation (deg) below which a satellite is not used in
% NL resolution (its float ambiguity is the least precise and most affected
% by multipath and mismodelled troposphere)
arE = optdef(options,'ARElev',0);
if arE > 0 && ~isempty(lls)
    ev = arrayfun(elvOf, lls(:));
    lls(ev < arE) = [];
end
nlsd = NaN(length(lls),1); nsds = NaN(length(lls),1);
xxk = amb.xk(bp+1:end);
for i=1:length(lls)
    sno = lls(i);
    f1 = freq(sno,1); f2 = freq(sno,2);
    w1 = c/f1;
    ins = find(sls==sno);

    if sno<33
        inr = sls==refs(1);
        nsd = xxk(inr) - xxk(ins); 
        nsds(i) = nsd;
        nlsd(i) = nsd*((f1+f2)/(w1*f1)) - fxwl(sno)*(f2/(f1-f2));

    elseif sno<59
        inr = sls==refs(2);
        nsd = xxk(inr) - xxk(ins); 
        nsds(i) = nsd;
        nlsd(i) = nsd*((f1+f2)/(w1*f1)) - fxwl(sno)*(f2/(f1-f2));

    elseif sno<95
        inr = sls==refs(3);
        nsd = xxk(inr) - xxk(ins); 
        nsds(i) = nsd;
        nlsd(i) = nsd*((f1+f2)/(w1*f1)) - fxwl(sno)*(f2/(f1-f2));

    elseif sno<111
        inr = sls==refs(4);
        nsd = xxk(inr) - xxk(ins); 
        nsds(i) = nsd;
        nlsd(i) = nsd*((f1+f2)/(w1*f1)) - fxwl(sno)*(f2/(f1-f2));

    else
        inr = sls==refs(5);
        nsd = xxk(inr) - xxk(ins); 
        nsds(i) = nsd;
        nlsd(i) = nsd*((f1+f2)/(w1*f1)) - fxwl(sno)*(f2/(f1-f2));

    end
end

Qnn = amb.pk(bp+1:end,bp+1:end);
nsls = sls;
if ~any(lls<33)
    del = nsls<33;
    nsls(del) = [];
    Qnn(del,:) = [];
    Qnn(:,del) = [];
end
if ~any(lls>32 & lls<59)
    del = nsls>32 & nsls<59;
    nsls(del) = [];
    Qnn(del,:) = [];
    Qnn(:,del) = [];
end
if ~any(lls>58 & lls<95)
    del = nsls>58 & nsls<95;
    nsls(del) = [];
    Qnn(del,:) = [];
    Qnn(:,del) = [];
end
if ~any(lls>94)
    del = nsls>94;
    nsls(del) = [];
    Qnn(del,:) = [];
    Qnn(:,del) = [];
end

ck = -eye(length(nsls));
for k=1:length(refs)
    ins = find(nsls==refs(k));
    switch k
        case 1
            ll = nsls<33;
            ck(ll,ins) = 1;
            ck(ins,ins) = 0;
        case 2
            ll = nsls>32 & nsls<59;
            ck(ll,ins) = 1;
            ck(ins,ins) = 0;
        case 3
            ll = nsls>58 & nsls<95;
            ck(ll,ins) = 1;
            ck(ins,ins) = 0;
        case 4
            ll = nsls>94 & nsls<111;
            ck(ll,ins) = 1;
            ck(ins,ins) = 0;
        case 5
            ll = nsls>110;
            ck(ll,ins) = 1;
            ck(ins,ins) = 0;
    end

end

Qn = ck*Qnn*ck';
rem = ~ismember(nsls,lls);
Qn(rem,:) = [];
Qn(:,rem) = [];
% The float ambiguities are in metres, the NL ambiguities in cycles:
% scale the covariance with the same factor, (f1+f2)/(lambda1*f1) = (f1+f2)/c
kept = nsls(~rem);
[~,ord] = ismember(lls,kept);
Qn = Qn(ord,ord);
sc = (freq(lls,1) + freq(lls,2))/c;
Qn = diag(sc)*Qn*diag(sc);

fpos = amb.xk(1:3);
lls = lls(:)';

% ARHold: a held integer that no longer agrees with the float NL
% ambiguity (more than half a cycle) is cleared
if useHold
    for i=1:length(lls)
        s = lls(i);
        if ~isnan(ars.hold(s)) && abs(nlsd(i)-ars.hold(s)) > 0.5
            ars.hold(s) = NaN; ars.cand(s) = NaN; ars.cnt(s) = 0;
        end
    end
end

% options.ARDebug = 1 (diagnostics only): WL/NL values of every epoch are
% stored in the global ARDBG (first filter pass)
dbg = optdef(options,'ARDebug',0) == 1;
if dbg
    if epn == 1
        if isempty(ARDBG) || ~isfield(ARDBG,'pass'), ARDBG = struct('pass',0); end
        ARDBG.pass = ARDBG.pass + 1;
    end
    if ARDBG.pass == 1
        if epn == 1
            nr = size(data.rnx.obs.ep,1);
            ARDBG.wlf = NaN(nr,156); ARDBG.wlfx = NaN(nr,156); ARDBG.nl = NaN(nr,156);
            ARDBG.nls = NaN(nr,156); ARDBG.ratio = NaN(nr,1); ARDBG.refs = NaN(nr,5);
            ARDBG.ep = data.rnx.obs.ep(:,1);
        end
        ARDBG.refs(epn,:) = refs;
        ARDBG.wlfx(epn,:) = fxwl;
        for i=1:length(als)          % float WL (window mean of SD HMW)
            snn = als(i); col = sdwl(1:epn,snn);
            a0 = find(isnan(col),1,'last'); if isempty(a0), a0 = 0; end
            ds = col(max(a0+1, epn-cen1):epn);
            ARDBG.wlf(epn,snn) = mean(ds,'omitmissing');
        end
        ARDBG.nl(epn,lls) = nlsd;
        ARDBG.nls(epn,lls) = sqrt(diag(Qn))';
    end
end

% ILS with ratio test; partial AR: drop one SD ambiguity per step until the
% test passes. options.ARPartial: 1 the one with the largest variance;
% 2 the one that agrees worst with its integer in the best candidate
% (largest |float - fixed|, cycles), i.e. a biased ambiguity (code bias
% in the WL, unmodelled error in the float solution) rather than a merely
% imprecise one
pMode = optdef(options,'ARPartial',2);
ok = false; afx = []; use = [];
if length(nlsd)>=minAR
    use = 1:length(nlsd);
    while numel(use)>=minAR
        try
            [afx,sq,acc] = f_lambda(nlsd(use),Qn(use,use),thrR);
        catch
            break
        end
        if dbg && ARDBG.pass == 1 && numel(use) == length(nlsd) && size(afx,2)>1
            ARDBG.ratio(epn) = sq(2)/max(sq(1),eps);
        end
        if acc
            ok = true; break
        end
        if pMode == 2 && ~isempty(afx)
            [~,mx] = max(abs(nlsd(use) - afx(:,1)));
        else
            [~,mx] = max(diag(Qn(use,use)));
        end
        use(mx) = [];
    end
end

if useHold
    % time consistency: count the validated solutions that agree; an
    % integer is held after K of them, and dropped when contradicted
    K = max(3, ceil(consT/data.rnx.head.time.int));
    if ok
        for k=1:numel(use)
            s = lls(use(k)); a = afx(k,1);
            if ~isnan(ars.hold(s)) && a~=ars.hold(s)
                ars.hold(s) = NaN; ars.cand(s) = a; ars.cnt(s) = 1; ars.hwl(s) = fxwl(s);
            elseif ars.cand(s)==a
                ars.cnt(s) = ars.cnt(s) + 1;
            else
                ars.cand(s) = a; ars.cnt(s) = 1; ars.hwl(s) = fxwl(s);
            end
            if isnan(ars.hold(s)) && ars.cnt(s)>=K
                ars.hold(s) = ars.cand(s);
            end
        end
    end
    bls = lls(~isnan(ars.hold(lls)));
    bls = bls(:);
    bfxnl = ars.hold(bls)'; bfxnl = bfxnl(:);
    if numel(bls)<minAR, return, end
else
    if ~ok, return, end
    bfxnl = afx(:,1);
    bls   = lls(use);
    bls   = bls(:);
    % a satellite whose NL fix changes without a reference change is dropped
    ddel = false(length(bfxnl),1);
    for kk=1:length(bfxnl)
        snk = bls(kk);
        ats = stes(1 + (snk>32) + (snk>58) + (snk>94) + (snk>110));
        if ~isnan(ars.pfxll(snk)) && bfxnl(kk)~=ars.pfxll(snk) && epn~=ats
            ddel(kk) = true;
        end
    end
    bfxnl(ddel) = []; bls(ddel) = [];
    if numel(bls)<minAR, return, end
end

% fixed SD ionosphere-free ambiguities (m) and the SD operator
nb  = numel(bls);
nif = NaN(nb,1);
D   = zeros(nb,numel(amb.xk));
for i=1:nb
    prn = bls(i);
    f1 = freq(prn,1); f2 = freq(prn,2);
    nif(i) = (c*f2/(f1^2-f2^2))*fxwl(prn) + (c/(f1+f2))*bfxnl(i);
    rf = refs(1 + (prn>32) + (prn>58) + (prn>94) + (prn>110));
    D(i,bp+find(sls==rf)) = 1; D(i,bp+find(sls==prn)) = -1;
end

% conditional (fixed) position and its validation
P   = amb.pk;
Qaa = D*P*D';
Qxa = P(1:3,:)*D';
xf  = amb.xk(1:3) - Qxa*(Qaa\(D*amb.xk - nif));
dxf = xf - amb.xk(1:3);
Pxx = P(1:3,1:3) + eye(3)*pFlr^2;
if dxf'*(Pxx\dxf) > 2*gammaincinv(pPos,1.5)   % chi-square, 3 dof
    if useHold   % the held set is not trusted any more: start again
        ars.hold(:) = NaN; ars.cand(:) = NaN; ars.cnt(:) = 0; ars.hwl(:) = NaN;
    end
    return
end

fpos = xf;
ars.D = D; ars.nif = nif;
for i=1:nb
    fxll(bls(i)) = bfxnl(i);
end

end

function v = optdef(o,f,d)
v = d;
if isstruct(o) && isfield(o,f) && ~isempty(o.(f)), v = o.(f); end
end
