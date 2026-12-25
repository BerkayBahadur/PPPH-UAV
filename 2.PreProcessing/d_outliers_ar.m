function [data] = d_outliers_ar(data,options)
% D_OUTLIERS_AR  Remove arcs whose Melbourne-Wubbena (MW) combination is
% too noisy for reliable wide-lane ambiguity resolution.
%
% options.ArcMWCheck
%   1 (default) an arc is removed if, in more than ArcMWRatio (default
%     0.30) of its epochs, its MW deviates by more than ArcMWThr (default
%     0.33 cycle) from its own moving median over ArcMWWin seconds
%     (default 120 s). This measures the short-term noise of the MW (code
%     noise and fast multipath), which is what makes a WL ambiguity
%     unresolvable.
%   2 deviation from the mean of the whole arc (original test). On long
%     static arcs it also removes satellites whose MW only drifts slowly
%     (e.g. code multipath of high satellites), which may leave too few
%     satellites for AR.
%   (0: no check; handled by the caller)

if nargin<2, options = struct; end
mode = 1;
if isfield(options,'ArcMWCheck') && ~isempty(options.ArcMWCheck), mode = options.ArcMWCheck; end
win = 120;
if isfield(options,'ArcMWWin') && ~isempty(options.ArcMWWin), win = options.ArcMWWin; end
thr = 0.33;
if isfield(options,'ArcMWThr') && ~isempty(options.ArcMWThr), thr = options.ArcMWThr; end
rat = 0.30;
if isfield(options,'ArcMWRatio') && ~isempty(options.ArcMWRatio), rat = options.ArcMWRatio; end

[arc] = d_arcs(data);
sn = size(data.rnx.pob,2);
ep = data.rnx.obs.ep(:,1);
dt = median(diff(ep),'omitnan');
nw = max(3, round(win/dt));

c  = 299792458; % m/s
frqs = data.freq;   % per-satellite frequencies of the selected pair

for k=1:sn
    % observations
    f1 = frqs(k,1); f2 = frqs(k,2);
    pnl = (data.rnx.sob(:,k,1).*f1 + data.rnx.sob(:,k,3).*f2)./(f1+f2);
    lwl = (data.rnx.sob(:,k,2).*f1 - data.rnx.sob(:,k,4).*f2)./(f1-f2);
    lamwl = c/(f1-f2);
    mw = (lwl - pnl)./(lamwl);
    % arcs
    ark = arc{k};
    for n=1:size(ark,1)
        st = ark(n,1); fn = ark(n,2);
        al = mw(st:fn);
        if mode == 2
            ref = mean(al,'omitmissing');
        else
            ref = movmedian(al, nw, 'omitnan');
        end
        dm = abs(al - ref);
        rt = sum(dm>thr)/length(dm);
        if rt>rat
            data.rnx.pob(st:fn,k) = 0;
        end
    end
end
end
