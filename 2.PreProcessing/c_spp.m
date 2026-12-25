function [pos,nsv] = c_spp(data,ep,x0,elvang)
% C_SPP  Code single point positioning (ionosphere-free code, precise
% orbits and clocks) of selected epochs.
%
%   [pos,nsv] = c_spp(data,ep,x0,elvang)
%
% data    after s_obs and c_satpos (data.rnx.sob, data.rnx.pob, data.freq,
%         data.sat.crt)
% ep      indices of the epochs to compute
% x0      start position (1x3, m); [0 0 0] if unknown
% elvang  elevation mask (deg), applied once the position is known
%
% pos     (numel(ep) x 3) ECEF position (m), NaN where no solution
% nsv     number of satellites used
%
% One receiver clock per constellation, a simple a-priori troposphere and
% elevation weighting; observations with residuals far above the epoch
% scatter are removed (at most three per epoch). The result serves as the
% a-priori position (metre level) and is not used as a solution.

c  = 299792458;
ne = numel(ep);
pos = NaN(ne,3); nsv = zeros(ne,1);
sysk = 1 + ((1:size(data.rnx.pob,2))>32) + ((1:size(data.rnx.pob,2))>58) + ((1:size(data.rnx.pob,2))>94);
f1 = data.freq(:,1); f2 = data.freq(:,2);
a1 = f1.^2./(f1.^2 - f2.^2); a2 = f2.^2./(f1.^2 - f2.^2);
x  = x0(:)';
for n = 1:ne
    i  = ep(n);
    ks = find(data.rnx.pob(i,:)==1 & ~isnan(squeeze(data.sat.crt(i,1,:)))');
    if numel(ks) < 5, continue, end
    P  = a1(ks).*squeeze(data.rnx.sob(i,ks,1))' - a2(ks).*squeeze(data.rnx.sob(i,ks,3))';
    S  = squeeze(data.sat.crt(i,1:3,ks))'; if numel(ks)==1, S = S(:)'; end
    V  = squeeze(data.sat.crt(i,4:6,ks))';
    dts = squeeze(data.sat.crt(i,7,ks)); dts = dts(:);
    rel = -2*sum(S.*V,2)/c;                     % c_relclk (m)
    sy  = sysk(ks)'; us = unique(sy); ns = numel(us);
    [~,col] = ismember(sy,us);
    use = ~isnan(P);
    if norm(x) < 6e6 || ~all(isfinite(x)), x = [0 0 0]; end
    ok = false;
    for rej = 0:3
        for it = 1:10
            known = norm(x) > 6e6;
            d   = S - x; rho = sqrt(sum(d.^2,2));
            if known
                [el,h] = elev_h(x,S);
                tr = 2.3*exp(-max(h,0)/7000)./sin(max(el,3)*pi/180);
                w  = sin(max(el,3)*pi/180).^2;
                u2 = use & el >= elvang;
            else
                tr = zeros(size(P)); w = ones(size(P)); u2 = use;
            end
            if sum(u2) < 3 + ns, break, end
            clk = zeros(numel(P),1);
            if it > 1, clk = cl(col); end
            v  = P - (rho - c*dts - rel + tr + clk);
            H  = [-d./rho, full(sparse(1:numel(P),col,1,numel(P),ns))];
            Hu = H(u2,:); W = w(u2);
            if it == 1
                % first iteration: clocks from the code (start of the
                % linearisation), then the full solution
                cl = zeros(ns,1);
                for q = 1:ns, cl(q) = median(v(u2 & col==q)); end
                v  = v - cl(col);
            end
            dx = (Hu'*(W.*Hu)) \ (Hu'*(W.*v(u2)));
            if any(~isfinite(dx)), break, end
            x  = x + dx(1:3)';
            cl = cl + dx(4:end);
            if norm(dx(1:3)) < 1e-3 && it > 1, ok = known; break, end
        end
        if ~ok, break, end
        % residuals and outlier rejection
        d = S - x; rho = sqrt(sum(d.^2,2));
        [el,h] = elev_h(x,S);
        tr = 2.3*exp(-max(h,0)/7000)./sin(max(el,3)*pi/180);
        r  = P - (rho - c*dts - rel + tr + cl(col));
        u2 = use & el >= elvang;
        s  = 1.4826*median(abs(r(u2) - median(r(u2))));
        [mx,j] = max(abs(r - median(r(u2))).*u2);
        if mx > max(10, 5*s) && sum(u2) > 4 + ns
            use(j) = false; ok = false;
        else
            break
        end
    end
    if ok
        pos(n,:) = x; nsv(n) = sum(u2);
    else
        x = x0(:)';                              % restart next epoch
    end
end
end

function [el,h] = elev_h(x,S)
% elevations (deg) of the satellites S seen from x, ellipsoidal height of x
p = xyz2plh(x,0); lat = p(1); lon = p(2); h = p(3);
u = [cos(lon)*cos(lat) sin(lon)*cos(lat) sin(lat)];
d = S - x;
el = asin((d*u')./sqrt(sum(d.^2,2)))*180/pi;
end
