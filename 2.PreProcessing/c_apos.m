function [data] = c_apos(data,options)
% C_APOS  A-priori receiver position of every epoch and satellite positions.
%
% options.ApproxPos
%   'auto'   (default) code single point positioning (c_spp)
%            static   : the median SPP position is used for all epochs if
%                       the RINEX header has no position or it is more
%                       than 100 m away from it; otherwise the header
%                       position is kept
%            kinematic: the SPP position of every epoch (gaps filled by
%                       interpolation), so that satellite positions (Earth
%                       rotation during the signal travel time) and
%                       elevations refer to the actual receiver position,
%                       also on long trajectories
%   'header' the RINEX header position for all epochs (it must exist)
%
% Output: data.rnx.recpos (epochs x 3), data.rnx.head.rec.pos (position of
% the first epoch, the start of the filter), data.sat.crt / data.sat.tfs
% (c_satpos).

if nargin < 2, options = struct; end
mode = 'auto';
if isfield(options,'ApproxPos') && ~isempty(options.ApproxPos), mode = lower(options.ApproxPos); end
kin = ~isfield(options,'ProMod') || isempty(options.ProMod) || options.ProMod == 1;
elv = 10; if isfield(options,'elvang') && ~isempty(options.elvang), elv = options.elvang; end
vb  = ~isfield(options,'Verbose') || isempty(options.Verbose) || options.Verbose > 0;

en   = size(data.rnx.pob,1);
rec0 = data.rnx.head.rec.pos(:)';
valid = numel(rec0)==3 && all(isfinite(rec0)) && norm(rec0) > 6.0e6 && norm(rec0) < 6.6e6;

if strcmp(mode,'header')
    if ~valid
        error('c_apos: the RINEX header has no valid approximate position; use options.ApproxPos = ''auto''.');
    end
    data.rnx.recpos = repmat(rec0,en,1);
    data = c_satpos(data);
    return
end

if ~valid, rec0 = [0 0 0]; end
data.rnx.recpos = repmat(rec0,en,1);
data = c_satpos(data);

% static: SPP of about one epoch every 30 s is enough
dt = median(diff(data.rnx.obs.ep(:,1)),'omitnan');
if kin, ep = 1:en; else, ep = 1:max(1,round(30/dt)):en; end
spp = c_spp(data,ep,rec0,elv);
if ~valid && any(~isnan(spp(:,1)))
    % first pass without a position: repeat with satellite positions
    % computed for the approximate position
    rec0 = median(spp,1,'omitnan');
    data.rnx.recpos = repmat(rec0,en,1);
    data = c_satpos(data);
    spp = c_spp(data,ep,rec0,elv);
end
ok = ~isnan(spp(:,1));
if ~any(ok)
    if ~valid, error('c_apos: no approximate position (RINEX header) and no code solution.'); end
    if vb, fprintf('Approximate position: no code solution, RINEX header position used\n'); end
    return
end

if kin
    rp = NaN(en,3); rp(ep(ok),:) = spp(ok,:);
    rp = fillmissing(rp,'linear',1,'EndValues','nearest');
    new = rp;
    if vb
        fprintf('Approximate position: code solution of every epoch (%d of %d epochs, max distance from the start %.0f m)\n', ...
            sum(ok), en, max(sqrt(sum((rp - rp(1,:)).^2,2))));
    end
else
    med = median(spp(ok,:),1);
    if ~valid || norm(med - rec0) > 100
        if vb
            if valid
                fprintf('Approximate position: RINEX header position %.0f m from the code solution, replaced\n', norm(med - rec0));
            else
                fprintf('Approximate position: from the code solution (none in the RINEX header)\n');
            end
        end
        new = repmat(med,en,1);
    else
        new = repmat(rec0,en,1);
    end
end
% satellite positions again if the position changed by more than 500 m
% (Earth rotation during the signal travel time: < 3 mm below that)
if max(sqrt(sum((new - data.rnx.recpos).^2,2))) > 500
    data.rnx.recpos = new;
    data = c_satpos(data);
else
    data.rnx.recpos = new;
end
data.rnx.head.rec.pos = new(1,:);
end
