function options = check_options(options)
% CHECK_OPTIONS  Complete and check the processing options.
%
%   options = check_options(options)
%
% Every option that is missing (or empty) is taken from default_options,
% for the processing mode given by options.ProMod (1 kinematic, default;
% 0 static). Nested options (options.system, options.vrt) are completed
% field by field. Unknown option names produce a warning, so that a misspelt
% option is not silently ignored. Some basic value checks are made.
%
% See also DEFAULT_OPTIONS.

if nargin < 1 || isempty(options), options = struct; end
if ~isstruct(options), error('check_options: options must be a struct.'); end

mode = 1;
if isfield(options,'ProMod') && ~isempty(options.ProMod), mode = options.ProMod; end
def = default_options(mode);

% fields set internally by the software or by older interfaces
internal = {'idxGrad','idxPCV','idxIFB','from','to','clock','dcb','clck_int'};
unk = setdiff(fieldnames(options), [fieldnames(def); internal(:)]);
for i = 1:numel(unk)
    warning('PPPH:options','Unknown option "%s" is ignored (see default_options).', unk{i});
end

srSet = isfield(options,'StateRate') && ~isempty(options.StateRate) && options.StateRate > 0;
options = fill(options, def);
% the two-rate filter needs the kinematic white-noise position model
if options.StateRate > 0 && (options.ProMod ~= 1 || options.KinModel ~= 1)
    if srSet
        warning('PPPH:options','options.StateRate needs ProMod = 1 and KinModel = 1; it is set to 0.');
    end
    options.StateRate = 0;
end

% basic checks
if ~any(options.ProMod == [0 1]), error('options.ProMod must be 0 (static) or 1 (kinematic).'); end
s = options.system;
if ~any([s.gps s.glo s.gal s.bds]), error('options.system: no constellation selected.'); end
if options.elvang < 0 || options.elvang >= 90, error('options.elvang must be in [0, 90) deg.'); end
if options.clkint <= 0, error('options.clkint must be positive (s).'); end
if ~any(strcmpi(options.ApproxPos,{'auto','header'}))
    error('options.ApproxPos must be ''auto'' or ''header''.');
end
if numel(options.ARWLWin) ~= 2 || options.ARWLWin(1) > options.ARWLWin(2)
    error('options.ARWLWin must be [min max] (s) with min <= max.');
end
if options.ARMinSat < 1, error('options.ARMinSat must be >= 1.'); end
if numel(options.UAVAccScale) ~= 2 || any(options.UAVAccScale <= 0)
    error('options.UAVAccScale must be [horizontal vertical] with positive factors.');
end
if options.RobK0 >= options.RobK1, error('options.RobK0 must be smaller than options.RobK1.'); end
if options.ARSmooth == 1 && options.Smooth ~= 1
    warning('PPPH:options','options.ARSmooth needs options.Smooth = 1; AR on the smoothed solution is off.');
    options.ARSmooth = 0;
end
if options.ARFeedback == 1 && options.ARHold ~= 1
    options.ARFeedback = 0;          % fix-and-hold needs held integers
end
end

function o = fill(o, d)
% recursive completion of the struct o with the defaults d
fn = fieldnames(d);
for i = 1:numel(fn)
    f = fn{i};
    if ~isfield(o,f) || isempty(o.(f))
        o.(f) = d.(f);
    elseif isstruct(d.(f)) && isstruct(o.(f))
        o.(f) = fill(o.(f), d.(f));
    end
end
end
