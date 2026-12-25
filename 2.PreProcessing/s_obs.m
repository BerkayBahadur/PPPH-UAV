function [data] = s_obs(data,options)
% S_OBS  Select the dual-frequency observations of every satellite and
% apply the satellite OSBs.
%
% The candidate frequency pairs and tracking modes come from
% signal_config. For every satellite the first pair that is tracked during
% most of the session is chosen; pairs whose four biases are available
% are preferred, so that the satellite can take part in ambiguity
% resolution.
%
% Output (satellite index k: G 1-32, R 33-58, E 59-94, C 95-156)
%   data.rnx.sob(:,k,1:4)  P1 L1 P2 L2 in metres, biases removed
%   data.rnx.pob(:,k)      1 if all four observations exist
%   data.rnx.sig(k,1:4)    selected RINEX observables
%   data.rnx.band(k,1:2)   selected RINEX bands
%   data.rnx.fob(k)        1 if the satellite may take part in AR
%   data.rnx.nob(k)        1 if one or more biases were missing (set to 0)
%   data.freq, data.wavl   frequency (Hz) / wavelength (m) of each band
%
% options.UseNoBias (default 1): use satellites without biases in the
% float solution (they never take part in AR). If 0 they are discarded.
% options.system.gps/.glo/.gal/.bds (default 1): 0 leaves the constellation
% out of the processing.

if nargin<2, options = struct; end
useNoBias = ~isfield(options,'UseNoBias') || isempty(options.UseNoBias) || logical(options.UseNoBias);
useSys = true(1,4);
if isfield(options,'system') && isstruct(options.system)
    fs = {'gps','glo','gal','bds'};
    for s=1:4
        if isfield(options.system,fs{s}) && ~isempty(options.system.(fs{s}))
            useSys(s) = logical(options.system.(fs{s}));
        end
    end
end

c   = 299792458;
cfg = signal_config;

sysl = 'GREC';
fld  = {'gps','glo','gal','bds'};
off  = [0 32 58 94];
nsat = [32 26 36 62];
dpair = [1 2; 1 2; 1 5; 2 6];   % nominal pair for unused satellites

glok = [];
if isfield(data.rnx.head,'glok'), glok = data.rnx.head.glok; end

rn = size(data.rnx.obs.ep,1);
cn = sum(nsat);
pob  = zeros(rn,cn);
sob  = NaN(rn,cn,4);
sig  = repmat({''},cn,4);
band = NaN(cn,2);
fob  = zeros(cn,1);
nob  = zeros(cn,1);
freq = NaN(cn,2);
wavl = NaN(cn,2);

for s=1:4
    sys = sysl(s);
    for prn=1:nsat(s)
        k = off(s) + prn;
        for j=1:2
            [freq(k,j),wavl(k,j)] = gnss_freq(sys,prn,dpair(s,j),glok);
        end
    end

    if ~useSys(s), continue, end
    obs = data.rnx.obs.(fld{s});
    seq = data.rnx.head.seq.(fld{s});
    if isempty(obs) || all(cellfun(@isempty,seq)), continue, end
    sc = cfg.(sys);

    for prn=1:min(nsat(s),size(obs,2))
        k = off(s) + prn;
        best = [];
        for p=1:size(sc.pairs,1)
            cand = pick_pair(obs,seq,prn,sc.pairs(p,:),sc,data.osb,sys,cfg);
            if isempty(cand), continue, end
            cand.p = p;
            best = [best cand]; %#ok<AGROW>
        end
        if isempty(best), continue, end

        % pairs tracked for at least half of the best coverage
        cnt = [best.cnt];
        ok  = best(cnt >= 0.5*max(cnt));
        sel = ok(find([ok.allb],1));      % prefer complete bias set
        if isempty(sel), sel = ok(1); end
        if ~sel.allb && ~useNoBias, continue, end

        bb = sel.bias; bb(isnan(bb)) = 0;
        for j=1:4
            sob(:,k,j) = obs(:,prn,sel.idx(j)) - bb(j)*c;
        end
        pob(:,k)    = ~isnan(sum(sob(:,k,:),3));
        sig(k,:)    = sel.code;
        band(k,:)   = sel.band;
        fob(k)      = sel.allb && sc.ar;
        nob(k)      = ~sel.allb;
        for j=1:2
            [freq(k,j),wavl(k,j)] = gnss_freq(sys,prn,sel.band(j),glok);
        end
    end
end

data.rnx.pob  = pob;
data.rnx.sob  = sob;
data.rnx.sig  = sig;
data.rnx.band = band;
data.rnx.fob  = fob;
data.rnx.nob  = nob;
data.freq     = freq;
data.wavl     = wavl;

if ~any(pob(:))
    error('s_obs: no usable dual-frequency observations (check options.system and the signals in signal_config).');
end
if ~isfield(options,'Verbose') || isempty(options.Verbose) || options.Verbose > 0
    print_summary(data,sysl,off,nsat,useSys);
end
end

% -------------------------------------------------------------------------
function cand = pick_pair(obs,seq,prn,pair,sc,osb,sys,cfg)
% Choose code and phase observables of both bands of one pair.
cand = [];
code = cell(1,4); idx = zeros(1,4); bias = NaN(1,4);
for j=1:2
    bnd = pair(j);
    fn  = ['b' num2str(bnd)];
    if ~isfield(sc.attr,fn), return, end
    for t=1:2   % 1 code (C), 2 phase (L)
        typ = 'CL';
        [o,i,b] = pick_obs(obs,seq,prn,[typ(t) num2str(bnd)],sc.attr.(fn),osb,sys,cfg);
        if isempty(o), return, end
        n = (j-1)*2 + t;           % order: P1 L1 P2 L2
        code{n} = o; idx(n) = i; bias(n) = b;
    end
end
cnt = sum(~isnan(obs(:,prn,idx(1)) + obs(:,prn,idx(2)) + ...
                 obs(:,prn,idx(3)) + obs(:,prn,idx(4))));
if cnt==0, return, end
cand.code = code;
cand.idx  = idx;
cand.bias = bias;
cand.band = pair;
cand.cnt  = cnt;
cand.allb = ~any(isnan(bias));
end

function [o,i,b] = pick_obs(obs,seq,prn,pre,attrs,osb,sys,cfg)
% First observed attribute with a bias, otherwise first observed attribute.
o = ''; i = 0; b = NaN;
for a = attrs
    cd = [pre a];
    ix = find(strcmp(seq,cd),1);
    if isempty(ix) || ix>size(obs,3) || all(isnan(obs(:,prn,ix))), continue, end
    bv = get_osb(osb,sys,prn,cd,cfg);
    if ~isnan(bv)
        o = cd; i = ix; b = bv;
        return
    end
    if isempty(o)
        o = cd; i = ix;            % keep as fallback, look for one with bias
    end
end
end

function print_summary(data,sysl,off,nsat,useSys) %#ok<INUSL>
names = {'GPS','GLONASS','Galileo','BeiDou'};
fprintf('Signal selection (bias product: %s)\n',data.osb.info.file);
for s=1:4
    if ~useSys(s)
        fprintf('  %-8s: not used (options.system)\n',names{s});
        continue
    end
    ks = off(s) + (1:nsat(s));
    used = ks(any(data.rnx.pob(:,ks)==1,1));
    if isempty(used)
        fprintf('  %-8s: no usable satellites\n',names{s});
        continue
    end
    combos = cellfun(@(a,b,c,d) [a ' ' b ' ' c ' ' d], ...
        data.rnx.sig(used,1),data.rnx.sig(used,2),data.rnx.sig(used,3),data.rnx.sig(used,4),'UniformOutput',false);
    [uc,~,ic] = unique(combos);
    txt = '';
    for u=1:numel(uc)
        txt = [txt sprintf('%s (%d)  ',uc{u},sum(ic==u))]; %#ok<AGROW>
    end
    fprintf('  %-8s: %2d sats | AR-eligible %2d | no bias %2d | %s\n',names{s}, ...
        numel(used),sum(data.rnx.fob(used)),sum(data.rnx.nob(used)),strtrim(txt));
end
end
