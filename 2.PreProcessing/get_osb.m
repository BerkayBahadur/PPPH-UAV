function [b,used] = get_osb(osb,sys,prn,code,cfg)
% GET_OSB  Satellite OSB (seconds) for one observable, NaN if unavailable.
%
% The exact observable is used if the product provides it. Otherwise a
% bias of the same equivalence group is accepted: signal_config.peq for
% PHASE and signal_config.ceq for CODE observables (code only between
% components of one signal, e.g. Galileo C1B -> C1C/C1X).
%   used : the observable whose bias was returned ('' if none)

b = NaN; used = '';
if ~isfield(osb.val,sys), return, end
tab = osb.val.(sys);

if isfield(tab,code) && prn<=numel(tab.(code)) && ~isnan(tab.(code)(prn))
    b = tab.(code)(prn); used = code;
    return
end

if nargin<5 || ~any(code(1)=='CL'), return, end
bnd = ['b' code(2)];
eqf = 'peq'; if code(1)=='C', eqf = 'ceq'; end
if ~isfield(cfg.(sys),eqf) || ~isfield(cfg.(sys).(eqf),bnd), return, end
groups = cfg.(sys).(eqf).(bnd);
for g = 1:numel(groups)
    grp = groups{g};
    if ~any(grp==code(3)), continue, end
    for a = grp
        alt = [code(1) code(2) a];
        if isfield(tab,alt) && prn<=numel(tab.(alt)) && ~isnan(tab.(alt)(prn))
            b = tab.(alt)(prn); used = alt;
            return
        end
    end
end
end
