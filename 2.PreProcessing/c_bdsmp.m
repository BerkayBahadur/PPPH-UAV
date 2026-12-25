function [data] = c_bdsmp(data,options)
% C_BDSMP  Correct the satellite-induced code bias of the BDS-2 IGSO and MEO
% satellites (Wanninger & Beer 2015, GPS Solut 19:639-648).
%
% The code observations of the BDS-2 IGSO and MEO satellites contain an
% elevation-dependent bias of about 1.5 m (B1I, MEO) between low elevation
% and the zenith. It is removed here with the published piecewise-linear model
% (nodes every 10 deg of elevation, 0..90 deg). GEO satellites are not
% corrected (no model). BDS-3 satellites do not show the effect.
%
% options.BDSCodeMP : 1 (default) apply, 0 off
%
% Input/output: data.rnx.sob(:,k,1) and (:,k,3) (P1, P2 in m) of the BDS-2
% satellites; elevation from data.sat.lcl(:,:,2) (deg); bands from
% data.rnx.band (RINEX band 2 = B1I, 7 = B2I, 6 = B3I).

if nargin > 1 && isfield(options,'BDSCodeMP') && ~isempty(options.BDSCodeMP) && options.BDSCodeMP == 0
    return
end

% correction nodes (m) at elevation 0:10:90 deg, rows B1I, B2I, B3I
igso = [-0.55 -0.40 -0.34 -0.23 -0.15 -0.04  0.09  0.19  0.27  0.35;
        -0.71 -0.36 -0.33 -0.19 -0.14 -0.03  0.08  0.17  0.24  0.33;
        -0.27 -0.23 -0.21 -0.15 -0.11 -0.04  0.05  0.14  0.19  0.32];
meo  = [-0.47 -0.38 -0.32 -0.23 -0.11  0.06  0.34  0.69  0.97  1.05;
        -0.40 -0.31 -0.26 -0.18 -0.06  0.09  0.28  0.48  0.64  0.69;
        -0.22 -0.15 -0.13 -0.10 -0.04  0.05  0.14  0.27  0.36  0.47];
nodes = 0:10:90;
prnI = [6 7 8 9 10 13 16];     % BDS-2 IGSO
prnM = [11 12 14];             % BDS-2 MEO
off  = 94;                     % satellite index of C01 - 1
brow = containers.Map({2,7,6},{1,2,3});

n = 0;
for prn = [prnI prnM]
    k = off + prn;
    if k > size(data.rnx.sob,2) || all(isnan(data.rnx.sob(:,k,1))), continue, end
    if ismember(prn,prnI), tb = igso; else, tb = meo; end
    el = data.sat.lcl(:,k,2);
    el = min(max(el,0),90);
    for j = 1:2
        b = data.rnx.band(k,j);
        if isnan(b) || ~isKey(brow,b), continue, end
        dc = interp1(nodes, tb(brow(b),:), el, 'linear');
        dc(isnan(dc)) = 0;
        jj = 2*j - 1;                       % 1 = P1, 3 = P2
        % the table values are corrections: they are added to the code
        % (checked with the MP combination, which they flatten)
        data.rnx.sob(:,k,jj) = data.rnx.sob(:,k,jj) + dc;
    end
    n = n + 1;
end
if n > 0 && ~(nargin > 1 && isfield(options,'Verbose') && ~isempty(options.Verbose) && options.Verbose == 0)
    fprintf('BDS-2 satellite-induced code bias corrected for %d satellites\n', n);
end
end
