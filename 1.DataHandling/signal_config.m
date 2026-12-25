function cfg = signal_config()
% SIGNAL_CONFIG  Signal selection rules for PPPH-UAV.
%
% For every constellation this table defines
%   pairs : candidate dual-frequency pairs (RINEX band numbers), in
%           priority order. The first pair that is tracked for most of the
%           session (and, if possible, has bias corrections) is used for
%           each satellite.
%   attr  : tracking-mode (RINEX attribute) priority for every band, as a
%           struct with fields b1..b9. Observed attributes with a bias in
%           the OSB file are preferred over observed attributes without.
%   peq   : PHASE-bias equivalence groups per band. A missing phase OSB
%           may be taken from another tracking mode of the same group.
%           Only use groups whose phase biases are known to be identical
%           (e.g. GPS L2C/L2W/L2X, documented by CODE and CNES). CODE
%           biases are substituted only within a ceq group.
%   ceq   : CODE-bias equivalence groups per band, in priority order. Only
%           for components of one and the same signal whose code biases
%           differ by ~0.1-0.2 ns (Galileo E1 B/C/X, E5a/E5b I/Q/X); never
%           for different signals (e.g. GPS C1C/C1W: DCBs reach >1 ns).
%           Example: receivers tracking E1B (C1B) get the C1C (or C1X) OSB,
%           as no analysis centre publishes C1B biases.
%   ar    : true if ambiguity resolution is allowed for this system.
%
% Adding a new signal only requires editing this table.

% GPS
cfg.G.pairs   = [1 2; 1 5];
cfg.G.attr.b1 = 'WCLXSPY';
cfg.G.attr.b2 = 'WSLXCDPY';
cfg.G.attr.b5 = 'QXI';
cfg.G.peq.b1  = {'CWPY','LSX'};
cfg.G.peq.b2  = {'CDLSXPWY'};
cfg.G.peq.b5  = {'IQX'};
cfg.G.ar      = true;

% GLONASS (FDMA: no ambiguity resolution between satellites)
cfg.R.pairs   = [1 2];
cfg.R.attr.b1 = 'PC';
cfg.R.attr.b2 = 'PC';
cfg.R.peq     = struct();
cfg.R.ar      = false;

% Galileo: E1/E5a, E1/E5b
cfg.E.pairs   = [1 5; 1 7];
cfg.E.attr.b1 = 'CXB';
cfg.E.attr.b5 = 'QXI';
cfg.E.attr.b7 = 'QXI';
cfg.E.peq.b1  = {'BCX'};
cfg.E.peq.b5  = {'IQX'};
cfg.E.peq.b7  = {'IQX'};
cfg.E.ceq.b1  = {'CXB'};
cfg.E.ar      = true;

% BeiDou: B1I/B3I, B1I/B2I, B1C/B2a (BDS-3)
% Band 7 is restricted to B2I (I/Q/X); B2b (D/P/Z) is a different signal.
cfg.C.pairs   = [2 6; 2 7; 1 5];
cfg.C.attr.b1 = 'PXD';
cfg.C.attr.b2 = 'IQX';
cfg.C.attr.b5 = 'PXD';
cfg.C.attr.b6 = 'IQX';
cfg.C.attr.b7 = 'IQX';
cfg.C.peq     = struct();
cfg.C.ar      = true;

end
