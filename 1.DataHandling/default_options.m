function opt = default_options(mode)
% DEFAULT_OPTIONS  Default processing options of PPPH-UAV.
%
%   opt = default_options            kinematic processing (default)
%   opt = default_options('static')  static processing
%
% Every option of the software is listed here with its default value. A
% user script sets only the options it wants to change; check_options
% (called by datahandling) fills in all the others from this list, so the
% two calls below are equivalent:
%
%   options = default_options('static');  options.elvang = 7;
%   options = struct('ProMod',0,'elvang',7);
%
% Only the options in this list are recognised: check_options warns about
% any other field (e.g. a misspelt option name).
%
% ---------------------------------------------------------------- general
%   ProMod      processing mode: 1 kinematic, 0 static
%   system      constellations to use: .gps .glo .gal .bds (1 use, 0 skip)
%   elvang      elevation mask (deg)
%   clkint      interval of the satellite clock file (s)
%   AntType     receiver antenna type and radome, e.g. 'TRM59800.00 SCIS',
%               used instead of the RINEX header ('' = header)
%   ApproxPos   a-priori receiver position used for the satellite positions,
%               elevations and the filter start:
%               'auto'   (default) code single point positioning (SPP) of
%                        every epoch; static: the median SPP position
%                        replaces the RINEX header position if that is
%                        missing or more than 100 m away; kinematic: the
%                        position of every epoch is used
%               'header' the RINEX header position for all epochs
%   Verbose     0 silent, 1 summaries (default), 2 details
%
% --------------------------------------------------------------- models
%   SatClk SatAPC RecAPC RecARP RelClk SatWind AtmTrop RelPath Solid
%               1 apply / 0 skip: satellite clock, satellite and receiver
%               antenna phase centre (PCO+PCV), receiver antenna reference
%               point (RINEX ANTENNA: DELTA H/E/N), relativistic clock
%               correction, phase wind-up, troposphere (GPT3 + VMF3),
%               relativistic path delay, solid Earth tide
%   OceanLoad   1 ocean tide loading (needs files.blq with the station)
%   TroGrad     1 estimate tropospheric horizontal gradients
%   RecPCV      1 estimate an elevation-dependent receiver PCV polynomial
%               (only for an antenna without calibration)
%   GloIFB      1 estimate a GLONASS inter-frequency code bias of the
%               receiver, linear in the frequency channel
%
% ------------------------------------------- filter: a-priori and noise
% Each value is given as a mantissa and an exponent: value = X*10^X2.
%   IntPos/IntPos2     a-priori std of the position (m)
%   IntClk/IntClk2     a-priori std of the receiver clocks (m)
%   IntTrop/IntTrop2   a-priori std of the zenith wet delay (m)
%   IntAmb/IntAmb2     a-priori std of the float ambiguities (m)
%   NosPos/NosPos2     process noise of the position (m^2/s; random walk,
%                      kinematic with KinModel = 0; static: 0)
%   NosClk/NosClk2     process noise of the receiver clocks (m^2/s)
%   NosTrop/NosTrop2   process noise of the zenith wet delay (m^2/s)
%   IntGrad, NosGrad   a-priori std (m) and process noise (m^2/s) of the
%                      tropospheric gradients (TroGrad = 1)
%   IntPCV             a-priori std of the PCV coefficients (m, RecPCV = 1)
%   IntGloIFB          a-priori std of the GLONASS IFB (m/channel)
%   KinModel           kinematic position model: 1 white noise (position
%                      estimated freely at every epoch), 0 random walk
%   KinPosStd          white-noise model: a-priori std of the position of
%                      every epoch (m)
%   StateRate          two-rate filter (s): slowly varying states
%                      (ambiguities, troposphere) are carried only every
%                      StateRate s (kinematic white-noise model only;
%                      0 = off). It keeps time-correlated errors of
%                      high-rate data out of these states.
%   Smooth             1 forward-backward smoothing, 0 forward filter only
%
% -------------------------------------------------- observation weights
%   CodeStd, PhaseStd  zenith std of the undifferenced code and phase (m)
%   vrt.<sys>.p/.l     factor applied to CodeStd / PhaseStd per system
%                      (<sys> = gps glo gal bds); vrt.bds.geo is the factor
%                      for the BeiDou GEO satellites (code and phase)
%   ElvWeight          2: sigma^2 ~ a^2 + b^2/sin^2(e), 1: 1/sin^2(e)
%   ElvWeightRatio     a^2/b^2 for ElvWeight = 2 (scalar or [code phase])
%   Robust             1 robust Kalman filter (sequential IGG III with the
%                      w-test), 2 original robust scheme, 0 off
%   RobS0              1 robust (MAD) unit-weight std per epoch, 0 a-priori
%   RobK0, RobK1       IGG III thresholds (full weight below RobK0,
%                      rejection above RobK1)
%
% ----------------------------------------------------- preprocessing
%   UseNoBias          1 use satellites without observable-specific biases
%                      in the float solution (never in AR), 0 discard them
%   CSMethod           cycle-slip detection: 2 persistence check + Doppler
%                      (d_cycslp2), 1 original (d_outliers + d_cycslp)
%   CSRepair           (CSMethod 2) 2 repair half-cycle and integer slips,
%                      1 half-cycle only, 0 none; or [G R E C] per system
%   HalfCycFix         1 shift arcs with an unflagged half-cycle offset
%   HalfCycMinT        minimum arc length for that test (s)
%   HalfCycFreq        frequency whose phase is shifted (1 or 2)
%   ArcMWCheck         remove arcs with a noisy Melbourne-Wubbena
%                      combination: 1 deviation from a moving median,
%                      2 deviation from the arc mean, 0 off
%   ArcMWWin           moving-median window (s)
%   ArcMWThr           deviation threshold (cycles)
%   ArcMWRatio         an arc is removed if more than this share of its
%                      epochs exceed ArcMWThr
%   BDSCodeMP          1 correct the BDS-2 satellite-induced code bias
%
% ------------------------------------------ ambiguity resolution (AR)
%   AR                 1 PPP-AR (fixed solution), 0 float solution only
%   ARWLWin            [min max] length of the wide-lane (HMW) averaging
%                      window (s): a WL is fixed after min s of data and
%                      averaged over the last max s
%   ARWLCorr           correlation time of the HMW combination (s), used
%                      for the precision of the WL mean
%   ARWLStd            maximum std of the single-differenced HMW (cycles)
%   ARWLFrac           maximum WL fractional part (cycles)
%   ARWLSig, ARWLSigAdd  the WL fractional part must also be below
%                      ARWLSig*sigma(mean) + ARWLSigAdd (cycles)
%   ARRefElev          the reference satellite of a system is kept while
%                      it is above this elevation (deg)
%   ARElev             satellites below this elevation (deg) are left out
%                      of narrow-lane AR (0 = elevation mask only)
%   ARMinSat           minimum number of narrow-lane ambiguities to fix
%   ARRatio            ratio-test threshold of the LAMBDA solution
%   ARPartial          partial AR: drop per step the ambiguity that 2 agrees
%                      worst with its integer, 1 has the largest variance
%   ARPosTest          chi-square probability of the fixed-minus-float
%                      position test
%   ARPosFloor         floor (m) added to the float position std in that
%                      test; formal float sigmas are too optimistic during
%                      convergence, so the test is a gross-error check
%   ARHold             1 an integer is held once it was obtained
%                      consistently for ARConsTime s; 0 epoch-by-epoch AR
%   ARConsTime         time of consistent solutions before an integer is
%                      held (s)
%   ARFeedback         1 fix-and-hold: held ambiguities constrain the float
%                      filter (with ARHold = 1)
%   ARFeedbackStd      std of that constraint (m)
%   ARSmooth           1 AR on the smoothed float solution (Smooth = 1)
%   ARDebug            1 store WL/NL diagnostics in the global ARDBG
%
% ---------------------------------------------------------- UAV module
%   UAVAccScale        [horizontal vertical] factors applied to the formal
%                      std of the filter for the camera position accuracy
%                      written by process_PPPAR_solutions (the formal std is
%                      too optimistic for high-rate kinematic data; the
%                      defaults are the ratios of the real errors against
%                      an RTKLIB PPK to the formal std, FLY_0098 example)
%
% See also CHECK_OPTIONS, DATAHANDLING.

if nargin < 1 || isempty(mode), mode = 'kinematic'; end
if isnumeric(mode)                 % ProMod value
    if mode == 0, mode = 'static'; else, mode = 'kinematic'; end
end
mode = lower(char(mode));
if ~any(strcmp(mode,{'kinematic','static'}))
    error('default_options: mode must be ''kinematic'' or ''static''.');
end
kin = strcmp(mode,'kinematic');

% general
opt.ProMod    = double(kin);
opt.system    = struct('gps',1,'glo',1,'gal',1,'bds',1);
opt.elvang    = 10;
opt.clkint    = 30;
opt.AntType   = '';
opt.ApproxPos = 'auto';
opt.Verbose   = 1;

% models
opt.SatClk  = 1;  opt.SatAPC  = 1;  opt.RecAPC  = 1;  opt.RecARP = 1;
opt.RelClk  = 1;  opt.SatWind = 1;  opt.AtmTrop = 1;  opt.RelPath = 1;
opt.Solid   = 1;
opt.OceanLoad = 0;
opt.TroGrad   = 0;
opt.RecPCV    = 0;
opt.GloIFB    = 0;

% filter: a-priori std and process noise (value = X*10^X2)
opt.IntPos  = 1;   opt.IntPos2  = 1;     % 10 m
opt.IntClk  = 1;   opt.IntClk2  = 5;     % 100 km
opt.IntTrop = 0.5; opt.IntTrop2 = 0;     % 0.5 m
opt.IntAmb  = 2;   opt.IntAmb2  = 1;     % 20 m
if kin
    opt.NosPos = 1; opt.NosPos2 = -1;    % 0.1 m^2/s (random walk only)
else
    opt.NosPos = 0; opt.NosPos2 = 0;     % static
end
opt.NosClk  = 1;   opt.NosClk2  = 5;     % white-noise-like clock
opt.NosTrop = 1;   opt.NosTrop2 = -8;    % 1e-8 m^2/s (~6 mm/sqrt(h))
opt.IntGrad = 0.003;
opt.NosGrad = 1e-11;
opt.IntPCV  = 0.01;
opt.IntGloIFB = 1.0;
opt.KinModel  = 1;
opt.KinPosStd = 100;
if kin, opt.StateRate = 5; else, opt.StateRate = 0; end
opt.Smooth    = 1;

% observation weights
opt.CodeStd  = 3;
opt.PhaseStd = 0.003;
opt.vrt.gps = struct('p',1,'l',1);
opt.vrt.glo = struct('p',2,'l',1);
opt.vrt.gal = struct('p',1,'l',1);
opt.vrt.bds = struct('p',1,'l',1,'geo',10);
opt.ElvWeight      = 2;
opt.ElvWeightRatio = 2.85;
opt.Robust = 1;
opt.RobS0  = 1;
opt.RobK0  = 2.5;
opt.RobK1  = 4.5;

% preprocessing
opt.UseNoBias   = 1;
opt.CSMethod    = 2;
opt.CSRepair    = 2;
opt.HalfCycFix  = 1;
opt.HalfCycMinT = 600;
opt.HalfCycFreq = 1;
opt.ArcMWCheck  = 1;
opt.ArcMWWin    = 120;
opt.ArcMWThr    = 0.33;
opt.ArcMWRatio  = 0.30;
opt.BDSCodeMP   = 1;

% ambiguity resolution
opt.AR          = 1;
opt.ARWLWin     = [120 240];
opt.ARWLCorr    = 30;
opt.ARWLStd     = 0.35;
opt.ARWLFrac    = 0.30;
opt.ARWLSig     = 3;
opt.ARWLSigAdd  = 0.15;
opt.ARRefElev   = 30;
opt.ARElev      = 0;
opt.ARMinSat    = 6;
opt.ARRatio     = 3;
opt.ARPartial   = 2;
opt.ARPosTest   = 0.999;
opt.ARPosFloor  = 0.10;
opt.ARHold      = 1;
opt.ARConsTime  = 60;
opt.ARFeedback  = 1;
opt.ARFeedbackStd = 0.001;
opt.ARSmooth    = 0;
opt.ARDebug     = 0;

% UAV module
opt.UAVAccScale = [1.3 2.7];
end
