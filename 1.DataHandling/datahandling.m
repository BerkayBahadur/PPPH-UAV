function [data,options] = datahandling(files,options)
% DATAHANDLING  Complete the options and read the input files.
%
%   [data,options] = datahandling(files,options)
%
% files.rnx   RINEX 3 observation file
% files.sp3   precise orbits (SP3)
% files.clk   precise satellite clocks (RINEX clock)
% files.atx   IGS antenna file (ANTEX), consistent with the products
% files.osb   observable-specific biases (Bias-SINEX), needed for AR
% files.uatx  (optional) user ANTEX file with receiver antennas that are
%             missing from files.atx
% files.blq   (optional) ocean tide loading coefficients (BLQ) of the
%             station, for options.OceanLoad = 1
%
% options     processing options; missing options are taken from
%             default_options (see check_options)

if nargin < 2, options = struct; end
options = check_options(options);
req = {'rnx','sp3','clk','atx','osb'};
for i = 1:numel(req)
    if ~isfield(files,req{i}) || isempty(files.(req{i}))
        error('datahandling: files.%s is not given.', req{i});
    end
    if ~isfile(files.(req{i}))
        error('datahandling: file not found: %s', files.(req{i}));
    end
end

[data] = r_rnx(files.rnx);
chk_err(data,files.rnx);

[data] = r_sp3(files.sp3,data);
chk_err(data,files.sp3);

[data] = r_clk(files.clk,data,options.clkint);
chk_err(data,files.clk);

c_atxframe(files.clk,files.atx);   % product and antenna file consistency

% receiver antenna: options.AntType overrides the RINEX header; antennas
% missing from the IGS file can be given in a user ANTEX file (files.uatx)
uatx = ''; antt = '';
if isfield(files,'uatx') && ~isempty(files.uatx), uatx = files.uatx; end
if ~isempty(options.AntType), antt = options.AntType; end
[data] = r_atx(files.atx,data,uatx,antt);

chk_err(data,files.atx);

[data] = r_osb(files.osb,data);
chk_err(data,files.osb);

% ocean tide loading coefficients of the station (optional BLQ file)
data.otl = [];
if isfield(files,'blq') && ~isempty(files.blq)
    data.otl = r_blq(files.blq, data.rnx.head.marker.name);
end
if options.OceanLoad == 1 && isempty(data.otl)
    warning('PPPH:otl','options.OceanLoad = 1 but no ocean loading coefficients were found (files.blq); not applied.');
end

end

function chk_err(data,fname)
% the readers report errors in data.err instead of stopping
if isfield(data,'err') && isfield(data.err,'cod') && data.err.cod == 1
    msg = '';
    if isfield(data.err,'msg') && ~isempty(data.err.msg), msg = strjoin(cellstr(data.err.msg),' '); end
    error('datahandling: reading %s failed. %s', fname, msg);
end
end
