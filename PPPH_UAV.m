classdef PPPH_UAV < handle
% PPPH_UAV  Graphical user interface of PPPH-UAV.
%
%   PPPH_UAV            opens the interface
%   app = PPPH_UAV;     also returns the app; after a run, app.Result holds
%                       the data, the filter outputs and the solution
%
% The interface edits the same options as a processing script. Every option
% of default_options can be changed: the common ones on the tabs, all the
% others in the table of the "Advanced" tab. Configurations (files and
% options) can be saved to and loaded from a .mat file.
%
% Scripted use of a saved configuration:
%   app = PPPH_UAV; app.loadConfig('ppph_config.mat'); app.process();
%
% See also DEFAULT_OPTIONS, DATAHANDLING, PREPROCESSING, MODELANDFILTERING,
% WRITE_SOLUTION, PROCESS_PPPAR_SOLUTIONS.

    properties
        Result = struct()   % outputs of the last run
    end

    properties (Access = private)
        Fig
        Opt                 % current options (single source of truth)
        Bind = struct('path',{},'ctrl',{},'type',{})
        File = struct()     % file edit fields
        Lever               % lever arm fields [forward right down]
        AdvTable
        AdvPaths = {}
        Status
        Root
    end

    methods
        function app = PPPH_UAV()
            app.Root = fileparts(mfilename('fullpath'));
            addpath(genpath(app.Root));
            app.Opt = default_options('kinematic');
            app.build();
            app.toControls();
            if nargout == 0, clear app; end
        end
    end

    % ------------------------------------------------------------ layout
    methods (Access = private)

        function build(app)
            app.Fig = uifigure('Name','PPPH-UAV','Position',[200 80 820 660], ...
                'Visible','off');
            main = uigridlayout(app.Fig,[3 1]);
            main.RowHeight = {30,'1x',40};
            t = uilabel(main,'Text','PPPH-UAV  -  static and kinematic PPP-AR', ...
                'FontSize',18,'FontWeight','bold','HorizontalAlignment','center');
            t.Layout.Row = 1;
            tg = uitabgroup(main); tg.Layout.Row = 2;
            tg.SelectionChangedFcn = @(~,e) app.tabChanged(e);

            app.tabFiles(uitab(tg,'Title','Files & general'));
            app.tabModels(uitab(tg,'Title','Models'));
            app.tabFilter(uitab(tg,'Title','Filter & weights'));
            app.tabAR(uitab(tg,'Title','Ambiguity resolution'));
            app.tabUAV(uitab(tg,'Title','UAV camera positions'));
            app.tabAdvanced(uitab(tg,'Title','Advanced'));

            b = uigridlayout(main,[1 6]); b.Layout.Row = 3;
            b.ColumnWidth = {130,130,150,'1x',120,110}; b.Padding = [0 0 0 0];
            uibutton(b,'Text','Save configuration','ButtonPushedFcn',@(~,~) app.saveConfig());
            uibutton(b,'Text','Load configuration','ButtonPushedFcn',@(~,~) app.loadConfig());
            uibutton(b,'Text','Default configuration','ButtonPushedFcn',@(~,~) app.defaults());
            app.Status = uilabel(b,'Text','','FontAngle','italic');
            uibutton(b,'Text','Option help','ButtonPushedFcn',@(~,~) doc('default_options'));
            run = uibutton(b,'Text','RUN','FontWeight','bold','FontSize',14, ...
                'ButtonPushedFcn',@(~,~) app.process());
            ic = fullfile(app.Root,'5.Icons','play_button-512.png');
            if isfile(ic), run.Icon = ic; end
            app.Fig.Visible = 'on';
        end

        function tabFiles(app,tab)
            g = app.tgrid(tab,16,{150,'1x',30,200});
            g.Scrollable = 'on';
            app.hdr(g,1,'Required files');
            app.fileRow(g,2,'rnx','Observation (RINEX 3)',{'*.rnx;*.obs;*.??o;*.??O','RINEX observation'});
            app.fileRow(g,3,'sp3','Precise orbit (SP3)',{'*.sp3;*.SP3','SP3'});
            app.fileRow(g,4,'clk','Precise clock (CLK)',{'*.clk;*.CLK','RINEX clock'});
            app.fileRow(g,5,'osb','Biases (OSB, Bias-SINEX)',{'*.bia;*.BIA','Bias-SINEX'});
            app.fileRow(g,6,'atx','Antenna file (ANTEX)',{'*.atx;*.ATX','ANTEX'});
            app.hdr(g,7,'Optional files');
            app.fileRow(g,8,'uatx','User antenna file (ANTEX)',{'*.atx;*.ATX','ANTEX'});
            app.fileRow(g,9,'blq','Ocean loading (BLQ)',{'*.blq;*.BLQ','BLQ'});
            app.fileRow(g,10,'sol','Solution output file',{'*.pos;*.txt','Solution file'},true);
            l = uilabel(g,'Text','(empty: <observation file>.pos)','FontAngle','italic');
            l.Layout.Row = 10; l.Layout.Column = 4;

            app.hdr(g,11,'General');
            s = app.sub(g,12,[1 2],{150,140,40,'1x'});
            app.lbl(s,1,'Processing mode');
            d = app.drop(s,1,2,'ProMod',{'Kinematic','Static'},{1,0});
            d.ValueChangedFcn = @(~,~) app.modeChanged();
            s = app.sub(g,13,[1 2],{150,70,90,80,80,'1x'});
            app.lbl(s,1,'Constellations');
            app.check(s,1,2,'system.gps','GPS');
            app.check(s,1,3,'system.glo','GLONASS');
            app.check(s,1,4,'system.gal','Galileo');
            app.check(s,1,5,'system.bds','BeiDou');
            s = app.sub(g,14,[1 4],{150,60,150,60,150,'1x'});
            app.lbl(s,1,'Elevation mask (deg)'); app.num(s,1,2,'elvang');
            app.lbl(s,1,3,'Clock interval (s, 0 auto)'); app.num(s,1,4,'clkint');
            s = app.sub(g,15,[1 4],{150,200,150,'1x'});
            app.lbl(s,1,'Antenna type');
            c = app.txt(s,1,2,'AntType');
            c.Placeholder = 'from RINEX header';
            c.Tooltip = 'Antenna and radome as in ANTEX, e.g. TRM59800.00     SCIS';
            app.lbl(s,1,3,'A-priori position');
            app.drop(s,1,4,'ApproxPos',{'auto (code solution)','RINEX header'},{'auto','header'});
            s = app.sub(g,16,[1 2],{150,200,'1x'});
            app.lbl(s,1,'Messages');
            app.drop(s,1,2,'Verbose',{'silent','summaries','details'},{0,1,2});
        end

        function tabModels(app,tab)
            g = app.tgrid(tab,10,{'1x','1x'});
            app.hdr(g,1,'Satellite',1); app.hdr(g,1,'Receiver',2);
            app.check(g,2,1,'SatClk','Satellite clock correction');
            app.check(g,3,1,'SatAPC','Satellite antenna phase centre (PCO+PCV)');
            app.check(g,4,1,'SatWind','Phase wind-up');
            app.check(g,5,1,'RelClk','Relativistic clock correction');
            app.check(g,2,2,'RecAPC','Receiver antenna phase centre (PCO+PCV)');
            app.check(g,3,2,'RecARP','Antenna reference point (RINEX delta H/E/N)');
            app.check(g,4,2,'RecPCV','Estimate receiver PCV (uncalibrated antenna)');
            app.check(g,5,2,'GloIFB','Estimate GLONASS inter-frequency code bias');
            app.hdr(g,7,'Atmosphere and geophysics',1);
            app.check(g,8,1,'AtmTrop','Troposphere (GPT3 + VMF3)');
            app.check(g,9,1,'TroGrad','Estimate tropospheric gradients');
            app.check(g,10,1,'RelPath','Relativistic path delay');
            app.check(g,8,2,'Solid','Solid Earth tide');
            app.check(g,9,2,'OceanLoad','Ocean tide loading (needs BLQ file)');
        end

        function tabFilter(app,tab)
            g = app.tgrid(tab,12,{170,'1x',170,'1x'});
            app.hdr(g,1,'A-priori std (value x 10^exp)',[1 2]);
            app.hdr(g,1,'Process noise (value x 10^exp)',[3 4]);
            app.pair(g,2,1,'IntPos','IntPos2','Position (m)');
            app.pair(g,3,1,'IntClk','IntClk2','Receiver clock (m)');
            app.pair(g,4,1,'IntTrop','IntTrop2','Zenith wet delay (m)');
            app.pair(g,5,1,'IntAmb','IntAmb2','Ambiguities (m)');
            app.pair(g,2,3,'NosPos','NosPos2','Position (m^2/s, random walk)');
            app.pair(g,3,3,'NosClk','NosClk2','Receiver clock (m^2/s)');
            app.pair(g,4,3,'NosTrop','NosTrop2','Zenith wet delay (m^2/s)');

            app.hdr(g,6,'Kinematic model and smoothing',[1 4]);
            app.lbl(g,7,'Kinematic position');
            app.drop(g,7,2,'KinModel',{'white noise','random walk'},{1,0});
            app.lbl(g,7,3,'White-noise position std (m)'); app.num(g,7,4,'KinPosStd');
            app.lbl(g,8,'Two-rate filter (s, 0 off)'); app.num(g,8,2,'StateRate');
            app.check(g,8,[3 4],'Smooth','Forward-backward smoothing');

            app.hdr(g,9,'Observation weights',[1 4]);
            app.lbl(g,10,'Code std (m)'); app.num(g,10,2,'CodeStd');
            app.lbl(g,10,3,'Phase std (m)'); app.num(g,10,4,'PhaseStd');
            app.lbl(g,11,'Elevation weighting');
            app.drop(g,11,2,'ElvWeight',{'a^2 + b^2/sin^2(e)','1/sin^2(e)'},{2,1});
            app.lbl(g,11,3,'Robust filter');
            app.drop(g,11,4,'Robust',{'IGG III (sequential)','original scheme','off'},{1,2,0});
            s = app.sub(g,12,[1 4],{170,42,42,42,42,50,42,42,42,42,65,42,'1x'});
            app.lbl(s,1,'Factors G R E C, code');
            sy = {'gps','glo','gal','bds'};
            for k = 1:4, app.num(s,1,1+k,['vrt.' sy{k} '.p']); end
            l = app.lbl(s,1,6,'phase'); l.HorizontalAlignment = 'right';
            for k = 1:4, app.num(s,1,6+k,['vrt.' sy{k} '.l']); end
            l = app.lbl(s,1,11,'BDS GEO'); l.HorizontalAlignment = 'right';
            app.num(s,1,12,'vrt.bds.geo');
        end

        function tabAR(app,tab)
            g = app.tgrid(tab,10,{220,'1x',220,'1x'});
            app.check(g,1,[1 4],'AR','PPP-AR (fixed solution); off: float only');
            app.hdr(g,2,'Narrow-lane (LAMBDA)',[1 4]);
            app.lbl(g,3,'Minimum number of ambiguities'); app.num(g,3,2,'ARMinSat');
            app.lbl(g,3,3,'Ratio test threshold'); app.num(g,3,4,'ARRatio');
            app.lbl(g,4,'Partial AR: drop the ambiguity');
            app.drop(g,4,2,'ARPartial',{'worst agreeing with integer','largest variance'},{2,1});
            app.lbl(g,4,3,'AR elevation mask (deg, 0 off)'); app.num(g,4,4,'ARElev');
            app.lbl(g,5,'Position test probability'); app.num(g,5,2,'ARPosTest');
            app.lbl(g,5,3,'Position test floor (m)'); app.num(g,5,4,'ARPosFloor');
            app.hdr(g,6,'Hold and feedback',[1 4]);
            app.check(g,7,[1 2],'ARHold','Hold validated integers');
            app.lbl(g,7,3,'Consistency time before hold (s)'); app.num(g,7,4,'ARConsTime');
            app.check(g,8,[1 2],'ARFeedback','Fix-and-hold (constrain the float filter)');
            app.check(g,8,[3 4],'ARSmooth','AR on the smoothed solution');
            app.hdr(g,9,'Wide-lane (Hatch-Melbourne-Wubbena)',[1 4]);
            app.lbl(g,10,'Max. WL fractional part (cyc)'); app.num(g,10,2,'ARWLFrac');
            app.lbl(g,10,3,'Max. WL std (cyc)'); app.num(g,10,4,'ARWLStd');
        end

        function tabUAV(app,tab)
            g = app.tgrid(tab,8,{170,'1x',30,200});
            l = uilabel(g,'WordWrap','on','Text', ['Optional. With a camera event file the ' ...
                'antenna trajectory is interpolated to the image times and the camera ' ...
                'positions are written. The CSV file has the columns image_name, ' ...
                'gps_timestamp (GPS seconds of week), gps_week, yaw, pitch, roll (deg).']);
            l.Layout.Row = [1 2]; l.Layout.Column = [1 4];
            app.fileRow(g,3,'events','Camera event file (CSV)',{'*.csv','CSV'});
            app.fileRow(g,4,'camout','Camera position output',{'*.txt','Text file'},true);
            l = uilabel(g,'Text','(empty: output.txt)','FontAngle','italic');
            l.Layout.Row = 4; l.Layout.Column = 4;
            app.hdr(g,6,'Lever arm: antenna phase centre to camera, body frame (m)',[1 4]);
            s = app.sub(g,7,[1 4],{170,60,80,60,80,60,80,'1x'});
            app.lbl(s,1,'Lever arm');
            lb = {'forward','right','down'};
            app.Lever = gobjects(1,3);
            for k = 1:3
                l = app.lbl(s,1,2*k,lb{k}); l.HorizontalAlignment = 'right';
                app.Lever(k) = uieditfield(s,'numeric','ValueDisplayFormat','%.4f');
                app.Lever(k).Layout.Row = 1; app.Lever(k).Layout.Column = 2*k+1;
            end
        end

        function tabAdvanced(app,tab)
            g = uigridlayout(tab,[2 1]); g.RowHeight = {35,'1x'};
            uilabel(g,'WordWrap','on','Text',['All other options (see "Option help" for ' ...
                'their meaning). Edit a value in the table; vectors as [a b].']);
            app.AdvTable = uitable(g,'ColumnName',{'Option','Value'}, ...
                'ColumnEditable',[false true],'ColumnWidth',{220,'auto'}, ...
                'CellEditCallback',@(~,e) app.advEdit(e));
        end

        % ---------------------------------------------- widget helpers
        function g = tgrid(~,tab,n,cw)
            % n rows of 22 px and a flexible last row that takes the rest
            g = uigridlayout(tab,[n+1 numel(cw)]);
            g.RowHeight = [repmat({22},1,n) {'1x'}];
            g.ColumnWidth = cw; g.Scrollable = 'on';
        end

        function hdr(~,g,r,txt,c)
            if nargin < 5, c = [1 min(2,numel(g.ColumnWidth))]; end
            l = uilabel(g,'Text',txt,'FontWeight','bold');
            l.Layout.Row = r; l.Layout.Column = c;
        end

        function l = lbl(~,g,r,c,txt)
            if nargin < 5, txt = c; c = 1; end
            l = uilabel(g,'Text',txt); l.Layout.Row = r; l.Layout.Column = c;
        end

        function s = sub(~,g,r,c,cw)
            s = uigridlayout(g,[1 numel(cw)]); s.ColumnWidth = cw;
            s.RowHeight = {22}; s.Padding = [0 0 0 0];
            s.Layout.Row = r; s.Layout.Column = c;
        end

        function c = num(app,g,r,col,path)
            c = uieditfield(g,'numeric','ValueDisplayFormat','%.10g');
            c.Layout.Row = r; c.Layout.Column = col;
            app.addBind(path,c,'num');
        end

        function c = txt(app,g,r,col,path)
            c = uieditfield(g,'text'); c.Layout.Row = r; c.Layout.Column = col;
            app.addBind(path,c,'text');
        end

        function c = check(app,g,r,col,path,label)
            % col: column or [first last] column span
            c = uicheckbox(g,'Text',label); c.Layout.Row = r; c.Layout.Column = col;
            app.addBind(path,c,'check');
        end

        function c = drop(app,g,r,col,path,items,data)
            c = uidropdown(g,'Items',items,'ItemsData',data);
            c.Layout.Row = r; c.Layout.Column = col;
            app.addBind(path,c,'drop');
        end

        function pair(app,g,r,col,p1,p2,label)
            app.lbl(g,r,col,label);
            s = app.sub(g,r,col+1,{'1x',30,'1x'});
            app.num(s,1,1,p1);
            uilabel(s,'Text','x10^','HorizontalAlignment','center');
            app.num(s,1,3,p2);
        end

        function fileRow(app,g,r,key,label,filt,save)
            if nargin < 7, save = false; end
            app.lbl(g,r,label);
            e = uieditfield(g,'text'); e.Layout.Row = r; e.Layout.Column = 2;
            b = uibutton(g,'Text','...','ButtonPushedFcn',@(~,~) app.browse(key,filt,save));
            b.Layout.Row = r; b.Layout.Column = 3;
            ic = fullfile(app.Root,'5.Icons','icon-folder-128.png');
            if isfile(ic), b.Icon = ic; b.Text = ''; end
            app.File.(key) = e;
        end

        function addBind(app,path,c,type)
            app.Bind(end+1) = struct('path',path,'ctrl',c,'type',type);
        end
    end

    % --------------------------------------------- options <-> controls
    methods (Access = private)

        function toControls(app)
            for k = 1:numel(app.Bind)
                b = app.Bind(k); v = getp(app.Opt,b.path);
                switch b.type
                    case 'num',   b.ctrl.Value = double(v);
                    case 'text',  b.ctrl.Value = char(v);
                    case 'check', b.ctrl.Value = logical(v);
                    case 'drop'
                        d = b.ctrl.ItemsData;
                        if iscell(d) && any(cellfun(@(x) isequal(x,v),d)), b.ctrl.Value = v; end
                end
            end
            app.refreshAdv();
        end

        function o = fromControls(app)
            for k = 1:numel(app.Bind)
                b = app.Bind(k); v = b.ctrl.Value;
                if strcmp(b.type,'check'), v = double(v); end
                app.Opt = setp(app.Opt,b.path,v);
            end
            o = app.Opt;
        end

        function refreshAdv(app)
            p = flatpaths(app.Opt);
            p = setdiff(p,{app.Bind.path},'stable');
            app.AdvPaths = p;
            val = cell(numel(p),1);
            for k = 1:numel(p), val{k} = val2str(getp(app.Opt,p{k})); end
            app.AdvTable.Data = [p(:) val];
        end

        function advEdit(app,e)
            r = e.Indices(1); p = app.AdvPaths{r}; old = getp(app.Opt,p);
            s = strtrim(char(e.NewData));
            if ischar(old)
                v = s;
            else
                v = str2num(s); %#ok<ST2NM> vectors such as [120 240]
                if isempty(v) || ~isnumeric(v)
                    uialert(app.Fig,sprintf('"%s" is not a valid value for %s.',s,p),'Option');
                    app.refreshAdv(); return
                end
            end
            app.Opt = setp(app.Opt,p,v);
            app.refreshAdv();
        end

        function tabChanged(app,e)
            if strcmp(e.NewValue.Title,'Advanced')
                app.fromControls(); app.refreshAdv();
            end
        end

        function modeChanged(app)
            o = app.fromControls();
            d = default_options(o.ProMod);
            for f = {'NosPos','NosPos2','StateRate'}
                app.Opt.(f{1}) = d.(f{1});
            end
            app.toControls();
            if o.ProMod == 0, m = 'static'; else, m = 'kinematic'; end
            app.Status.Text = sprintf('Mode-dependent defaults of %s processing set.',m);
        end

        function defaults(app)
            o = app.fromControls();
            app.Opt = default_options(o.ProMod);
            app.toControls();
            app.Status.Text = 'Default options restored (files kept).';
        end
    end

    % ------------------------------------------ actions (also scriptable)
    methods

        function browse(app,key,filt,save)
            if save
                [f,p] = uiputfile(filt,'Output file');
            else
                [f,p] = uigetfile([filt; {'*.*','All files'}],'Select file');
            end
            figure(app.Fig);
            if ischar(f), app.File.(key).Value = fullfile(p,f); end
        end

        function f = files(app)
            k = fieldnames(app.File);
            for i = 1:numel(k), f.(k{i}) = strtrim(app.File.(k{i}).Value); end
        end

        function saveConfig(app,file)
            % saveConfig(app)        asks for the file
            % saveConfig(app,file)   saves files and options to a .mat file
            if nargin < 2
                [f,p] = uiputfile('*.mat','Save configuration','ppph_config.mat');
                figure(app.Fig);
                if ~ischar(f), return, end
            else
                [p,f,x] = fileparts(file); f = [f x];
            end
            cfg.options = app.fromControls(); %#ok<STRNU>
            cfg.files = app.files();
            cfg.leverArm = [app.Lever.Value];
            save(fullfile(p,f),'cfg');
            app.Status.Text = ['Configuration saved: ' f];
        end

        function loadConfig(app,file)
            % loadConfig(app)        asks for the file
            % loadConfig(app,file)   loads a configuration saved by saveConfig
            if nargin < 2
                [f,p] = uigetfile('*.mat','Load configuration');
                figure(app.Fig);
                if ~ischar(f), return, end
            else
                [p,f,x] = fileparts(file); f = [f x];
            end
            S = load(fullfile(p,f));
            if ~isfield(S,'cfg') || ~isfield(S.cfg,'options')
                uialert(app.Fig,'The file is not a PPPH-UAV configuration.','Load'); return
            end
            c = S.cfg; m = 1;
            if isfield(c.options,'ProMod'), m = c.options.ProMod; end
            app.Opt = mergeopt(default_options(m),c.options);
            if isfield(c,'files')
                k = intersect(fieldnames(c.files),fieldnames(app.File));
                for i = 1:numel(k), app.File.(k{i}).Value = c.files.(k{i}); end
            end
            if isfield(c,'leverArm') && numel(c.leverArm) == 3
                for i = 1:3, app.Lever(i).Value = c.leverArm(i); end
            end
            app.toControls();
            app.Status.Text = ['Configuration loaded: ' f];
        end

        function process(app)
            % process(app)  runs the processing with the current settings
            o = app.fromControls(); F = app.files();
            req = {'rnx','sp3','clk','osb','atx'};
            for i = 1:numel(req)
                if isempty(F.(req{i})) || ~isfile(F.(req{i}))
                    uialert(app.Fig,sprintf('Please select a valid %s file.',upper(req{i})),'Files');
                    return
                end
            end
            files = struct();
            for k = [req {'uatx','blq'}]
                if ~isempty(F.(k{1})), files.(k{1}) = F.(k{1}); end
            end
            solf = F.sol;
            if isempty(solf), [p,n] = fileparts(F.rnx); solf = fullfile(p,[n '.pos']); end

            h = waitbar(0.05,'Reading data...','Name','PPPH-UAV');
            cl = onCleanup(@() delete(h(isvalid(h))));
            try
                [data,opt] = datahandling(files,o);
                waitbar(0.2,h,'Preprocessing...');
                data = preprocessing(data,opt);
                [xs,pks,kofs,ress,satno,fxpos,tfxl] = modelandfiltering(data,opt,h,0.3,0.95);
                waitbar(0.96,h,'Writing the solution...');
                sol = write_solution(solf,data,xs,pks,fxpos,tfxl,satno,opt);
                app.Result = struct('data',data,'options',opt,'xs',xs,'pks',pks, ...
                    'kofs',kofs,'ress',ress,'satno',satno,'fxpos',fxpos,'tfxl',tfxl,'sol',sol);
                msg = {sprintf('Solution written to %s',solf), ...
                       sprintf('%d epochs, fixed %.1f %%',numel(sol.q),100*mean(sol.q==1))};
                if isfield(sol,'static')
                    msg{end+1} = sprintf('Static XYZ (m): %.4f %.4f %.4f',sol.static);
                end
                if ~isempty(F.events)
                    camf = F.camout;
                    if isempty(camf), camf = fullfile(fileparts(F.events),'output.txt'); end
                    cam = process_PPPAR_solutions(F.events,data,fxpos,[app.Lever.Value],camf, ...
                        sol.std,opt.UAVAccScale);
                    app.Result.camera = cam;
                    msg{end+1} = sprintf('Camera positions written to %s',camf);
                end
                delete(h);
                uialert(app.Fig,msg,'PPPH-UAV','Icon','success');
                app.Status.Text = 'Processing completed.';
            catch ME
                delete(h(isvalid(h)));
                uialert(app.Fig,ME.message,'Processing error');
                app.Status.Text = 'Processing failed.';
            end
        end
    end
end

% ------------------------------------------------------- local functions
function v = getp(s,path)
p = strsplit(path,'.');
v = getfield(s,p{:});
end

function s = setp(s,path,v)
p = strsplit(path,'.');
s = setfield(s,p{:},v);
end

function p = flatpaths(s,pre)
if nargin < 2, pre = ''; end
p = {};
f = fieldnames(s);
for i = 1:numel(f)
    n = [pre f{i}];
    if isstruct(s.(f{i})), p = [p flatpaths(s.(f{i}),[n '.'])]; %#ok<AGROW>
    else, p{end+1} = n; %#ok<AGROW>
    end
end
end

function t = val2str(v)
if ischar(v), t = v;
elseif isscalar(v), t = num2str(v,10);
else, t = mat2str(v);
end
end

function d = mergeopt(d,s)
f = fieldnames(s);
for i = 1:numel(f)
    if isfield(d,f{i}) && isstruct(d.(f{i})) && isstruct(s.(f{i}))
        d.(f{i}) = mergeopt(d.(f{i}),s.(f{i}));
    elseif isfield(d,f{i})
        d.(f{i}) = s.(f{i});
    end
end
end
