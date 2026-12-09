function NH = method0_gm(task_id)
% ============================================================
% GAUSS-MARKOV OCEAN-CURRENT FORECASTING: SLURM ARRAY VERSION
%
% This driver keeps Jim O'Donnell's Gauss-Markov forecasting
% machinery, but processes only the locations assigned to one
% SLURM array task.
%
% Input arguments:
%   task_id - SLURM array task number passed by method0_gm_array.R
%
% Inputs expected in the working directory:
%   1. GM_temporary_training_data.mat
%   2. GM_temporary_locations.csv
%
% Output:
%   GM_temporary_forecasts.mat
%
% Supporting MATLAB files required:
%   GMforecast.m, harmn_v4.m, harmnsyn_v3.m,
%   CovWithNaN.m, MYdetrend.m
% ============================================================

if nargin < 1 || isempty(task_id) || ~isscalar(task_id) || ...
        ~isfinite(task_id) || task_id < 1 || task_id ~= floor(task_id)
    error('method0_gm requires a positive integer task_id.');
end

location_file = 'GM_temporary_locations.csv';
output_file   = 'GM_temporary_forecasts.mat';

fprintf('Gauss-Markov array task %d starting.\n', task_id);
fprintf('Location file: %s\n', location_file);
fprintf('Output file:   %s\n', output_file);

%% Tidal constituents: M2, K1, N2, S2, O1, M4
Thrs = [12.4206 23.9345 12.6583 12 25.8193 6.2103];
NH = length(Thrs);

%% ------------------------------------------------------------
% Load HF-radar input data
% -------------------------------------------------------------
D = load('GM_temporary_training_data.mat');

u = D.u;
v = D.v;
lon = double(D.lon(:));
lat = double(D.lat(:));
time = double(D.time(:));

timeidx = datetime(time, ...
    'ConvertFrom','datenum', ...
    'TimeZone','UTC');

%% ------------------------------------------------------------
% Read ALL locations defined by common_setup.R
% -------------------------------------------------------------
if ~isfile(location_file)
    error('%s was not found. Run method0_gm_array.R first.', location_file);
end

loc_table = readtable(location_file, 'TextType','string');

requiredVars = {'loc_id','lat','lon'};
if ~all(ismember(requiredVars, loc_table.Properties.VariableNames))
    error('%s must contain loc_id, lat, and lon columns.', location_file);
end

nLoc = height(loc_table);
targetLat = double(loc_table.lat);
targetLon = double(loc_table.lon);

if nLoc == 0
    error('%s contains no locations.', location_file);
end

%% ------------------------------------------------------------
% Match every R location to the nearest HF-radar grid point
% -------------------------------------------------------------
iplt = zeros(nLoc,1);
jplt = zeros(nLoc,1);
gridLat = zeros(nLoc,1);
gridLon = zeros(nLoc,1);

for k = 1:nLoc
    [~, iplt(k)] = min(abs(lon - targetLon(k)));
    [~, jplt(k)] = min(abs(lat - targetLat(k)));

    gridLon(k) = lon(iplt(k));
    gridLat(k) = lat(jplt(k));
end

fprintf('Matched %d R locations to the HF-radar grid.\n', nLoc);

%% ------------------------------------------------------------
% Remove locations with completely missing u or v series
% -------------------------------------------------------------
% Preserve row numbers from the original GM_temporary_locations.csv
gm_location_index = (1:nLoc)';
keepLoc = true(nLoc,1);

for k = 1:nLoc

    ud_check = squeeze(u(:, jplt(k), iplt(k)));
    vd_check = squeeze(v(:, jplt(k), iplt(k)));

    % Since final evaluation requires both u and v forecasts,
    % remove location if either entire component is missing.
    if all(isnan(ud_check)) || all(isnan(vd_check))

        fprintf(['Skipping location %s (lat %.4f, lon %.4f): ', ...
                 'entire u or v series is NaN.\n'], ...
                 char(loc_table.loc_id(k)), ...
                 targetLat(k), targetLon(k));

        keepLoc(k) = false;
    end
end

fprintf('Keeping %d of %d requested locations.\n', ...
        sum(keepLoc), nLoc);

% Keep only valid locations
loc_table = loc_table(keepLoc, :);

targetLat = targetLat(keepLoc);
targetLon = targetLon(keepLoc);

iplt = iplt(keepLoc);
jplt = jplt(keepLoc);

gridLat = gridLat(keepLoc);
gridLon = gridLon(keepLoc);

% Preserve indices of retained locations in original R location file
gm_location_index = gm_location_index(keepLoc);

% Update number of locations
nLoc = height(loc_table);

if nLoc == 0
    error('No valid locations remain after removing all-NaN locations.');
end

%% ------------------------------------------------------------
% Gauss-Markov settings
% -------------------------------------------------------------
% Keep Nauto and Ntide as Training data length - 1
% 1080 observations are used before/through each forecast origin.
% Because MATLAB indexing is inclusive, 1079 represents 1080 samples
Nauto  = 1079;      % historical interval controlling initial data requirement
NDuse  = 6*24;     % recent observations used by GM predictor
Ntide  = 1079;      % interval used for harmonic tidal fit
nfore  = 12;       % forecast horizon

MaxLag = 300;      % covariance lag interval
Ntrim  = 2.5*24;   % Gaussian covariance taper width
Noise  = 0.05;     % diagonal covariance noise/regularization term

detrendMode = 'mean';

NdataPass = max([Nauto Ntide MaxLag]);
ist  = NdataPass + 1;
iend = length(timeidx) - nfore;

if iend < ist
    error('Not enough time observations for the selected GM settings.');
end

nWindows = iend - ist + 1;

% Numeric POSIX times are saved because R.matlab does not decode
% MATLAB datetime objects reliably.
forecast_time_posix = posixtime(timeidx(ist:iend));

%% ------------------------------------------------------------
% Preallocate output cells for all locations
% -------------------------------------------------------------
foreuGM = cell(1,nLoc);
forevGM = cell(1,nLoc);
obsu    = cell(1,nLoc);
obsv    = cell(1,nLoc);
erruGM  = cell(1,nLoc);
errvGM  = cell(1,nLoc);

for ipp = 1:nLoc
    foreuGM{ipp} = nan(nWindows, nfore+1);
    forevGM{ipp} = nan(nWindows, nfore+1);
    obsu{ipp}    = nan(nWindows, nfore+1);
    obsv{ipp}    = nan(nWindows, nfore+1);
    erruGM{ipp}  = nan(nWindows, nfore+1);
    errvGM{ipp}  = nan(nWindows, nfore+1);
end

%% ------------------------------------------------------------
% Run rolling Gauss-Markov forecasts at every requested location
% -------------------------------------------------------------
td = timeidx;

for ipp = 1:nLoc

    if ipp == 1 || mod(ipp,25) == 0 || ipp == nLoc
        fprintf('Starting location %d of %d: %s\n', ...
            ipp, nLoc, char(loc_table.loc_id(ipp)));
    end

    ud = squeeze(u(:, jplt(ipp), iplt(ipp)));
    vd = squeeze(v(:, jplt(ipp), iplt(ipp)));

    if length(ud) ~= length(timeidx) || length(vd) ~= length(timeidx)
    error(['Dimension mismatch at location %d: ', ...
           'length(u)=%d, length(v)=%d, length(time)=%d'], ...
           ipp, length(ud), length(vd), length(timeidx));
    end

    for nh = ist:iend

        row = 1 + nh - ist;

        % Historical data through forecast origin t = 0
        tu = td(nh-NdataPass:nh);
        uu = ud(nh-NdataPass:nh);
        vu = vd(nh-NdataPass:nh);

        % Actual values at horizons 0:12
        utst = ud(nh:nh+nfore);
        vtst = vd(nh:nh+nfore);

        obsu{ipp}(row,:) = utst(:)';
        obsv{ipp}(row,:) = vtst(:)';

        % ----------------------------------------------------
        % Eastward current (u)
        % Require at least 50% available historical observations.
        % ----------------------------------------------------
        if mean(~isnan(uu)) >= 0.50
            try
                [ufr,uerr] = GM_fcst( ...
                    nfore,tu,uu,Ntide,Thrs,NDuse,MaxLag,Ntrim, ...
                    Noise,detrendMode,utst,0);

                foreuGM{ipp}(row,:) = reshape(ufr(end-nfore:end),1,[]);
                erruGM{ipp}(row,:)  = uerr(:)';
            catch ME
                warning('GM u forecast failed at location %d, row %d: %s', ...
                    ipp,row,ME.message);
            end
        end

        % ----------------------------------------------------
        % Northward current (v)
        % ----------------------------------------------------
        if mean(~isnan(vu)) >= 0.50
            try
                [vfr,verr] = GM_fcst( ...
                    nfore,tu,vu,Ntide,Thrs,NDuse,MaxLag,Ntrim, ...
                    Noise,detrendMode,vtst,0);

                forevGM{ipp}(row,:) = reshape(vfr(end-nfore:end),1,[]);
                errvGM{ipp}(row,:)  = verr(:)';
            catch ME
                warning('GM v forecast failed at location %d, row %d: %s', ...
                    ipp,row,ME.message);
            end
        end
    end
end

%% ------------------------------------------------------------
% Save output in MAT v6 format for R.matlab compatibility
% -------------------------------------------------------------
save(output_file, ...
    'foreuGM','forevGM', ...
    'obsu','obsv', ...
    'erruGM','errvGM', ...
    'forecast_time_posix', ...
    'gm_location_index', ...
    'iplt','jplt','gridLat','gridLon','targetLat','targetLon', ...
    'Thrs','Ntide','NDuse','MaxLag','Ntrim','Noise','nfore', ...
    '-v6');

fprintf('\n=============================================\n');
fprintf('GAUSS-MARKOV FORECASTING COMPLETED\n');
fprintf('Locations processed: %d\n',nLoc);
fprintf('Forecast windows per location: %d\n',nWindows);
fprintf('Array task: %d\n',task_id);
fprintf('Output: %s\n',output_file);
fprintf('=============================================\n');

end


%% ============================================================
% GAUSS-MARKOV FORECAST FOR ONE COMPONENT
% =============================================================
function [ugm,uerr] = GM_fcst(Nfore,tu,uu,Ntide,Thrs,NDuse,MaxLag,Ntrim, ...
                               Noise,detrendMode,utst,DOplots1)

    t = datenum(tu);
    tf = 24*(t-t(end));
    delt = tf(2)-tf(1);

    % Estimate tide and project it to required times
    [ax,~,~] = harmn_v4(uu(end-Ntide:end)', ...
                         tf(end-Ntide:end)', ...
                         length(Thrs),Thrs);

    rg = -delt*NDuse:delt:delt*Nfore;
    utprd = harmnsyn_v3(ax,rg,length(Thrs),Thrs);

    % Estimate temporal covariance from detided residuals
    [~,~,uoutx2] = harmn_v4(uu(end-MaxLag:end)', ...
                             tf(end-MaxLag:end)', ...
                             length(Thrs),Thrs);

    ydtd2 = uu(end-MaxLag:end)-uoutx2;
    NLL = length(ydtd2);

    [Auu,lags] = EstimateCovar( ...
        ydtd2,1,NLL,MaxLag,NDuse,detrendMode);

    % Gaussian taper of long-lag covariance estimates
    if Ntrim ~= 0
        gsdamp = exp((-lags.^2)/(Ntrim).^2);
        AuuDamp = Auu .* gsdamp;
    else
        AuuDamp = Auu;
    end

    % Detide recent data used directly by the GM predictor
    [~,~,uoutx3] = harmn_v4(uu(end-NDuse:end)', ...
                             tf(end-NDuse:end)', ...
                             length(Thrs),Thrs);

    udd = uu(end-NDuse:end)-uoutx3;

    [x,~,~] = GMforecast( ...
        udd,tf(end-NDuse:end),rg,AuuDamp,lags,Noise,detrendMode);

    % Final forecast = GM residual forecast + projected tide
    ugm = x + utprd;

    % Jim's original GM error sign: forecast - actual
    uerr = ugm(end-Nfore:end)-utst;

    if DOplots1 == 1
        figure;
        plot(0:Nfore,utst,'k+'); hold on;
        plot(rg,ugm,'b-');
        title('GM + tide forecast');
    end
end


%% ============================================================
% EMPIRICAL TEMPORAL COVARIANCE ESTIMATION
% =============================================================
function [SRyUseLatest,lags] = EstimateCovar( ...
    y,dt,NLL,MaxLag,NDuse,detrendMode) %#ok<INUSD>

    nuseCorr = NLL-MaxLag:NLL;

    if strcmp(detrendMode(1:4),'line')
        ydtrnd = MYdetrend(y(nuseCorr)');
    else
        ydtrnd = y(nuseCorr)'-nanmean(y(nuseCorr)');
    end

    SRyUseLatest = CovWithNaN(ydtrnd,ydtrnd);
    lags = (-MaxLag:MaxLag)*dt;
end
