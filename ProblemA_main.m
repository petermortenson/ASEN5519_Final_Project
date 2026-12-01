% ASEN 5519 Final Project
% Part A: Time-Variable Gravity and Earth System Mass Redistribution
% December 2026
% Peter Mortenson

%% Initialize
clear; clc; close all;
restoredefaultpath; rehash;

fprintf('Initializing script and filepaths...')

% Constants
const.rho_w   = 1000;         % Water density (kg/m^3)
const.rho_ave = 5514;         % Earth avg density (kg/m^3)
const.R       = 6378136.3;    % Earth radius (m)
const.A_e     = 3.618e+8;     % Earth surface area (km^2)
const.A_c     = 47000;        % Central Valley Aquifer area (km^2)

% Define grid
res     = 0.5;                       % Grid resolution (deg)
lat     = res/2:res:180-res/2;       % Co-latitude vector (deg)
lon     = res/2:res:360-res/2;       % Longitude vector (deg)

% File paths
paths.dataPath        = 'data';
paths.gracePath       = 'data/GRACE_GRACE-FO_L2';     % Path to unzipped GRACE SH coeffs
paths.llnPath         = 'PREM-LLNs-complete-2.dat';   % File with LLNs
paths.helperFcns      = 'funcs';                      % Path to helper functions
paths.shbundlePath    = 'shbundle-library';           % Path to SH bundle tools

% Add helpers/tools to path
addpath(genpath(paths.dataPath), '-end')
addpath(genpath(paths.helperFcns), '-end')
addpath(genpath(paths.shbundlePath), '-end')

fprintf('\t done \n')

%% READ DATA

fprintf('Reading data...\t')

% Read monthly SH coefficients
[n, m, Cnm, Snm, graceTime] = readSHcoeffs(paths.gracePath);

% Read GIA lon, lat, and 0km geoid height rate
lon_GIA = ncread('Tellus_GIA_L3_PELTIER_ICE6G-D_1-DEG_v1.0.nc','lon');
lat_GIA = ncread('Tellus_GIA_L3_PELTIER_ICE6G-D_1-DEG_v1.0.nc','lat');
km0_GIA = ncread('Tellus_GIA_L3_PELTIER_ICE6G-D_1-DEG_v1.0.nc','GIA_geoid_rate_0km_smooth');    % m/yr
km0_GIA = flip(km0_GIA, 2);     % Flip to decreasing latitude

% Read LLNs
LLN = readmatrix(paths.llnPath);
LLN = [zeros(1,size(LLN,2)); LLN];  % Add 0th degree
kn  = LLN(n+1,4);

% Read California border coordinates
caliBorder = readmatrix('California_Border_Lat_long');

% Read basin-averaged California water storage data
waterStorage = readmatrix("WaterStorage_California");

fprintf('\t done \n')



%% PART 1: Emerging Trends in Earth's Evolving Water Cycle

fprintf('Running Part 1...\t')

% Create figure directory if not existent
paths.figPath   = 'figures/ProblemA1';          % Directory to save figures
[~, ~]          = mkdir(paths.figPath);

% Compute TVG coefficients, reference to mean
dCnm = Cnm - mean(Cnm, 2);
dSnm = Snm - mean(Snm, 2);

% Fit TVG trend
[dC_TVG, dS_TVG] = tvgTrend(dCnm, dSnm, graceTime);

% Extract trend coefficients
dCnm_0 = dC_TVG(:,1);       dSnm_0 = dS_TVG(:,1);       % Intercept
dCnm_tr = dC_TVG(:,2);      dSnm_tr = dS_TVG(:,2);      % Linear trend
dCnm_Ann_c = dC_TVG(:,3);   dSnm_Ann_c = dS_TVG(:,3);   % Annual amplitude cos terms
dCnm_Ann_s = dC_TVG(:,4);   dSnm_Ann_s = dS_TVG(:,4);   % Annual amplitude sin terms

% Calculate and plot TVG linear trend variance
degVar = degreeVariance(n, dCnm_tr, dSnm_tr, paths.figPath);

% Plot geoid height rate
plotSurf(lon_GIA, flip(lat_GIA), km0_GIA', [], [], [], 'Geoid Height Rate', 'm/year', paths.figPath)

% GIA GSHA
dCS_GIA = gsha(km0_GIA', 'ls', 'cell', max(n))/const.R;
[dC_GIA,dS_GIA,~] = cs2vec(dCS_GIA,false);

% Correct linear terms for GIA
dCnm_tr_corr = dCnm_tr - dC_GIA(:);
dSnm_tr_corr = dSnm_tr - dS_GIA(:);

% Calculate surface mass change in [m EWH/year]
H = surfaceEWH(n, m, dCnm_tr_corr, dSnm_tr_corr, kn, lat, lon, 1, const);

% Plot H
plotSurf(lon, lat, H*100, [-2,2], [], [], 'Surface Mass Change', 'cm EWH per year', paths.figPath)

fprintf('\t done \n')


%% PART 2: Greenland Ice Sheet Mass Loss

% fprintf('Running Part 2...\t')
% 
% graceMonthlyShCoeff = getGraceMonthlyShCoeff(paths.gracePath);
% problemA2(graceMonthlyShCoeff)
% 
% fprintf('\t done \n')

%% PART 3: Terrestrial Water Storage and Groundwater Storage Changes in California

fprintf('Running Part 3...\t')

paths.figPath   = 'figures/ProblemA3';          % Directory to save figures
[~, ~]          = mkdir(paths.figPath);

% Calculate GIA time series, reference to mean
tMean = mean(graceTime);
dC_GIA_ts = dC_GIA .* (graceTime - tMean);
dS_GIA_ts = dS_GIA .* (graceTime - tMean);

% Correct TVG for GIA
dCnm_corr = dCnm - dC_GIA_ts';
dSnm_corr = dSnm - dS_GIA_ts';

% Calculate basin-averaged surface mass change
[W_C, W_S, Hbar] = basinAverage(n, graceTime, ...
                             dCnm_corr, dSnm_corr, ...
                             lon, lat, ...
                             caliBorder, kn, ...
                             const, paths.figPath, ...
                             [230,250], [30,45]);

% Water storage analysis
waterStorageComponents(waterStorage, graceTime, Hbar, const.A_c, paths.figPath)

fprintf('\t done \n')