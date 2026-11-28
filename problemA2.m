%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function performs all calculations and creates all plots requested
% in Part A of Question 2 of the Final Project.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function problemA2(graceMonthlyShCoeff)

% Initialize the TVG structure by setting it to the SH Coefficients
% structure
numFiles = length(graceMonthlyShCoeff);
graceMonthlyTvg = graceMonthlyShCoeff;

% Compute the TVG SH coefficients
for ii = 1:numFiles
    graceMonthlyTvg(ii).Cnm = graceMonthlyTvg(ii).Cnm - graceMonthlyShCoeff(1).Cnm;
    graceMonthlyTvg(ii).Snm = graceMonthlyTvg(ii).Snm - graceMonthlyShCoeff(1).Snm;
end

% The main final project script will need to take the path to the SHBundle
% package as an input so that it can be added to the MATLAB path.

% Get GIA netcdf data
geoidReboundRate = ncread(".\data\Tellus_GIA_L3_PELTIER_ICE6G-D_1-DEG_v1.0.nc", "GIA_mass_rate_0km_smooth");
latBounds = -89:1:90;
lonBounds = 0:1:359;
[lonGrid, latGrid] = meshgrid(lonBounds, latBounds);

giaShCoeffCsGrid = gsha(geoidReboundRate', 'aq', 'cell', 60);

[giaShCoeff.Cnm, giaShCoeff.Snm, degreeOrder] = cs2vec(giaShCoeffCsGrid);
giaShCoeff.Cnm = giaShCoeff.Cnm';
giaShCoeff.Snm = giaShCoeff.Snm';
giaShCoeff.degree = degreeOrder(1,:)';
giaShCoeff.order = degreeOrder(2,:)';

% Correct TVG SH coefficients for GIA
for jj = 1:numFiles
    graceMonthlyTvg(jj).Cnm = graceMonthlyTvg(jj).Cnm - giaShCoeff.Cnm...
        * graceMonthlyTvg(jj).dataDecimalYear - graceMonthlyTvg(1).dataDecimalYear;
    graceMonthlyTvg(jj).Snm = graceMonthlyTvg(jj).Snm - giaShCoeff.Snm...
        * graceMonthlyTvg(jj).dataDecimalYear - graceMonthlyTvg(1).dataDecimalYear;
end

% Calculate weights to perform Gaussian smoothing
weights150 = calculateGaussianWeights(60, 150000, constants.EARTH_RADIUS);
weights300 = calculateGaussianWeights(60, 300000, constants.EARTH_RADIUS);
weights450 = calculateGaussianWeights(60, 450000, constants.EARTH_RADIUS);

% Calculate Gaussian Smoothed TVG
for kk = 1:numFiles
    for mm = 1:60
        degreeIndexes = find(graceMonthlyTvg(kk).degree == mm);
        graceMonthlyTvg(kk).CnmGs150(degreeIndexes) = graceMonthlyTvg(kk).Cnm(degreeIndexes)/weights150(mm);
        graceMonthlyTvg(kk).SnmGs150(degreeIndexes) = graceMonthlyTvg(kk).Snm(degreeIndexes)/weights150(mm);
        graceMonthlyTvg(kk).CnmGs300(degreeIndexes) = graceMonthlyTvg(kk).Cnm(degreeIndexes)/weights300(mm);
        graceMonthlyTvg(kk).SnmGs300(degreeIndexes) = graceMonthlyTvg(kk).Snm(degreeIndexes)/weights300(mm);
        graceMonthlyTvg(kk).CnmGs450(degreeIndexes) = graceMonthlyTvg(kk).Cnm(degreeIndexes)/weights450(mm);
        graceMonthlyTvg(kk).SnmGs450(degreeIndexes) = graceMonthlyTvg(kk).Snm(degreeIndexes)/weights450(mm);
        degreeIndexes = [];
    end
end

% Construct basin kernel
greenlandBorder = load(".\data\Greenland_Border_Lat_long");
greenland = geopolyshape(greenlandBorder(:,1), greenlandBorder(:,2));
basinKernel = isinterior(greenland, geopointshape(latGrid(:), lonGrid(:)));
basinKernel = double(reshape(basinKernel, [180, 360]));

% Perform GSHA on the basin kernel
basinKernelShCoeffCsGrid = gsha(basinKernel, 'aq', 'cell', 60);

smoothedBasinKernel = gshs_grid(basinKernelShCoeffCsGrid, deg2rad(lonBounds),...
    deg2rad(latBounds)*-1, constants.EARTH_RADIUS, 'quant', 'none');

for nn = 1:numFiles
    graceMonthlyTvg(nn).csFormatGs150 = vec2cs([graceMonthlyTvg(nn).degree graceMonthlyTvg(nn).order]',...
        graceMonthlyTvg(nn).CnmGs150' , graceMonthlyTvg(nn).SnmGs150');
    graceMonthlyTvg(nn).csFormatGs300 = vec2cs([graceMonthlyTvg(nn).degree graceMonthlyTvg(nn).order]',...
        graceMonthlyTvg(nn).CnmGs300' , graceMonthlyTvg(nn).SnmGs300');
    graceMonthlyTvg(nn).csFormatGs450 = vec2cs([graceMonthlyTvg(nn).degree graceMonthlyTvg(nn).order]',...
        graceMonthlyTvg(nn).CnmGs450' , graceMonthlyTvg(nn).SnmGs450');
    
    ewh(nn).gs150 = gshs_grid(graceMonthlyTvg(nn).csFormatGs150, deg2rad(lonBounds),...
        deg2rad(latBounds)*-1, constants.EARTH_RADIUS, 'height', 0, 'max_lm',...
        60, 'quant', 'water', 'sub_WGS84', false)./1000;
    ewh(nn).gs300 = gshs_grid(graceMonthlyTvg(nn).csFormatGs300, deg2rad(lonBounds),...
        deg2rad(latBounds)*-1, constants.EARTH_RADIUS, 'height', 0, 'max_lm',...
        60, 'quant', 'water', 'sub_WGS84', false)./1000;
    ewh(nn).gs450 = gshs_grid(graceMonthlyTvg(nn).csFormatGs450, deg2rad(lonBounds),...
        deg2rad(latBounds)*-1, constants.EARTH_RADIUS, 'height', 0, 'max_lm',...
        60, 'quant', 'water', 'sub_WGS84', false)./1000;

    % Calculate volume of surface mass change over whole of Greenland
    volMassGs150(nn) = sum(sum(ewh(nn).gs150))*constants.GREENLAND_SURFACE_AREA;
    volMassGs300(nn) = sum(sum(ewh(nn).gs300))*constants.GREENLAND_SURFACE_AREA;
    volMassGs450(nn) = sum(sum(ewh(nn).gs450))*constants.GREENLAND_SURFACE_AREA;
end

figure
imagesc(lonBounds,latBounds,basinKernel);
set(gca,'YDir','normal')
colorbar;colormap(redblue(600))
hold on
plot(greenlandBorder(:,2), greenlandBorder(:,1), 'Color', 'k')
xlim([280, 350]); ylim([60, 85])
set(gca,'fontsize',16,'fontweight','bold');
title('Greenland Basin Kernel [N/D]')
xlabel('Longitude (deg)')
ylabel('Latitude (deg)')

figure
imagesc(lonBounds,latBounds,smoothedBasinKernel);
set(gca,'YDir','normal')
colorbar;colormap(redblue(600))
hold on
plot(greenlandBorder(:,2), greenlandBorder(:,1), 'Color', 'k')
xlim([280, 350]); ylim([60, 85])
set(gca,'fontsize',16,'fontweight','bold');
title('Greenland Basin Kernel SH Expansion to Degree 60 [N/D]')
xlabel('Longitude (deg)')
ylabel('Latitude (deg)')

figure
plot([graceMonthlyShCoeff.dataDatetime], volMassGs450)

load coastlines;

minmax=[-0.5  +0.5];

figure 
worldmap world;
geoshow(latGrid,lonGrid,ewh(end).gs450,'DisplayType', 'texturemap');
colorbar;colormap(redblue(600))
hold on;geoshow(coastlat, coastlon,'DisplayType','line', 'Color','black');
clim(minmax)
setm(gca,'MLabelParallel','south')
set(gca,'fontsize',16,'fontweight','bold');
setm(gca,'fontsize',16,'fontweight','bold');
title('Equivalent Water Height with 450 km Gaussian Filter, n = 60 [m]')