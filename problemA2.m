%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function performs all calculations and creates all plots requested
% in Part A of Question 2 of the Final Project.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function problemA2(graceMonthlyShCoeff, loadLoveNumbers)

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
latBounds = ncread('.\data\Tellus_GIA_L3_PELTIER_ICE6G-D_1-DEG_v1.0.nc','lat');
lonBounds = ncread('.\data\Tellus_GIA_L3_PELTIER_ICE6G-D_1-DEG_v1.0.nc','lon');
[lonGrid, latGrid] = meshgrid(lonBounds, latBounds);
geoidReboundRate = flip(geoidReboundRate, 2);

giaShCoeffCsGrid = gsha(geoidReboundRate', 'ls', 'cell', 60)/constants.EARTH_RADIUS;

[giaShCoeff.Cnm, giaShCoeff.Snm, degreeOrder] = cs2vec(giaShCoeffCsGrid);
giaShCoeff.Cnm = giaShCoeff.Cnm';
giaShCoeff.Snm = giaShCoeff.Snm';
giaShCoeff.degree = degreeOrder(1,:)';
giaShCoeff.order = degreeOrder(2,:)';

% Correct TVG SH coefficients for GIA
for jj = 1:numFiles
    graceMonthlyTvg(jj).Cnm = graceMonthlyTvg(jj).Cnm - (giaShCoeff.Cnm...
        * (graceMonthlyTvg(jj).dataDecimalYear - graceMonthlyTvg(1).dataDecimalYear));
    graceMonthlyTvg(jj).Snm = graceMonthlyTvg(jj).Snm - (giaShCoeff.Snm...
        * (graceMonthlyTvg(jj).dataDecimalYear - graceMonthlyTvg(1).dataDecimalYear));
end

% Calculate weights to perform Gaussian smoothing
weights150 = calculateGaussianWeights(60, 150000, constants.EARTH_RADIUS);
weights300 = calculateGaussianWeights(60, 300000, constants.EARTH_RADIUS);
weights450 = calculateGaussianWeights(60, 450000, constants.EARTH_RADIUS);

% Calculate Gaussian Smoothed TVG
for kk = 1:numFiles
    for mm = 1:60
        degreeIndexes = find(graceMonthlyTvg(kk).degree == mm);
        graceMonthlyTvg(kk).CnmGs150(degreeIndexes) = graceMonthlyTvg(kk).Cnm(degreeIndexes)*weights150(mm);
        graceMonthlyTvg(kk).SnmGs150(degreeIndexes) = graceMonthlyTvg(kk).Snm(degreeIndexes)*weights150(mm);
        graceMonthlyTvg(kk).CnmGs300(degreeIndexes) = graceMonthlyTvg(kk).Cnm(degreeIndexes)*weights300(mm);
        graceMonthlyTvg(kk).SnmGs300(degreeIndexes) = graceMonthlyTvg(kk).Snm(degreeIndexes)*weights300(mm);
        graceMonthlyTvg(kk).CnmGs450(degreeIndexes) = graceMonthlyTvg(kk).Cnm(degreeIndexes)*weights450(mm);
        graceMonthlyTvg(kk).SnmGs450(degreeIndexes) = graceMonthlyTvg(kk).Snm(degreeIndexes)*weights450(mm);
        degreeIndexes = [];
    end
end

% Construct basin kernel
greenlandBorder = load(".\data\Greenland_Border_Lat_long");
greenland = geopolyshape(greenlandBorder(:,1), greenlandBorder(:,2));
basinKernel = isinterior(greenland, geopointshape(latGrid(:), lonGrid(:)));
basinKernel = double(reshape(basinKernel, [180, 360]));

% Perform GSHA on the basin kernel
basinKernelShCoeffCsGrid = gsha(basinKernel, 'ls', 'cell', 60);
[basinKernelShCoeff.Cnm, basinKernelShCoeff.Snm, ~] = cs2vec(basinKernelShCoeffCsGrid, false);
basinKernelShCoeff.Cnm = basinKernelShCoeff.Cnm';
basinKernelShCoeff.Snm = basinKernelShCoeff.Snm';
smoothedBasinKernel = gshs_grid(basinKernelShCoeffCsGrid, deg2rad(lonBounds),...
    deg2rad(latBounds)*-1, constants.EARTH_RADIUS, 'max_lm', 60, 'quant', 'none', 'sub_WGS84', false);

% Calculate kernel surface area
meanLatDiff = deg2rad(mean(diff(latBounds))) * ones(size(latBounds));
meanLonDiff = deg2rad(mean(diff(lonBounds))) * ones(size(lonBounds));
cellArea = (sin(deg2rad(latBounds+90)) .* meanLatDiff) * meanLonDiff';
% Need in units of steradian for basin averaging approach
greenlandAreaSteradians = sum(cellArea(basinKernel == 1));
% Convert cell area from steradians to km
cellArea = cellArea * (constants.EARTH_RADIUS/1000)^2;
greenlandArea = sum(cellArea(basinKernel == 1));             

for nn = 1:numFiles
    graceMonthlyTvg(nn).csFormatGs150 = vec2cs([graceMonthlyTvg(nn).degree graceMonthlyTvg(nn).order]',...
        graceMonthlyTvg(nn).CnmGs150' , graceMonthlyTvg(nn).SnmGs150');
    graceMonthlyTvg(nn).csFormatGs300 = vec2cs([graceMonthlyTvg(nn).degree graceMonthlyTvg(nn).order]',...
        graceMonthlyTvg(nn).CnmGs300' , graceMonthlyTvg(nn).SnmGs300');
    graceMonthlyTvg(nn).csFormatGs450 = vec2cs([graceMonthlyTvg(nn).degree graceMonthlyTvg(nn).order]',...
        graceMonthlyTvg(nn).CnmGs450' , graceMonthlyTvg(nn).SnmGs450');
    
    % Divide each by 1000 to convert from m to km
    ewh(nn).gs150 = gshs_grid(graceMonthlyTvg(nn).csFormatGs150, deg2rad(lonBounds),...
        deg2rad(latBounds)*-1, constants.EARTH_RADIUS, 'height', 0, 'max_lm',...
        60, 'quant', 'water', 'sub_WGS84', false)./1000;
    ewh(nn).gs300 = gshs_grid(graceMonthlyTvg(nn).csFormatGs300, deg2rad(lonBounds),...
        deg2rad(latBounds)*-1, constants.EARTH_RADIUS, 'height', 0, 'max_lm',...
        60, 'quant', 'water', 'sub_WGS84', false)./1000;
    ewh(nn).gs450 = gshs_grid(graceMonthlyTvg(nn).csFormatGs450, deg2rad(lonBounds),...
        deg2rad(latBounds)*-1, constants.EARTH_RADIUS, 'height', 0, 'max_lm',...
        60, 'quant', 'water', 'sub_WGS84', false)./1000;
if nn == 1
    volumeGs150(nn) = sum(sum(ewh(nn).gs150 .* cellArea .* basinKernel))/greenlandArea;
    volumeGs300(nn) = sum(sum(ewh(nn).gs300 .* cellArea .* basinKernel))/greenlandArea;
    volumeGs450(nn) = sum(sum(ewh(nn).gs450 .* cellArea .* basinKernel))/greenlandArea;

    seaLevelRiseGs150(nn) = sum(sum(ewh(nn).gs150 .* cellArea))/constants.GLOBAL_OCEAN_SURFACE_AREA;
    seaLevelRiseGs300(nn) = sum(sum(ewh(nn).gs300 .* cellArea))/constants.GLOBAL_OCEAN_SURFACE_AREA;
    seaLevelRiseGs450(nn) = sum(sum(ewh(nn).gs450 .* cellArea))/constants.GLOBAL_OCEAN_SURFACE_AREA;
else
    volumeGs150(nn) = volumeGs150(nn-1) + sum(sum(ewh(nn).gs150 .* cellArea .* basinKernel))/greenlandArea;
    volumeGs300(nn) = volumeGs300(nn-1) + sum(sum(ewh(nn).gs300 .* cellArea .* basinKernel))/greenlandArea;
    volumeGs450(nn) = volumeGs450(nn-1) + sum(sum(ewh(nn).gs450 .* cellArea .* basinKernel))/greenlandArea;

    seaLevelRiseGs150(nn) = seaLevelRiseGs150(nn-1) + sum(sum(ewh(nn).gs150 .* cellArea))/constants.GLOBAL_OCEAN_SURFACE_AREA;
    seaLevelRiseGs300(nn) = seaLevelRiseGs300(nn-1) + sum(sum(ewh(nn).gs300 .* cellArea))/constants.GLOBAL_OCEAN_SURFACE_AREA;
    seaLevelRiseGs450(nn) = seaLevelRiseGs450(nn-1) + sum(sum(ewh(nn).gs450 .* cellArea))/constants.GLOBAL_OCEAN_SURFACE_AREA;
end
    
end

% Find linear fit to volume change
[linearFitGs150, fitErrorGs150] = polyfit([graceMonthlyTvg.dataDecimalYear], volumeGs150, 1);
[linearFitGs300, fitErrorGs300] = polyfit([graceMonthlyTvg.dataDecimalYear], volumeGs300, 1);
[linearFitGs450, fitErrorGs450] = polyfit([graceMonthlyTvg.dataDecimalYear], volumeGs450, 1);

ylinearFitGs150 = linearFitGs150(1)*[graceMonthlyTvg.dataDecimalYear] + linearFitGs150(2);
ylinearFitGs300 = linearFitGs300(1)*[graceMonthlyTvg.dataDecimalYear] + linearFitGs300(2);
ylinearFitGs450 = linearFitGs450(1)*[graceMonthlyTvg.dataDecimalYear] + linearFitGs450(2);

averageYearlyLossGs150 = mean(diff(volumeGs150)./diff([graceMonthlyTvg.dataDecimalYear]));
averageYearlyLossGs300 = mean(diff(volumeGs300)./diff([graceMonthlyTvg.dataDecimalYear]));
averageYearlyLossGs450 = mean(diff(volumeGs450)./diff([graceMonthlyTvg.dataDecimalYear]));


% Map load Love kn to degree vector of GRACE data
for uu = 1:60
    degreeIndexes = find(graceMonthlyTvg(kk).degree == uu);
    temp(degreeIndexes) = loadLoveNumbers.k(uu);
    degreeIndexes = [];
end
temp = temp';
% Calculate volume via smoothed basin average
ewhConstant = ((constants.EARTH_RADIUS * constants.AVG_EARTH_DENSITY) /...
    (3 * constants.WATER_DENSITY * (greenlandAreaSteradians))) .*...
    ((2 * graceMonthlyTvg(1).degree + 1) ./ (1 + temp));

basinAverageEwh = ((4*pi*ewhConstant .* basinKernelShCoeff.Cnm)' * [graceMonthlyTvg.Cnm]) + ...
    ((4*pi*ewhConstant .* basinKernelShCoeff.Snm)' * [graceMonthlyTvg.Snm]);
for yy = 1:numFiles
    if yy == 1
        volumeSmoothedKernel(yy) = sum(sum(basinAverageEwh(yy) .*cellArea .* smoothedBasinKernel))/greenlandArea;
    else
        volumeSmoothedKernel(yy) = volumeSmoothedKernel(yy-1) + sum(sum(basinAverageEwh(yy) .*cellArea .* smoothedBasinKernel))/greenlandArea;
    end
end

[linearFitBasin, fitErrorBasin] = polyfit([graceMonthlyTvg.dataDecimalYear], volumeSmoothedKernel, 1);
ylinearFitBasin = linearFitBasin(1)*[graceMonthlyTvg.dataDecimalYear] + linearFitBasin(2);

averageYearlyLossBasin = mean(diff(volumeSmoothedKernel)./diff([graceMonthlyTvg.dataDecimalYear]));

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

load coastlines;

figure 
worldmap world;
geoshow(latGrid,lonGrid,ewh(end).gs150,'DisplayType', 'texturemap');
colorbar;colormap(redblue(600))
hold on;geoshow(coastlat, coastlon,'DisplayType','line', 'Color','black');
setm(gca,'MLabelParallel','south')
set(gca,'fontsize',16,'fontweight','bold');
setm(gca,'fontsize',16,'fontweight','bold');
title('Equivalent Water Height with 150 km Gaussian Filter, n = 60 [m]')

figure 
worldmap world;
geoshow(latGrid,lonGrid,ewh(end).gs300,'DisplayType', 'texturemap');
colorbar;colormap(redblue(600))
hold on;geoshow(coastlat, coastlon,'DisplayType','line', 'Color','black');
setm(gca,'MLabelParallel','south')
set(gca,'fontsize',16,'fontweight','bold');
setm(gca,'fontsize',16,'fontweight','bold');
title('Equivalent Water Height with 300 km Gaussian Filter, n = 60 [m]')

figure 
worldmap world;
geoshow(latGrid,lonGrid,ewh(end).gs450,'DisplayType', 'texturemap');
colorbar;colormap(redblue(600))
hold on;geoshow(coastlat, coastlon,'DisplayType','line', 'Color','black');
setm(gca,'MLabelParallel','south')
set(gca,'fontsize',16,'fontweight','bold');
setm(gca,'fontsize',16,'fontweight','bold');
title('Equivalent Water Height with 450 km Gaussian Filter, n = 60 [m]')

figure
scatter([graceMonthlyShCoeff.dataDatetime], volumeGs150, 'DisplayName', 'GRACE Measured')
hold on
plot([graceMonthlyShCoeff.dataDatetime], ylinearFitGs150, 'r--',...
    'DisplayName', ['y = ', num2str(linearFitGs150(1)), 'x + ', num2str(linearFitGs150(2)), '; R^2 = ', num2str(fitErrorGs150.rsquared)])
grid on
xlabel('Time [years]')
ylabel('Volumetric Water Mass Surface Change [km^3]')
title(['Greenland Ice Loss from Gaussian Smoothing Radius 150 km; Avg = ', num2str(averageYearlyLossGs150), ' Gigatons/year'])
legend('show', 'location', 'Best')

figure
scatter([graceMonthlyShCoeff.dataDatetime], volumeGs300, 'DisplayName', 'GRACE Derived')
hold on
plot([graceMonthlyShCoeff.dataDatetime], ylinearFitGs300, 'r--',...
    'DisplayName', ['y = ', num2str(linearFitGs300(1)), 'x + ', num2str(linearFitGs300(2)), '; R^2 = ', num2str(fitErrorGs300.rsquared)])
grid on
xlabel('Time [years]')
ylabel('Volumetric Water Mass Surface Change [km^3]')
title(['Greenland Ice Loss from Gaussian Smoothing Radius 300 km; Avg = ', num2str(averageYearlyLossGs300), ' Gigatons/year'])
legend('show', 'location', 'Best')

figure
scatter([graceMonthlyShCoeff.dataDatetime], volumeGs450, 'DisplayName', 'GRACE Derived')
hold on
plot([graceMonthlyShCoeff.dataDatetime], ylinearFitGs450, 'r--',...
    'DisplayName', ['y = ', num2str(linearFitGs450(1)), 'x + ', num2str(linearFitGs450(2)), '; R^2 = ', num2str(fitErrorGs450.rsquared)])
grid on
xlabel('Time [years]')
ylabel('Volumetric Water Mass Surface Change [km^3]')
title(['Greenland Ice Loss from Gaussian Smoothing Radius 450 km; Avg = ', num2str(averageYearlyLossGs450), ' Gigatons/year'])
legend('show', 'location', 'Best')

figure
scatter([graceMonthlyShCoeff.dataDatetime], volumeSmoothedKernel, 'DisplayName', 'GRACE Derived')
hold on
plot([graceMonthlyShCoeff.dataDatetime], ylinearFitBasin, 'r--',...
    'DisplayName', ['y = ', num2str(linearFitBasin(1)), 'x + ', num2str(linearFitBasin(2)), '; R^2 = ', num2str(fitErrorBasin.rsquared)])
grid on
xlabel('Time [years]')
ylabel('Volumetric Water Mass Surface Change [km^3]')
title(['Greenland Ice Loss from Regional Basin Average; Avg = ', num2str(averageYearlyLossBasin), ' Gigatons/year'])
legend('show', 'location', 'Best')

figure
scatter([graceMonthlyShCoeff.dataDatetime], seaLevelRiseGs150*10e6, 'ro', 'DisplayName', 'Gaussian Smoohting r = 150 km')
hold on
scatter([graceMonthlyShCoeff.dataDatetime], seaLevelRiseGs300*10e6, 'go', 'DisplayName', 'Gaussian Smoohting r = 300 km')
scatter([graceMonthlyShCoeff.dataDatetime], seaLevelRiseGs450*10e6, 'bo', 'DisplayName', 'Gaussian Smoohting r = 450 km')
grid on
xlabel('Time [years]')
ylabel('Mean Sea Level Rise [mm]')
title('GRACE Derived Mean Sea Level Rise')
legend('Show', 'Location', 'Best')