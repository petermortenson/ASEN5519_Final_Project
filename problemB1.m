%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function implements the calculations and plotting for problem B1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function problemB1(graceMonthlyShCoeff, amazonGnssData, loadLoveNumbers)

% Initialize the TVG structure by setting it to the SH Coefficients
% structure
numGraceFiles = length(graceMonthlyShCoeff);
graceMonthlyTvg = graceMonthlyShCoeff;

% Compute the TVG by removing the mean value of the coefficient over the
% time series
for ii = 1:numGraceFiles
    graceMonthlyTvg(ii).Cnm = graceMonthlyTvg(ii).Cnm - mean([graceMonthlyShCoeff.Cnm], 2);
    graceMonthlyTvg(ii).Snm = graceMonthlyTvg(ii).Snm - mean([graceMonthlyShCoeff.Snm], 2);
end

% Remove mean deformation from GNSS data
numGnssSites = length(amazonGnssData);

for jj = 1:numGnssSites
    siteLat = amazonGnssData(jj).latitude;
    siteLon = amazonGnssData(jj).longitude;

    amazonGnssData(jj).dailyVariation =...
        amazonGnssData(jj).verticalDeformation...
        - mean(amazonGnssData(jj).verticalDeformation);

    % Get the unique years for the site data
    siteYears = unique(amazonGnssData(jj).dataYear);

    for kk = 1:length(siteYears)
        % Get the unique months for this year
        siteMonths = unique(amazonGnssData(jj).dataMonth(amazonGnssData(jj).dataYear == siteYears(kk)));
        for mm = 1:length(siteMonths)
            amazonGnssData(jj).monthlyVariation(siteMonths(mm),kk) = mean(amazonGnssData(jj).dailyVariation( ...
                amazonGnssData(jj).dataYear == siteYears(kk) & ...
                amazonGnssData(jj).dataMonth == siteMonths(mm)));
        end
    end
    
    %Calculate the legendre function
    for hh = 1:length(graceMonthlyTvg(1).degree)
        pnm(hh) = f_nlegendre_fun_rec_fast(graceMonthlyTvg(1).degree(hh),...
            graceMonthlyTvg(1).order(hh), cos(deg2rad(siteLat+90)));
    end

    for yy = 1:numGraceFiles
        for uu = 1:61
            degreeIndexes = find(graceMonthlyTvg(yy).degree == uu-1);
            loadLoveHn(degreeIndexes) = loadLoveNumbers.h(uu);
            loadLoveKn(degreeIndexes) = loadLoveNumbers.k(uu);
            degreeIndexes = [];
        end
        gnssSite(jj).graceVerticalDeformation(yy) = constants.EARTH_RADIUS *...
                dot((loadLoveHn./(1+loadLoveKn)), graceMonthlyTvg(yy).Cnm .*...
                cos(graceMonthlyTvg(1).order*deg2rad(siteLon)).*pnm' +...
                graceMonthlyTvg(yy).Snm .*...
                sin(graceMonthlyTvg(1).order*deg2rad(siteLon)).*pnm');
    end
end

latBounds = -89.5:1:89.5;
lonBounds = 0.5:1:359.5;
[lonGrid, latGrid] = meshgrid(lonBounds, latBounds);

graceMonthlyTvg(164).csFormat = vec2cs([graceMonthlyTvg(164).degree graceMonthlyTvg(164).order]',...
    graceMonthlyTvg(164).Cnm' , graceMonthlyTvg(164).Snm');

% For surface mass change field check, use index 164 (June 1018)
ewhJune2018 = gshs_grid(graceMonthlyTvg(164).csFormat, deg2rad(lonBounds),...
    deg2rad(latBounds), constants.EARTH_RADIUS, 'height', 0, 'max_lm',...
    60, 'quant', 'water', 'sub_WGS84', false);
try
    load("pnmFull.mat")
catch
    for rr = 1:length(latBounds)
        for hh = 1:length(graceMonthlyTvg(1).degree)
            pnmFull(rr, hh) = f_nlegendre_fun_rec_fast(graceMonthlyTvg(1).degree(hh),...
                graceMonthlyTvg(1).order(hh), cos(deg2rad(latBounds(rr)+90)));
        end
    end
    save("pnmFull")
end

verticalDeformationJune2018 = (constants.EARTH_RADIUS *...
                (((loadLoveHn./(1+loadLoveKn))' .* graceMonthlyTvg(164).Cnm) .*...
                cos(graceMonthlyTvg(164).order*deg2rad(lonBounds)) +...
                ((loadLoveHn./(1+loadLoveKn))' .* graceMonthlyTvg(164).Snm) .*...
                sin(graceMonthlyTvg(164).order*deg2rad(lonBounds)))'*pnmFull')';

load coastlines.mat

figure 
worldmap([-15 15], [-85 -30]);
geoshow(latGrid,lonGrid,ewhJune2018*1e2,'DisplayType', 'texturemap');
colorbar; colormap(jet(600))
hold on; geoshow(coastlat, coastlon,'DisplayType','line', 'Color','black');
clim([-75 +125])
setm(gca,'MLabelParallel','south')
set(gca,'fontsize',16,'fontweight','bold');
setm(gca,'fontsize',16,'fontweight','bold');
title('GRACE Estimated Equivalent Water Height (Unfiltered) for June 2018, n = 60 [cm]')

figure 
worldmap([-15 15], [-85 -30]);
geoshow(latGrid,lonGrid,verticalDeformationJune2018*1e2,'DisplayType', 'texturemap');
colorbar; colormap(jet(600))
hold on; geoshow(coastlat, coastlon,'DisplayType','line', 'Color','black');
clim([-2.5 +2.5])
setm(gca,'MLabelParallel','south')
set(gca,'fontsize',16,'fontweight','bold');
setm(gca,'fontsize',16,'fontweight','bold');
title('GRACE Estimated Vertical Deformation for June 2018, n = 60 [cm]')

figure
plot(amazonGnssData(1).dataDatetime, amazonGnssData(1).dailyVariation*1e2, 'DisplayName', amazonGnssData(1).siteName)
hold on
for jj = 2:numGnssSites
    plot(amazonGnssData(jj).dataDatetime, amazonGnssData(jj).dailyVariation*1e2, 'DisplayName', amazonGnssData(jj).siteName)
end
xlabel('Time')
ylabel('Temporally Corrected Vertical Deformation [cm]')
title('Daily Variations in Amazonian GNSS Station Height')
legend('show', 'Location', 'bestoutside')
fontsize(16, "points")

figure
plot(amazonGnssData(1).dataMonthDate,...
    reshape(amazonGnssData(1).monthlyVariation(amazonGnssData(1).monthlyVariation ~=0)*1e2,...
    [length(amazonGnssData(1).dataMonthDate), 1]), 'DisplayName', amazonGnssData(1).siteName)
hold on
for jj = 2:numGnssSites
    plot(amazonGnssData(jj).dataMonthDate,... 
        reshape(amazonGnssData(jj).monthlyVariation(amazonGnssData(jj).monthlyVariation ~=0)*1e2,...
        [length(amazonGnssData(jj).dataMonthDate), 1]), 'DisplayName', amazonGnssData(jj).siteName)
end
xlabel('Time')
ylabel('Temporally Corrected Vertical Deformation [cm]')
title('Monthly Variations in Amazonian GNSS Station Height')
legend('show', 'Location', 'bestoutside')
fontsize(16, "points")

figure
plot([graceMonthlyTvg.dataDatetime], [gnssSite(1).graceVerticalDeformation]*1e2, 'DisplayName', amazonGnssData(1).siteName)
hold on
for jj = 2:numGnssSites
    plot([graceMonthlyTvg.dataDatetime], [gnssSite(jj).graceVerticalDeformation]*1e2, 'DisplayName', amazonGnssData(jj).siteName)
end
ylim([-6, 6])
xlabel('Time')
ylabel('Vertical Deformation [cm]')
title('GRACE Estimated Monthly Variations in Amazonian GNSS Station Height')
legend('show', 'Location', 'bestoutside')
fontsize(16, "points")

for jj = 1:numGnssSites
    figure
    plot(amazonGnssData(jj).dataDatetime, amazonGnssData(jj).dailyVariation*1e2, 'r', 'DisplayName', 'GNSS Observed (Daily)')
    hold on
    plot(amazonGnssData(jj).dataMonthDate,...
        reshape(amazonGnssData(jj).monthlyVariation(amazonGnssData(jj).monthlyVariation ~=0)*1e2,...
        [length(amazonGnssData(jj).dataMonthDate), 1]), 'g', 'DisplayName', 'GNSS Observed (Monthly)', 'LineWidth', 2)
    plot([graceMonthlyTvg.dataDatetime], [gnssSite(jj).graceVerticalDeformation]*1e2, 'b', 'DisplayName', 'GRACE Estimated', 'LineWidth', 2)
    xlim([min(amazonGnssData(jj).dataMonthDate), max(amazonGnssData(jj).dataMonthDate)])
    xlabel('Time')
    ylabel('Vertical Deformation [cm]')
    title(['Vertical Deformation Comparison between GRACE Estimate and Monthly Averaged GNSS Observations for GNSS Site ', amazonGnssData(jj).siteName])
    legend('show', 'Location', 'best')
    fontsize(16, "points")
end