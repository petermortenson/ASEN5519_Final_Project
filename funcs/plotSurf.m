%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plots a field on geographic axes.
% Input:
%           lon         : Longitude vector [lon x 1]
%           lat         : Latitude vector [lat x 1]
%           Z           : Geographic field to plot [lon x lat]
%           colorLim    : Colormap limits [1 x 2]
%           lonLim      : Axes longitude limits [1 x 2]
%           latLim      : Axes latitude limits [1 x 2]
%           var         : Variable name (string)
%           units       : Units of plotted variable (string)
%           figPath     : Path to save figs; unsaved if empty (string)
% Output:
%           (None)
% Saves:
%           One figure saved to specified file path.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [] = plotSurf(lon, lat, Z, colorLim, lonLim, latLim, var, units, figPath)
% Plot surface on geographic axis
    arguments
        lon             % Longitude vector
        lat             % Latitude vector
        Z               % Surface/Z variable to plot
        colorLim = []   % Colormap limits
        lonLim = []     % Axes longitude limits
        latLim = []     % Axes latitude limits
        var = []        % Variable name (string)
        units = []      % Units of plotted variable (string)
        figPath = []    % Location to save figure (unsaved if not provided)
    end

    % Condition inputs
    lon = lon(:);
    lat = lat(:);

    % Assert lon/lat ranges/centers
    if max(abs(lon)) > 180
        lon = lon - 360*(lon > 180);
    end
    if max(abs(lat)) > 90
        lat = 90 - lat;
    end

    % Set axis limits if not specified
    if numel(lonLim) ~= 2
        lonLim = [min(lon), max(lon)];
    end
    if numel(latLim) ~= 2
        latLim = [min(lat), max(lat)];
    end


    [LON, LAT] = meshgrid(lon, lat);       % Make grid for plotting
    fig = figure();

    axesm('MapProjection','robinson', ...
          'MapLatLimit',latLim, ...
          'MapLonLimit',lonLim);
    axis off          % hides the plain axes box; keeps the map frame
    geoshow(LAT, LON, Z, 'DisplayType', 'texturemap');
    colorbar; colormap(jet(600));

    % Set colormap limits if not specified
    if numel(colorLim) == 2 
        clim(colorLim);
    end

    % Format units
    if ~isempty(units)
        units = sprintf('[%s]', units);
    end
    hold on; 
    load coastlines;
    geoshow(coastlat, coastlon,'DisplayType','line', 'Color','black');
    setm(gca, 'MeridianLabel', 'on', 'ParallelLabel', 'on');
    setm(gca, 'MLabelParallel', 'south');
    setm(gca, 'MLineLocation', 90);
    setm(gca, 'PLineLocation', 45);
    setm(gca, 'MLabelLocation', 90);
    % title(sprintf('%s %s', var, units));
    if isa(figPath, 'char') || isa(figPath, 'string')
        exportgraphics(fig, fullfile(figPath, sprintf('%s.png', var)), 'Resolution', 300);
    end
end