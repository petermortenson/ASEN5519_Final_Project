%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Computes basin-averaged surface mass change for a given region.
% Input:
%           n       : Degree vector (across all orders m) [nm x 1]
%           t       : Time vector [t x 1]
%           dC      : TVG C coefficients [nm x 1]
%           dS      : TVG S coefficients [nm x 1]
%           lon     : Longitude vector [lon x 1]
%           lat     : Latitude vector [lat x 1]
%           border  : Region/Basin border as vector of pts [lat; lon]
%           kn      : Load Love Numbers [nm x 1]
%           const   : Constant structure (struct)
%           figPath : Path to save figs; unsaved if empty (string)
%           lonLim  : Axes longitude limits for plotting [1 x 2]
%           latLim  : Axes latitude limits for plotting [1 x    
% Out:    
%           W_C     : Basin kernel spherical harmonic coefficients [nm x 1]
%           W_S     : Basin kernel spherical harmonic coefficients [nm x 1]
%           Hbar    : Basin-averaged surface mass change [t x 1]
% Saves:
%           3 figures saved within figPath if specified
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [W_C, W_S, Hbar] = basinAverage(n, t, dC, dS, lon, lat, border, kn, const, figPath, lonLim, latLim)
    arguments
        n           % Degree vector
        t           % Time vector
        dC          % TVG C coefficients
        dS          % TVG S coefficients
        lon         % Longitude vector
        lat         % Latitude vector
        border      % Region/Basin border as vector of pts [lat; lon]
        kn          % Load Love Numbers
        const       % Constant structure
        figPath = [];                       % Path to save figs (unsaved if empty)
        lonLim = [min(lon), max(lon)];      % Axes longitude limits for plotting
        latLim = [min(lat), max(lat)];      % Axes latitude limits for plotting
    end

    % Generate basin kernel
    [LON, LAT] = meshgrid(lon, lat);       % Make grid
    kernel = double(inpolygon(LON, LAT, border(:,2), 90-border(:,1)));
    
    % Smoothed basin kernel
    smoothKernel = gsha(kernel, 'ls', 'cell', 60);      % To degree 60
    [W_C,W_S,~] = cs2vec(smoothKernel,false);
    smoothKernel = gshs_grid(smoothKernel, deg2rad(lon), deg2rad(90-lat), const.R, ...
                            'quant','none', 'sub_WGS84', false);

    % Plot raw and smoothed basin kernels
    plotSurf(lon, lat, kernel, [0, 1], lonLim, latLim,...
            'California Basin Kernel', [], figPath)
    plotSurf(lon, lat, smoothKernel, [0, 1], [230, 250], [30, 45],...
            'California Basin Kernel: Smoothed', [], figPath)
    
    % Kernel surface area
    dTheta = deg2rad(mean(diff(lat))) * ones(size(lat));
    dLam = deg2rad(mean(diff(lon))) * ones(size(lon));
    cellOmega = (sin(deg2rad(lat)) .* dTheta)' * dLam;    % steradians per grid cell
    omega = sum(cellOmega(kernel == 1));             % Basin angular area
    
    % Calculate surface mass change in [m EWH/year]
    frac = ((const.R * const.rho_ave) / (3 * const.rho_w * omega)) .* ((2*n + 1) ./ (1 + kn));
    wC = frac .* W_C' * 4*pi;       % Remove 4 pi normalization
    wS = frac .* W_S' * 4*pi;       % Remove 4 pi normalization
    Hbar = (wC' * dC) + (wS' * dS);

    fprintf('frac \t : %d x %d \n', size(frac))
    fprintf('W_C \t : %d x %d \n', size(W_C))
    fprintf('W_S \t : %d x %d \n', size(W_S))
    fprintf('wC \t : %d x %d \n', size(wC))
    fprintf('wS \t : %d x %d \n', size(wS))
    fprintf('Hbar \t : %d x %d \n', size(Hbar))
    
    % Plot H
    fig = figure();
    plot(t, Hbar, 'LineWidth', 2)
    xlim([t(1), t(end)])
    xlabel('Time')
    ylabel('m EWH')
    title('Basin-averaged California surface mass change')
    grid()
    
    % Save figure if input figure path is valid
    if isa(figPath, 'char') || isa(figPath, 'string')
        exportgraphics(fig, fullfile(figPath, 'CaliforniaSurfaceMass.png'), 'Resolution', 300);
    end
end