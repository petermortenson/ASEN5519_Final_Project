%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Analyzes components of terrestrial water storage (TWS) and estimates 
% groundwater storage.
% Input:
%           storageMatrix   : Water storage components [tWS x 4]
%           t               : TWS time vector [t x 1]
%           TWS             : TWS time series [t x 1]
%           A               : Basin area (km^2)
%           figPath         : Path to save figs; unsaved if empty (string)
% Output:
%           (None)
% Saves:
%           3 figures saved within figPath if specified
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [] = waterStorageComponents(storageMatrix, t, TWS, A, figPath)
    arguments
        storageMatrix
        t
        TWS
        A
        figPath = []
    end

    tWS = storageMatrix(:,1);    % Water storage time vector (dec yrs)
    SM = storageMatrix(:,2);     % Soil Moisture [m EWH]
    SWE = storageMatrix(:,3);    % Snow Water Equivalent [m EWH]
    SWS = storageMatrix(:,4);    % Surface Water Storage [m EWH]
    
    
    % Interpolate GRACE TWS to water storage time series
    TWS = interp1(t, TWS, tWS, 'linear');
    TWS = TWS - mean(TWS);      % Remove epoch mean
    
    % Calculate Ground Water Storage (GWS)
    GWS = TWS - (SM + SWS + SWE);
    smoothGWS = movmean(GWS, 12);           % 12-month moving mean

    % Central Valley Aquifer storage volume
    volGWS = GWS * A * 1e6;           % GWS volume (m^3)
    volGWS_smooth = smoothGWS * A * 1e6;           % GWS volume (m^3)
    
    % Plot TWS components
    fig1 = figure();
    plot(tWS, GWS, 'LineWidth', 1, 'DisplayName', 'GRACE TWS')
    hold on;
    plot(tWS, SM, 'LineWidth', 1, 'DisplayName', 'Soil Moisture (SM)')
    plot(tWS, SWS, 'LineWidth', 1, 'DisplayName', 'Surface Water Storage (SWS)')
    plot(tWS, SWE, 'LineWidth', 1, 'DisplayName', 'Snow Water Equivalent (SWE)')
    xlim([tWS(1), tWS(end)])
    xlabel('Time')
    ylabel('m EWH')
    title('California basin-averaged terrestrial water storage')
    grid()
    legend()
    
    % Plot GWS
    fig2 = figure();
    plot(tWS, GWS, 'LineWidth', 2, 'DisplayName', 'Monthly')
    hold on;
    plot(tWS, smoothGWS, 'LineWidth', 2, 'DisplayName', '12-month smoothed')
    xlim([tWS(1), tWS(end)])
    xlabel('Time')
    ylabel('m EWH')
    title('California basin-averaged groundwater storage')
    grid()
    legend()

    % Plot GWS volume
    fig3 = figure();
    plot(tWS, volGWS / (1000^3), 'LineWidth', 2, 'DisplayName', 'Monthly')
    hold on;
    plot(tWS, volGWS_smooth / (1000^3), 'LineWidth', 2, 'DisplayName', '12-month smoothed')
    xlim([tWS(1), tWS(end)])
    xlabel('Time')
    ylabel('km$^3$', 'Interpreter', 'latex')
    title('Central Valley Aquifer basin-averaged groundwater storage volume')
    grid()
    legend()
    
    if ~isempty(figPath)
        exportgraphics(fig1, fullfile(figPath, 'CaliforniaTWS_components.png'), 'Resolution', 300);
        exportgraphics(fig2, fullfile(figPath, 'CaliforniaGW.png'), 'Resolution', 300);
        exportgraphics(fig3, fullfile(figPath, 'CaliforniaGW_volume.png'), 'Resolution', 300);
    end
end