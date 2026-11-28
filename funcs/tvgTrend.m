%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Computes TVG trend from spherical harmonic TVG coefficients.
% Input:
%           dC      : TVG C coefficients [nm x t]
%           dS      : TVG S coefficients [nm x t]
%           t       : TVG time vector [t x 1]
% Output:
%           coeffC  : Linear SH C coefficients [nm x 4]
%           coeffS  : Linear SH S coefficients [nm x 4]
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [coeffC, coeffS] = tvgTrend(dC, dS, t)
% Fit trend via linear squares
    A = [ones(size(t)), t, cos(2*pi*t), sin(2*pi*t)];       % Design matrix
    X_C = A \ dC';                                  % Solve Cnm
    X_S = A \ dS';                                  % Solve Snm
    C_0 = X_C(1,:);         S_0 = X_S(1,:);         % Intercept
    C_tr = X_C(2,:);        S_tr = X_S(2,:);        % Linear trend
    C_Ann_c = X_C(3,:);     S_Ann_c = X_S(3,:);     % Annual amplitude cos terms
    C_Ann_s = X_C(4,:);     S_Ann_s = X_S(4,:);     % Annual amplitude sin terms

    coeffC = [C_0', C_tr', C_Ann_c', C_Ann_s'];     % Return linear C coefficients
    coeffS = [S_0', S_tr', S_Ann_c', S_Ann_s'];     % Return linear S coefficients
end