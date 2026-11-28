%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Computes surface mass change in equivalent water height (EWH) from
% spherical harmonic coefficients.
% Input:
%         coeffPath : Path to directory containing SH coefficients (string)
% Output:
%           n       : Coefficient degree [nm x 1]
%           m       : Coefficient order [nm x 1]
%           dC      : TVG C coefficients [nm x t]
%           dS      : TVG S coefficients [nm x t]
%           kn      : Load Love Numbers [nm x 1]
%           theta   : Colatitude vector [lat x 1]
%           lam     : Longitude vector [lon x 1]
%           W       : Filter (UNTESTED)
%           const   : Constant structure (struct)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function H = surfaceEWH(n, m, dC, dS, kn, theta, lam, W, const)


    % Condition inputs
    theta = theta(:);       lam = reshape(lam,[1,numel(lam)]);
    n = n(:);               m = m(:);
    dC = dC(:);             dS = dS(:);
    kn = kn(:);
    W = W(:);

    % Pull constants
    rho_w   = const.rho_w;      % Water density
    rho_ave = const.rho_ave;    % Average crust density
    R       = const.R;          % Planet radius

    % Assert radians
    if max(theta) > 2*pi
        theta = deg2rad(theta);
    end
    if max(lam) > 2*pi
        lam = deg2rad(lam);
    end
    
    % Associated Legendre functions
    nmax = max(n);
    Pnm = legendreP(nmax, theta);
    
    % Coefficients
    c       = cos(m * lam);
    s       = sin(m * lam);
    frac    = ((R * rho_ave) / (3 * rho_w)) .* W .* ((2*n + 1) ./ (1 + kn));

    % Design matrices and solution
    A = (Pnm .* (frac .* dC))' * c;
    B = (Pnm .* (frac .* dS))' * s;
    H = A + B;
end