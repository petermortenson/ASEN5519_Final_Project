%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Reads spherical harmonic (SH) coefficients from all files within a given
% directory.
% Input:
%         coeffPath : Path to directory containing SH coefficients (string)
% Output:
%           n       : Coefficient degree [nm x 1]
%           m       : Coefficient order [nm x 1]
%           C       : C coefficients [nm x t]
%           S       : S coefficients [nm x t]
%           t       : Time vector [t x 1]
% Notes:
%           Files expected to be arranged as [n, m, C, S] with last 8
%           characters of filename specifying date in decimal years.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [n, m, C, S, t] = readSHcoeffs(coeffPath)

    % Find files
    files = dir(coeffPath);
    files = files(~[files.isdir]);
    fileNames = {files.name};

    % Read first file for shapes, degrees, and orders
    f1 = readmatrix(fullfile(coeffPath, fileNames{1}), 'FileType', 'text');
    n = f1(:,1);  % [nm x 1]
    m = f1(:,2);  % [nm x 1]

    % Initialize coefficient variables
    C = zeros(numel(n), numel(fileNames));  % [nm x t]
    S = zeros(numel(n), numel(fileNames));  % [nm x t]
    t = zeros(numel(fileNames),1);  % [t x 1]

    % Read each file
    for f = 1:numel(fileNames)
        fname = fileNames{f};
        t(f) = str2double(fname(end-8:end));
        file = fullfile(coeffPath, fname);
        fid = fopen(file, 'r');
        coeff = fscanf(fid, '%f', [4 Inf])';   % reads 4 values per row, then transposes
        fclose(fid);
        C(:,f) = coeff(:,3);
        S(:,f) = coeff(:,4);
    end

end