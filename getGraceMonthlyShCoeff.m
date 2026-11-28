%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function reads the GRACE and GRACE-FO monthly Spherical Harmonic
% coefficient estimates and returns it in a structure of the following 
% format.
%           graceMonthlyShCoeff
%               |---fileNumber
%               |---dataDate
%               |---degree
%               |---order
%               |---Cnm
%               |---Snm
% Input:
%           pathToDataFolder        -Path to the folder containing GRACE 
%                                    and GRACE-FO TVG data (str)
% Output:
%           graceMonthlyShCoeff     -GRACE and GRACE-FO SH Coeff data
%                                    (struct)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function graceMonthlyShCoeff = getGraceMonthlyShCoeff(pathToDataFolder)

% Check if folder exists and get absolute path
[status, info] = fileattrib(pathToDataFolder);
    if status
        pathToDataFolder = info.Name;
    
        % Get the file list from the data folder
        dataFileList = dir(pathToDataFolder);
    
        % Remove any result that is a directory
        dataFileList = dataFileList(~[dataFileList.isdir]);
        
        % Preallocate structure for speed
        numFiles = length(dataFileList);
        graceMonthlyShCoeff(numFiles).fileNumber = 0;
        graceMonthlyShCoeff(numFiles).dataDecimalYear = 0;
        graceMonthlyShCoeff(numFiles).dataDatetime = datetime("today");
        graceMonthlyShCoeff(numFiles).degree = 0;
        graceMonthlyShCoeff(numFiles).order = 0;
        graceMonthlyShCoeff(numFiles).Cnm = 0;
        graceMonthlyShCoeff(numFiles).Snm = 0;

        for ii = 1:numFiles
            % First, parse file name to get file number and data date
            splitFileName = strsplit(dataFileList(ii).name, '_');
    
            graceMonthlyShCoeff(ii).fileNumber = str2double(splitFileName{1});
            graceMonthlyShCoeff(ii).dataDecimalYear = str2double(splitFileName{4});
            graceMonthlyShCoeff(ii).dataDatetime = convertDecimalYearToDate(str2double(splitFileName{4}));
    
            % Load the file data
            fileData = load(fullfile(dataFileList(ii).folder, dataFileList(ii).name));
    
            % Add the file data to the structure
            graceMonthlyShCoeff(ii).degree = fileData(:, 1);
            graceMonthlyShCoeff(ii).order = fileData(:, 2);
            graceMonthlyShCoeff(ii).Cnm = fileData(:, 3);
            graceMonthlyShCoeff(ii).Snm = fileData(:, 4);
        end
    else
        error('Folder does not exist; check input path... exiting');
    end

end