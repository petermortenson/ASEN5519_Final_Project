%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function reads the LLN data file and outputs them to a data
% structure.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function loadLoveNumbers = getLoadLoveNumbers(pathToDataFile)

% Check if folder exists and get absolute path
[status, info] = fileattrib(pathToDataFile);
    if status
        pathToDataFile = info.Name;
        % Read data file
        fid = fopen(pathToDataFile);
        data = textscan(fid, '%f %f %f %f %f %f', 'HeaderLines', 1);
        fclose(fid);
        % Create output data structure
        loadLoveNumbers.degree = [0; data{:,1}];
        loadLoveNumbers.h = [0; data{:,2}];
        loadLoveNumbers.l = [0; data{:,3}];
        loadLoveNumbers.k = [0; data{:,4}];
        loadLoveNumbers.nl = [0; data{:,5}];
        loadLoveNumbers.nk = [0; data{:,6}];
    else
        error('Folder does not exist; check input path... exiting');
    end

end