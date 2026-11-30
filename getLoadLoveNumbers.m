%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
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
        loadLoveNumbers.degree = data{:,1};
        loadLoveNumbers.h = data{:,2};
        loadLoveNumbers.l = data{:,3};
        loadLoveNumbers.k = data{:,4};
        loadLoveNumbers.nl = data{:,5};
        loadLoveNumbers.nk = data{:,6};
    else
        error('Folder does not exist; check input path... exiting');
    end

end