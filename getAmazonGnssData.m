%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function reads the Amazon GNSS site data and returns it in a 
% structure of the following format.
%           amazonGnssData
%               |---siteName
%               |---latitude
%               |---longitude
%               |---dataYear
%               |---dataMonth
%               |---dataDay
%               |---dataDatetime
%               |---verticalDeformation
% Input:
%           pathToDataFolder        -Path to the folder containing Amazon 
%                                    GNSS data (str)
% Output:
%           amazonGnssData          -Amazon GNSS data
%                                    (struct)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function amazonGnssData = getAmazonGnssData(pathToDataFolder)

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
        amazonGnssData(numFiles).siteName = "AAAA";
        amazonGnssData(numFiles).latitude = 0;
        amazonGnssData(numFiles).longitude = 0;
        amazonGnssData(numFiles).dataYear = 0;
        amazonGnssData(numFiles).dataMonth = 0;
        amazonGnssData(numFiles).dataDay = 0;
        amazonGnssData(numFiles).dataDatetime = datetime("today");
        amazonGnssData(numFiles).dataMonthDate = datetime("today");
        amazonGnssData(numFiles).verticalDeformation = 0;

        for ii = 1:numFiles
            fid = fopen(fullfile(dataFileList(ii).folder, dataFileList(ii).name));
            data = textscan(fid, '%d %d %d %f', 'HeaderLines', 1);
            fclose(fid);
            % Parse file name so that site lat/lon can be assigned.
            fileName = strsplit(dataFileList(ii).name, '.');
            amazonGnssData(ii).siteName = [fileName{1}];
            [amazonGnssData(ii).latitude, amazonGnssData(ii).longitude] = setSitePosition(amazonGnssData, ii);
            amazonGnssData(ii).dataYear = double(data{:,1});
            amazonGnssData(ii).dataMonth = double(data{:,2});
            amazonGnssData(ii).dataDay = double(data{:,3});
            amazonGnssData(ii).dataDatetime = datetime(data{:,1}, data{:,2}, data{:,3});
            amazonGnssData(ii).verticalDeformation = data{:,4};
            % Create datetime vector with unique year/month combos
            yearMonthKey = (amazonGnssData(ii).dataYear*100) + amazonGnssData(ii).dataMonth;
            [uniqueKeys, indexes] = unique(yearMonthKey);
            amazonGnssData(ii).dataMonthDate = datetime(amazonGnssData(ii).dataYear(indexes),...
                amazonGnssData(ii).dataMonth(indexes), 1);
        end

    else
        error('Folder does not exist; check input path... exiting');
    end

end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function uses a switch to set the site latitude and longitude
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [lat, lon] = setSitePosition(amazonGnssData, siteIndex)

    switch amazonGnssData(siteIndex).siteName
        case 'AMCO'
            lat = -12.545;
            lon = -55.727;
        case 'PICR'
            lat = -10.43;
            lon = -45.173;
        case 'MABA'
            lat = -5.362;
            lon = -49.122;
        case 'BELE'
            lat = -1.409;
            lon = -48.463;
        case 'BOAV'
            lat = 2.845;
            lon = -60.701;
        case 'MTSR'
            lat = -12.545;
            lon = -55.727;
        case 'MTCN'
            lat = -13.556;
            lon = -52.271;
        case 'MTJI'
            lat = -11.449;
            lon = -58.724;
        case 'SAGA'
            lat = -0.144;
            lon = -67.058;
        case 'NAUS'
            lat = -3.023;
            lon = -60.055;
        case 'PAIT'
            lat = -4.288;
            lon = -56.036;
        case 'APMA'
            lat = -0.047;
            lon = -51.097;
        case 'TOGU'
            lat = -11.747;
            lon = -49.049;
    end

end