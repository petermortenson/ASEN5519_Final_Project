%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function retreives polar motion data and returns a data structure
% with the following quantities.
%           polarMotionData
%               |---dataDatetime
%               |---xp
%               |---xpError
%               |---yp
%               |---ypError
%               |---lengthOfDay
%               |---LengthOfDayError
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function polarMotionData = getPolarMotionData(pathToDataFile)

% Check if folder exists and get absolute path
[status, info] = fileattrib(pathToDataFile);
    if status
        pathToDataFile = info.Name;
        % Read data file
        fid = fopen(pathToDataFile);
        data = textscan(fid, '%f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f', 'HeaderLines', 6);
        fclose(fid);
        % Create output data structure
        polarMotionData.dataDatetime = datetime(data{:,1}, data{:,2}, data{:,3}, data{:,1}, 0, 0);
        polarMotionData.dataDecimalDate = data{:,5};
        polarMotionData.dataDecimalDate = (polarMotionData.dataDecimalDate - polarMotionData.dataDecimalDate(1));
        polarMotionData.xp = data{:,6};
        polarMotionData.xpError = data{:, 14};
        polarMotionData.yp = data{:,7};
        polarMotionData.ypError = data{:, 15};
        polarMotionData.lengthOfDay = data{:,13};
        polarMotionData.lengthOfDayError = data{:,21};
    else
        error('Folder does not exist; check input path... exiting');
    end

end