%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function converts a decimal year (represented as a double) into its
% equivalent representation as a datetime variable.
% Input:
%           decimalYear             -Time of year (double)
% Output:
%           date                    -Time of year (datetime)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function date = convertDecimalYearToDate(decimalYear)

% Split integer and decimal portion of year
yearPart = floor(decimalYear);
fracPart = decimalYear - yearPart;
% Step 2: Determine if leap year
daysInYear = 365 + leapyear(yearPart);
% Step 3: Convert fractional part to days and create datetime
date = datetime(yearPart, 1, 1) + fracPart * daysInYear;

end