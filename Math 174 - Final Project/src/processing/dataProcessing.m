function [dataT, dataApproxT] = dataProcessing(fileName)
    % This function reads the data from the spreadsheet and extracts the important information. 
    % Input:
    %   fileName - The file name of the .xls file
    % Output:
    %   dataT - Table of real world data (timestep, infected, deceased, recovered, active cases).
    %   dataApproxT - Table of approximated values (susceptible and quarantined).

    rawT = readtable(fileName);
    dataT = rawT(:, ["t", "I", "D", "R", "AC"]);   % Table of real world data.
    dataApproxT = rawT(:, ["t", "S", "Q"]);   % Table of approximated susceptible and quarantined
end