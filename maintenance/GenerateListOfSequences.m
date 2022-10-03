% Generate list of sequences
% Georg Oeltzschner 2022

% Set up super structure
ListOfSequences = struct;

% Field strengths
fieldStrengths = {'ThreeTesla', 'SevenTesla'};
% Vendor structs
vendors = {'Philips', 'Siemens', 'GE'};
% Localizations
localizations = {'PRESS', 'sLASER', 'STEAM'};

% Generate tree structure
for fIndex = 1:length(fieldStrengths)
    for vIndex= 1:length(vendors)
        for lIndex= 1:length(vendors)
            ListOfSequences.(fieldStrengths{fIndex}).(vendors{vIndex}).(localizations{lIndex}) = struct;
        end
    end
end

