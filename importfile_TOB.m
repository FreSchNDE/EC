function tobData = importfile_TOB(filename, options)
arguments
    filename
    options.preprocess = true
end

%% Import data
opts = fixedWidthImportOptions("NumVariables", 11);
opts.VariableNames = ["idx", "datetime", "bat_V", "p_dBar", "temp_C", "cond_mS_per_cm", "salin_PSU", "do_ml_ml_per_l", "sat_percent", "lat_deg_str", "lon_deg_str"];
opts.VariableWidths = [11, 20, 9, 9, 9, 9, 9, 9, 9, 12, 12];
opts.VariableTypes = ["uint16", "datetime", "double", "double", "double", "double", "double", "double", "double", "string", "string"];
opts.DataLines = [39, Inf];
% opts.Delimiter = " ";
% opts.ConsecutiveDelimitersRule = "join";
% opts.LeadingDelimitersRule = "ignore";
opts.PartialFieldRule = "keep";
opts.EmptyLineRule = "skip";
opts.ExtraColumnsRule = "ignore";

% opts = setvaropts(opts, "EmptyFieldRule", "auto");
opts = setvaropts(opts, "datetime", "InputFormat", "dd/MM/yyyy HH:mm:ss", "DatetimeFormat", "preserveinput");
% opts = setvaropts(opts, ["lat_deg_str", "lon_deg_str"], "TreatAsMissing", "###########", "FillValue", string(missing));

tobData = readtable(filename, opts);

%% Format Lat and Long
tobData.lat_deg = arrayfun(@parseLatitude, tobData.lat_deg_str);
tobData.lon_deg = arrayfun(@parseLongitude, tobData.lon_deg_str);
tobData = removevars(tobData, ["lat_deg_str", "lon_deg_str"]);

%% Load manual sinking segment metadata
metaFile = replace(filename, '.TOB', '.sinkmeta.mat');
if ~isfile(metaFile)
    error('Metadata file not found: %s', metaFile);
end
meta = load(metaFile);  % loads idxSinking and idxInAirBefore

%% Assign event labels
cats = ["in air before", "sinking"];
n = height(tobData);
tobData.EventLabel = categorical(repmat("", n, 1), cats);

% Assign labels based on manual selection
tobData.EventLabel(tobData.idx >= meta.idxInAirBefore(1) & tobData.idx <= meta.idxInAirBefore(2)) = "in air before";
tobData.EventLabel(tobData.idx >= meta.idxSinking(1) & tobData.idx <= meta.idxSinking(2)) = "sinking";

% Move label column to front
tobData = movevars(tobData, "EventLabel", "Before", "idx");


if options.preprocess
    %% Make sinking part strictly monotonic

    sinkMask = (tobData.EventLabel == "sinking");
    idxSink = find(sinkMask);
    pSink = tobData.p_dBar(idxSink);

    % Recursively remove non-monotonic points
    while any(diff(pSink) <= 0)
        dP = diff(pSink);
        badIdxRel = find(dP <= 0, 1, 'first');  % first violation
        % Decide whether to remove current or next point based on deviation
        if badIdxRel == length(pSink)
            removeRel = badIdxRel;
        else
            % Compare slope before and after
            slopeBefore = abs(pSink(badIdxRel) - pSink(max(1, badIdxRel-1)));
            slopeAfter = abs(pSink(badIdxRel+1) - pSink(badIdxRel));
            if slopeBefore < slopeAfter
                removeRel = badIdxRel;
            else
                removeRel = badIdxRel + 1;
            end
        end
        % Remove the selected index
        pSink(removeRel) = [];
        idxSink(removeRel) = [];
    end

    % Reconstruct table with cleaned sinking segment
    keepIdx = true(height(tobData),1);
    oldSinkMask = (tobData.EventLabel == "sinking");
    allSinkIdx = find(oldSinkMask);
    removeFromSink = setdiff(allSinkIdx, idxSink);
    keepIdx(removeFromSink) = false;
    tobData = tobData(keepIdx, :);

    %% Calibrate pressure (zero-offset correction)
    pCorrection = mean(tobData.p_dBar(tobData.EventLabel == "in air before"));
    tobData.p_dBar = tobData.p_dBar - pCorrection;
end


end

%% Helper functions
function lat = parseLatitude(str)
lat = sscanf(str, '%f');
if contains(str, 'S')
    lat = -lat;
end
if isempty(lat)
    lat = NaN;
end
end

function lon = parseLongitude(str)
lon = sscanf(str, '%f');
if contains(str, 'W')
    lon = -lon;
end
if isempty(lon)
    lon = NaN;
end
end
