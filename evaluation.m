% Evaluate and produce report graphics using the TEOS-10 toolbox

%% Setup
clc
clear
addpath(genpath('./GSW'));

% Directorys holding .TOB files
dirWarnow = './WAMO_008_Warnow/';
dirBreitling = './WAMO_008_Breitling/';

filesWarnow = dir(fullfile(dirWarnow, '*.TOB'));
filesBreitling = dir(fullfile(dirBreitling, '*.TOB'));


% tobData = importfile_TOB("G:\Meine Ablage\Studium\Advanced Research Laboratory\EC\evaluation\WAMO_008_Warnow\J7010823.TOB");


%% Load and prepare data

% Warnow data
data_warnow = struct("table", cellfun(@(filename)importfile_TOB(fullfile(dirWarnow,filename)), {filesWarnow.name},"UniformOutput",false), "startPosLat", NaN, "startPosLon", NaN, "maxP", NaN, "distanceToStart_m", NaN);
data_warnow = arrayfun(@findStartingPos, data_warnow);
data_warnow = arrayfun(@findMaxPressure, data_warnow);

% Breitling data
data_breitling = struct("table", cellfun(@(filename)importfile_TOB(fullfile(dirBreitling,filename)), {filesBreitling.name},"UniformOutput",false), "startPosLat", NaN, "startPosLon", NaN, "maxP", NaN, "distanceToStart_m", NaN);
data_breitling = arrayfun(@findStartingPos, data_breitling);
data_breitling = arrayfun(@findMaxPressure, data_breitling);

function strct = findStartingPos(strct)
sinkRow = find(strct.table.EventLabel == "sinking", 1, "first");
strct.startPosLat = strct.table.lat_deg(sinkRow);
strct.startPosLon = strct.table.lon_deg(sinkRow);
end

function strct = findMaxPressure(strct)
% strct.maxP = max(strct.table.p_dBar);
strct.maxP = max(strct.table.p_dBar(strct.table.EventLabel == "sinking"));
end


%% Calculate secondary values
% Save secondary values outside of table to save RAM (only sinking values evaluated)

measuredVars = ["cond_mS_per_cm", "do_ml_ml_per_l", "sat_percent"];

% Warnow
data_warnow = arrayfun(@prepSinkingMask, data_warnow);
data_warnow = arrayfun(@prepSinkingP, data_warnow);
data_warnow = arrayfun(@calcAbsSalinity, data_warnow);
data_warnow = arrayfun(@calcConservativeTemp, data_warnow);
data_warnow = arrayfun(@calcDensity, data_warnow);
data_warnow = arrayfun(@calcBVFrequencySq, data_warnow);
data_warnow = addDistanceToStart(data_warnow);
data_warnow = arrayfun(@(strct)extractMeas(strct, measuredVars), data_warnow);

% Breitling
data_breitling = arrayfun(@prepSinkingMask, data_breitling);
data_breitling = arrayfun(@prepSinkingP, data_breitling);
data_breitling = arrayfun(@calcAbsSalinity, data_breitling);
data_breitling = arrayfun(@calcConservativeTemp, data_breitling);
data_breitling = arrayfun(@calcDensity, data_breitling);
data_breitling = arrayfun(@calcBVFrequencySq, data_breitling);
data_breitling = addDistanceToStart(data_breitling);
data_breitling = arrayfun(@(strct)extractMeas(strct, measuredVars), data_breitling);

function strct = prepSinkingMask(strct)
strct.sinkingMask = strct.table.EventLabel == "sinking";
end

function strct = prepSinkingP(strct)
strct.sinkingP = strct.table.p_dBar(strct.sinkingMask);
end

function strct = extractMeas(strct, colNames)
for varName = colNames
    vals = strct.table.(varName);
    strct.(varName) = vals(strct.sinkingMask);
end

end

function strct = calcAbsSalinity(strct)
% Convert Practical Salinity to Absolute Salinity
% https://www.teos-10.org/pubs/gsw/html/gsw_SA_from_SP.html

pressure = strct.sinkingP;
practicalSalinity = strct.table.salin_PSU(strct.sinkingMask);
lon = strct.table.lon_deg(strct.sinkingMask);
lat = strct.table.lat_deg(strct.sinkingMask);

strct.absoluteSalinity = gsw_SA_from_SP(practicalSalinity, pressure, lon, lat);
end

function strct = calcConservativeTemp(strct)
% Convert in-situ temperature to Conservative Temperature
% https://www.teos-10.org/pubs/gsw/html/gsw_CT_from_t.html

absoluteSalinity = strct.absoluteSalinity;
inSituTemp = strct.table.temp_C(strct.sinkingMask);
pressure = strct.sinkingP;

strct.conservativeTemp = gsw_CT_from_t(absoluteSalinity, inSituTemp, pressure);
end

function strct = calcDensity(strct)
% Compute in-situ density
% https://www.teos-10.org/pubs/gsw/html/gsw_rho.html
% Maybe it is better to use https://www.teos-10.org/pubs/gsw/html/gsw_rho_CT_exact.html or https://www.teos-10.org/pubs/gsw/html/gsw_rho_t_exact.html ?

absoluteSalinity = strct.absoluteSalinity;
conservativeTemp = strct.conservativeTemp;
pressure = strct.sinkingP;

strct.inSituDensity = gsw_rho(absoluteSalinity, conservativeTemp, pressure);
end

function strct = calcBVFrequencySq(strct)
% Compute Brunt–Väisälä frequency squared and mid-pressures
% https://www.teos-10.org/pubs/gsw/html/gsw_Nsquared.html

absoluteSalinity = strct.absoluteSalinity;
conservativeTemp = strct.conservativeTemp;
pressure = strct.sinkingP;
lat = strct.table.lat_deg(strct.sinkingMask);

[strct.N2, strct.p_mid] = gsw_Nsquared(absoluteSalinity, conservativeTemp, pressure, lat);
end


function dataset = addDistanceToStart(dataset)
% Adds cumulative geodetic distance (in meters) between stations to each dataset struct.
% https://www.teos-10.org/pubs/gsw/html/gsw_distance.html

dataset(1).distanceToStart_m = 0;
for stationId = 2:numel(dataset)
    lon = [dataset(stationId-1).startPosLon, dataset(stationId).startPosLon];
    lat = [dataset(stationId-1).startPosLat, dataset(stationId).startPosLat];
    dataset(stationId).distanceToStart_m = dataset(stationId-1).distanceToStart_m + gsw_distance(lon, lat);
end

end

%% Print PSU salinity for logger plot software

% Get salin_PSU from the first sinking row
idxWarnow1 = find(data_warnow(1).sinkingMask, 1, 'first');
valWarnow1 = data_warnow(1).table.salin_PSU(idxWarnow1);


idxBreitling1 = find(data_breitling(1).sinkingMask, 1, 'first');
valBreitling1 = data_breitling(1).table.salin_PSU(idxBreitling1);

idxWarnowLast = find(data_warnow(end-1).sinkingMask, 1, 'first');
valWarnowLast = data_warnow(end-1).table.salin_PSU(idxWarnowLast);

% Display values
fprintf('salin_PSU Warnow(1):       %.3f PSU \n', valWarnow1);
fprintf('salin_PSU Breitling(1):    %.3f PSU \n', valBreitling1);
fprintf('salin_PSU Warnow(end-1):   %.3f PSU \n', valWarnowLast);

%% Estimate estuarine circulation using the Knudsen theorem (Unterwarnow only)

% Freshwater input from the Warnow river at Mühlendamm
Q_fw = 12.7; % [m^3/s]

stationsPerBox = 3;
nBoxes = ceil(numel(data_warnow) / stationsPerBox);

box_DistRange = nan(nBoxes, 2);
box_Dist = zeros(1, nBoxes);
box_Q_in = nan(1, nBoxes);
box_Q_out = nan(1, nBoxes);
box_S_in = nan(1, nBoxes);
box_S_out = nan(1, nBoxes);

for b = 1:nBoxes
    idxStart = (b-1)*stationsPerBox + 1;
    idxEnd   = min(b*stationsPerBox, numel(data_warnow));
    currentStations = data_warnow(idxStart:idxEnd);

    % Distance range of this box
    box_DistRange(b,:) = [min([currentStations.distanceToStart_m]), max([currentStations.distanceToStart_m])];
    box_Dist(b) = mean([currentStations.distanceToStart_m]);

    % Outgoing surface absolute salinity S_out
    surfVals = arrayfun(@(struct) struct.absoluteSalinity(1:10), currentStations, UniformOutput=false);
    box_S_out(b) = mean(vertcat(surfVals{:}));

    % Incoming bottom absolute salinity S_in
    bottomVals = arrayfun(@(struct) struct.absoluteSalinity((end-9):end), currentStations, UniformOutput=false);
    box_S_in(b) = mean(vertcat(bottomVals{:}));

    % Estimate inflow and outflow using Knudsen theorem
    box_Q_in(b)  = Q_fw * box_S_out(b) / (box_S_in(b) - box_S_out(b));
    box_Q_out(b) = Q_fw * box_S_in(b)/(box_S_in(b) - box_S_out(b));
end

fig5 = findobj("Tag", "fig5");
close(fig5)
fig5 = figure(Tag="fig5", Name="Knudsen Box Model", Units="centimeters");
layout5 = tiledlayout(fig5, 2, 1, Padding="tight", Units="centimeters", TileSpacing="none", PositionConstraint="outerposition", TileIndexing="rowmajor");
layout5.OuterPosition = [0,0, 8.65, 7];


% Upper axis, box salinity
fig5_ax1 = nexttile(layout5, 1);
hold(fig5_ax1, 'on');

yLim = [0, max([box_S_in, box_S_out]).*1.2];
ylim(fig5_ax1, yLim);
barObjects = gobjects(nBoxes,1);
for b = 1:nBoxes
    barObjects(b) = fill(fig5_ax1, [box_DistRange(b,1); box_DistRange(b,2); box_DistRange(b,2); box_DistRange(b,1)], [yLim(1), yLim(1), yLim(2), yLim(2)], hex2rgb(FigureHelper.gray), EdgeColor="none");
end

fig5_ax1_line1 = plot(fig5_ax1, box_Dist, box_S_out, '^', 'DisplayName', 'S_{out} (surface)', Color=FigureHelper.blue, MarkerFaceColor=FigureHelper.blue);
fig5_ax1_line2 = plot(fig5_ax1, box_Dist, box_S_in, 'v', 'DisplayName', 'S_{in} (bottom)', Color=FigureHelper.red, MarkerFaceColor=FigureHelper.red);
ylabel(fig5_ax1, 'Absolute Salinity [g/kg]');
legend([fig5_ax1_line1, fig5_ax1_line2]);
xlim(fig5_ax1, "tight")


% Lower axis, box flow
fig5_ax2 = nexttile(layout5, 2);
hold(fig5_ax2, 'on');


yLim = [0, max([box_Q_in, box_Q_out]).*1.2];
ylim(fig5_ax2, yLim);
barObjects = gobjects(nBoxes,1);
for b = 1:nBoxes
    barObjects(b) = fill(fig5_ax2, [box_DistRange(b,1); box_DistRange(b,2); box_DistRange(b,2); box_DistRange(b,1)], [yLim(1), yLim(1), yLim(2), yLim(2)], hex2rgb(FigureHelper.gray), EdgeColor="none");
end

fig5_ax2_line1 = plot(fig5_ax2, box_Dist, box_Q_out, '->', 'DisplayName', 'Q_{out} (surface outflow)', Color=FigureHelper.blue, MarkerFaceColor=FigureHelper.blue);
fig5_ax2_line2 = plot(fig5_ax2, box_Dist, box_Q_in, '-<', 'DisplayName', 'Q_{in} (bottom inflow)', Color=FigureHelper.red, MarkerFaceColor=FigureHelper.red);
ylabel(fig5_ax2, 'Flow [m^3/s]');
legend([fig5_ax2_line1, fig5_ax2_line2], Location="southeast");
xlim(fig5_ax2, xlim(fig5_ax1))

% Formatting
axArray = [fig5_ax1, fig5_ax2];
xlabel(fig5_ax2, 'Distance from Mühlendamm [m]');
fig5_ax1.XAxis.TickLabels = [];
fig5_ax1.YDir = 'reverse';
grid(axArray, 'on');
FigureHelper.axesFormat(axArray, addCommaButtons=false, setTickLength=true);
fontsize(axArray, 8, "points");


%% Create map figure
% Matlab offers diffrent options for plotting maps, see https://www.mathworks.com/help/map/choose-a-2-d-map-display.html
% MapAxes, GeographicAxes, axesm

latlim = [54.0853811516962, 54.2084628434086]; % South, North
lonlim = [12.0688868167416, 12.2244543617348]; % West, East

fig1 = findobj("Tag", "ECMap");
close(fig1)
fig1 = figure(Tag="ECMap", Name="Figure ECMap", Units="centimeters");
layout1 = tiledlayout(fig1,1,1, Padding="tight", Units="centimeters", TileSpacing="none", PositionConstraint="outerposition", TileIndexing="columnmajor"); % compact(looser then tight) or tight
fig1_ax1 = geoaxes(layout1, fontName="XCharter", fontsize=11);
hold(fig1_ax1, "on");
geobasemap(fig1_ax1, 'topographic')
grid(fig1_ax1, "off");


minDepth = min([data_warnow.maxP, data_breitling.maxP]);
maxDepth = max([data_warnow.maxP, data_breitling.maxP]);

warnowSizes = 20 + ([data_warnow.maxP] - minDepth) .* (100 - 20) ./ (maxDepth - minDepth);
breitlingSizes = 20 + ([data_breitling.maxP] - minDepth) .* (100 - 20) ./ (maxDepth - minDepth);

scatterWarnow = geoscatter(fig1_ax1, [data_warnow.startPosLat], [data_warnow.startPosLon], warnowSizes, [data_warnow.maxP], "+", LineWidth=2); % hex2rgb(FigureHelper.red)
scatterBreitling = geoscatter(fig1_ax1, [data_breitling.startPosLat], [data_breitling.startPosLon], breitlingSizes, [data_breitling.maxP], "x", LineWidth=2); % hex2rgb(FigureHelper.blue)
geolimits(fig1_ax1, latlim, lonlim)
colormap(fig1, FigureHelper.colormapTurboLight);
cc = colorbar(fig1_ax1, "northoutside");
cc.Label.String = "max depth [m]";
cc.Label.FontSize = 11;
FigureHelper.colorbarFormat(cc, "orientation","horizontalNorth", setTickLength=false);


fontsize(fig1, 11, "points");
fontsize(layout1, 11, "points");
fontsize(fig1_ax1, 11, "points");

layout1.OuterPosition = [0,0, 8.65, 12];


%% Create up/down cast figure

filePath = "./WAMO_008_Warnow/J7010859.TOB";
fileStationNo = 6;

% Raw CTD pressure Measurements at Warnow station 6.


rawDataset = importfile_TOB(filePath, preprocess=false);

fig3 = findobj("Tag", "fig3");
close(fig3)
fig3 = figure(Tag="fig3", Name="Up / downcast", Units="centimeters");
layout3 = tiledlayout(fig3, 1, 1, Padding="tight", Units="centimeters", TileSpacing="tight", PositionConstraint="outerposition", TileIndexing="rowmajor");

fig3_ax1 = nexttile(layout3, 1);


fig3_ax1_line1 = plot(fig3_ax1, rawDataset.idx, rawDataset.p_dBar, 'Color', [0.3, 0.3, 0.3]); % full profile (gray)
hold(fig3_ax1, "on");

% Highlight 'sinking' section
sinkingMask = rawDataset.EventLabel == "sinking";
plot(fig3_ax1, rawDataset.idx(sinkingMask), rawDataset.p_dBar(sinkingMask), 'r', 'LineWidth', 1.5); % highlight in red


xlabel(fig3_ax1, 'Measurement Index');
ylabel(fig3_ax1, 'Pressure [dbar]');


fig3_ax1.YDir = 'reverse';
ylim(fig3_ax1, "padded");
grid(fig3_ax1, 'on');
FigureHelper.axesFormat(fig3_ax1, addCommaButtons=false, setTickLength=true);
fontsize(fig3_ax1, 8, "points")


layout3.OuterPosition = [0,0, 8.65, 6];

legend(fig3_ax1, {'Full profile', 'Sinking segment'}, 'Location', 'north');

%% Plot measurements and computed data

% Define plotting parameters
variables = {'cond_mS_per_cm', 'do_ml_ml_per_l', 'sat_percent', 'absoluteSalinity', 'conservativeTemp', 'inSituDensity', 'N2'};

variableNames = {'Conductivity [mS/cm]', 'Dissolved O_2 [ml/l]', 'O_2 Saturation [%]', 'Absolute Salinity [g/kg]', 'Conservative Temp [°C]', 'Density [kg/m³]', 'Brunt–Väisälä Freq. [Hz^2]'};

nVars = numel(variables);

fig2 = findobj("Tag", "fig2");
close(fig2)
fig2 = figure(Tag="fig2", Name="Meas & Calc", Units="centimeters");
layout2 = tiledlayout(fig2, nVars, 2, Padding="tight", Units="centimeters", TileSpacing="tight", PositionConstraint="outerposition", TileIndexing="rowmajor");

% Prepare grids for interpolation
yWarnow = vertcat(data_warnow.sinkingP);
xQueryWarnow = [data_warnow.distanceToStart_m];
yQueryWarnow = uniquetol(yWarnow, 0.01);

yBreitling = vertcat(data_breitling.sinkingP);
xQueryBreitling = [data_breitling.distanceToStart_m];
yQueryBreitling = uniquetol(yBreitling, 0.01);

% Precompute global clim values for all variables (Warnow + Breitling)
clims = containers.Map();
for varIdx = 1:nVars
    varName = variables{varIdx};

    if strcmp(varName, 'N2')
        allWarnowVals = vertcat(data_warnow.N2) / (2*pi)^2; % rad²/s² → Hz²
        allBreitlingVals = vertcat(data_breitling.N2) / (2*pi)^2;
    else
        allWarnowVals = vertcat(data_warnow.(varName));
        allBreitlingVals = vertcat(data_breitling.(varName));
    end

    varMin = min([allWarnowVals; allBreitlingVals]);
    varMax = max([allWarnowVals; allBreitlingVals]);
    clims(varName) = [varMin, varMax];
end


% Plot Warnow data (left) and Breitling data (right)
for varIdx = 1:nVars
    varName = variables{varIdx};
    thisClim = clims(varName);

    if strcmp(varName, 'N2')
        yWarnowTemp = vertcat(data_warnow.p_mid);
        yQueryWarnowTemp = uniquetol(yWarnowTemp, 0.01);
        yBreitlingTemp = vertcat(data_breitling.p_mid);
        yQueryBreitlingTemp = uniquetol(yBreitlingTemp, 0.01);

        plotFalsecolor(layout2, data_warnow, varName, variableNames{varIdx}, 'Warnow', varIdx*2-1, xQueryWarnow, yQueryWarnowTemp, thisClim, false);
        plotFalsecolor(layout2, data_breitling, varName, variableNames{varIdx}, 'Breitling', varIdx*2, xQueryBreitling, yQueryBreitlingTemp, thisClim, true);
    else
        plotFalsecolor(layout2, data_warnow, varName, variableNames{varIdx}, 'Warnow', varIdx*2-1, xQueryWarnow, yQueryWarnow, thisClim, false);
        plotFalsecolor(layout2, data_breitling, varName, variableNames{varIdx}, 'Breitling', varIdx*2, xQueryBreitling, yQueryBreitling, thisClim, true);
    end
end


layout2.OuterPosition = [0 0 17.3 27];


function plotFalsecolor(layout, dataset, varName, varLabel, titleText, tileNum, xQuery, yQuery, cstmclim, includeCBar)
% Function for plotting falsecolor plot

% Interpolate the data
dataGrid = interpolateVariable(dataset, varName, xQuery, yQuery);

% Plot
maxDepth = 20;

fig2_currentAx = nexttile(layout, tileNum);

pcolor(fig2_currentAx, xQuery, yQuery, dataGrid, EdgeColor="none", FaceColor="interp");
set(fig2_currentAx, 'YDir', 'reverse');
hold(fig2_currentAx, "on");
aa = [dataset.distanceToStart_m];
lines = xline(fig2_currentAx, aa(2:(end-1)), ":", LineWidth=0.5, DisplayName="Station #", LabelHorizontalAlignment="center", LabelVerticalAlignment="bottom", LabelOrientation="aligned", LabelColor=FigureHelper.gray, Color=FigureHelper.gray, Alpha=1);
area(fig2_currentAx, aa, [dataset.maxP], maxDepth+1, FaceColor=FigureHelper.gray, EdgeColor="black");
xlabel(fig2_currentAx, 'Distance to station #1 [m]');
ylabel(fig2_currentAx, 'Pressure [dbar]');
title(fig2_currentAx, [varLabel, ' - ', titleText]);
xlim(fig2_currentAx, [0, max([dataset.distanceToStart_m])]);
ylim(fig2_currentAx, [0, maxDepth]);

clim(fig2_currentAx, cstmclim);

if includeCBar
    cc = colorbar(fig2_currentAx, "eastoutside"); % Limits=max([]),
    FigureHelper.colorbarFormat(cc, "orientation","vertical");
    fontsize(cc, 8, "points")
end

fig2_currentAx.UserData.FileName = varName + "_" + titleText;

FigureHelper.axesFormat(fig2_currentAx, addCommaButtons=false, setTickLength=true);
fontsize(fig2_currentAx, 8, "points")
fontsize(lines, 5, "points")
end

function dataGrid = interpolateVariable(dataset, varName, xQuery, yQuery)
% Function to interpolate variable data efficiently

% Concatenate all data points
if strcmp(varName, 'N2')
    % Use p_mid for N2
    allPressures = vertcat(dataset.p_mid);
    allDistances = repelem(vertcat(dataset.distanceToStart_m), cellfun(@numel, {dataset.p_mid}));
else
    allPressures = vertcat(dataset.sinkingP);
    allDistances = repelem(vertcat(dataset.distanceToStart_m), cellfun(@numel, {dataset.sinkingP}));
end
allValues = vertcat(dataset.(varName));

% Convert N2 from rad^2/s^2 to Hz^2 if needed
if strcmp(varName, 'N2')
    allValues = allValues / (2*pi)^2; % Convert rad^2/s^2 to Hz^2
end

% Perform scattered interpolation
F = scatteredInterpolant(allDistances, allPressures, allValues, 'linear', 'none');
dataGrid = transpose(F({xQuery, yQuery}));
end

%% Create TS-diagram (Temperature–Salinity)


fig4 = findobj("Tag", "fig4");
close(fig4)
fig4 = figure(Tag="fig4", Name="TS Diagram", Units="centimeters");
layout4 = tiledlayout(fig4, 1, 1, Padding="tight", Units="centimeters", TileSpacing="tight", PositionConstraint="outerposition", TileIndexing="rowmajor");
layout4.OuterPosition = [0,0, 8.65, 6];
fig4_ax1 = nexttile(layout4);

% Collect data
S_warnow = vertcat(data_warnow.absoluteSalinity);
T_warnow = vertcat(data_warnow.conservativeTemp);

S_breitling = vertcat(data_breitling.absoluteSalinity);
T_breitling = vertcat(data_breitling.conservativeTemp);

% Plot Warnow (blue)
scatter(fig4_ax1, S_warnow, T_warnow, 6, 'b', 'filled', 'DisplayName', 'Warnow');
hold(fig4_ax1, 'on');

% Plot Breitling (red)
scatter(fig4_ax1, S_breitling, T_breitling, 6, 'r', 'filled', 'DisplayName', 'Breitling');

% Isopycnals
% SA_grid = linspace(min([S_warnow; S_breitling]), max([S_warnow; S_breitling]), 50);
% CT_grid = linspace(min([T_warnow; T_breitling]), max([T_warnow; T_breitling]), 50);
% [SA_mat, CT_mat] = meshgrid(SA_grid, CT_grid);
% sigma0 = gsw_sigma0(SA_mat, CT_mat); % potential density anomaly
% contour(fig4_ax1, S_warnow, T_warnow, sigma0, 'k', 'ShowText', 'on');

% Axis labels and legend
xlabel(fig4_ax1, 'Absolute Salinity S_A [g/kg]', 'Interpreter', 'tex');
ylabel(fig4_ax1, 'Conservative Temperature \Theta [°C]', 'Interpreter', 'tex');
legend(fig4_ax1, 'Location', 'best');
grid(fig4_ax1, 'on');


FigureHelper.axesFormat(fig4_ax1, addCommaButtons=false, setTickLength=true);
fontsize(fig4_ax1, 8, "points")

%% Export graphics

dirOut = "./img";

% drawnow
% for currentAx = findall(layout2, 'Type', 'axes')'
% exportgraphics(currentAx, fullfile(dirOut, currentAx.UserData.FileName + ".pdf"), ContentType="vector", BackgroundColor="none");
% end

% exportgraphics(layout5, fullfile(dirOut, "knudsen.pdf"), ContentType="vector", BackgroundColor="none");
% exportgraphics(fig1_ax1, fullfile(dirOut, "map.pdf"), ContentType="vector", BackgroundColor="none");
% exportgraphics(fig3_ax1, fullfile(dirOut, "ctdCast.pdf"), ContentType="vector", BackgroundColor="none");
% exportgraphics(fig4_ax1, fullfile(dirOut, "TS.pdf"), ContentType="vector", BackgroundColor="none");