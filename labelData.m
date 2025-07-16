%% Manual selection of sinking segments using Brush Tool
clc;
clear;

folders = {'./WAMO_008_Warnow', './WAMO_008_Breitling'};

for f = 1:numel(folders)
    folder = folders{f};
    files = dir(fullfile(folder, '*.TOB'));

    for i = 1:numel(files)
        filePath = fullfile(folder, files(i).name);
        fprintf('\n--- File: %s ---\n', files(i).name);

        % --- Data Import (without preprocessing) ---
        opts = fixedWidthImportOptions("NumVariables", 11);
        opts.VariableNames = ["idx", "datetime", "bat_V", "p_dBar", "temp_C", ...
            "cond_mS_per_cm", "salin_PSU", "do_ml_ml_per_l", "sat_percent", ...
            "lat_deg_str", "lon_deg_str"];
        opts.VariableWidths = [11, 20, 9, 9, 9, 9, 9, 9, 9, 12, 12];
        opts.VariableTypes = ["uint16", "datetime", "double", "double", "double", ...
            "double", "double", "double", "double", "string", "string"];
        opts.DataLines = [39, Inf];
        opts.PartialFieldRule = "keep";
        opts.EmptyLineRule = "skip";
        opts.ExtraColumnsRule = "ignore";
        opts = setvaropts(opts, "datetime", "InputFormat", "dd/MM/yyyy HH:mm:ss", ...
            "DatetimeFormat", "preserveinput");

        data = readtable(filePath, opts);

        isConfirmed = false;
        while ~isConfirmed
            fig = figure('Name', files(i).name, 'NumberTitle', 'off');
            h = plot(data.idx, data.p_dBar, 'k');
            hold on
            yline(mean(data.p_dBar([1:50, end-50:end])))
            hold off
            xlabel('Index');
            ylabel('Pressure [dbar]');
            title('Step 1: Brush sinking segment');
            set(gca, 'YDir', 'reverse');
            grid on;
            axis padded
            brush on;

            % Step 1: Select sinking segment
            uiwait(msgbox('Step 1: Use brush tool to select the sinking segment. Then click OK.'));
            brushed = logical(get(h, 'BrushData'));
            idxSinking = data.idx(brushed);
            idxSinking = [min(idxSinking), max(idxSinking)];

            % Step 2: Select in-air-before segment
            title('Step 2: Brush in-air-before segment');
            set(h, 'BrushData', []);  % reset brush
            uiwait(msgbox('Step 2: Now brush the in-air-before segment. Then click OK.'));
            brushed = logical(get(h, 'BrushData'));
            idxInAir = data.idx(brushed);
            idxInAir = [min(idxInAir), max(idxInAir)];

            % Automatically prevent overlap
            if idxInAir(2) >= idxSinking(1)
                idxInAir(2) = idxSinking(1) - 1;
                fprintf('⚠️ Adjusted in-air-before end index to %d to avoid overlap.\n', idxInAir(2));
            end

            close(fig);

            fprintf('→ Sinking:       idx %d to %d\n', idxSinking(1), idxSinking(2));
            fprintf('→ In-air-before: idx %d to %d\n', idxInAir(1), idxInAir(2));

            % GUI confirmation dialog
            choice = questdlg( ...
                sprintf('Sinking:       idx %d to %d\nIn-air-before: idx %d to %d\n\nConfirm selection?', ...
                idxSinking(1), idxSinking(2), idxInAir(1), idxInAir(2)), ...
                'Confirm Segment Selection', ...
                'Yes', 'No', 'No');

            isConfirmed = strcmp(choice, 'Yes');
        end

        % Save selection metadata
        metadata = struct();
        metadata.filename = files(i).name;
        metadata.idxSinking = idxSinking;
        metadata.idxInAirBefore = idxInAir;

        savePath = fullfile(folder, replace(files(i).name, '.TOB', '.sinkmeta.mat'));
        save(savePath, '-struct', 'metadata');
        fprintf('✔ Segment saved to: %s\n', savePath);
    end
end

disp('✅ All files processed.');
