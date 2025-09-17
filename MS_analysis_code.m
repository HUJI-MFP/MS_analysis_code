%% Step 1: User selects mass spectrum file
[file_name, file_path] = uigetfile({'*.xlsx;*.csv', 'Excel and CSV Files'}, 'Select Mass Spectrum File');
if file_name == 0
    disp('No file selected. Exiting.');
    return;
end
full_file_path = fullfile(file_path, file_name);
data = readtable(full_file_path);
mz_1 = data{:, 1};        % m/z values (first column)
mz = round(mz_1 , 2);
abundance_1 = data{:, 2}; % Abundance values (second column)
abundance = round(abundance_1 , 2);

%% Step 2: Define molar masses for amino acids and hydroxy acids (using molar masses)
amino_acids = {
    'Glycine', round(75.067, 2);
    'Alanine', round(89.093, 2);
    'Serine', round(105.093, 2);
    'Threonine', round(119.119, 2);
    'Proline', round(115.13, 2);
    'Aspartic acid', round(133.1, 2);
    'Glutamic acid', round(147.13, 2);
    'Aspragine', round(132.12, 2);
    'Glutamine', round(146.15, 2);
    'Cysteine', round(121.158, 2);
    'Valine', round(117.148, 2);
    'Leucine', round(131.174, 2);
    'Isoleucine', round(131.174, 2);
    'Phenylalanine', round(165.190, 2);
    'Tyrosine', round(181.190, 2);
    'Tryptophan', round(204.23, 2);
    'Histidine', round(155.155, 2);
    'Lysine', round(146.189, 2);
    'Ornithin', round(132.16, 2);
    'Diaminobutyric acid', round(118.13, 2);
    'Diaminopropionic acid', round(104.109, 2);
    'Methionine', round(149.21, 2);
    'DOPA', round(197.187, 2);
    'Arginine', round(174.190, 2);
    'no amino acid',round(17400.190, 2) 
};

hydroxy_acids = {
    'Lactic Acid', round(90.078, 2);
    'Glycolic Acid', round(76.052, 2);
    'Phenyllactic Acid', round(166.17, 2);
    'no hydroxy acid',round(17400.190, 2) 
};

[AA_idx, AA_ok] = listdlg('ListString', amino_acids(:,1), 'SelectionMode', 'multiple', 'PromptString', 'Select Amino Acid(s):');
if ~AA_ok, disp('No amino acid selected. Exiting.'); return; end
selected_AA = amino_acids(AA_idx, :);
AA_masses = cell2mat(selected_AA(:,2));

[HA_idx, HA_ok] = listdlg('ListString', hydroxy_acids(:,1), 'SelectionMode', 'multiple', 'PromptString', 'Select Hydroxy Acid(s):');
if ~HA_ok, disp('No hydroxy acid selected. Exiting.'); return; end
selected_HA = hydroxy_acids(HA_idx, :);
HA_masses = cell2mat(selected_HA(:,2));

manual_masses = inputdlg('Enter additional masses (comma-separated):', 'Manual Mass Entry', [1 50]);
if ~isempty(manual_masses)
    manual_masses = str2double(strsplit(manual_masses{1}, ','));
    manual_masses = manual_masses(~isnan(manual_masses));
else
    manual_masses = [];
end

mode_choice = questdlg('Select ionization mode:', 'Ionization Mode', 'Positive', 'Negative', 'Cancel', 'Positive');
if strcmp(mode_choice, 'Cancel')
    disp('No ionization mode selected. Exiting.');
    return;
elseif strcmp(mode_choice, 'Positive')
    ionization_adjust = -1;
elseif strcmp(mode_choice, 'Negative')
    ionization_adjust = +1;
end

tolerance = 0.5; % Mass tolerance
matched_labels = strings(size(mz)); % Initialize with empty strings
oligomer_data = {}; % To store data for the table

for p = 1:length(mz)
    mass_to_match = mz(p) + ionization_adjust;

    for a = 0:25
        for h = 0:25
            for aa1 = 1:length(AA_masses)
                for ha1 = 1:length(HA_masses)

                    oligomer_mass = (a * AA_masses(aa1) + h * HA_masses(ha1)) - ...
                                    (max(a + h - 1, 0) * 18);

                

                    if abs(oligomer_mass - mass_to_match) <= tolerance
                        label_parts = {};
                        if a > 0
                            label_parts{end+1} = sprintf('%d%s', a, selected_AA{aa1, 1});
                        end
                        if h > 0
                            label_parts{end+1} = sprintf('%d%s', h, selected_HA{ha1, 1});
                        end

                        if ~isempty(label_parts)
                            label_str = strjoin(label_parts, ' + ');

                            if isempty(matched_labels(p))
                                matched_labels(p) = label_str;

                                % Only store if abundance is higher than 1.5%
                                if abundance(p) > 2.5
                                    oligomer_data{end+1, 1} = label_str;
                                    oligomer_data{end, 2} = mz(p);
                                    oligomer_data{end, 3} = abundance(p);
                                end
                            else
                                % Only assign label if it's not already assigned
                                if ~ismember(label_str, matched_labels)
                                    matched_labels(p) = label_str;

                                    % Only store if abundance is higher than 1.5%
                                    if abundance(p) > 2.5
                                        oligomer_data{end+1, 1} = label_str;
                                        oligomer_data{end, 2} = mz(p);
                                        oligomer_data{end, 3} = abundance(p);
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end

%% Step 3: Sort the oligomer data by relative abundance (Descending Order)
if ~isempty(oligomer_data)
    % Sort by the third column (relative abundance) in descending order
    oligomer_data = sortrows(oligomer_data, 3, 'descend');
    
    % Create a table for display
    oligomer_table = cell2table(oligomer_data, 'VariableNames', {'Oligomer Size(condenstation)', 'Mass (m/z)', 'Relative Abundance (%)'});

    % Display the table
    disp(oligomer_table);
    
    % Automatically save as Excel file with the same name but 'table' appended
    [folder, ~, ~] = fileparts(full_file_path); % Get folder from file path
    new_file_name = [file_name(1:end-4), '_table.xlsx']; % Append 'table' to the original file name
    output_file = fullfile(folder, new_file_name);
    
    % Save the table to the chosen folder
    writetable(oligomer_table, output_file);
    disp(['Table saved as: ', output_file]);

else
    disp('No oligomers found with relative abundance greater than 1.5%.' );
end

%% Step 4: Plot the Original Mass Spectrum and Insert the Excel Table Next to the Figure
figure;

% Create the title string
AA_names = strjoin(selected_AA(:,1), ', ');  % Combine selected amino acids with commas
HA_names = strjoin(selected_HA(:,1), ', ');  % Combine selected hydroxy acids with commas
title_str = sprintf('%s & %s direct inject MS', AA_names, HA_names);

% Create subplot for the mass spectrum plot
% Use 'stem' to create a stick plot with lines
h = stem(mz, abundance, 'Marker', 'none', 'LineWidth', 1.5 );
xlabel('Mass (m/z)', 'FontSize', 18,'FontWeight','bold');
ylabel('Relative Abundance (%)', 'FontSize', 18,'FontWeight','bold');
title(title_str, 'FontSize', 24, 'FontWeight', 'bold');
ylim([0 110])

% Add labels to peaks that are found in the calculation and have abundance > 10%
peaks_above_30 = find(abundance > 30);  % Find peaks with abundance > 10%
for i = 1:length(peaks_above_30)
    peak_idx = peaks_above_30(i);
    text(mz(peak_idx), abundance(peak_idx), sprintf(' %.2f', mz(peak_idx)), ...
        'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center', ...
        'FontSize', 8, 'Color', 'black');
end

% Add labels for peaks found in the oligomer data
for i = 1:length(mz)
    % Check if the peak m/z matches any in oligomer_data
    if any(abs(mz(i) - cell2mat(oligomer_data(:, 2))) <= tolerance)
        text(mz(i), abundance(i), sprintf(' %.2f', mz(i)), ...
            'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center', ...
            'FontSize', 8, 'Color', 'blue','BackgroundColor', 'white');  % Use blue color for matched peaks
    end
end

% Convert the table data to a cell array
oligomer_data_cell = table2cell(oligomer_table);

% Adjust the table size to match the number of rows
table_height = size(oligomer_data_cell, 1) * 19 - 12; % Adjust the height based on number of rows
if table_height < 250
    table_height = 200; % Set minimum table height
end

% Display the table next to the plot
uitable('Data', oligomer_data_cell, 'ColumnName', oligomer_table.Properties.VariableNames, ...
        'Position', [1338 219 401 table_height]); % Adjust size and position as needed

disp('Matching complete!');


