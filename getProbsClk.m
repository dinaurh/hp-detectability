
function [stateSummary, X] = getProbsClk(SimOutputPath, latlonlims, bathydata, HMMdata,trainfilter)

%%%%%%%%%%%%%%%%%%% LOAD EXAMPLE TAG STRUCTURE AND SET PATHS
train_filtering=trainfilter; 

load(SimOutputPath)

dirPath = HMMdata; %Path to HMM classification data


%%%%%%%%%%%%%%%%%%% CLICK TRAIN DETECTOR SETTINGS 

max_increase = 0.5; % proportional increase/decrease in ICI between 2 ICIs
max_decrease = 0.5;
max_ici2=0.250; %max ICI in a train 
min_clicks=5;


tagid=tagdata.tagid;

clk_trains=tagdata.clicks; % Porpoise clicks produced



%%%%%%%%%%%%%%%%%%% BEHAVIOURAL CLASSIFICATION 


% Get HMM dive data
filename = ['HMMdata_' tagid '_alldives_withBS.txt'];
fullFilePath = fullfile(dirPath, filename);
data = readtable(fullFilePath);
divetimes=data.StartCue;
diveserial=738486.537962963+divetimes/86400;
diveend=data.EndCue;
diveends=738486.537962963+diveend/86400;

% Extract Behavioural state for each click
click_times = clk_trains(:,1);
behavstate = ones(size(click_times)) * 4;

% Loop over each dive interval
for j = 1:length(diveserial)
    % Logical index of clicks within this dive
    in_dive = click_times >= diveserial(j) & click_times <= diveends(j);
    
    % Assign corresponding behavioral state
    behavstate(in_dive) = data.bd(j);
end

behav_bins = sort(unique(behavstate, 'rows')');
behav_bin_idx = behavstate + 1;

%%%%%%%%%%%%%%%%%%% REMOVE NON-TRAIN CLICKS

if train_filtering == 1
for detectorIndex = 1:length(siminfo.dettimeseries)
    % Get the clktimes for the current detector
    clktimes = siminfo.dettimeseries(detectorIndex).clktimes;

    % Apply the detectClickTrain function
    clktimes_with_train = detect_click_trains(clktimes, 0.001,max_ici2,max_increase, max_decrease,min_clicks);

    % Store the result back into the dettimeseries structure
    siminfo.dettimeseries(detectorIndex).clktimes = clktimes_with_train;  % Update with new column
end
x = 6;  % Define the column to check for 0 (no click train assigned)

for i = 1:length(siminfo.dettimeseries)
    clk_data = siminfo.dettimeseries(i).clktimes;

    valid_rows = clk_data(:, x) ~= 0;


    siminfo.dettimeseries(i).clktimes = clk_data(valid_rows, :);
end
keep_idx = true(1, length(siminfo.dettimeseries));

for i = 1:length(siminfo.dettimeseries)
    clk_data = siminfo.dettimeseries(i).clktimes;

    if size(clk_data, 2) >= 6
        clk_data(:, 6) = [];
    end

    clk_data(~any(clk_data, 2), :) = [];

    siminfo.dettimeseries(i).clktimes = clk_data;

    % If clktimes is now completely empty, mark this structure for removal
    if isempty(clk_data)
        keep_idx(i) = false;
    end
end

% Remove the entire dettimeseries entries where clktimes became empty
siminfo.dettimeseries = siminfo.dettimeseries(keep_idx);
end



nonEmptyRows = ~arrayfun(@(x) isempty(x.clktimes), siminfo.dettimeseries);

siminfo.dettimeseries = siminfo.dettimeseries(nonEmptyRows);



%%%% FIGURE OUT TRACK AND HYDROPHONE POSITIONS IN NORTHING EASTING AND GPS


[ track_xy ] = latLong2Northings( tagdata.trackdata(:, [2, 3]), siminfo.reflatlong);

idx = knnsearch(tagdata.trackdata(:, 1), clk_trains(:,1));

north = track_xy(idx, 1);
east = track_xy(idx, 2);
matched_depths = tagdata.trackdata(idx, 4);

clk_trains_with_location = [clk_trains, north, east, matched_depths];




%%%%%%%%%%%%%%%%%%% FIGURE OUT WATER DEPTH AT HYDROPHONES AND CREATE A
%%%%%%%%%%%%%%%%%%% COLUMN OF WATER DEPTHS FOR EACH SENSOR 

load(bathydata);
load(latlonlims);


[meshdata] = calcBathSurface2( latlonlims(2), latlonlims(1), latlonlims(4), latlonlims(3), bathy, 0.01);
close all

[nRows, nCols] = size(meshdata.x);

northing_grid = zeros(nRows, nCols);
easting_grid  = zeros(nRows, nCols);

for col = 1:nCols
    latlon_col = [meshdata.x(:, col), meshdata.y(:, col)];  % [lat, lon] for this column

    % Convert to local coordinates
    xy_col = latLong2Northings(latlon_col, siminfo.reflatlong);  % returns [east, north]

    % Assign to output matrices
    easting_grid(:, col)  = xy_col(:, 1);  % Easting
    northing_grid(:, col) = xy_col(:, 2);  % Northing
end


%%%%%%%%%%%%%%%%%%% HYDROPHONE DEPTHS 

nHydros = numel(siminfo.hydrophonearray(:,1));

depth_hydrophones = zeros(size(siminfo.hydrophonearray(:,1)));

for i = 1:nHydros
    east_h = siminfo.hydrophonearray(i,1);
    north_h = siminfo.hydrophonearray(i,2);

    dist = sqrt((easting_grid - east_h).^2 + (northing_grid - north_h).^2);
    
    validMask = ~isnan(meshdata.z);
    dist(~validMask) = inf;  

    [~, idx] = min(dist(:));
    [row, col] = ind2sub(size(dist), idx);
    
    depth_hydrophones(i) = meshdata.z(row, col);
end




%%%%%%% MATRIX OF ALL POSSIBLE COMBINATIONS oF BEHAVIOURAL VARIABLES

%%% HYDROPHONE DEPTHS
global_bin_edges = [0, -20, -40, -80, -120, -160, -220];  

global_bin_edges = sort(global_bin_edges);  

sensor_depths = siminfo.hydrophonearray(:,3);

min_depth = min(sensor_depths);
max_depth = max(sensor_depths);


lower_idx = find(global_bin_edges <= min_depth, 1, 'last');
upper_idx = find(global_bin_edges >= max_depth, 1, 'first');

if lower_idx > 1
    lower_idx = lower_idx - 1;
end
if upper_idx < length(global_bin_edges)
    upper_idx = upper_idx + 1;
end

sensor_depths_bins = global_bin_edges(lower_idx:upper_idx);



%%%%%%%%%%%%%%%%%%% WATER DEPTH AT HYDROPHONES

fine_step   = 10;
coarse_step = 20;
deep_step   = 50;

transition_1 = -30;   % fine to coarse
transition_2 = -70;   % coarse to deep
deepest_bin_edge = -200;  % deepest global edge

global_fine_bins   = 10:-fine_step:transition_1;
global_coarse_bins = (transition_1 - coarse_step):-coarse_step:transition_2;
global_deep_bins   = (transition_2 - deep_step):-deep_step:deepest_bin_edge;

global_bins = unique([global_fine_bins, global_coarse_bins, global_deep_bins,-200], 'stable');

min_depth = min(depth_hydrophones);
max_depth = max(depth_hydrophones);

global_bins = sort(global_bins, 'descend');

in_range = global_bins <= max_depth & global_bins >= min_depth;
in_range_idx = find(in_range);

start_idx = max(in_range_idx(1) - 1, 1); 
end_idx   = min(in_range_idx(end) + 1, length(global_bins));  

water_depth_bins = global_bins(start_idx:end_idx);



%%%%%%%%%%%%%%%%%%% DISTANCE FROM HYDROPHONE

distance_bin_size = 100;  
distance_bins = 0:distance_bin_size:1200; 


%%%%%%%%%%%%%%%%%%% PORPOISE DEPTHS

porpdepths = clk_trains_with_location(:,11);

min_depth = floor(min(porpdepths));  
max_depth=2;

transition_depth = -30;


if min_depth > transition_depth
    fine_bin_size = 10;
    porp_depth_bins = max_depth:-fine_bin_size:min_depth - fine_bin_size;

elseif max_depth <= transition_depth
    coarse_bin_size = 30;
    porp_depth_bins = max_depth:-coarse_bin_size:min_depth - coarse_bin_size;

else
    fine_bin_size = 10;
    coarse_bin_size = 40;
    
    fine_bins   = max_depth:-fine_bin_size:transition_depth;
    coarse_bins = (transition_depth - coarse_bin_size):-coarse_bin_size:min_depth - coarse_bin_size;

    porp_depth_bins = [fine_bins, coarse_bins];
end



%%%% INTER CLICK INTERVALS 

%Calculate ICIs
click_times = clk_trains_with_location(:, 1);
click_times_sec = click_times * 86400;
ici = diff(click_times_sec);
ici(end + 1) = ici(end); 
ici(ici < 0) = 0;

% Binning ICIs
    small_bins = [0, 0.1,0.5];

    ici_medium_size = 5;
    medium_bins = 0.5 + ici_medium_size : ici_medium_size : 20;
    large_bins = [60,inf];

ici_bins = unique([small_bins, medium_bins, large_bins]);

ici_bin_ids = discretize(ici, ici_bins);




%%%%TIME OF DAY
time_of_day_hours = mod(click_times, 1) * 24;
sunrise = 8 + 6/60;
sunset  = 15 + 48/60;

time_of_day_bin_ids = ones(size(time_of_day_hours)); % 1 = night
time_of_day_bin_ids(time_of_day_hours >= sunrise & ...
                    time_of_day_hours <  sunset) = 2; % 2 = day
time_bins = [1 2];   % two bins: night / day



%%%% CIRCULAR VARIANCE

window_size = 50;  % Number of samples per circular variance calculation
[circular_variance_pitch, circular_variance_roll, time_vector,circular_variance_heading] = calculate_circular_variance(tagdata.orientation, window_size);


% Use knnsearch to find the closest times from time_vector for each click time in clk_trains_with_location
[matched_indices, ~] = knnsearch(time_vector, clk_trains_with_location(:,1));

matched_pitch_variance = circular_variance_pitch(matched_indices);
matched_roll_variance = circular_variance_roll(matched_indices);
matched_heading_variance = circular_variance_heading(matched_indices);


roll_step = 0.5;
pitch_step = 0.5;
heading_step = 0.5;


if any(isnan(matched_roll_variance))
    matched_roll_variance = fillmissing(matched_roll_variance, 'linear', 'EndValues', 'nearest');
end
if any(isnan(matched_pitch_variance))
    matched_pitch_variance = fillmissing(matched_pitch_variance, 'linear', 'EndValues', 'nearest');
end
if any(isnan(matched_heading_variance))
    matched_heading_variance = fillmissing(matched_heading_variance, 'linear', 'EndValues', 'nearest');
end


% ROLL BINNING
min_roll = min(matched_roll_variance);
max_roll = max(matched_roll_variance);

bin_min_roll = floor(min_roll / roll_step) * roll_step;
bin_max_roll = ceil(max_roll / roll_step) * roll_step;

fine_roll_bins = [0, 0.05, 0.2];

regular_roll_bins = bin_min_roll:roll_step:bin_max_roll;

roll_bins = unique([fine_roll_bins, regular_roll_bins(regular_roll_bins >= bin_min_roll)]);

if roll_bins(end) > 1
    roll_bins(end) = 1;
end

roll_bin_ids = discretize(matched_roll_variance, roll_bins);



% PITCH BINNING
min_pitch = min(matched_pitch_variance);
max_pitch = max(matched_pitch_variance);

bin_min_pitch = floor(min_pitch / pitch_step) * pitch_step;
bin_max_pitch = ceil(max_pitch / pitch_step) * pitch_step;

fine_pitch_bins = [0, 0.05, 0.2];

regular_pitch_bins = bin_min_pitch:pitch_step:bin_max_pitch;

pitch_bins = unique([fine_pitch_bins, regular_pitch_bins(regular_pitch_bins >= bin_min_pitch)]);

if pitch_bins(end) > 1
    pitch_bins(end) = 1;
end

pitch_bin_ids = discretize(matched_pitch_variance, pitch_bins);




% Heading BINNING
min_heading = min(matched_heading_variance);
max_heading = max(matched_heading_variance);

bin_min_heading = floor(min_heading / heading_step) * heading_step;
bin_max_heading = ceil(max_heading / heading_step) * heading_step;

fine_heading_bins = [0, 0.05, 0.2];

regular_heading_bins = bin_min_heading:heading_step:bin_max_heading;


heading_bins = unique([fine_heading_bins, regular_heading_bins(regular_heading_bins >= bin_min_heading)]);

if heading_bins(end) > 1
    heading_bins(end) = 1;
end

heading_bin_ids = discretize(matched_heading_variance, heading_bins);





% RELATIVE AMPLITUDE

relative_amplitude = clk_trains_with_location(:, 8);
relative_amplitude=0.8866*(relative_amplitude+174)+44.2728;
amp_step_size = 20;

min_amp = min(relative_amplitude);
max_amp = max(relative_amplitude);

bin_min = floor(min_amp / amp_step_size) * amp_step_size;  
if max_amp <= 0
    bin_max = 0;  
else
    bin_max = ceil(max_amp / amp_step_size) * amp_step_size;   
end

amplitude_bins = bin_min:amp_step_size:bin_max;
% 
% if any(isnan(relative_amplitude))
%     relative_amplitude = fillmissing(relative_amplitude, 'linear', 'EndValues', 'nearest');
% end

amplitude_bin_ids = discretize(relative_amplitude, amplitude_bins);

porpdepths = clk_trains_with_location(:,11);
%porpdepths=fill_nan_depths(porpdepths);




%%%%%%%%%%%%%% REMOVE HYDROPHONES LOWER THAN WATER DEPTH

id_column_1 = (1:length(sensor_depths))';
id_column_0 = (0:length(sensor_depths)-1)';

 depthIDs = [id_column_1, sensor_depths, depth_hydrophones, id_column_0];

valid_rows = sensor_depths >= depth_hydrophones;
depth_hydrophones=depth_hydrophones(valid_rows);
depthIDs2 = depthIDs(valid_rows, :);


northings=siminfo.hydrophonearray(valid_rows,1);
eastings=siminfo.hydrophonearray(valid_rows,2);


%%%%%%%%%%%%%%%% COMPUTE DISTANCES BETWEEN EVERY CLICK SENSOR PAIR 


num_clicks = size(clk_trains_with_location, 1);
num_hydrophones = length(northings);


click_north = clk_trains_with_location(:, 9);
click_east = clk_trains_with_location(:, 10);


click_indices = [];
hydro_indices = [];
distances = [];


max_distance = 1200;



for i = 1:num_clicks
    click_n = click_north(i);
    click_e = click_east(i);


    n_min = click_n - max_distance;
    n_max = click_n + max_distance;
    e_min = click_e - max_distance;
    e_max = click_e + max_distance;

    in_box = northings >= n_min & northings <= n_max & ...
             eastings >= e_min & eastings <= e_max;

    candidate_idxs = find(in_box);

    for j = candidate_idxs'
        hydro_n = northings(j);
        hydro_e = eastings(j);

        dist = sqrt((click_n - hydro_n)^2 + (click_e-hydro_e)^2);


        if dist <= max_distance
            click_indices(end+1, 1) = i;
            hydro_indices(end+1, 1) = j;
            distances(end+1, 1) = dist;
        end
    end
    if mod(i, 1000) == 0
        fprintf('\r%d / %d clicks computed...', i, num_clicks);
    end
end

distance_sparse = sparse(click_indices, hydro_indices, distances, num_clicks, num_hydrophones);


%%%%%%%%%%%%%%%%%%%%%%%%%% COUNT CLICKS BASED ON DISTANCE WATER DEPTH

porp_depth_bins = sort(porp_depth_bins);
water_depth_bins = sort(water_depth_bins);
distance_bins = sort(distance_bins);
sensor_depths_bins = sort(sensor_depths_bins);


porp_depth_bin_idx = discretize(porpdepths, porp_depth_bins);
water_depth_bin_idx = discretize(depth_hydrophones, water_depth_bins);
sensor_depth_bin_idx=discretize(depthIDs2(:,2), sensor_depths_bins);

sensor_depth_centers   = (sensor_depths_bins(1:end-1) + sensor_depths_bins(2:end)) / 2;
water_depth_centers    = (water_depth_bins(1:end-1) + water_depth_bins(2:end)) / 2;
distance_centers       = (distance_bins(1:end-1) + distance_bins(2:end)) / 2;
porp_depth_centers     = (porp_depth_bins(1:end-1) + porp_depth_bins(2:end)) / 2;
ici_centers            = (ici_bins(1:end-1) + ici_bins(2:end)) / 2;
ici_centers(end) = 60;
    time_centers=time_bins;

heading_centers          = (heading_bins(1:end-1) + heading_bins(2:end)) / 2;
pitch_centers          = (pitch_bins(1:end-1) + pitch_bins(2:end)) / 2;
roll_centers           = (roll_bins(1:end-1) + roll_bins(2:end)) / 2;
amplitude_centers      = (amplitude_bins(1:end-1) + amplitude_bins(2:end)) / 2;

sensor_depths_bins=sensor_depth_centers;
water_depth_bins=water_depth_centers;
porp_depth_bins=porp_depth_centers;
ici_bins=ici_centers;
time_bins=time_centers;
heading_bins=heading_centers;

pitch_bins=pitch_centers;
roll_bins=roll_centers;
amplitude_bins=amplitude_centers;



num_combinations = numel(sensor_depths_bins) * ...
                   numel(water_depth_bins)   * ...
                   numel(distance_bins)      * ...
                   numel(porp_depth_bins)    * ...
                   numel(ici_bins)           * ...
                   numel(time_bins)          * ...
                   numel(heading_bins)           * ...
                   numel(pitch_bins)         * ...
                   numel(roll_bins)          * ...
                   numel(amplitude_bins)          * ...
                   numel(behav_bins);

disp(['Total combinations: ', num2str(num_combinations)]);


[depth_grid, water_depth_grid, dist_grid,porp_grid,ici_grid,time_grid, heading_grid,pitch_grid,roll_grid, amplitude_grid, behav_grid] = ndgrid(sensor_depths_bins, water_depth_bins, distance_bins, porp_depth_bins,ici_bins, time_bins,heading_bins, pitch_bins, roll_bins, amplitude_bins, behav_bins);

all_combinations = [depth_grid(:), water_depth_grid(:), dist_grid(:),porp_grid(:), ici_grid(:), time_grid(:), heading_grid(:),pitch_grid(:), roll_grid(:), amplitude_grid(:),behav_grid(:)];



% Size of each bin set
n1 = numel(sensor_depths_bins);
n2 = numel(water_depth_bins);
n3 = numel(distance_bins);
n4 = numel(porp_depth_bins);
n5 = numel(ici_bins);
n6 = numel(time_bins);
n7 = numel(heading_bins);
n8 = numel(pitch_bins);
n9 = numel(roll_bins);
n10 = numel(amplitude_bins);
n11 = numel(behav_bins);


% Precomputed strides
s2 = n1;
s3 = n1 * n2;
s4 = n1 * n2 * n3;
s5 = n1 * n2 * n3 * n4;
s6 = n1 * n2 * n3 * n4*n5;
s7 = n1 * n2 * n3 * n4 * n5 * n6;
s8 = n1 * n2 * n3 * n4 * n5 * n6 * n7;
s9 = n1 * n2 * n3 * n4 * n5 * n6 * n7 * n8;
s10 = n1 * n2 * n3 * n4 * n5 * n6 * n7 * n8 * n9;
s11 = n1 * n2 * n3 * n4 * n5 * n6 * n7 * n8 * n9*n10;




counts = zeros(size(all_combinations, 1), 1);  
total_iterations = length(hydro_indices);

for k = 1:total_iterations
     if mod(k, floor(total_iterations / 100)) == 0
        fprintf('Progress: %.0f%%\n', (k / total_iterations) * 100);
    end

    i = click_indices(k);  % Click index
    j = hydro_indices(k);  % Sensor index


    dist = distances(k);
    d_bin=discretize(dist,distance_bins);

    if isempty(d_bin)
        continue;
    end

    i1=sensor_depth_bin_idx(j);
    i2=water_depth_bin_idx(j);
    i3=d_bin;
    i4=porp_depth_bin_idx(i);
    i5=ici_bin_ids(i);
    i6=time_of_day_bin_ids(i);
    i7=heading_bin_ids(i);
    i8=pitch_bin_ids(i);
    i9=roll_bin_ids(i);
    i10=amplitude_bin_ids(i);
    i11=behav_bin_idx(i);

    matching_row = i1 + (i2 - 1) * s2 + (i3 - 1) * s3 + (i4 - 1) * s4 + (i5 - 1) * s5+ (i6 - 1) * s6 + (i7 - 1) * s7 + (i8 - 1) * s8 + (i9 - 1) * s9 + (i10 - 1) * s10+ (i11 - 1) * s11;
    if ~isempty(matching_row)
        counts(matching_row) = counts(matching_row) + 1;  % Increment count
    end
end
sum(counts)

disp(length(hydro_indices));


receiver_ids = [siminfo.dettimeseries.recieverid]+1';  % Column vector of all receiver IDs
valid_ids = depthIDs2(:,1);  % these are the valid receiver IDs
[is_valid, ~] = ismember(receiver_ids, valid_ids);
siminfo.dettimeseries = siminfo.dettimeseries(is_valid);

% Build map: sensor_id to row number in depthIDs2
valid_sensor_ids = depthIDs2(:,1);
sensor_id_to_row = containers.Map(valid_sensor_ids, 1:length(valid_sensor_ids));
counts2 = zeros(size(all_combinations, 1), 1);  % To store the count for each combination

total_clicks = 0;

% Loop over each detected click timeseries in siminfo.dettimeseries
for det_idx = 1:length(siminfo.dettimeseries)
    detimes = siminfo.dettimeseries(det_idx).clktimes;  % Get the detected clicks
    sensor_id = siminfo.dettimeseries(det_idx).recieverid;  % Get sensor IDs for this timeseries
    row_sensor = sensor_id_to_row(sensor_id+1); %map the row number among valid sensors for this sensor id
    num_clicks = size(detimes, 1);

    for click_idx = 1:num_clicks

        clk_id=detimes(click_idx,5);
        dist = distance_sparse(clk_id + 1, row_sensor);
        d_bin=discretize(dist,distance_bins);

        if isempty(d_bin)
            continue;
        end

        i1=sensor_depth_bin_idx(row_sensor);
        i2=water_depth_bin_idx(row_sensor);
        i3=d_bin;
        i4=porp_depth_bin_idx(clk_id+1);
        i5=ici_bin_ids(clk_id+1);
        i6=time_of_day_bin_ids(clk_id+1);
        i7=heading_bin_ids(clk_id+1);
        i8=pitch_bin_ids(clk_id+1);
        i9=roll_bin_ids(clk_id+1);
        i10=amplitude_bin_ids(clk_id+1);
        i11=behav_bin_idx(clk_id+1);

        matching_row = i1 + (i2 - 1) * s2 + (i3 - 1) * s3 + (i4 - 1) * s4 + (i5 - 1) * s5+ (i6 - 1) * s6 + (i7 - 1) * s7 + (i8 - 1) * s8 + (i9 - 1) * s9 + (i10 - 1) * s10+ (i11 - 1) * s11;

        if ~isempty(matching_row)
            counts2(matching_row) = counts2(matching_row) + 1;  
        end
        total_clicks = total_clicks + 1;
    end

    if mod(det_idx, floor(length(siminfo.dettimeseries) / 10)) == 0
        fprintf('Processed %d/%d detection timeseries. Total clicks processed: %d\n', ...
                det_idx, length(siminfo.dettimeseries), total_clicks);
    end
end



% CHECK THAT TOTAL CLICK SENSOR COMBINATIONS MATCH
valid_idx = counts ~= 0;

filtered_combinations = all_combinations(valid_idx, :);
filtered_counts       = counts(valid_idx);
filtered_counts2      = counts2(valid_idx);

filteredDataClicks = [filtered_combinations, filtered_counts, filtered_counts2];


filteredDataClicks(:,14)=filteredDataClicks(:,13)./filteredDataClicks(:,12);
sum(counts2)
sum(filteredDataClicks(:,13))


% CHECK THAT TOTAL CLICK DETECTIONS MATCH BETWEEN RAW DATA AND CLICKS IN
% DATASET

total_clicks = 0;

for i = 1:length(siminfo.dettimeseries)
    total_clicks = total_clicks + size(siminfo.dettimeseries(i).clktimes, 1);
end
disp(total_clicks);


% CHECK FOR PROBABILITIES ABOVE 1 (sanity check)

problem_rows = filteredDataClicks(filteredDataClicks(:,14) > 1, :);
disp(problem_rows);



X = filteredDataClicks;

distCol  = 3;
stateCol = 11;
count1   = 12;
count2   = 13;

G = X(:, [distCol stateCol]);

[uniqueGroups, ~, idx] = unique(G, 'rows');

sumCol12 = accumarray(idx, X(:, count1), [], @sum);

sumCol13 = accumarray(idx, X(:, count2), [], @sum);

agg = [uniqueGroups sumCol12 sumCol13];



A = agg;

A = A(A(:,2) ~= 4, :);
state = A(:,2);
avail = A(:,3);
actual = A(:,4);

uniqueStates = unique(state);

sumAvail = zeros(size(uniqueStates));
sumActual = zeros(size(uniqueStates));
pState = zeros(size(uniqueStates));

for i = 1:length(uniqueStates)
    s = uniqueStates(i);

    idx = state == s;

    sumAvail(i) = sum(avail(idx));
    sumActual(i) = sum(actual(idx));

    pState(i) = sumActual(i) / sumAvail(i);
end

stateSummary = [uniqueStates, sumAvail, sumActual, pState];
stateSummary = stateSummary(stateSummary(:,1) < 4, :);


end