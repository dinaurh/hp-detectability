
function [stateSummarySEC, X] = getProbsSec(SimOutputPath, latlonlims, bathydata, HMMdata,trainfilter)

%%%%%%%%%%%%%%%%%%% LOAD EXAMPLE TAG STRUCTURE AND SET PATHS
train_filtering=trainfilter; 

load(SimOutputPath);

dirPath = HMMdata; %Path to HMM classification data



%%%%%%%%%%%%%%%%%%% CLICK TRAIN SETTINGS

max_increase = 0.5; % proportional increase/decrease in ICI between 2 ICIs
max_decrease = 0.5;
max_ici2=0.250; %max ICI in a train 
min_clicks=5;


tagid=tagdata.tagid;
clk_trains=tagdata.clicks;

% Behavioural State data 
filename = ['HMMdata_' tagid '_alldives_withBS.txt'];
fullFilePath = fullfile(dirPath, filename);

%%%%%%%%%%%%%%%%%%% TRAIN FILTERING
if train_filtering == 1
for detectorIndex = 1:length(siminfo.dettimeseries)

    clktimes = siminfo.dettimeseries(detectorIndex).clktimes;

    clktimes_with_train = detect_click_trains(clktimes, 0.001,max_ici2,max_increase, max_decrease,min_clicks);

    siminfo.dettimeseries(detectorIndex).clktimes = clktimes_with_train;  % Update with new column
end
x = 6;  % Click train column

for i = 1:length(siminfo.dettimeseries)
    clk_data = siminfo.dettimeseries(i).clktimes;

    valid_rows = clk_data(:, x) ~= 0; % Rows with click trains


    siminfo.dettimeseries(i).clktimes = clk_data(valid_rows, :); % Keep only click train clicks
end
keep_idx = true(1, length(siminfo.dettimeseries));

for i = 1:length(siminfo.dettimeseries)
    clk_data = siminfo.dettimeseries(i).clktimes;

    if size(clk_data, 2) >= 6
        clk_data(:, 6) = [];
    end

    clk_data(~any(clk_data, 2), :) = []; % Remove empty rows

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



%%%%% MATCH LOCATIONS FROM TRACKDATA FOR EACH CLICK IN TOTAL CLICK TRAINS
%%%%% STRUCTURE AND CONVERT POSITIONS INTO NE


track_depths = tagdata.trackdata(:, 4);     % Depth
[ track_xy ] = latLong2Northings( tagdata.trackdata(:, [2, 3]), siminfo.reflatlong);

idx = knnsearch(tagdata.trackdata(:, 1), clk_trains(:,1));

% Extract the matched data using the indices
eastclk = track_xy(idx, 1);
northclk = track_xy(idx, 2);
matched_depths = tagdata.trackdata(idx, 4);

% Combine matched data with original clk_trains
clk_trains_with_location = [clk_trains, eastclk, northclk, matched_depths];





%%%%%%%%%%%%%%%%%%%%%% GET AVERAGE POSITIONS FOR EVERY SNAPSHOT
snapshotLength = 1;

% Extract the start and end serial times and convert them to seconds
startTime = (tagdata.tagonoff(1) - datenum('0000-01-01')) * 86400;  % Convert start serial time to seconds
endTime = (tagdata.tagonoff(2) - datenum('0000-01-01')) * 86400;    % Convert end serial time to seconds

snapbins=startTime:snapshotLength:endTime;
snapbinsserial=(tagdata.tagonoff(1)):snapshotLength/86400:(tagdata.tagonoff(2));
snapbinsrelative=snapbins-startTime;
serialTime = clk_trains_with_location(:, 1);  %

binIdx = discretize(tagdata.trackdata(:, 1), snapbinsserial);


% Means
meanE = accumarray(binIdx(~isnan(binIdx)), track_xy(~isnan(binIdx),1), [], @mean, NaN);
meanN = accumarray(binIdx(~isnan(binIdx)), track_xy(~isnan(binIdx),2), [], @mean, NaN);
meanD = accumarray(binIdx(~isnan(binIdx)), track_depths(~isnan(binIdx)), [], @mean, NaN);

averagePositions = [snapbinsrelative(1:end-1)', meanE, meanN, meanD, snapbinsserial(1:end-1)'];

snapshotTimes=snapbinsrelative(1:end-1)';



%%%%%%%%%%%%%%%%%%%%%% INTER CLICK INTERVALS

start_time = tagdata.tagonoff(1);           % Start of tag
snapshot_duration_sec = 1;  
click_times_sec = (tagdata.clicks(:,1) - start_time) * 86400;

ici = diff(click_times_sec);

sec_grid = averagePositions(:,1); % already in seconds

avg_ici = nan(size(sec_grid));

for k = 1:length(ici)
    t_start = click_times_sec(k);
    t_end   = click_times_sec(k+1);

    idx = sec_grid >= t_start & sec_grid < t_end;

    avg_ici(idx) = ici(k);
end

avg_ici(sec_grid >= click_times_sec(end)) = ici(end);

first_click_time = click_times_sec(1);

pre_idx = isnan(avg_ici) & (sec_grid < first_click_time);

avg_ici(pre_idx) = first_click_time - sec_grid(pre_idx);


%%%%%%%%%%%%%%%%%%%%%% DAY OR NIGHT

time_of_day_hours = mod(averagePositions(:,5), 1) * 24;

sunrise = 8 + 6/60;
sunset  = 15 + 48/60;

   
time_of_day_bin_ids = ones(size(time_of_day_hours)); % 1 = night
time_of_day_bin_ids(time_of_day_hours >= sunrise & ...
                    time_of_day_hours <  sunset) = 2; % 2 = day
time_bins = [1 2];   % two bins: night / day




%%%%%%%%%%%%%%%%%%%%%% CIRCULAR VARIANCE OF ROLL PITCH HEADING


orientation_times = tagdata.orientation(:,1);

pitch   = tagdata.orientation(:,3);
roll    = tagdata.orientation(:,4);
heading = tagdata.orientation(:,2);

% Convert to second bins (not minutes despite variable name)
time_idx = floor(orientation_times * 86400);

% Convert to group indices
[unique_times, ~, groupID] = unique(time_idx);

% Compute circular variance using accumarray
pitch_circular_variance = 1 - abs(accumarray(groupID, exp(1i*pitch), [], @mean));
roll_circular_variance  = 1 - abs(accumarray(groupID, exp(1i*roll), [], @mean));
heading_circular_variance = 1 - abs(accumarray(groupID, exp(1i*heading), [], @mean));
minute_indices2 = averagePositions(:,1)+1;
pitch_circular_variance = pitch_circular_variance(minute_indices2);
roll_circular_variance = roll_circular_variance(minute_indices2);
heading_circular_variance = heading_circular_variance(minute_indices2);


%%%%%%%%%%%%%%%%%%%%%% CLICK LEVEL AVERAGES 

clicking_times=clk_trains_with_location(:,1);
elapsed_seconds = (clicking_times - start_time) * 86400;
minute_indices = floor(elapsed_seconds / snapshot_duration_sec);
max_minute = max(minute_indices);
num_minutes = max_minute + 1;
amplitudes=0.8866*(clk_trains_with_location(:,8)+174)+41.2728;
avg_relative_amplitude = accumarray(minute_indices + 1, amplitudes, [num_minutes, 1], @mean, 0);
minute_indices2 = averagePositions(:,1)+1;
neededLength = size(averagePositions, 1);

if length(avg_relative_amplitude) < neededLength
    avg_relative_amplitude(end+1:neededLength) = 0;
end
avg_relative_amplitude = avg_relative_amplitude(minute_indices2);
avg_relative_amplitude = fillmissing(avg_relative_amplitude, 'linear');


%%%%%%%%%%%%%%%%%%%%%% BEHAVIOURAL STATES


data = readtable(fullFilePath);
divetimes=data.StartCue;
diveserial=738486.537962963+divetimes/86400;
diveend=data.EndCue;
diveends=738486.537962963+diveend/86400;
click_times = averagePositions(:,5);
behavstate = ones(size(click_times)) * 4;

% Loop over each dive interval
for j = 1:length(diveserial)
    % Logical index of clicks within this dive
    in_dive = click_times >= diveserial(j) & click_times <= diveends(j);
    
    % Assign corresponding behavioral state
    behavstate(in_dive) = data.bd(j);
end

behav_edges = [0,1,2, 3, 4,5];
behav_state_bin = discretize(behavstate, behav_edges);
behav_centers = [0,1,2, 3, 4];


%%%%%%%%%%%%%%%%%%% FIGURE OUT WATER DEPTH AT HYDROPHONES AND CREATE A
%%%%%%%%%%%%%%%%%%% COLUMN OF WATER DEPTHS FOR EACH SENSOR 


%[bathy, latlonlims] = getbathydata2(drtrack, bathyfolder); 
load(bathydata);
load(latlonlims);

[meshdata] = calcBathSurface2( latlonlims(2), latlonlims(1), latlonlims(4), latlonlims(3), bathy, 0.001);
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



 %%%%%%%%%%%%%%%%%%%%%% HYDROPHONE DEPTHS

nHydros = numel(siminfo.hydrophonearray(:,1));

depth_hydrophones = zeros(size(siminfo.hydrophonearray(:,1)));

for i = 1:nHydros
    north_h = siminfo.hydrophonearray(i,1);
    east_h = siminfo.hydrophonearray(i,2);

    dist = sqrt((easting_grid - north_h).^2 + (northing_grid - east_h).^2);
    
    validMask = ~isnan(meshdata.z);
    dist(~validMask) = inf;  

    [~, idx] = min(dist(:));
    [row, col] = ind2sub(size(dist), idx);
    
    depth_hydrophones(i) = meshdata.z(row, col);
end




%%%%%%%%%%%%%% REMOVE HYDROPHONES LOWER THAN WATER DEPTH
sensor_depths = siminfo.hydrophonearray(:, 3);

id_column_1 = (1:length(sensor_depths))';
id_column_0 = (0:length(sensor_depths)-1)';

 depthIDs = [id_column_1, sensor_depths, depth_hydrophones, id_column_0];

valid_rows = sensor_depths >= depth_hydrophones;
depth_hydrophones=depth_hydrophones(valid_rows);
depthIDs2 = depthIDs(valid_rows, :);

northings=siminfo.hydrophonearray(valid_rows,1);
eastings=siminfo.hydrophonearray(valid_rows,2);


%%%%%%% BINNING SENSOR DEPTHS

global_bin_edges = [0, -20, -40, -80, -120, -160, -220];  % must be increasing for discretize

global_bin_edges = sort(global_bin_edges);  % Ensure monotonic increasing for discretize

sensor_depths = depthIDs2(:,2);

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

sensor_depth_bin_idx = discretize(depthIDs2(:,2), sensor_depths_bins);



%%%%%%% BINNING WATER DEPTHS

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

start_idx = max(in_range_idx(1) - 1, 1);  % one before min
end_idx   = min(in_range_idx(end) + 1, length(global_bins));  % one after max

water_depth_bins = global_bins(start_idx:end_idx);



%%%%%%% DISTANCE BINS


distance_bin_size = 100;  
distance_bins = 0:distance_bin_size:1200;  



%%%%%%% BINNING PORPOISE DEPTHS


porpdepths = averagePositions(:,4);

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



%%%%%%% BINNING ICIs

ici=avg_ici;

small_bins = [0, 0.1,0.5];

ici_medium_size = 5;
medium_bins = 0.5 + ici_medium_size : ici_medium_size : 20;
large_bins = [60,inf];

ici_bins = unique([small_bins, medium_bins, large_bins]);

ici_bin_ids = discretize(ici, ici_bins);



%%%%%%% BINNING CIRCVARs


matched_pitch_variance=pitch_circular_variance;
matched_roll_variance=roll_circular_variance  ;
matched_heading_variance=heading_circular_variance  ;


roll_step = 0.5;
pitch_step = 0.5;
heading_step = 0.5;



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




%%%%%%% SOURCE LEVEL BINNNING


relative_amplitude=avg_relative_amplitude;
amp_step_size = 20;

min_amp = min(amplitudes);
max_amp = max(relative_amplitude);

bin_min = floor(min_amp / amp_step_size) * amp_step_size;  % Nearest lower bin edge
if max_amp <= 0
    bin_max = 0;  % Set max bin to 0, no need for bins above it
else
    bin_max = ceil(max_amp / amp_step_size) * amp_step_size;   % Nearest upper bin edge
end

amplitude_bins = [0,bin_min:amp_step_size:bin_max];


amplitude_bin_ids = discretize(relative_amplitude, amplitude_bins);





%%%%%%%%%%%%%%%% COMPUTE DISTANCES BETWEEN EVERY CLICK SENSOR PAIR 


num_clicks = size(averagePositions, 1);
num_snaps = max(averagePositions(:,1)+1);

num_hydrophones = length(northings);

% distance_matrix = NaN(num_clicks, num_hydrophones);

click_north = averagePositions(:, 2);
click_east = averagePositions(:, 3);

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
            click_indices(end+1, 1) = snapshotTimes(i)+1;
            hydro_indices(end+1, 1) = j;
            distances(end+1, 1) = dist;
        end
    end
    if mod(i, 1000) == 0
        fprintf('\r%d / %d clicks computed...', i, num_clicks);
    end
end

disp('Done computing per-click distances.');

distance_sparse = sparse(click_indices, hydro_indices, distances, num_snaps, num_hydrophones);






%%%%%%%%%%%%%%%%%%%%%%%%%% COUNT CLICKS BASED ON DISTANCE WATER DEPTH
%%%%%%%%%%%%%%%%%%%%%%%%%% SENSOR DEPTH DISTANCE TIME OF DAY 

porp_depth_bins = sort(porp_depth_bins);
water_depth_bins = sort(water_depth_bins);
distance_bins = sort(distance_bins);
sensor_depths_bins = sort(sensor_depths_bins);

porp_depth_bin_idx = discretize(porpdepths, porp_depth_bins);
water_depth_bin_idx = discretize(depth_hydrophones, water_depth_bins);

sensor_depth_centers   = (sensor_depths_bins(1:end-1) + sensor_depths_bins(2:end)) / 2;
water_depth_centers    = (water_depth_bins(1:end-1) + water_depth_bins(2:end)) / 2;
distance_centers       = (distance_bins(1:end-1) + distance_bins(2:end)) / 2;
porp_depth_centers     = (porp_depth_bins(1:end-1) + porp_depth_bins(2:end)) / 2;
ici_centers            = (ici_bins(1:end-1) + ici_bins(2:end)) / 2;
ici_centers(end) = 60;

    time_centers=time_bins;
pitch_centers          = (pitch_bins(1:end-1) + pitch_bins(2:end)) / 2;
heading_centers          = (heading_bins(1:end-1) + heading_bins(2:end)) / 2;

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
                   numel(behav_centers);


disp(['Total combinations: ', num2str(num_combinations)]);

[depth_grid, water_depth_grid, dist_grid,porp_grid,ici_grid,time_grid, heading_grid,pitch_grid,roll_grid, amplitude_grid,behav_grid] = ndgrid(sensor_depths_bins, water_depth_bins, distance_bins, porp_depth_bins,ici_bins, time_bins,heading_bins, pitch_bins, roll_bins, amplitude_bins,behav_centers);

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

max_snapshot = max(averagePositions(:,1));
all_snapshots = (0:max_snapshot)';

% Use ismember to find row index in averagePositions
[is_match, row_in_avg] = ismember(all_snapshots, averagePositions(:,1), 'legacy');



counts = zeros(size(all_combinations, 1), 1);  
% [row_idx, col_idx, dist_vals] = find(distance_sparse);  % Automatically excludes zeros (missing distances)
total_iterations = length(hydro_indices);
for k = 1:total_iterations
     if mod(k, floor(total_iterations / 100)) == 0
        fprintf('Progress: %.0f%%\n', (k / total_iterations) * 100);
    end

    i = click_indices(k);  % Click index
    j = hydro_indices(k);  % Sensor index
    snap=row_in_avg(i);
    dist = distances(k);
    d_bin=discretize(dist,distance_bins);

    if isempty(d_bin)
        continue;
    end

    i1=sensor_depth_bin_idx(j);
    i2=water_depth_bin_idx(j);
    i3=d_bin;
    i4=porp_depth_bin_idx(snap);
    i5=ici_bin_ids(snap);
    i6=time_of_day_bin_ids(snap);
    i7=heading_bin_ids(snap);
    i8=pitch_bin_ids(snap);
    i9=roll_bin_ids(snap);
    i10=amplitude_bin_ids(snap);
    i11=behav_state_bin(snap);



    matching_row = i1 + (i2 - 1) * s2 + (i3 - 1) * s3 + (i4 - 1) * s4 + (i5 - 1) * s5+ (i6 - 1) * s6 + (i7 - 1) * s7 + (i8 - 1) * s8 + (i9 - 1) * s9 + (i10 - 1) * s10+ (i11 - 1) * s11;




    if ~isempty(matching_row)
        counts(matching_row) = counts(matching_row) + 1;  % Increment count
    end
end
sum(counts)
disp(length(hydro_indices));





%%%%%%%%%%%% DETECTION POSITIVE SNAPS

sim_start_time = tagdata.tagonoff(1);  % Simulation start in serial time

num_sensors = length(siminfo.dettimeseries);

for k = 1:num_sensors
    detimes = siminfo.dettimeseries(k).clktimes;

    if isempty(detimes)
        continue;
    end

    % Get click IDs from column 5
    click_ids = detimes(:, 5);

    % Get MATLAB serial time for each click
    click_serial_times = clk_trains_with_location(click_ids + 1, 1);

    % Convert to seconds since simulation start
    click_seconds = (click_serial_times - sim_start_time) * 86400;  % 86400 sec in a day

    % Convert to snapshot/minute indices
    click_minutes = floor(click_seconds / snapshot_duration_sec);

    % Store in column 6
    detimes(:, 6) = click_minutes;

    % Keep only the first row per minute
    [~, first_idx] = unique(click_minutes, 'first');
    detimes_filtered = detimes(first_idx, :);

    % Save back to structure
    siminfo.dettimeseries(k).clktimes = detimes_filtered;
end



%%%%%%%%%%%% COUNT MINUTES FOR EACH CONDITION
% filter out any sensors where water depth is higher than sensor depth
receiver_ids = [siminfo.dettimeseries.recieverid]+1';  % Column vector of all receiver IDs
valid_ids = depthIDs2(:,1);  % these are the valid receiver IDs
[is_valid, ~] = ismember(receiver_ids, valid_ids);
siminfo.dettimeseries = siminfo.dettimeseries(is_valid);

% Build map: sensor_id -> row number in depthIDs2
valid_sensor_ids = depthIDs2(:,1);
sensor_id_to_row = containers.Map(valid_sensor_ids, 1:length(valid_sensor_ids));

% Initialize the counts array
counts2 = zeros(size(all_combinations, 1), 1);  % To store the count for each combination

% Track progress for detected clicks
total_clicks = 0;

 for det_idx = 1:length(siminfo.dettimeseries)
    detimes = siminfo.dettimeseries(det_idx).clktimes;  % Get the detected clicks
    sensor_id = siminfo.dettimeseries(det_idx).recieverid;  % Get sensor IDs for this timeseries
    row_sensor = sensor_id_to_row(sensor_id+1); %map the row number among valid sensors for this sensor id



    num_clicks = size(detimes, 1);
    for click_idx = 1:num_clicks

        clk_id=detimes(click_idx,6);
        snap=row_in_avg(clk_id+1);


        dist=distance_sparse(clk_id+1, row_sensor); 

        d_bin=discretize(dist,distance_bins);

        if isempty(d_bin)
            continue;
        end



        i1=sensor_depth_bin_idx(row_sensor);
        i2=water_depth_bin_idx(row_sensor);
        i3=d_bin;
        i4=porp_depth_bin_idx(snap);
        i5=ici_bin_ids(snap);
        i6=time_of_day_bin_ids(snap);
        i7=heading_bin_ids(snap);
        i8=pitch_bin_ids(snap);
        i9=roll_bin_ids(snap);
        i10=amplitude_bin_ids(snap);
        i11=behav_state_bin(snap);



        matching_row = i1 + (i2 - 1) * s2 + (i3 - 1) * s3 + (i4 - 1) * s4 + (i5 - 1) * s5+ (i6 - 1) * s6 + (i7 - 1) * s7 + (i8 - 1) * s8 + (i9 - 1) * s9 + (i10 - 1) * s10+ (i11 - 1) * s11;


        % increment the count for the matching combin^    ation
        if ~isempty(matching_row)
            counts2(matching_row) = counts2(matching_row) + 1;  
        end

        % Increment the total_clicks counter for progress tracking
        total_clicks = total_clicks + 1;
    end

    if mod(det_idx, floor(length(siminfo.dettimeseries) / 10)) == 0
        fprintf('Processed %d/%d detection timeseries. Total clicks processed: %d\n', ...
                det_idx, length(siminfo.dettimeseries), total_clicks);
    end
end

valid_idx = counts ~= 0;

filtered_combinations = all_combinations(valid_idx, :);
filtered_counts       = counts(valid_idx);
filtered_counts2      = counts2(valid_idx);

filteredDataClicks = [filtered_combinations, filtered_counts, filtered_counts2];


filteredDataClicks(:,14)=filteredDataClicks(:,13)./filteredDataClicks(:,12);
sum(counts2)
sum(filteredDataClicks(:,13))
total_clicks = 0;
for i = 1:length(siminfo.dettimeseries)
    total_clicks = total_clicks + size(siminfo.dettimeseries(i).clktimes, 1);
end
disp(total_clicks);

problem_rows = filteredDataClicks(filteredDataClicks(:,14) > 1, :);
disp(problem_rows)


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

stateSummarySEC = [uniqueStates, sumAvail, sumActual, pState];
stateSummarySEC = stateSummarySEC(stateSummarySEC(:,1) < 4, :);


end