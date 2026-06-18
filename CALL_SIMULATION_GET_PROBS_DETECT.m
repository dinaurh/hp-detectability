
%This script calls the JAVA simulation using a preprocessed 12-hr subset
%example tagdata from deployment hp21_330a if runsim is set to 1. If runsim is not set to 1, 
%the simulation output ExampleOutput.mat included in this example on the tagdata included is
%loaded in for further processing steps. The number of available and
%detected detection units is calculated to then obtained probabilities of
%detection and make plots illustrating behavioural differences in
%detectability and detection units.
%Required toolboxes: Statistics and Machine Learning Toolbox, Text
%Analytics Toolbox. The script sets the directory in the folder in which it
%is located - make sure all functions and data are located in this same
%folder. 

runsim=0; %Set to 1 if you want to run the simulation yourself, or to 0 to use provided outputs
trainfilter=0; % Set to 1 if you want to get click-train-classified results


required = {
    'Statistics and Machine Learning Toolbox'
    'Text Analytics Toolbox'
};

installed = {ver().Name};

missing = required(~ismember(required, installed));

if ~isempty(missing)
    warning(['Missing toolbox(es): ' strjoin(missing, ', ') newline ...
             'Install them from MATLAB Add-On Explorer or contact your MATLAB administrator.']);
end




% Get the full path of the currently open script
thisFile = matlab.desktop.editor.getActiveFilename;

if isempty(thisFile)
    error('Save the script and run it from the Editor, not the Command Window.')
end

baseDir = fileparts(thisFile);

% Add this folder and all subfolders to the MATLAB path
addpath(genpath(baseDir))
if runsim==1
    load('tagdataminimum12.mat'); %Load the tag data structure

[probdetsettings] = probtracksettings(); % Set simulation settings
probdetsettings.gridSpacing=500; % Sensor grid spacing
probdetsettings.maxrange=1200; % Range to which clicks are max detectable

buzzici = 0.016; %the cutoff of the ici in seconds.
%detect click trains and remove buzzes
tagdata = detclktrain(tagdata, buzzici);

%set the beam profile
type = 'porp_measured';
[ Xq,Yq,dBq, braw] = create_beam_profile(type);
tagdata.beamprofile  = braw;
tagdata.tagstart=tagdata.tagonoff(1,1);
% run he simualtion
[probdet, ~, siminfo] = simprobdettrackj(tagdata, probdetsettings,  'SaveTimeSeries' ,true);

save('OwnSimOutput.mat');

load('OwnSimOutput.mat');
SimOutputPath = fullfile(baseDir, 'OwnSimOutput.mat');

else
SimOutputPath = fullfile(baseDir, 'ExampleOutput.mat');
%load(SimOutputPath);
load('ExampleOutput.mat', 'probdetsettings')
end




bathydata     = fullfile(baseDir, 'bathy.mat');
latlonlims    = fullfile(baseDir, 'latlonlims.mat');
HMMdata       = fullfile(baseDir, 'Classification');



[states, dataClk] = getProbsClk(SimOutputPath, latlonlims, bathydata, HMMdata,trainfilter);
[statesSEC, dataSEC] = getProbsSec(SimOutputPath, latlonlims, bathydata, HMMdata,trainfilter);
[statesMIN, dataMIN] = getProbsMin(SimOutputPath, latlonlims, bathydata, HMMdata,trainfilter);
vals = [0.5 1.5 2.5];
close all
statesMIN(ismember(statesMIN(:,1), vals), :) = [];

dataMIN(ismember(dataMIN(:,11), vals), :) = [];

figure;
hold on;

% Offsets for each dataset so bars don’t overlap completely
offset = 0.2;

bar(states(:,1) - offset, states(:,4), 0.2, 'FaceColor', [0 0.4470 0.7410]);
bar(statesSEC(:,1), statesSEC(:,4), 0.2, 'FaceColor', [0.8500 0.3250 0.0980]);
bar(statesMIN(:,1) + offset, statesMIN(:,4), 0.2, 'FaceColor', [0.9290 0.6940 0.1250]);

xlabel('Behavioral State');
ylabel('Probability of Detection');
title('Detection Probability by Behavioral State');

xticks(0:3);
xticklabels({'Inter-breath-interval', 'Pelagic feeding', 'Non-feeding', 'Benthic feeding'});

legend({'Click-by-click', 'Positive Seconds', 'Positive Minutes'}, 'Location', 'best');
grid on;

% OVERALL DETECTION PROBS
overall_states    = sum(states(:,3))    / sum(states(:,2));
overall_statesSEC = sum(statesSEC(:,3)) / sum(statesSEC(:,2));
overall_statesMIN = sum(statesMIN(:,3)) / sum(statesMIN(:,2));


text_str = sprintf('Overall P(det):\nClick: %.2f\nSeconds: %.2f\nMinutes: %.2f', ...
    overall_states, overall_statesSEC, overall_statesMIN);

x_lim = xlim;
y_lim = ylim;
text(x_lim(2), y_lim(2), text_str, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
    'FontSize', 10, 'BackgroundColor', 'white', 'EdgeColor', 'black');

hold off;


figure;
hold on;

y_click  = 3;  
y_sec    = 2;  
y_min    = 1;  

state_colors = [0 0.4470 0.7410;   
                0.8500 0.3250 0.0980; 
                0.9290 0.6940 0.1250; 
                0.4940 0.1840 0.5560]; 

p_click  = states(:,4);
p_sec    = statesSEC(:,4);
p_min    = statesMIN(:,4);

ref_click = p_click(states(:,1)==2);
ref_sec   = p_sec(statesSEC(:,1)==2);
ref_min   = p_min(statesMIN(:,1)==2);

ratio_click = p_click / ref_click;
ratio_sec   = p_sec   / ref_sec;
ratio_min   = p_min   / ref_min;

h = gobjects(4,1);  % preallocate handles

for s = 0:3
    % Click
    idx = states(:,1)==s;
    h(s+1) = plot(ratio_click(idx), y_click*ones(sum(idx),1), 'o', ...
        'MarkerFaceColor', state_colors(s+1,:), 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
    
    % Seconds
    idx = statesSEC(:,1)==s;
    plot(ratio_sec(idx), y_sec*ones(sum(idx),1), 'o', ...
        'MarkerFaceColor', state_colors(s+1,:), 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
    
    % Minutes
    idx = statesMIN(:,1)==s;
    plot(ratio_min(idx), y_min*ones(sum(idx),1), 'o', ...
        'MarkerFaceColor', state_colors(s+1,:), 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
end

xline(1, '--k', 'LineWidth', 1);

xlabel('Ratio to State 2 Probability');
yticks([y_min y_sec y_click]);
yticklabels({'Positive Minutes','Positive Seconds','Click-by-click'});
ylabel('Dataset');
title('Probability Ratios Relative to Behavioral State 2');

legend(h, {'Inter-breath-interval','Pelagic feeding','Non-feeding','Benthic feeding'}, 'Location', 'best');
grid on;
hold off;




datasets = {states, statesSEC, statesMIN};
dataset_names = {'Click-by-click', 'Positive Seconds', 'Positive Minutes'};

behLabels = { ...
    'Inter-breath-interval', ...
    'Pelagic feeding', ...
    'Non-feeding', ...
    'Benthic feeding'};

max_radius = probdetsettings.maxrange; % max radius for scaling
scale_radii = [50, 100, 200]; % reference circles

figure;

for i = 1:3
    data = datasets{i};
    
    unique_states = unique(data(:,1));
    n_states = length(unique_states);
    

    base_colors = [0 0.4470 0.7410;    
                   0.8500 0.3250 0.0980;
                   0.9290 0.6940 0.1250;
                   0.4940 0.1840 0.5560];
    state_colors = repmat(base_colors, ceil(n_states/4), 1);
    
    % Compute radii and angular widths
    radii = zeros(1, n_states);
    angles = zeros(1, n_states);
    total_time = sum(data(:,2));
    
    for s = 1:n_states
        idx = data(:,1) == unique_states(s);
        if any(idx)
            prob_det = mean(data(idx,4));
        else
            prob_det = 0;
        end
        radii(s) = sqrt(prob_det * max_radius^2);
        angles(s) = sum(data(idx,2)) / total_time * 2*pi;
    end
    
    % Plot slices
    subplot(1,3,i);
    hold on;
    theta_start = 0;
    
    for s = 1:n_states
        theta = linspace(theta_start, theta_start + angles(s), 50);
        r = radii(s)*ones(size(theta));
        [x, y] = pol2cart(theta, r);
        x = [0 x]; y = [0 y];
        patch(x, y, state_colors(s,:), 'EdgeColor','k');
        theta_start = theta_start + angles(s);
    end
    
    % Add radial scale circles
    theta_full = linspace(0, 2*pi, 100);
    for sr = scale_radii
        [x_circ, y_circ] = pol2cart(theta_full, sr);
        plot(x_circ, y_circ, '--k');
        text(sr, 0, sprintf('%dm', sr), 'HorizontalAlignment','left', 'VerticalAlignment','bottom', 'FontSize',8);
    end
    
    axis equal;
    axis off;
    title(dataset_names{i});
    
    % Label legend with behaviour names instead of numbers
    state_labels = behLabels(unique_states+1);  
    legend(state_labels, 'Location', 'bestoutside');
end



datasets   = {dataClk, dataSEC, dataMIN};
titlesTxt  = {'Click-by-click', 'Positive Seconds', 'Positive Minutes'};
behStates  = 0:3;
colors     = lines(numel(behStates));

behLabels = { ...
    'Inter-breath-interval', ...
    'Pelagic feeding', ...
    'Non-feeding', ...
    'Benthic feeding'};

figure;

for d = 1:3
    data = datasets{d};

    dist = data(:,3);
    beh  = data(:,11);
    emit = data(:,12);
    det  = data(:,13);

    subplot(1,3,d); hold on;

    for b = 1:numel(behStates)
        bs = behStates(b);

        idx = beh == bs;

        [dist_u,~,ic] = unique(dist(idx));
        emit_sum = accumarray(ic, emit(idx), [], @sum);
        det_sum  = accumarray(ic, det(idx),  [], @sum);

        P = det_sum ./ emit_sum;

        plot(dist_u, P, '-o', ...
            'Color', colors(b,:), ...
            'LineWidth', 1.5, ...
            'DisplayName', behLabels{b});
    end

    title(titlesTxt{d});
    xlabel('Distance');
    ylabel('P (Detected / Emitted)');
    legend('Location','best');
    grid on;
end

datasets   = {dataClk, dataSEC, dataMIN};
titlesTxt  = {'Click-by-click', 'Positive Seconds', 'Positive Minutes'};
behStates  = 0:3;
colors     = lines(numel(behStates));

behLabels = { ...
    'Inter-breath-interval', ...
    'Pelagic feeding', ...
    'Non-feeding', ...
    'Benthic feeding'};

binWidth = 100; 

figure;

for d = 1:3
    data = datasets{d};

    dist   = data(:,3);    % raw distances from dataset
    beh    = data(:,11);   % behavioural state
    emit   = data(:,12);   % emitted clicks
    det    = data(:,13);    % detected clicks

    subplot(1,3,d); hold on;

    for b = 1:numel(behStates)
        bs = behStates(b);

        idx = beh == bs;

        [dist_u,~,ic] = unique(dist(idx));
        emit_sum = accumarray(ic, emit(idx), [], @sum);
        det_sum  = accumarray(ic, det(idx),  [], @sum);

        P_bin = det_sum ./ emit_sum;

        r_in  = dist_u - binWidth/2;  % inner edge of the 100m bin
        r_out = dist_u + binWidth/2;  % outer edge of the 100m bin
        annulus_area = pi * (r_out.^2 - r_in.^2);

        P_weighted = P_bin .* annulus_area;

        plot(dist_u, P_weighted, '-o', ...
            'Color', colors(b,:), ...
            'LineWidth', 1.5, ...
            'DisplayName', behLabels{b});
    end

    title(titlesTxt{d});
    xlabel('Distance (m)');
    ylabel('Area-weighted P (Detected / Emitted × Annulus Area)');
    legend('Location','best');
    grid on;
end


function tagdata = detclktrain(tagdata, buzzici)
% DETCLKTRAIN detects click trains and removes buzzes from a tagdata
% struct.
% TAGDATA = DETCLKTRAIN(TAGDATA, BUZZICI) detects click trains from the
% clicks defined in the TAGDATA struct and removes buzzes defined as click
% trains with an ICI below BUZZICI in seconds. The clicks field in TAGDATA
% is replaced with the processed clicks and the resulting TAGDATA struct
% returned by the function

% IMPORTANT  -must only use the click train clciks otherwise we have loads of false positives.
tagdata.clicks = getclicktraindetection(tagdata.clicks, tagdata.tagid, false);
%get rid if buzz clicks becuase we want only standard echolocation clicks.
ici = clks2ici(tagdata.clicks, tagdata.samplerate);
indexbzz = ici>buzzici;
%3/02/2022 -having the index around this way is really important as it means the
%echo is removed instead of the the main click if it has not been removed.
indexbzz = [indexbzz(1); indexbzz];
% remove the buzzes form the data
tagdata.clicks = tagdata.clicks(indexbzz, :);

%filt some times...
timelims = tagdata.tagonoff;

index = tagdata.clicks(:,1)>timelims(1) & tagdata.clicks(:,1)<timelims(2);
tagdata.clicks =tagdata.clicks(index,:);

index = tagdata.trackdata(:,1)>timelims(1) & tagdata.trackdata(:,1)<timelims(2);
tagdata.trackdata =tagdata.trackdata(index,:);

index = tagdata.orientation(:,1)>timelims(1) & tagdata.orientation(:,1)<timelims(2);
tagdata.orientation =tagdata.orientation(index,:);

end