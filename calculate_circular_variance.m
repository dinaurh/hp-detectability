function [circular_variance_pitch, circular_variance_roll, time_vector,circular_variance_heading] = calculate_circular_variance(orientation_data, window_size)
    % Function to calculate the circular variance for pitch and roll over time.
    % Additionally, returns the corresponding time vector for each circular variance value.
    %
    % Input:
    %   orientation_data - A matrix with time (in serial time, column 1), pitch (column 2), and roll (column 3) in radians.
    %   window_size - The size of the sliding window for calculating the variance.
    %
    % Output:
    %   circular_variance_pitch - A vector of circular variances for pitch over time.
    %   circular_variance_roll - A vector of circular variances for roll over time.
    %   time_vector - A time vector corresponding to the circular variance values.
    
    % Get the number of data points
    num_data_points = size(orientation_data, 1);
    
    % Initialize the result vectors for circular variance of pitch and roll
    circular_variance_pitch = NaN(num_data_points, 1);  % To store pitch variance
    circular_variance_roll = NaN(num_data_points, 1);   % To store roll variance
        circular_variance_heading = NaN(num_data_points, 1);   % To store head variance

    
    time_vector = orientation_data(:, 1);  % MATLAB serial time for each data point
    
    % Loop over the data and calculate the circular variance over the window
    for t = window_size:num_data_points
        pitch_window = orientation_data(t-window_size+1:t, 3);
        roll_window = orientation_data(t-window_size+1:t, 4);
        heading_window = orientation_data(t-window_size+1:t, 2);

        sin_sum_pitch = sum(sin(pitch_window));
        cos_sum_pitch = sum(cos(pitch_window));

        
        % Calculate the sum of sines and cosines for roll
        sin_sum_roll = sum(sin(roll_window));
        cos_sum_roll = sum(cos(roll_window));
                
        sin_sum_heading = sum(sin(heading_window));
        cos_sum_heading = sum(cos(heading_window));
        
        R_pitch = sqrt(sin_sum_pitch^2 + cos_sum_pitch^2);
        R_roll = sqrt(sin_sum_roll^2 + cos_sum_roll^2);
        R_heading = sqrt(sin_sum_heading^2 + cos_sum_heading^2);

        circular_variance_pitch(t) = 1 - (R_pitch / window_size);
        circular_variance_roll(t) = 1 - (R_roll / window_size);
        circular_variance_heading(t) = 1 - (R_heading / window_size);

    end


end
