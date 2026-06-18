function result = detect_click_trains(click_data, min_ici, max_ici, max_increase, max_decrease, min_clicks_in_train)
% Detect click trains from a matrix of click data.
% Column 1 must be time in seconds.
%
% Inputs:
% click_data            - NxM matrix, column 1 is time (seconds), others are metadata
% min_ici               - minimum allowed ICI (default: 0.001s)
% max_ici               - maximum allowed ICI (default: 0.250s)
% max_increase          - maximum allowed ICI increase (default: 0.5 = 50%)
% max_decrease          - maximum allowed ICI decrease (default: 0.5 = 50%)
% min_clicks_in_train   - minimum number of clicks to form a valid train (default: 5)
%
% Output:
% result                - Nx(M+1) matrix, last column is train ID

    if nargin < 6
        min_clicks_in_train = 5;
    end
    if nargin < 5
        max_decrease = 0.5;
    end
    if nargin < 4
        max_increase = 0.5;
    end
    if nargin < 3
        max_ici = 0.25;
    end
    if nargin < 2
        min_ici = 0.001;
    end

    click_data = sortrows(click_data, 1);
    times = click_data(:,1);
    n = length(times);
    train_ids = zeros(n,1);
    
    train_id = 1;
    i = 1;

    while i < n
        current_train = i;
        ici = times(i+1) - times(i);

        if ici < min_ici || ici > max_ici
            i = i + 1;
            continue;
        end

        current_train(end+1) = i + 1;
        prev_ici = ici;
        j = i + 2;

        while j <= n
            ici = times(j) - times(j-1);

            if ici < min_ici
                j = j + 1;
                continue;
            elseif ici > max_ici
                break;
            end

            lower_bound = prev_ici * (1 - max_decrease);
            upper_bound = prev_ici * (1 + max_increase);

            if ici >= lower_bound && ici <= upper_bound
                current_train(end+1) = j;
                prev_ici = ici;
                j = j + 1;
            else
                break;
            end
        end

        if length(current_train) >= min_clicks_in_train
            train_ids(current_train) = train_id;
            train_id = train_id + 1;
            i = current_train(end) + 1;
        else
            i = i + 1;
        end
    end

    result = [click_data, train_ids];
end
