function [meshdata] = calcBathSurface2(latmin, latmax, lonmin, lonmax, bathy, resolution)
    % Ensure the bathy data is numeric and check for proper input
    latitudes = double(bathy(:, 1));  % Ensure latitudes are double
    longitudes = double(bathy(:, 2)); % Ensure longitudes are double
    depths = double(bathy(:, 3));     % Ensure depths are double

    % Display the range of the bathymetry data for debugging
    disp(['Bathymetry Data Latitudes: ', num2str(min(latitudes)), ' to ', num2str(max(latitudes))]);
    disp(['Bathymetry Data Longitudes: ', num2str(min(longitudes)), ' to ', num2str(max(longitudes))]);

    % Force latmin < latmax and lonmin < lonmax
    if latmin > latmax
        temp = latmin;
        latmin = latmax;
        latmax = temp;
    end
    if lonmin > lonmax
        temp = lonmin;
        lonmin = lonmax;
        lonmax = temp;
    end

    % Create a grid of latitudes and longitudes based on the specified resolution
    latGrid = latmin:resolution:latmax;
    lonGrid = lonmin:resolution:lonmax;

    % Debug the grid creation
    disp(['Number of Latitude Points: ', num2str(numel(latGrid))]);
    disp(['Number of Longitude Points: ', num2str(numel(lonGrid))]);

    % If the grid size is too small, throw an error
    if numel(latGrid) < 2 || numel(lonGrid) < 2
        error('Grid size is too small. Increase the resolution or check lat/lon ranges.');
    end

    % Check the grid size to make sure it is reasonable
    disp(['Latitude Grid: ', num2str(latGrid(1)), ' to ', num2str(latGrid(end))]);
    disp(['Longitude Grid: ', num2str(lonGrid(1)), ' to ', num2str(lonGrid(end))]);

    % Create a meshgrid for the grid of latitudes and longitudes
    [latMesh, lonMesh] = meshgrid(latGrid, lonGrid);

    % Check mesh grid size and validity
    disp(['Lat Mesh Size: ', num2str(size(latMesh))]);
    disp(['Lon Mesh Size: ', num2str(size(lonMesh))]);

    % Create the scattered interpolant object
    F = scatteredInterpolant(longitudes, latitudes, depths, 'linear', 'none');

    % Interpolate the depths to the grid using scattered interpolant
    try
        depthGrid = F(lonMesh, latMesh);
    catch
        error('Interpolation failed. Check if the input data ranges overlap with the grid.');
    end

    % Check for any NaNs or issues in the interpolated data
    if any(isnan(depthGrid), 'all')
        warning('Interpolation resulted in NaN values.');
    end

    % Create the meshdata structure
    meshdata.x = latMesh;
    meshdata.y = lonMesh;
    meshdata.z = depthGrid;

    % Optionally, plot the bathymetry surface to visually check the result
    figure;
    surf(latMesh, lonMesh, depthGrid);
    xlabel('Latitude');
    ylabel('Longitude');
    zlabel('Depth (m)');
    title('Interpolated Bathymetric Surface');
end
