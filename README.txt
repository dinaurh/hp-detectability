Project: Acoustic detection probability of harbour porpoises depends on behaviour, detection unit and click-train classification. (2026)
Code authors: Dinah Hartmann and Jamie Macaulay (University of St Andrews)
Contact: djh38@st-andrews.ac.uk
MATLAB version: MATLAB_R2024b

This folder contains a 12hr subset of harbour porpoise tagdata (tagdataminimum12.mat) from the deployment hp21_330a, which is used to call a simulation of click detectors around this track and functions to obtain detection probabilities by behavioural state and detection unit. The Statistics and Machine Learning or Text Analytics Toolbox are required to run the MATLAB code.

Use the script CALL_SUIMULATION_GET_PROBS_DETECT.m to call the simulation and detection probabilities. The simulation can either be run and produce a new output file into the project folder, or a preprocessed simulation output
example ExampleOutput.mat can be loaded in for further processing in case the simulation does not run locally (this can happen e.g. on Mac computers with Apple Silicon chips). 
Set runsim to 1 if you want to run the simulation yourself.
Set the trainfilter to 1 to run the script with click train classified data. 
simprobdettrackj.m is a function that calls the simulation (most recent version cetsim_1_21.jar) 
probtracksettings.m creates a structure that contains the settings for the simulations. 

The getProbs.m functions count the number of detected and available detection units for different combinations of binned behavioural, detector and environmental variables. The columns of these variables are structured in the following ordered: Sensor depth, water depth at the sensor, distance from the sensor, porpoise depth, inter-click-interval, day/night, heading circular variance, pitch circular variance, roll circular variance, click source level, behavioural state (0-3), detected and available detection units, probability of detection for that combination of variables. The data in bathy.mat contains the bathymetric data to get water depths. 
We then aggregate and plot these outputs as detection probabilities, behavioural ratios and effective detection radius, according to the formulations given in the paper. 

The following files and functions compute and interpolate the simulated beam pattern: See function descriptions for more details. porp_beam_measured2.mat, create_beam_profile.html, porpoise_beam_profile.mat, create_beam_profile.m, measured_porp_beam.m, beamsurf2raw.m

Clicktraindetection2.m and get clicktraindetection.m are scripts that apply a clustering algorithm to the click data in the tagdata structure to remove false positive click classifications of the raw PAMGuard click detection outputs. Upon running the functions, the click data in the tagdata structures gets replaced with the updated outputs. See supplement for details. 

calcBathSurface2.m interpolates the bathymetric surface and plots it.

detect_click_trains.m is our click train classification algorithm that builds click trains using subsequent percentage ICI differences and minimum number of clicks (and max absolute ICI in a train). It is applied to our simulated detection time series and creates a 6th column that contains 0s where no click train was classified and series of same-integers where clicks were classified to belong to the same click train. 

calculate_circulate_variance.m calculates the circular variance of the orientation tag data (radians) using a sample window size that can be set in the function (see function for details).

Clks2ici.m calculates the interclickintervals of clicks, using either time stamps or the number of samples between clicks for higher resolution. 

latLong2Northings.m and latLong2meters.m convert lat/long format location data into northing/easting data in meters based on a reference lat/long point that can be set in the function. The reference point for the tagdata set given here is contained in latlonlims.mat 

Classification contains a file with behavioural state information with time stamps of dive starts and ends and the behavioural state estimated by the HMM, which is used to classify the porpoise dive track into behavioural states. 

