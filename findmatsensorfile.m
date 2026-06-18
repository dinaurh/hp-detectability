function sensorfile = findmatsensorfile(sensorfolder, tagid)

depthfiles = dir([sensorfolder '*.mat']);

sensorfile = [];
for i=1:length(depthfiles)
    if contains(depthfiles(i).name, tagid)
        sensorfile = [depthfiles(i).folder '/' depthfiles(i).name];
        break;
    end
end

end
