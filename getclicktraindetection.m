function [clicktraindet] = getclicktraindetection(clkdata, tagid, forcerecalc)
%GETCLICKTRAINDETECTION Get the click train detections for harbour dtags

if nargin<3
   forcerecalc=false;  
end

clicktrainfolder = ['/home/djh38/Documents/Chapter1/simoutput'];

clicktrainfile = findmatsensorfile(clicktrainfolder, tagid);

if (isempty(clicktrainfile) || forcerecalc)
 
    % anything between 1-9 is a porpoise >9 is some sort of noise e.g.
    % 200kHz sonar and 0 is unclassified. 
    clicks = clkdata(clkdata(:,5)>0 & clkdata(:,5)<10, :);
    
    %run the click train detector
    [clicktraindet, indexOK] = clicktraindetection2(clicks);
    %save([clicktrainfolder '/' tagid '_clk_trains.mat'], 'clicktraindet'); 

else
    %clicktraindet = load(clicktrainfile);
        %clicktraindet = clicktraindet.clicktraindet;

end


end

