function [clickout, indexOK] = clicktraindetection2(clicks, ampclustmax)
%CLICKTRAINDETECTION A simple click train detector which removes false
%positive from PAMGuard's click classifiers.
%
% [CLICKOUT, INDEXOK] = CLICKTRAINDETECTION(CLICKS) runs a click train
% detector on click. The click train detection is fairly simple - it
% clusters clicks by amplitude and then selects the largest cluster as the
% true click train - this is only useful for a situation for tag data were
% there are click trains art consistant amplitudes. CLICKOUT are the clicks
% which have been sucessfully classified as
% belonging to a click train. INDEXOK is an index array of the successfully
% classified clicks based on the input CLICKS array. CLICKS is an array of
% click data.
%
% Code to convert a struct to convert the CLICKSSTRUCT to a CLICKS array.
% This allows the clicks to be saved in a much more space efficient array.
% ------------------------------------------------------------------
%     clicks(:,1) = [clicksstruct.date]; % the datenum of the clk.
%     clicks(:,2) = [clicksstruct.startSample]; % the start sample in
%     samples
%     clicks(:,3) = [clicksstruct.UID]; %the UID.
%     clicks(:,4) = [clicksstruct.duration]; %the duration in samples.
%     clicks(:,5) = [clicksstruct.type]; %the species flag.
%     clicks(:,6) = [clicksstruct.amplitude]; % peak to peak amplitude (linear)

% [CLICKOUT, INDEXOK] = CLICKTRAINDETECTION(CLICKS, AMPCLUSTMAX) allows
% AMPCLUSTMAX - the minimum cluster distance before clicks are grouped in
% dB. The default is 15dB, however, this can be reduced for lower amplitude
% click trains.


%the time bin to analsyse.
timebin = 2; %seconds

if nargin<2
    %the maximum distance in dB clicks can be
    ampclustmax = 15; %dB
end

% %the number of clusters.
% k=2;

timemin = min(clicks(:,1));
timemax = max(clicks(:,1));

%click train detection
disp([datestr(timemin) ' ' datestr(timemax)])

timebins= timemin:timebin/60/60/24:timemax;

clktimes = clicks(:,1);

%index of which clicks are OK to use.
indexOK = zeros(length(clktimes), 1);
for i=1:length(timebins)-1
    
    if (mod(i, 1)==0)
        disp(['Click train detection: ' num2str(100*i/length(timebins)) '%'])
    end
    
    timestart = timebins(i);
    timeend = timebins(i+1);
    
    index = clktimes>timestart & clktimes<timeend;
    
    clksinbin = clicks(index,:);
    
    clkamp = 20*log10(clksinbin(:,6));
    
    % now perform a series of tests.
    
    %are the clicks always increasing or decreasing in amplitude - if so
    %this is simply a quick change in amplitude
    ampdiff = diff(clkamp);
    if (sum(ampdiff>0)==0 || sum(ampdiff<0)==0)
        %keep all clicks
        %        disp(['All clicks descending or ascending in amplitude ' datestr(timebins(i))])
        indexOK(index)=true;
        continue;
    end
    
    %cluster the amplitudes
    %     [idx, C] = kmeans(clkamp,k);
    
    idx = clusterdata(clkamp,'Maxclust',2);
    
    clust = unique(idx);
    T = [];
    n=1;
    for j=clust'
        ampclust = clkamp(idx == j);
        timeclust = clksinbin(idx == j, 1);
        
        C(n) = mean(ampclust); % the mean amplitude of each cluster
T(n,:) = [min(timeclust), max(timeclust)];
        n=n+1;
    end
    
    
    %     %do the times of the clusters overlap?
    %     if max(T(:,1)) < min(T(:,2))
    %         overlap=true;
    %     else
    %         overlap=false;
    %     end
    
    %are the clusters far enough apart to indicate false positives?
    %must also make sure that the clusters ovelap in time...otherwise might
    %just be a buzz
    if (length(C)>1 && (abs(diff(C)) > ampclustmax))
        [~, maxind] = max(C);
        [~, minind] = min(C);
        
        %index of clicks in the highest amplitude cluster.
        cindexmax = idx == maxind;
        
        %should we get rid of the other cluster?
        cindexmin = idx == minind;
        ctimesmin = clksinbin(cindexmin,1);
        
        ici = diff(ctimesmin)*60*60*24;
        
%         disp(['ICI: ' num2str(median(ici))])
        
        if (median(ici)<0.01 && length(ctimesmin)>20)
            %keep everything - probably a buzz
            indexOK(index)=true;
        else
            %only use highest amplitude clustering.
            indexOK(index) = cindexmax;
        end
    else
        indexOK(index)=true;
    end
    
    
end

%filter the clicks
clickout = clicks(logical(indexOK),:);

