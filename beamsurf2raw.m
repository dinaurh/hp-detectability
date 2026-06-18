function [beamraw] = beamsurf2raw(Xq,Yq,tlq, nanbeamdB)
%BEAMSURF2RAW Converts a beam surface to a series of raw measurments
%   BEAMRAW = BEAMSURF2RAW(XQ,YQ,TL1, NANBEAMDB) converts a horz angle
%   (XQ), VERT ANGLE (YQ), BEAM LOSS (TLQ) surface into a 3XN array of 
%   measurments [[horz, vert, beam loss (dB)];...]
dfltnanval= true; % true to repalce beam profile data with defauilt nan values

if nargin<4
    nanbeamdB=-45;
end


% % remove NaN values
% Xq=linspace(min(min(Xq)), max(max(Xq)), 100);
% Yq=linspace(min(min(Yq)), max(max(Yq)), 100);
% [Xq,Yq] = meshgrid(Xq,Yq);

% get raw beam measurements from surface.
n=1;
beamraw=zeros(numel(Xq), 3);
for i=1:length(Xq(:,1))
    for j=1:length(Yq(1,:))
        if (~isnan(tlq(i,j)))
            beamraw(n,1) = Xq(i,j);
            beamraw(n,2) = Yq(i,j);
            beamraw(n,3) = tlq(i,j);
            n=n+1;
        elseif (dfltnanval)
            beamraw(n,1) = Xq(i,j);
            beamraw(n,2) = Yq(i,j);
            beamraw(n,3) = nanbeamdB;
            n=n+1;
        end
    end
end

beamraw=beamraw(1:n-1,:);

end

