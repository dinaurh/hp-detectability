function [ northings ] = latLong2Northings( latlon, reflatlon )
%LATLONG2NORTHINGS Converts an array of latitude and longitude to northings
%and eastings.
%   Just a convenience function for using latLong2meters really. Return the
%   northings=[eastings, northings]

if nargin<2
    reflatlon = latlon(1,:); 
end

if ~isempty(latlon)
    northings=[]; 
end

northings=zeros(length(latlon(:,1)),2);
for n=1:length(latlon(:,1))
    [~, northings(n,1), northings(n,2)] = latLong2meters(reflatlon(1), reflatlon(2), latlon(n,1), latlon(n,2));
end

end

