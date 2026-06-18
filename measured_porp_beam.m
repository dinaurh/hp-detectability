function [Xq, Yq, tlq, beamraw] = measured_porp_beam(porpbeam)
%MEASURED_PORP_BEAM Get measured porpoise beam
%   [XQQ, YQ, TLQ, BEAMRAW] = MEASURED_PORP_BEAM() provides an
%   empircally measured porpoise beam surface. XQ is horixontal angles, YQ
%   are vertical angles. TLQ are the beam measurements. BEAMRAW is a list
%   of raw beam measurements making up the surface.
if nargin<1
    porpbeam = load('porp_beam_measured2.mat');
end
Xq =    porpbeam.Xinterp;
Yq =    porpbeam.Yinterp;
tlq =   porpbeam.ZinterpBeam;
% beamraw = porpbeam.beam_field;
nanbeamdB=-45; % dB beam measure if surface is NaN.
dfltnanval= true; % true to repalce beam profile data with defauilt nan values
% remove NaN values
Xq=linspace(min(min(Xq)), max(max(Xq)), 100);
Yq=linspace(min(min(Yq)), max(max(Yq)), 100);
[Xq,Yq] = meshgrid(Xq,Yq);
% 2026-03-09this approach seems to cause serious confusion in Java surface in CetSim
% [beamraw] = beamsurf2raw(Xq,Yq,tlq, nanbeamdB);
%% TEST
beamraw = load("porpoise_beam_profile.mat");
beamraw=beamraw.beam_field(:,1:3);
%add corner values
beamraw(end+1,1) = 180;
beamraw(end,2) = -90;
beamraw(end,3) = nanbeamdB;
beamraw(end+1,1) = 180;
beamraw(end,2) = 90;
beamraw(end,3) = nanbeamdB;
beamraw(end+1,1) = -180;
beamraw(end,2) = -90;
beamraw(end,3) = nanbeamdB;
beamraw(end+1,1) = -180;
beamraw(end,2) = 90;
beamraw(end,3) = nanbeamdB;
beamraw(end+1,1) = 0;
beamraw(end,2) = 90;
beamraw(end,3) = nanbeamdB;
beamraw(end+1,1) = 0;
beamraw(end,2) = -90;
beamraw(end,3) = nanbeamdB;
end