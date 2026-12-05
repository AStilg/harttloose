function [xiv,etav,phiv,xi,eta,phi]=rtpv2xietaphiv(isProlate,conk,rv,tv,pv,r,t,p);
%rtpv2xietaphiv - vector field transformation for spherical to spheroidal.
%
%Usage:
%
% [xiv,etav,phiv,xi,eta,phi]=rtpv2xietaphiv(isProlate,conk,rv,tv,pv,r,t,p);
%
% conk - coordinate interfocal distance (real>0).
% xiv, etav, phiv - spheroidal vector field.
% xi, eta, phi - spheroidal coordinates.
% rv, tv, pv, - spherical vector field.
% r, t, p, - spherical coordinates.
% 
% [xietaphiv,xietaphi]=rtpv2xietaphiv(isProlate,conk,rv,tv,pv,r,t,p);
%
% xietaphiv - [N x 3] spheroidal vector field.
% xietaphi - [N x 3] spheroidal coordinates.
%
% [xietaphiv,xietaphi]=rtpv2xietaphiv(isProlate,conk,rtpv,rtp);
%
% rtpv - [N x 3] spherical vector field.
% rtp - [N x 3] spherical coordinates.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if nargin == 4
   r = tv(:,1);
   t = tv(:,2);
   p = tv(:,3);
   pv = rv(:,3);
   tv = rv(:,2);
   rv = rv(:,1);
end

[xi,eta,phi,xifac,etafac] = rtp2xietaphi(isProlate,conk,r,t,p);
[radial,polar] = spheroidal_polar_rotation(isProlate,xi,eta,xifac,etafac,t(:));

xiv = radial.*rv(:) + polar.*tv(:);
etav = polar.*rv(:) - radial.*tv(:);
phiv = pv(:);

if nargout < 3
    xiv = [xiv etav phiv];
    etav = [xi eta phi];
end
