function [rv,thetav,phiv,r,t,p]=xietaphiv2rtpv(isProlate,conk,xiv,etav,phiv,xi,eta,p);
%xietaphiv2rtpv - vector field transformation for spheroidal to sph. polar.
%
%Usage:
%
% [rv,thetav,phiv,r,theta,phi]=xietaphiv2rtpv(isProlate,conk,xiv,etav,phiv,xi,eta,phi);
%
% conk - coordinate interfocal distance (real>0).
% xiv, etav, phiv - spheroidal vector field.
% xi, eta, phi - spheroidal coordinates.
% rv, thetav, phiv, - sph. polar vector field.
% r, theta, phi - spherical polar coordinates.
% 
% [rtpv,rtp]=xietaphiv2rtpv(isProlate,conk,xiv,etav,phiv,xi,eta,phi);
%
% rtpv - [N x 3] sph. polar vector field.
% rtp - [N x 3] sph. polar coordinates.
%
% [rtpv,rtp]=xietaphiv2rtpv(isProlate,conk,xietaphiv,xietaphi);
%
% xietaphiv - [N x 3] spheroidal vector field.
% xietaphi - [N x 3] spheroidal coordinates. Optional columns 4 and 5
% contain xifac and etafac as returned by rtp2xietaphi.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if nargin == 4
    [r,t,p,xifac,etafac] = xietaphi2rtp(isProlate,conk,etav);
    xi = etav(:,1);
    eta = etav(:,2);
    phiv = xiv(:,3);
    etav = xiv(:,2);
    xiv = xiv(:,1);
else
    xi = xi(:);
    eta = eta(:);
    [r,t,p,xifac,etafac] = xietaphi2rtp(isProlate,conk,xi,eta,p(:));
end

[radial,polar] = spheroidal_polar_rotation(isProlate,xi,eta,xifac,etafac,t);
rv = radial.*xiv(:) + polar.*etav(:);
thetav = polar.*xiv(:) - radial.*etav(:);
phiv = phiv(:);

if nargout < 3
    rv = [rv thetav phiv];
    thetav = [r t p];
end
