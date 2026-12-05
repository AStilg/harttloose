function [xi,eta,phi,xifac,etafac]=rtp2xietaphi(isProlate,conk,r,theta,phi)
% rtp2xietaphi - computes the coordinate transformation from sph. polar to
% 					spheroidal coordinates.
%
% For accurate values near singular points we must also compute 
% sqrt(xi.^2-sigma) and sqrt(1-eta.^2).
%
% usage:
%
% [xi,eta,phi]=rtp2xietaphi(isProlate,conk,r,theta,phi);
%
% or 
% 
% [xi,eta,phi,xifac,etafac]=rtp2xietaphi(isProlate,conk,r,theta,phi);
%
% or 
%
% [xietaphi,xifac_etafac]=rtp2xietaphi(isProlate,conk,r,theta,phi);
% 
% or
% 
% [allparameters]=rtp2xietaphi(isProlate,conk,rtp);
%
% NOTE: [Nx3]: rtp can always be be used.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if nargin == 3
    theta = r(:,2);
    phi = r(:,3);
    r = r(:,1);
end
if conk == 0
    conk = 1e-100;
end

r = r(:);
theta = theta(:);
phi = phi(:);
if isscalar(r) && ~isscalar(theta)
    r = repmat(r,size(theta));
end
sinTheta = sin(theta);
cosTheta = cos(theta);
sinTheta(theta == pi) = 0;
cosTheta(theta == pi/2) = 0;
% Work in units of the larger length before forming transverse distances.
radius = abs(r);
scale = max(radius,conk);
scaledRadius = r./scale;
scaledFocal = conk./scale;
rho = scaledRadius.*sinTheta;
z = scaledRadius.*cosTheta;
if isProlate
    transverse = abs(rho);
    axial = z;
else
    transverse = abs(z);
    axial = rho;
end

% In the meridional ellipse let u = sinh(mu), v = sin(nu). Then
% u*v = transverse/scaledFocal and u^2-v^2 = (r-conk)*(r+conk)/conk^2.
% Solve for the larger root by addition and recover the smaller by division.
gap = (abs(radius-conk)./scale).*(1 + min(radius,conk)./scale);
root = sqrt((gap + hypot(gap,2*scaledFocal.*transverse))/2);
other = transverse./root;
other(root == 0) = 0;  % coincident roots at the prolate foci or oblate rim

scaledU = root;
v = other;
inside = radius < conk;
scaledU(inside) = other(inside);
v(inside) = root(inside);
scaledCosh = hypot(scaledFocal,scaledU);
u = scaledU./scaledFocal;
coshMu = max(1,scaledCosh./scaledFocal);
cosNu = max(-1,min(1,axial./scaledCosh));

if isProlate
    xi = coshMu;
    eta = cosNu;
    outerAxis = rho == 0 & radius >= conk;
    eta(outerAxis) = sign(z(outerAxis));
    xifac = u;
    etafac = v;
else
    xi = u;
    eta = min(1,v);
    eta(rho == 0) = 1;
    eta(z < 0) = -eta(z < 0);  % choose the upper face at z == 0
    xifac = coshMu;
    etafac = cosNu;
end

if nargout == 1
    xi = [xi,eta,phi,xifac,etafac];
elseif nargout == 2
    xi = [xi,eta,phi];
    eta = [xifac,etafac];
end
