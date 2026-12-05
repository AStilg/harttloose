function [r,theta,phi,xifac,etafac]=xietaphi2rtp(isProlate,conk,xi,eta,phi,xifac,etafac);
% xietaphi2rtp - compute the transformation of spheroidal coordinates back
% 				to sph. polar. For accurate conversion near singular points 
% 				sqrt(xi.^2-sigma) and sqrt(1-eta.^2) should also be provided.
%
% The fourth and fifth outputs return the scale factors used in the conversion.
%
% usage:
% 
% [r,theta,phi] = xietaphi2rtp(isProlate,conk,xi,eta,phi,xifac,etafac); %(5)
%
% or 
% 
% [r,theta,phi] = xietaphi2rtp(isProlate,conk,xi,eta,phi,xifac); %(4)
% 
% or
% 
% [r,theta,phi] = xietaphi2rtp(isProlate,conk,xi,eta,phi); %(3)
%
% or
%
% [allparams] = xietaphi2rtp(isProlate,conk,xietaphi);
%
% NOTE: xietaphi can be [N x (3,4,5)] of the three (n) cases of the above.
% NOTE: allparams can always be used as an [N x 3] output.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if nargin==3
    if size(xi,2)==3
        phi=xi(:,3);
        eta=xi(:,2);
        xi=xi(:,1);
    elseif size(xi,2)==4
        xifac=xi(:,4);
        phi=xi(:,3);
        eta=xi(:,2);
        xi=xi(:,1);
    elseif size(xi,2)==5
        etafac=xi(:,5);
        xifac=xi(:,4);
        phi=xi(:,3);
        eta=xi(:,2);
        xi=xi(:,1);
    end
end
if conk==0
    conk=1e-100;
end

if ~exist('xifac','var')
    if isProlate
        xifac=sqrt(xi-1).*sqrt(xi+1);
    else
        xifac=hypot(1,xi);
    end
end
if ~exist('etafac','var')
    etafac=sqrt((1-eta).*(1+eta));
end

rho=conk.*etafac.*xifac;
z=conk.*eta.*xi;
theta=atan2(rho,z);
r=hypot(rho,z);

if nargout==1
    r=[r(:),theta(:),phi(:)];
end
