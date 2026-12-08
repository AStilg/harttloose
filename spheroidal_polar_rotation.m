function [radial,polar]=spheroidal_polar_rotation(isProlate,xi,eta,xifac,etafac,theta)
% spheroidal_polar_rotation - components of the xi unit vector in the
%                             spherical (r,theta) basis.
%
% usage:
% [radial,polar]=spheroidal_polar_rotation(isProlate,xi,eta,xifac,etafac,theta)
%
% xi, eta        - spheroidal coordinates.
% xifac, etafac  - the factors rtp2xietaphi returns.
% theta          - spherical polar angle. fixes the basis at the origin,
%                  the foci and the oblate rim, where the xi direction is
%                  not defined.
%
% NOTE: the xi unit vector in the spherical (r,theta) basis is proportional
% to [xi*xifac, sigma*eta*etafac]. it is scaled before multiplying so
% far-field points keep the small polar component without overflow.
% used by rtpv2xietaphiv and xietaphiv2rtpv.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

scale=max(1,xi);
radial=(xi./scale).*xifac;
polar=(2*isProlate-1)*(eta./scale).*etafac;
magnitude=hypot(radial,polar);
singular=magnitude==0;
magnitude(singular)=1;
radial=radial./magnitude;
polar=polar./magnitude;

% at the origin use the supplied polar angle. At a focus use the axial
% basis, and at the oblate rim use the outward cylindrical radial basis.
if any(singular)
    if ~isscalar(theta)
        theta=theta(singular);
    end
    axial=abs(eta(singular))==1;
    axial_sign=axial.*sign(eta(singular));
    radial(singular)=(~axial).*sin(theta)+axial_sign.*cos(theta);
    polar(singular)=(~axial).*cos(theta)-axial_sign.*sin(theta);
end
end
