function [radial,polar] = spheroidal_polar_rotation(isProlate,xi,eta,xifac,etafac,theta)
% The xi unit vector projected onto the spherical (r,theta) basis is
% proportional to [xi*xifac, sigma*eta*etafac]. Scale before multiplying
% so far-field points retain the small polar component without overflow.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

scale = max(1,xi);
radial = (xi./scale).*xifac;
polar = (2*isProlate-1)*(eta./scale).*etafac;
magnitude = hypot(radial,polar);
singular = magnitude == 0;
magnitude(singular) = 1;
radial = radial./magnitude;
polar = polar./magnitude;

% At the origin use the supplied polar angle. At a focus use the axial
% basis, and at the oblate rim use the outward cylindrical radial basis.
if any(singular)
    if ~isscalar(theta)
        theta = theta(singular);
    end
    axial = abs(eta(singular)) == 1;
    axialSign = axial.*sign(eta(singular));
    radial(singular) = (~axial).*sin(theta) + axialSign.*cos(theta);
    polar(singular) = (~axial).*cos(theta) - axialSign.*sin(theta);
end
end
