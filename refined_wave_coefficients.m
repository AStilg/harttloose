function [u,degree,lambda]=refined_wave_coefficients(isProlate,n,m,c,precision,all_degrees)
% refined_wave_coefficients - expansion coefficients and eigenvalue of one
%                             spheroidal mode, refined at high precision and
%                             returned in double precision.
%
% usage:
% [u,degree,lambda]=refined_wave_coefficients(isProlate,n,m,c,precision,all_degrees)
%
% u, degree, lambda - those of spheroidal_eigenpair, as doubles.
% all_degrees       - must be false: refinement evaluates a single mode.
%
% NOTE: this is the precision option of spheroidalS1, spheroidalR1 and
% spheroidalR2. Requires Symbolic Math Toolbox.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if all_degrees
    error('spheroidal_eigenpair:singleMode', ...
        'The precision option evaluates one mode. Use the single-mode field outputs.')
end
[lambda,u,degree]=spheroidal_eigenpair(isProlate,n,m,c,precision);
% the existing Legendre, Bessel and quadrature routines use doubles.
u=double(u);
lambda=double(lambda);
end
