function [u,degree,lambda] = refined_wave_coefficients(isProlate,n,m,c,precision,allDegrees)
if allDegrees
    error('spheroidal_eigenpair:singleMode', ...
        'The precision option evaluates one mode. Use the single-mode field outputs.')
end
[lambda,u,degree] = spheroidal_eigenpair(isProlate,n,m,c,precision);
% The existing Legendre, Bessel and quadrature routines use doubles.
u = double(u);
lambda = double(lambda);
end
