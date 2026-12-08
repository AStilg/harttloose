function [Rnm,dRnm_mod,eigenvalues,Rnm_full,sumz]=spheroidalR2(isProlate,n,m,c,xi,allvalues,derivative,precision);
% spheroidalR2 - calculates the radial spheroidal
% wavefunctions, R_{nm}(c,\eta). Can output all wavefunctions of
% same m and partiy.
%
% usage:
% [Rnm,dRnm_mod,eigenvalues]=spheroidalR2(isProlate,n,m,c,xi)
%
% or
%
% [Rnm,dRnm_mod,eigenvalues]=spheroidalR2(isProlate,n,m,c,xi,allvalues)
%
% or
%
% [Rnm,dRnm]=spheroidalR2(isProlate,n,m,c,xi,allvalues,'natural')
%
% Pass 'through-n' for all degrees of the requested parity up to n.
% This retains the full angular expansion used by the quadrature.
%
% valid input arguments:
% prolate: xi>1.
% oblate: xi>0.
%
% Default behaviour is that only the requested value is given.
%
% NOTE: The derivative is,
%
% dRnm_mod = \frac{d}{d\xi}(\xi(\xi^2-sign(c.^2))R_{nm}(c,\eta))
% thus:
% dR=(dRnm_mod+(sign(c.^2)-3.*xi.^2).*Rnm)./(xi.*(xi.^2-sign(c.^2)))
%
% With derivative='natural' the second output is instead
%
% dRnm = \xi(\xi^2-sign(c.^2))\frac{d}{d\xi}R_{nm}(c,\eta)
%
% computed directly. Near the focal set (xi->1 prolate, xi->0 oblate)
% recovering it from dRnm_mod cancels, so prefer it there.
%
% NOTE: if allvalues, the last few rows are guaranteed to be wrong.
%
% For a single mode, append a decimal precision to refine the eigenvalue
% and coefficients before evaluating the field in double precision.
% Requires Symbolic Math Toolbox. See spheroidal_eigenpair.
% Refined R2 supports the field, derivative and eigenvalue outputs.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if nargin<6
    allvalues=false;
end

throughN=strcmpi(allvalues,'through-n');
if throughN || strcmpi(allvalues,'all')
    allvalues=true;
end

if nargin<7 || isempty(derivative)
    derivative='modified';
end
natural=strcmpi(derivative,'natural');
if ~natural && ~strcmpi(derivative,'modified')
    error('derivative must be ''modified'' or ''natural''.')
end

if n<abs(m)
    error('n must be greater or equal to |m|.')
end
m=abs(m);

% derived parameters:
xi=(xi(:).');
isOdd=mod(n+abs(m),2);
N=ceil(n+abs(double(c))+15);
refine=nargin>=8 && ~isempty(precision);
if refine
    [U,r,eigenvalues]=refined_wave_coefficients(isProlate,n,m,c,precision,allvalues || nargout>=4);
    c=double(c);
    rowDegree=n;
else
    [U,r,eigenvalues]=spheroidal_u_coefficients(isProlate,isOdd,m,c,N);
    rowDegree=r;
end
% The historical full outputs need every degree for every radius.
fullTables=nargout>=4;

if throughN && ~fullTables
    rows=find(r<=n);
elseif allvalues || fullTables
    rows=(1:numel(r)).';
else
    rows=find(rowDegree==n);
end

% Every degree d of the angular expansion gives R_n; the quadrature takes
% the most trustworthy for each row and radius.
[Rnm,dRnm_mod,Rnm_full,sumz]=spheroidal_radial_quadrature(2,isProlate,U,r, ...
    rowDegree,rows,m,c,xi,N,natural,nargout>=2,fullTables,nargout>=5);
if throughN && fullTables
    Rnm=Rnm(r<=n,:);
    dRnm_mod=dRnm_mod(r<=n,:);
elseif ~allvalues && numel(rows)>1
    Rnm=Rnm(r==n,:);
    dRnm_mod=dRnm_mod(r==n,:);
end
end
