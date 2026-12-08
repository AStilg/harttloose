function [Rnm,dRnm_mod,eigenvalues]=spheroidalR1(isProlate,n,m,c,xi_in,allvalues,derivative,precision);
% spheroidalR1 - calculates the radial spheroidal
% 				 wavefunctions, R_{nm}(c,\eta). Can output all 
%                wavefunctions of same m and partiy.
%
% usage:
% [Rnm,dRnm_mod,eigenvalues]=spheroidalR1(isProlate,n,m,c,xi_in)
%
% or
%
% [Rnm,dRnm_mod,eigenvalues]=spheroidalR1(isProlate,n,m,c,xi_in,allvalues)
%
% or
%
% [Rnm,dRnm]=spheroidalR1(isProlate,n,m,c,xi_in,allvalues,'natural')
%
% Note: xi must be [N x (1 or 2)] of either: [xi(:)] or [xi(:),xifac(:)] where
% xifac is sqrt(xi.^2-(2*isProlate-1)). xifac only has useful application to prolate
% cases.
%
% Default behaviour is that only the requested value is given.
%
% NOTE: The derivative is,
%
% dRnm_mod = \frac{d}{d\xi}(\xi(\xi^2\mp 1)R_{nm}(c,\eta))
%
% With derivative='natural' the second output is instead
%
% dRnm = \xi(\xi^2\mp 1)\frac{d}{d\xi}R_{nm}(c,\eta)
%
% computed directly. Near the focal set (xi->1 prolate, xi->0 oblate)
% recovering it from dRnm_mod cancels, so prefer it there.
%
% NOTE: Two different series are used to generate prolate and oblate
% spheroidalR1. Though both series are valid one is more convergent than
% the other for either prolate or oblate coordinates.
%
% NOTE: if allvalues, the last few rows are guaranteed to be wrong.
%
% For a single mode, append a decimal precision to refine the eigenvalue
% and coefficients before evaluating the field in double precision.
% Requires Symbolic Math Toolbox. See spheroidal_eigenpair.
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

if lower(allvalues)=='all'
    allvalues=true;
end

if nargin<7 || isempty(derivative)
    derivative='modified';
end
natural=strcmpi(derivative,'natural');
if ~natural && ~strcmpi(derivative,'modified')
    error('derivative must be ''modified'' or ''natural''.')
end

m=abs(m);
if n<m
    error('n must be greater or equal to |m|.')
end

% derived parameters:

xi=xi_in(:,1).';
isOdd=mod(n+abs(m),2);
requested=n;
if nargin>=8 && ~isempty(precision)
    [U,r,eigenvalues]=refined_wave_coefficients(isProlate,n,m,c,precision,allvalues);
    c=double(c);
else
    N=ceil(n+abs(c)+15);
    [U,r,eigenvalues]=spheroidal_u_coefficients(isProlate,isOdd,m,c,N);
    if allvalues
        n=r';
    else
        U=U(r==n,:);
        eigenvalues=eigenvalues(r==n);
    end
end

xi_arg=sqrt((1+xi).*(-1+xi));
if size(xi_in,2)==2
    xi_arg=xi_in(:,2).';
end
if ~isProlate
    xi_arg=xi;
end

% Repeated radii (every point on one spheroidal surface, for example) give
% identical columns: compute each distinct (xi, xi_arg) pair once.
[~,distinct,expand]=unique([xi;xi_arg].','rows','stable');
xi=xi(distinct);
xi_arg=xi_arg(distinct);

% Phase-weighted superposition coefficients, shared by every sum below.
phaseU=(1i).^(r'-n').*U;

%compute all functions (for derivatives too)
nv=[abs(m):r(end)+1].';
J=sbesselj(nv,c*xi_arg).';
nv=nv(r-abs(m)+1);

% compute normalisations for the bessel functions requested.
if isProlate % eta=0 for prolate
    L=legendrecol(r(end)+1,0,abs(m),1);
    besselNormalisation=L(r-abs(m)+1);
    if isOdd
        besselNormalisation=sqrt(((1-m+nv).*(1+m+nv).*(1+2.*nv))./(3+2.*nv)).*L(r-abs(m)+2);
    end
else % eta=1 for oblate:
    
    besselNormalisation=(2*r+1)./spherical_harmonic_normalisation(r,m)/sqrt(2*pi)/2;

end
spheroidalNormalisation=U*besselNormalisation;

RJs=(besselNormalisation).*J(r-abs(m)+1,:);

%compute Rnm
if isProlate
    Rnm=(xi./xi_arg).^(isOdd).*(phaseU*RJs)./spheroidalNormalisation;
    if m==0
        if isOdd
            Rnm(:,xi==1)=repmat((1i).^(n'+1).*(spherical_harmonic_normalisation(1,0)./spheroidalNormalisation).*U(:,1),[1,sum(xi==1)]); %hack
        else
            Rnm(:,xi==1)=repmat((1i).^(n').*(spherical_harmonic_normalisation(0,0)./spheroidalNormalisation).*U(:,1),[1,sum(xi==1)]); %hack
        end
    else
        Rnm(:,xi==1)=0;
    end
else
    if allvalues
        oblsum=(phaseU*RJs);
    else %hack for sum 0?
        oblsum=cumsum(phaseU.'.*RJs); %neumaiersum is alternative....
        oblsum=oblsum(end,:);
    end
    Rnm=(((xi.^2)+1)./(xi.^2)).^(abs(m)/2).*oblsum./spheroidalNormalisation;

    if isOdd
        Rnm(:,xi==0)=0;
    else
        Rnm(:,xi==0)=repmat((-1).^m.*c.^m*(((1i).^(n'-m).*U(:,1))*((besselNormalisation(1)).*(2.^(1+nv(1)).*factorial(nv(1)+1)./factorial(2*(nv(1)+1)))))./spheroidalNormalisation,[1,sum(xi==0)]);
    end
    
end

%compute dRnm_mod
if isProlate
    xifactor=(c.*xi.^2.*xi_arg);
    if natural
        % the modified form less (3*xi.^2-1).*Rnm, term by term. r*xi^2-isOdd
        % written so nothing cancels as xi->1.
        xifactord=(r.*((xi-1).*(xi+1))+(r-isOdd));
    else
        xifactord=(-(1+isOdd)+(3+r).*xi.^2);
    end
    
    RJs2=besselNormalisation.*(xifactord.*J(r-abs(m)+1,:)-xifactor.*J(r-abs(m)+2,:));

    dRnm_mod=(xi./xi_arg).^(isOdd).*(phaseU*RJs2)./spheroidalNormalisation;

    if natural
        dRnm_mod(:,xi==1)=0;
    elseif m==0
        if isOdd
            dRnm_mod(:,xi==1)=2*Rnm(:,xi==1);
        end
    else
        dRnm_mod(:,xi==1)=0;
    end
else
    xifactor=(xi.*(1+xi.^2));
    if natural
        % the modified form less (3*xi.^2+1).*Rnm, term by term.
        % (1+xi^2)r-m written so nothing cancels as xi->0.
        RJs2=(besselNormalisation).*(((r-abs(m))+r.*xi.^2).*J(r-abs(m)+1,:)-c*xifactor.*J(r-abs(m)+2,:));
    else
        xifactord=((3.*xi.^2-(m-1)));
        RJs2=(besselNormalisation).*((xifactor.*r./xi+xifactord).*J(r-abs(m)+1,:)-c*xifactor.*J(r-abs(m)+2,:));
    end
    dRnm_mod=(((xi.^2)+1)./(xi.^2)).^(abs(m)/2).*(phaseU*RJs2)./spheroidalNormalisation;
    
    if natural
        dRnm_mod(:,xi==0)=0;
    else
        dRnm_mod(:,xi==0)=(1+isOdd)*Rnm(:,xi==0);
    end
end

% The series loses digits to cancellation for some modes and radii (low
% oblate modes at large c, at intermediate xi). Estimate that loss from the
% sums over absolute values of the same terms, relative to the local size
% of the oscillating function (from R and its derivative, so that zeros of
% R do not count as loss), and recompute those entries from the angular
% quadrature, as spheroidalR2 does with y in place of j.
if abs(c)>0
    if isProlate
        prefactor=abs((xi./xi_arg).^(isOdd));
        span=xi.*xi_arg.^2;       % xi*(xi^2-1)
        onFocalSet=xi==1;
    else
        prefactor=abs((((xi.^2)+1)./(xi.^2)).^(abs(m)/2));
        span=xi.*(xi.^2+1);
        onFocalSet=xi==0;
    end
    absU=abs(U);
    normalisation=abs(spheroidalNormalisation);
    normalisationError=(absU*abs(besselNormalisation))./normalisation;
    errR=eps*(prefactor.*(absU*abs(RJs))./normalisation+normalisationError.*abs(Rnm));
    errD=eps*(prefactor.*(absU*abs(RJs2))./normalisation+normalisationError.*abs(dRnm_mod));
    scale=abs(c).*span;
    envelope=hypot(abs(Rnm),abs(dRnm_mod./scale)); % R can be below sqrt(realmin)
    loss=errR>1e-13*envelope | errD>1e-13*scale.*envelope;
    % Rows past the requested degree are not refined (see NOTE above).
    loss=loss & ~onFocalSet & (n(:)<=max(requested));
    radii=find(any(loss,1));
    if ~isempty(radii)
        modes=find(any(loss,2));
        [Rq,dRq]=spheroidal_radial_quadrature(1,isProlate,U,r,n(:),modes,m,c, ...
            xi(radii),ceil(max(requested)+abs(c)+15),natural,true,false,false);
        replace=loss(modes,radii);
        block=Rnm(modes,radii);
        block(replace)=Rq(replace);
        Rnm(modes,radii)=block;
        block=dRnm_mod(modes,radii);
        block(replace)=dRq(replace);
        dRnm_mod(modes,radii)=block;
    end
end

Rnm=Rnm(:,expand);
dRnm_mod=dRnm_mod(:,expand);

% if ~allvalues
%     Rnm=Rnm(:);
%     dRnm_mod=dRnm_mod(:);
% end

