function [Rnm,dRnm_mod,eigenvalues,Rnm_full,sumz]=spheroidalR2(isProlate,n,m,c,xi,allvalues);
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
% valid input arguments:
% prolate: xi>=1.
% oblate: xi>=0.
%
% Default behaviour is that only the requested value is given.
%
% NOTE: The derivative is,
%
% dRnm_mod = \frac{d}{d\xi}(\xi(\xi^2-sign(c.^2))R_{nm}(c,\eta))
% thus:
% dR=(dRnm_mod+(sign(c.^2)-3.*xi.^2).*Rnm)./(xi.*(xi.^2-sign(c.^2)))
%
% NOTE: if allvalues, the last few rows are guaranteed to be wrong.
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

if n<abs(m)
    error('n must be greater or equal to |m|.')
end
m=abs(m);

% derived parameters:
xi=(xi(:).');
isOdd=mod(n+abs(m),2); %not needed for this method
N=ceil(n+abs(c)+15+floor(2./sqrt(min(xi(:)))));

% compute superposition weights:
[U,r,eigenvalues]=spheroidal_u_coefficients(isProlate,isOdd,abs(m),c,N);

% Ifac=U0(r==n,r==nd);

% Use the same quadrature order for every radius in the call.
[angle,weight]=gausslegendreroot(6*(N+1),[0,pi/2]);
eta=cos(angle);
sigma=2*isProlate-1;
nd=r.';
angular=legendrecol(r(end)+3,eta,m,1);
Y=2*angular(r-m+1,:).*(sin(angle).*weight).';
I2=(1i).^(r.'-r).*U/2/pi;

Rnm=zeros(numel(r),numel(xi));
dRnm_mod=Rnm;
if nargout>=5
    sumz=zeros(numel(r),numel(r),numel(xi));
end

% A table of all quadrature nodes, radii and Bessel orders can be larger
% than RAM. Bound each double-precision table to about 16 MiB per batch.
batchSize=max(1,floor(2^21/(numel(eta)*(2*numel(r)))));
orders=nd(1):nd(end)+1;
index=nd-orders(1)+1;
rows=(1:numel(r)).';
angularDerivative=sqrt((1-m+nd).*(nd+m+1).*(2*nd+1)./(2*nd+3));
for first=1:batchSize:numel(xi)
    batch=first:min(first+batchSize-1,numel(xi));
    [XI,ETA]=meshgrid(xi(batch),eta);
    X=XI(:);
    E=ETA(:);
    radius=sqrt(X.^2+sigma.*(E.^2-1));
    argument=c.*radius;

    J=neumann_orders(orders,argument);
    P=legendrecol(nd(end)+1,E.*X./radius,m,1);
    Jn=J(:,index);
    Pn=P(nd-m+1,:).';
    dJ=c.^2.*X.*(nd.*Jn./argument.^2-J(:,index+1)./argument);
    dP=sigma.*c.^2.*E.*((-1-nd).*E.*X.*Pn+ ...
        angularDerivative.*argument.*P(nd-m+2,:).'./c)./argument.^2./(X.^2-sigma);

    product=Jn.*conj(Pn);
    derivative=(3*X.^2-sigma).*product+X.*(X.^2-sigma).*(Pn.*dJ+Jn.*dP);
    % Columns of each table are ordered by radius within each degree.
    integrals=Y*reshape(product,numel(eta),[]);
    derivatives=Y*reshape(derivative,numel(eta),[]);
    sums=reshape(U*integrals,numel(r),numel(batch),numel(r));
    dsums=reshape(U*derivatives,numel(r),numel(batch),numel(r));

    for j=1:numel(batch)
        k=batch(j);
        if isProlate
            offset=floor((r-m)./(8.5*(abs(xi(k))-1)+1)/2);
        else
            offset=floor((r-m)./(4.5*abs(xi(k))+.5)/2);
        end
        cols=max(1,rows-offset-1);
        selected=sub2ind(size(U),rows,cols);
        values=reshape(sums(:,j,:),size(U));
        derivs=reshape(dsums(:,j,:),size(U));
        Rnm(:,k)=values(selected)./I2(selected);
        dRnm_mod(:,k)=derivs(selected)./I2(selected);
        if nargout>=5
            sumz(:,:,k)=values;
        end
    end
end
if nargout>=4
    Rnm_full=values./I2; % historical fourth output uses the last radius
end
if ~allvalues
    Rnm=Rnm(r==n,:);
    dRnm_mod=dRnm_mod(r==n,:);
end
end

function J=neumann_orders(orders,z)
% Positive real arguments admit forward recurrence for spherical Neumann
% functions. Seed with the library values at the first two required orders.
if ~isreal(z) || any(z <= 1e-15)
    J=sbessely(orders,z);
    return
end
J=zeros(numel(z),numel(orders));
J(:,1:2)=sbessely(orders(1:2),z);
for j=2:numel(orders)-1
    J(:,j+1)=((2*orders(j)+1)./z).*J(:,j)-J(:,j-1);
end
end
