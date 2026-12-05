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

% Use the same quadrature order for every radius in the call.
[angle,weight]=quadrature_nodes(6*(N+1));
eta=cos(angle);
sigma=2*isProlate-1;
nd=r.';
angular=legendrecol(r(end),eta,m,1);
Y=2*angular(r-m+1,:).*(sin(angle).*weight).';
I2=(1i).^(r.'-r).*U/2/pi;

% The historical full outputs need every degree for every radius.
fullTables=nargout>=4;

if allvalues || fullTables
    rows=(1:numel(r)).';
else
    rows=find(r==n);
end

% Each selected value is one entry of U*Y*product. Folding the output rows
% of U into the quadrature weights reduces the work from a full matrix
% product per radius to one weighted sum per selected entry.
if ~fullTables
    W=Y.'*U(rows,:).';
end

Rnm=zeros(numel(rows),numel(xi));
dRnm_mod=Rnm;
if nargout>=5
    sumz=zeros(numel(r),numel(r),numel(xi));
end

% Column of the selected degree for each output row and radius.
if isProlate
    scale=8.5*(abs(xi)-1)+1;
else
    scale=4.5*abs(xi)+.5;
end
offset=floor((r(rows)-m)./scale/2);
cols=max(1,rows-offset-1);

% A table of all quadrature nodes, radii and Bessel orders can be larger
% than RAM. Bound each double-precision table to about 16 MiB per batch.
neta=numel(eta);
batchSize=max(1,floor(2^21/(neta*(2*numel(r)))));
for first=1:batchSize:numel(xi)
    batch=first:min(first+batchSize-1,numel(xi));
    if fullTables
        degrees=numel(r);
    else
        degrees=max(cols(:,batch),[],'all');
    end
    d=nd(1:degrees);
    orders=d(1):d(end)+1;
    index=d-orders(1)+1;

    X=repmat(xi(batch),neta,1);
    X=X(:);
    E=repmat(eta,numel(batch),1);
    radius=sqrt(X.^2+sigma.*(E.^2-1));
    argument=c.*radius;

    J=neumann_orders(orders,argument);
    [Pn,Pnext]=legendre_degrees(d,E.*X./radius,m);
    Jn=J(:,index);
    dJ=c.^2.*X.*(d.*Jn./argument.^2-J(:,index+1)./argument);
    angularDerivative=sqrt((1-m+d).*(d+m+1).*(2*d+1)./(2*d+3));
    dP=sigma.*c.^2.*E.*((-1-d).*E.*X.*Pn+ ...
        angularDerivative.*argument.*Pnext./c)./argument.^2./(X.^2-sigma);

    product=Jn.*conj(Pn);
    derivative=(3*X.^2-sigma).*product+X.*(X.^2-sigma).*(Pn.*dJ+Jn.*dP);

    selected=rows+numel(r)*(cols(:,batch)-1);
    if fullTables
        for j=1:numel(batch)
            k=batch(j);
            nodes=(j-1)*neta+(1:neta);
            % Keep the original order of operations: the unselected entries
            % are dominated by cancellation and are sensitive to it.
            values=U*(Y*product(nodes,:));
            derivs=U*(Y*derivative(nodes,:));
            Rnm(:,k)=values(selected(:,j))./I2(selected(:,j));
            dRnm_mod(:,k)=derivs(selected(:,j))./I2(selected(:,j));
            if nargout>=5
                sumz(:,:,k)=values;
            end
        end
    else
        % Gather, for every node, the selected degree of each row and radius.
        nb=numel(batch);
        radiusOffset=repelem(0:nb-1,numel(rows));
        gather=(1:neta).'+neta*radiusOffset+neta*nb*(reshape(cols(:,batch),1,[])-1);
        rowWeights=repmat(W,1,nb);
        Rnm(:,batch)=reshape(sum(rowWeights.*product(gather),1),[],nb)./I2(selected);
        dRnm_mod(:,batch)=reshape(sum(rowWeights.*derivative(gather),1),[],nb)./I2(selected);
    end
end
if nargout>=4
    Rnm_full=values./I2; % historical fourth output uses the last radius
end
if ~allvalues && numel(rows)>1
    Rnm=Rnm(r==n,:);
    dRnm_mod=dRnm_mod(r==n,:);
end
end

function [angle,weight]=quadrature_nodes(count)
% Gauss-Legendre nodes depend only on their number, and repeated calls
% (one per azimuthal mode and parity) reuse a handful of orders.
persistent counts angles weights
if isempty(counts)
    counts=zeros(1,0);
    angles={};
    weights={};
end
slot=find(counts==count,1);
if isempty(slot)
    [angle,weight]=gausslegendreroot(count,[0,pi/2]);
    if numel(counts)>=16
        counts(1)=[];
        angles(1)=[];
        weights(1)=[];
    end
    counts(end+1)=count;
    angles{end+1}=angle;
    weights{end+1}=weight;
else
    angle=angles{slot};
    weight=weights{slot};
end
end

function [Pn,Pnext]=legendre_degrees(d,x,m)
% Normalised associated Legendre functions of degrees d and d+1 at the
% points x, one column per degree. This is the recurrence of legendrecol
% with xflag set, run down columns so each step writes contiguous memory.
top=d(end)+1;
P=zeros(numel(x),top-m+1);
P(:,1)=sqrt((2*m+1)/(4*pi)*prod(1-1/2./(1:m)))*ones(size(x));
if top>m
    P(:,2)=sqrt(2*m+3).*x.*P(:,1);
end
for ii=2:top-m
    jj=ii+m;
    a=sqrt((2*jj-1).*(2.*jj+1)./(jj-m)/(jj+m));
    b=sqrt((2*jj+1)*(jj-m-1)*(jj+m-1)./(jj-m)/(jj+m)/(2*jj-3));
    P(:,ii+1)=a*x.*P(:,ii)-b*P(:,ii-1);
end
Pn=P(:,d-m+1);
Pnext=P(:,d-m+2);
if m>0
    st=sqrt((1-x).*(1+x)).^m;
    Pn=Pn.*st;
    Pnext=Pnext.*st;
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
