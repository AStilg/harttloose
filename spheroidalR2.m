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
sigma=2*isProlate-1;
nd=r.';
I2=(1i).^(r.'-rowDegree).*U/2/pi;

% The historical full outputs need every degree for every radius.
fullTables=nargout>=4;

if allvalues || fullTables
    rows=(1:numel(r)).';
else
    rows=find(rowDegree==n);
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
offset=floor((rowDegree(rows)-m)./scale/2);
cols=max(1,(rowDegree(rows)-r(1))/2-offset);

% The integrand y_d(c*r)P_d over the angle is nearly singular where the
% spherical radius r is smallest (eta=0 prolate, eta=1 oblate). With delta
% the angular distance from that point, r^2/c^2=a^2+sin(delta)^2 where a
% below is the distance of the radius from the focal set. Radii with a<a0
% use a sinh-mapped rule (delta=s*sinh(t)) that resolves that scale; radii
% in an octave s<=a<2s share the rule for s.
a0=0.5;
if isProlate
    a=sqrt((xi-1).*(xi+1));
else
    a=abs(xi);
end
rule=zeros(size(xi));
nearSet=a<a0;
rule(nearSet)=ceil(log2(a0./max(a(nearSet),2^-1000)));

count=6*(N+1);
for g=unique(rule)
    members=find(rule==g);
    [eta,sth,measure]=angular_rule(count,g,a0,isProlate);
    neta=numel(eta);
    Y=2*legendre_degrees(nd,eta,m,sth).'.*measure.';
    if ~fullTables
        % Each selected value is one entry of U*Y*product. Folding the
        % output rows of U into the quadrature weights reduces the work
        % from a full matrix product per radius to one weighted sum per
        % selected entry.
        W=Y.'*U(rows,:).';
    end

    % A table of all quadrature nodes, radii and Bessel orders can be
    % larger than RAM. Bound each double-precision table to about 16 MiB.
    batchSize=max(1,floor(2^21/(neta*(2*numel(r)))));
    for first=1:batchSize:numel(members)
        batch=members(first:min(first+batchSize-1,numel(members)));
        nb=numel(batch);
        if fullTables
            degrees=numel(r);
        else
            degrees=max(cols(:,batch),[],'all');
        end
        X=repmat(xi(batch),neta,1);
        [product,dtable]=radial_tables(X(:),repmat(eta,nb,1), ...
            repmat(sth,nb,1),nd(1:degrees),m,c,sigma,natural);

        selected=rows+size(U,1)*(cols(:,batch)-1);
        if fullTables
            for j=1:nb
                k=batch(j);
                nodes=(j-1)*neta+(1:neta);
                values=U*(Y*product(nodes,:));
                derivs=U*(Y*dtable(nodes,:));
                Rnm(:,k)=values(selected(:,j))./I2(selected(:,j));
                dRnm_mod(:,k)=derivs(selected(:,j))./I2(selected(:,j));
                if nargout>=5
                    sumz(:,:,k)=values;
                end
            end
        else
            % Gather, for every node, the selected degree of each row and
            % radius.
            radiusOffset=repelem(0:nb-1,numel(rows));
            gather=(1:neta).'+neta*radiusOffset+neta*nb*(reshape(cols(:,batch),1,[])-1);
            rowWeights=repmat(W,1,nb);
            Rnm(:,batch)=reshape(sum(rowWeights.*product(gather),1),[],nb)./I2(selected);
            dRnm_mod(:,batch)=reshape(sum(rowWeights.*dtable(gather),1),[],nb)./I2(selected);
        end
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

function [product,dtable]=radial_tables(X,E,ST,d,m,c,sigma,natural)
% Integrands at the points (X,E)=(xi,eta) with ST=sin(theta)=sqrt(1-E.^2),
% for the degrees d. Every small quantity (xi^2-sigma, r^2, sin(theta'))
% is formed from factors that carry it, rather than as a difference of
% nearly equal numbers.
if sigma>0
    x2s=(X-1).*(X+1);
    r2=x2s+E.^2;
else
    x2s=X.^2+1;
    r2=X.^2+ST.^2;
end
radius=sqrt(r2);
argument=c.*radius;
cosine=E.*X./radius;   % cos(theta') of the spherical coordinates
sine=sqrt(x2s).*ST./radius;

orders=d(1):d(end)+1;
index=d-orders(1)+1;
J=neumann_orders(orders,argument);
[Pn,Pnext]=legendre_degrees(d,cosine,m,sine);
Jn=J(:,index);
dJ=c.^2.*X.*(d.*Jn./argument.^2-J(:,index+1)./argument);
angularDerivative=sqrt((1-m+d).*(d+m+1).*(2*d+1)./(2*d+3));
% X*(X^2-sigma)*dP/dX, without dividing by X^2-sigma and multiplying back.
XdP=sigma.*c.^2.*E.*X.*((-1-d).*E.*X.*Pn+ ...
    angularDerivative.*argument.*Pnext./c)./argument.^2;

product=Jn.*conj(Pn);
dtable=X.*x2s.*Pn.*dJ+Jn.*XdP;
if ~natural
    dtable=(3*X.^2-sigma).*product+dtable;
end
end

function [eta,sth,measure]=angular_rule(count,g,a0,isProlate)
% Nodes eta=cos(theta), sin(theta) and weights for d(eta) on [0,1].
% g=0: Gauss-Legendre in theta. g>0: theta measured from the nearly
% singular point as delta=s*sinh(t), s=a0*2^-g, Gauss-Legendre in t.
% Rules depend only on (count,g,isProlate) and are reused between calls.
persistent keys rules
if isempty(keys)
    keys=zeros(0,3);
    rules={};
end
slot=find(keys(:,1)==count & keys(:,2)==g & keys(:,3)==isProlate,1);
if ~isempty(slot)
    [eta,sth,measure]=rules{slot}{:};
    return
end
[x,w]=gausslegendreroot(count,[0,1]);
if g==0
    theta=pi/2*x;
    eta=cos(theta);
    sth=sin(theta);
    measure=sth.*(pi/2*w);
else
    s=a0*2^-g;
    T=asinh((pi/2)/s);
    delta=s*sinh(T*x);
    ddelta=T*w.*s.*cosh(T*x);
    if isProlate % nearly singular at theta=pi/2
        eta=sin(delta);
        sth=cos(delta);
    else         % nearly singular at theta=0
        eta=cos(delta);
        sth=sin(delta);
    end
    measure=sth.*ddelta;
end
if size(keys,1)>=64
    keys(1,:)=[];
    rules(1)=[];
end
keys(end+1,:)=[count,g,isProlate];
rules{end+1}={eta,sth,measure};
end

function [Pn,Pnext]=legendre_degrees(d,x,m,st)
% Normalised associated Legendre functions of degrees d and d+1 at the
% points x with st=sqrt(1-x.^2) supplied, one column per degree. This is
% the recurrence of legendrecol with xflag set, run down columns so each
% step writes contiguous memory.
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
    st=st.^m;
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
