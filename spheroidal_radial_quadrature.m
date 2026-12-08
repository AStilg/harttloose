function [Rnm,dRnm_mod,Rnm_full,sumz]=spheroidal_radial_quadrature(kind,isProlate,U,r,n,rows,m,c,xi,N,natural,doderivative,fulltables,dosumz,eigenvalues)
% spheroidal_radial_quadrature - calculates the radial spheroidal
%                                wavefunctions of the first (kind=1) or
%                                second (kind=2) kind from the angular
%                                integral of spherical wavefunctions.
%
% usage:
% [Rnm,dRnm_mod]=spheroidal_radial_quadrature(kind,isProlate,U,r,n,rows,m,c,xi)
%
% or
%
% [Rnm,dRnm_mod,Rnm_full,sumz]=spheroidal_radial_quadrature(kind,isProlate, ...
%     U,r,n,rows,m,c,xi,N,natural,doderivative,fulltables,dosumz,eigenvalues)
%
% e.g. R2 of every degree of one parity:
% [U,r]=spheroidal_u_coefficients(isProlate,isOdd,m,c);
% [Rnm,dRnm_mod]=spheroidal_radial_quadrature(2,isProlate,U,r,r,1:length(r),m,c,xi);
%
% kind         - 1 for R1, 2 for R2.
% U, r         - coefficients and degrees from spheroidal_u_coefficients.
% n            - mode degree of each row of U.
% rows         - rows of U to calculate.
% xi           - radial coordinates.
% N            - 3*(N+1) angular points. default: length(r)-1.
% natural      - true for xi*(xi^2-sigma)*dR/dxi. default: false, the
%                modified derivative of spheroidalR2.
% doderivative - default: when dRnm_mod is requested.
% fulltables   - every degree at every radius (the Rnm_full and sumz of
%                spheroidalR2). default: false.
% dosumz       - default: when sumz is requested.
% eigenvalues  - optional, from spheroidal_u_coefficients. Improves oblate
%                R2 below xi=1/64.
%
% Rnm and dRnm_mod are [length(rows) x length(xi)]. Rnm_full is every
% degree's estimate at the last radius, sumz the unnormalised integrals at
% every radius.
%
% NOTE: z_d(c*r)P_d(cos(theta')) of degree d, projected on S_n at fixed xi,
% is I2(n,d)*R_n(xi) with I2=i^(d-n)*U(n,d)/(2*pi) and z=j (kind 1) or y
% (kind 2). Every degree gives R_n; the most trustworthy one is kept.
%
% spheroidalR1 uses this where its bessel series cancels; spheroidalR2
% uses it throughout.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if nargin<10 || isempty(N)
    N=length(r)-1;
end
if nargin<11 || isempty(natural)
    natural=false;
end
if nargin<12 || isempty(doderivative)
    doderivative=nargout>=2;
end
if nargin<13 || isempty(fulltables)
    fulltables=false;
end
if nargin<14 || isempty(dosumz)
    dosumz=nargout>=4;
end
xi=xi(:).';

% oblate R2 near the focal disk: xi=0 is an ordinary point of the radial
% equation (it is singular only at xi=+-i, the focal ring) but the
% spherical multipoles are centred on the disk. so evaluate at xi=1/64 and
% continue inward along the radial equation.
xi_disk=1/64;
if kind==2 && ~isProlate && nargin>=15 && ~isempty(eigenvalues) ...
        && ~fulltables && ~dosumz && any(xi<xi_disk)
    near=xi<xi_disk;
    [Rfar,dRfar]=spheroidal_radial_quadrature(kind,isProlate,U,r,n,rows, ...
        m,c,[xi(~near),xi_disk],N,true,true,false,false);
    [Rnear,dRnear]=continue_to_disk(Rfar(:,end),dRfar(:,end),xi_disk,xi(near), ...
        eigenvalues(rows)-c.^2,m,c,natural);
    Rnm=zeros(length(rows),length(xi));
    Rnm(:,~near)=Rfar(:,1:end-1);
    Rnm(:,near)=Rnear;
    dRnm_mod=[];
    if doderivative
        dRfar=dRfar(:,1:end-1);
        if ~natural
            %modified derivative d/dxi(xi*(xi^2+1)*R)
            xi_far=xi(~near);
            dRfar=dRfar+(3*xi_far.^2+1).*Rfar(:,1:end-1);
        end
        dRnm_mod=Rnm;
        dRnm_mod(:,~near)=dRfar;
        dRnm_mod(:,near)=dRnear;
    end
    Rnm_full=[];
    sumz=[];
    return
end

sigma=2*isProlate-1;
nd=r(:).';
I2=(1i).^(r(:).'-n(:)).*U/2/pi;

Rnm=zeros(length(rows),length(xi));
dRnm_mod=[];
if doderivative
    dRnm_mod=Rnm;
end
sumz=[];
if dosumz
    sumz=zeros(length(r),length(r),length(xi));
end

% degrees past the largest coefficient of every row never win (see
% degree_estimates), so stop one degree after the last peak.
if fulltables
    degrees=length(r);
else
    [~,peak]=max(abs(U(rows,:)),[],2);
    degrees=min(length(r),max(peak)+1);
end
nr=length(rows);
I2r=reshape(I2(rows,1:degrees),nr,1,degrees);

% y_d(c*r)P_d is nearly singular where r is smallest (eta=0 prolate, eta=1
% oblate). radii closer than a0 to the focal set use a sinh-mapped rule
% (angle from that point = s*sinh(t)); radii in s<=a<2s share one rule.
% j_d(c*r)P_d is regular, so kind 1 always uses the plain rule.
a0=0.5;
if isProlate
    a=sqrt((xi-1).*(xi+1));
else
    a=abs(xi);
end
rule=zeros(size(xi));
nearset=a<a0;
if kind==2
    rule(nearset)=ceil(log2(a0./max(a(nearset),2^-1000)));
end

count=3*(N+1); %three points per degree. more only add rounding.
for g=unique(rule)
    members=find(rule==g);
    [eta,sth,measure]=angular_rule(count,g,a0,isProlate);
    neta=length(eta);
    Y=2*legendre_degrees(nd,eta,m,sth).'.*measure.';
    % fold U into the weights. use all of U then select, so a subset of
    % rows rounds the same as the full set.
    W=Y.'*U.';
    W=W(:,rows);
    Wt=W.';
    absW=abs(Wt);

    % keep each table to about 16 MiB.
    batchsize=max(1,floor(2^21/(neta*(2*length(r)))));
    for first=1:batchsize:length(members)
        batch=members(first:min(first+batchsize-1,length(members)));
        nb=length(batch);
        X=repmat(xi(batch),neta,1);
        [product,dtable]=radial_tables(X(:),repmat(eta,nb,1), ...
            repmat(sth,nb,1),nd(1:degrees),m,c,sigma,natural,doderivative,kind);

        [Rnm_full,pick]=degree_estimates(Wt,absW,product,neta,nr,nb,degrees,I2r);
        Rnm(:,batch)=Rnm_full(pick);
        if doderivative
            [dRnm_full,pick]=degree_estimates(Wt,absW,dtable,neta,nr,nb,degrees,I2r);
            dRnm_mod(:,batch)=dRnm_full(pick);
        end
        if dosumz
            sumz(:,:,batch)=permute(Rnm_full.*I2r,[1,3,2]);
        end
    end
end
Rnm_full=reshape(Rnm_full(:,end,:),nr,degrees); %last radius
end

function [R,dR]=continue_to_disk(R0,P0,xi0,targets,lambda,m,c,natural)
% oblate R at targets<xi0 from R0 and the natural derivative P0 at xi0 by
% taylor steps of (s*R')'=(lambda-c^2*xi^2-m^2/s)*R, s=xi^2+1, lambda the
% unshifted eigenvalue of each row. times s it has polynomial coefficients:
% s^2*R''+2*xi*s*R'-(lambda*s-c^2*xi^2*s-m^2)*R=0.
% steps have kappa*h<=1, kappa bounding the local wavenumber.
lambda=lambda(:);
kappa=abs(c)+sqrt(max(abs(lambda)))+m+1;
[targets,order]=sort(targets(:).','descend');
R=zeros(length(R0),length(targets));
dR=R;
x=xi0;
value=R0(:);
slope=P0(:)./(xi0.*(xi0.^2+1)); %dR/dxi
for ii=1:length(targets)
    span=x-targets(ii);
    steps=max(1,ceil(span*kappa));
    h=span/steps;
    for jj=1:steps
        [value,slope]=taylor_step(value,slope,x,-h,lambda,m,c);
        x=x-h;
    end
    x=targets(ii); %no drift
    R(:,order(ii))=value;
    if natural
        dR(:,order(ii))=x.*(x.^2+1).*slope;
    else
        dR(:,order(ii))=(3*x.^2+1).*value+x.*(x.^2+1).*slope;
    end
end
end

function [value,slope]=taylor_step(value,slope,x0,h,lambda,m,c)
% one taylor step from x0 to x0+h in tau=(xi-x0)/h: R=sum_k b(:,k+1).*tau.^k
% at tau=1. polynomials in tau, ascending powers:
s=[x0^2+1,2*x0*h,h^2];                 %xi^2+1
A=conv(s,s);                           %s^2
B=2*h*conv([x0,h],s);                  %h*2*xi*s
xi2s=conv(conv([x0,h],[x0,h]),s);      %xi^2*s
C=-h^2*(lambda.*[s,0,0]-c.^2.*xi2s-[m^2,0,0,0,0]); %one row per mode
terms=80;
b=zeros(length(value),terms+1);
b(:,1)=value;
b(:,2)=h*slope;
size0=abs(b(:,1))+abs(b(:,2));
quiet=0;
for k=0:terms-2
    %coefficient of tau^k, solved for b_{k+2}
    acc=zeros(length(value),1);
    for j=1:min(4,k+2)
        if k-j+2>=0
            acc=acc+A(j+1)*(k-j+2)*(k-j+1)*b(:,k-j+3);
        end
    end
    for j=0:min(3,k+1)
        acc=acc+B(j+1)*(k-j+1)*b(:,k-j+2);
    end
    for j=0:min(4,k)
        acc=acc+C(:,j+1).*b(:,k-j+1);
    end
    b(:,k+3)=-acc/(A(1)*(k+2)*(k+1));
    if all(abs(b(:,k+3))<=eps*size0)
        quiet=quiet+1;
        if quiet>=3
            b=b(:,1:k+3);
            break
        end
    else
        quiet=0;
    end
end
powers=0:size(b,2)-1;
value=sum(b,2);
slope=(b*powers.')/h;
end

function [estimates,pick]=degree_estimates(Wt,absW,table,neta,nr,nb,degrees,I2r)
% estimates of every row for every radius and degree [nr x nb x degrees]
% and the index of the one to keep for each row and radius.
%
% an estimate goes wrong when its sum cancels (bounded by the same sum of
% absolute values) or when the spherical expansion behind it diverges, as
% high degrees do near the focal set. correct estimates agree, so each is
% charged its rounding bound plus its distance to the nearer neighbour.
table=reshape(table,neta,nb*degrees);
estimates=reshape(Wt*table,nr,nb,degrees)./I2r;
score=eps*reshape(absW*abs(table),nr,nb,degrees)./abs(I2r);
if degrees>1
    gap=abs(diff(estimates,1,3));
    edge=inf(nr,nb);
    score=score+min(cat(3,edge,gap),cat(3,gap,edge));
end
[~,best]=min(score,[],3);
pick=(1:nr).'+nr*(0:nb-1)+nr*nb*(best-1);
end

function [product,dtable]=radial_tables(X,E,ST,d,m,c,sigma,natural,doderivative,kind)
% integrands at (X,E)=(xi,eta), ST=sin(theta), for degrees d. small
% quantities (xi^2-sigma, r^2, sin(theta')) are formed from factors, not
% differences.
if sigma>0
    x2s=(X-1).*(X+1);
    r2=x2s+E.^2;
else
    x2s=X.^2+1;
    r2=X.^2+ST.^2;
end
rr=sqrt(r2);
kr=c.*rr;
costh=E.*X./rr; %cos(theta') of the spherical coordinates
sinth=sqrt(x2s).*ST./rr;

orders=d(1):d(end)+1;
indx=d-orders(1)+1;
if kind==1
    J=bessel_orders(orders,kr);
else
    J=neumann_orders(orders,kr);
end
[Pn,Pnext]=legendre_degrees(d,costh,m,sinth);
Jn=J(:,indx);
product=Jn.*conj(Pn);
if ~doderivative
    dtable=[];
    return
end
dJ=c.^2.*X.*(d.*Jn./kr.^2-J(:,indx+1)./kr);
dPfac=sqrt((1-m+d).*(d+m+1).*(2*d+1)./(2*d+3));
%X*(X^2-sigma)*dP/dX without dividing by X^2-sigma
XdP=sigma.*c.^2.*E.*X.*((-1-d).*E.*X.*Pn+ ...
    dPfac.*kr.*Pnext./c)./kr.^2;

dtable=X.*x2s.*Pn.*dJ+Jn.*XdP;
if ~natural
    dtable=(3*X.^2-sigma).*product+dtable;
end
end

function [eta,sth,measure]=angular_rule(count,g,a0,isProlate)
% points eta=cos(theta), sin(theta) and weights on [0,1]. g=0: gauss-
% legendre in theta. g>0: angle from the nearly singular point is
% s*sinh(t), s=a0*2^-g, gauss-legendre in t. rules are cached.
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
    if isProlate %nearly singular at theta=pi/2
        eta=sin(delta);
        sth=cos(delta);
    else %nearly singular at theta=0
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
% normalised associated legendre functions of degrees d and d+1, one column
% per degree. the recurrence of legendrecol with xflag, run down columns.
top=d(end)+1;
P=zeros(length(x),top-m+1);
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
% spherical neumann functions, forward recurrence for positive real z.
if ~isreal(z) || any(z <= 1e-15)
    J=sbessely(orders,z);
    return
end
J=zeros(length(z),length(orders));
J(:,1:2)=sbessely(orders(1:2),z);
for ii=2:length(orders)-1
    J(:,ii+1)=((2*orders(ii)+1)./z).*J(:,ii)-J(:,ii-1);
end
end

function J=bessel_orders(orders,z)
% spherical bessel functions, downward recurrence from the two highest
% orders. where those underflow, sbesselj does every order.
J=zeros(length(z),length(orders));
J(:,end-1:end)=sbesselj(orders(end-1:end),z);
for ii=length(orders)-1:-1:2
    J(:,ii-1)=((2*orders(ii)+1)./z).*J(:,ii)-J(:,ii+1);
end
weak=~(abs(J(:,end))>1e-250);
if any(weak)
    J(weak,:)=sbesselj(orders,z(weak));
end
end
