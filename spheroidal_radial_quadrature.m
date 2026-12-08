function [R,dR,values,sumz]=spheroidal_radial_quadrature(kind,isProlate,U,r,rowDegree,rows,m,c,xi,N,natural,wantDerivative,fullTables,wantSumz,eigenvalues)
% spheroidal_radial_quadrature - radial spheroidal functions of the first
%                               (kind=1) or second (kind=2) kind from the
%                               angular integral of spherical wavefunctions.
%
% USAGE:
%
% [R,dR]=spheroidal_radial_quadrature(kind,isProlate,U,r,rowDegree,rows,m,c,xi)
%
% or
%
% [R,dR,values,sumz]=spheroidal_radial_quadrature(kind,isProlate,U,r, ...
%     rowDegree,rows,m,c,xi,N,natural,wantDerivative,fullTables,wantSumz, ...
%     eigenvalues)
%
% For example, R2 for every degree of one parity:
%
% [U,r]=spheroidal_u_coefficients(isProlate,isOdd,m,c);
% [R2,dR2]=spheroidal_radial_quadrature(2,isProlate,U,r,r,1:numel(r),m,c,xi);
%
% spheroidalR1 and spheroidalR2 use this; it is the method behind R2 and
% the fallback for R1 where its Bessel series cancels.
%
% The spherical wavefunction z_d(c*r)P_d(cos theta') of degree d, projected
% on the angular function S_n at fixed xi, is I2(n,d)*R_n(xi), with
% I2=i^(d-n)*U(n,d)/(2*pi) and z=j (kind 1) or y (kind 2).
%
% U, r            -- coefficients and degrees from spheroidal_u_coefficients
%                    (or a refined row); rowDegree the degree of each row.
% rows            -- rows of U to evaluate.
% m, c            -- azimuthal mode and size parameter.
% xi              -- radii (taken as a row).
% N               -- sets the number of angular nodes, 3*(N+1).
%                    Default numel(r)-1, as spheroidalR2 uses.
% natural         -- derivative xi*(xi^2-sigma)*dR/dxi, else (default) the
%                    modified one of spheroidalR2.
% wantDerivative  -- compute dR. Default: when it is requested.
% fullTables      -- tabulate every degree (historical spheroidalR2
%                    outputs). Default false.
% wantSumz        -- fill sumz. Default: when it is requested.
% eigenvalues     -- eigenvalue of each row of U, as spheroidal_u_coefficients
%                    returns them. Optional; with them, oblate R2 below
%                    xi=1/64 is continued from xi=1/64 along the radial
%                    equation, which is more accurate there.
%
% R, dR are numel(rows) x numel(xi). values holds every degree's estimate
% at the last radius evaluated; sumz the unnormalised table at every radius.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if nargin<10 || isempty(N)
    N=numel(r)-1;
end
if nargin<11 || isempty(natural)
    natural=false;
end
if nargin<12 || isempty(wantDerivative)
    wantDerivative=nargout>=2;
end
if nargin<13 || isempty(fullTables)
    fullTables=false;
end
if nargin<14 || isempty(wantSumz)
    wantSumz=nargout>=4;
end
xi=xi(:).';

% Near the focal disk the oblate coordinates are nearly cylindrical and xi
% passes smoothly through the disk: xi=0 is an ordinary point of the radial
% equation, whose only singular points are xi=+-i (the focal ring). R2 is
% analytic there, but the spherical multipoles behind the quadrature are
% centred on the disk and become nearly singular as xi->0. So evaluate the
% quadrature at xi=1/64, where it is accurate, and continue inward.
nearDisk=1/64;
if kind==2 && ~isProlate && nargin>=15 && ~isempty(eigenvalues) ...
        && ~fullTables && ~wantSumz && any(xi<nearDisk)
    near=xi<nearDisk;
    [Rfar,dRfar]=spheroidal_radial_quadrature(kind,isProlate,U,r,rowDegree,rows, ...
        m,c,[xi(~near),nearDisk],N,true,true,false,false);
    [Rnear,dRnear]=continue_to_disk(Rfar(:,end),dRfar(:,end),nearDisk,xi(near), ...
        eigenvalues(rows)-c.^2,m,c,natural);
    R=zeros(numel(rows),numel(xi));
    R(:,~near)=Rfar(:,1:end-1);
    R(:,near)=Rnear;
    dR=[];
    if wantDerivative
        dRfar=dRfar(:,1:end-1);
        if ~natural
            % modified derivative d/dxi(xi*(xi^2+1)*R)
            farXi=xi(~near);
            dRfar=dRfar+(3*farXi.^2+1).*Rfar(:,1:end-1);
        end
        dR=R;
        dR(:,~near)=dRfar;
        dR(:,near)=dRnear;
    end
    values=[];
    sumz=[];
    return
end

sigma=2*isProlate-1;
nd=r(:).';
I2=(1i).^(r(:).'-rowDegree(:)).*U/2/pi;

Rnm=zeros(numel(rows),numel(xi));
dRnm_mod=[];
if wantDerivative
    dRnm_mod=Rnm;
end
sumz=[];
if wantSumz
    sumz=zeros(numel(r),numel(r),numel(xi));
end

% Every degree d of the angular expansion gives R_n: the integral of
% y_d(c*r)P_d against S_n is I2(n,d)*R_n wherever the expansion behind it
% converges. Each radius takes, for each row, the degree whose estimate is
% most trustworthy (see degree_estimates). Far from the focal set that is
% where S_n has most of its weight, where the quadrature cancels least;
% nearer, lower degrees win. Degrees past the largest coefficient of every
% row never win, so the tables stop one degree after the last such peak.
if fullTables
    degrees=numel(r);
else
    [~,peak]=max(abs(U(rows,:)),[],2);
    degrees=min(numel(r),max(peak)+1);
end
nr=numel(rows);
I2rows=reshape(I2(rows,1:degrees),nr,1,degrees);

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
if kind==2
    rule(nearSet)=ceil(log2(a0./max(a(nearSet),2^-1000)));
end
% j_d(c*r)P_d is a regular wave, smooth over the angle at every radius, so
% kind 1 uses the plain rule throughout.

% Three nodes per degree resolve every rule; more only add rounding (at
% c=200, two per degree already lose two digits in places).
count=3*(N+1);
for g=unique(rule)
    members=find(rule==g);
    [eta,sth,measure]=angular_rule(count,g,a0,isProlate);
    neta=numel(eta);
    Y=2*legendre_degrees(nd,eta,m,sth).'.*measure.';
    % Every value is an entry of U*Y*product. Folding the output rows of U
    % into the quadrature weights leaves one matrix product per batch.
    % Multiply by all of U and then select, so a subset of rows has the
    % same rounding as the full set.
    W=Y.'*U.';
    W=W(:,rows);
    Wt=W.';
    absWt=abs(Wt);

    % A table of all quadrature nodes, radii and Bessel orders can be
    % larger than RAM. Bound each double-precision table to about 16 MiB.
    batchSize=max(1,floor(2^21/(neta*(2*numel(r)))));
    for first=1:batchSize:numel(members)
        batch=members(first:min(first+batchSize-1,numel(members)));
        nb=numel(batch);
        X=repmat(xi(batch),neta,1);
        [product,dtable]=radial_tables(X(:),repmat(eta,nb,1), ...
            repmat(sth,nb,1),nd(1:degrees),m,c,sigma,natural,wantDerivative,kind);

        % Node-by-(radius,degree) tables: rows of product run over the
        % nodes of one radius, then the next.
        [values,pick]=degree_estimates(Wt,absWt,product,neta,nr,nb,degrees,I2rows);
        Rnm(:,batch)=values(pick);
        if wantDerivative
            [derivs,pick]=degree_estimates(Wt,absWt,dtable,neta,nr,nb,degrees,I2rows);
            dRnm_mod(:,batch)=derivs(pick);
        end
        if wantSumz
            sumz(:,:,batch)=permute(values.*I2rows,[1,3,2]);
        end
    end
end
% every degree's estimate at the last radius
values=reshape(values(:,end,:),nr,degrees);
R=Rnm;
dR=dRnm_mod;
end

function [R,dR]=continue_to_disk(R0,P0,xi0,targets,lambda,m,c,natural)
% Oblate radial functions at targets<xi0 from R and the natural derivative
% P=xi*(xi^2+1)*dR/dxi at xi0, by Taylor steps along
% (s*R')'=(lambda-c^2*xi^2-m^2/s)*R with s=xi^2+1. lambda (one per row) is
% the unshifted eigenvalue. Multiplied by s this has polynomial
% coefficients, s^2*R''+2*xi*s*R'-(lambda*s-c^2*xi^2*s-m^2)*R=0, so the
% Taylor coefficients follow from a short recurrence. Steps are short
% enough (kappa*h<=1) that each series converges quickly without
% cancellation; kappa bounds the local wavenumber.
lambda=lambda(:);
kappa=abs(c)+sqrt(max(abs(lambda)))+m+1;
[targets,order]=sort(targets(:).','descend');
R=zeros(numel(R0),numel(targets));
dR=R;
x=xi0;
value=R0(:);
slope=P0(:)./(xi0.*(xi0.^2+1)); % dR/dxi
for k=1:numel(targets)
    span=x-targets(k);
    steps=max(1,ceil(span*kappa));
    h=span/steps;
    for step=1:steps
        [value,slope]=taylor_step(value,slope,x,-h,lambda,m,c);
        x=x-h;
    end
    x=targets(k); % no drift
    R(:,order(k))=value;
    if natural
        dR(:,order(k))=x.*(x.^2+1).*slope;
    else
        dR(:,order(k))=(3*x.^2+1).*value+x.*(x.^2+1).*slope;
    end
end
end

function [value,slope]=taylor_step(value,slope,x0,h,lambda,m,c)
% One Taylor step of the oblate radial equation from x0 to x0+h, in the
% scaled variable tau=(xi-x0)/h: R=sum_k b(:,k+1).*tau.^k, evaluated at
% tau=1. Polynomial coefficients in tau (ascending powers):
s=[x0^2+1,2*x0*h,h^2];                 % xi^2+1
A=conv(s,s);                           % s^2
B=2*h*conv([x0,h],s);                  % h*2*xi*s
xi2s=conv(conv([x0,h],[x0,h]),s);      % xi^2*s
% C=-h^2*(lambda*s-c^2*xi^2*s-m^2), one row per mode
C=-h^2*(lambda.*[s,0,0]-c.^2.*xi2s-[m^2,0,0,0,0]);
terms=80;
b=zeros(numel(value),terms+1);
b(:,1)=value;
b(:,2)=h*slope;
size0=abs(b(:,1))+abs(b(:,2));
quiet=0;
for k=0:terms-2
    % coefficient of tau^k, solved for b_{k+2}
    acc=zeros(numel(value),1);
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

function [estimates,pick]=degree_estimates(Wt,absWt,table,neta,nr,nb,degrees,I2rows)
% The estimate of every row for every radius and degree, nr x nb x degrees,
% and the linear index of the one to keep for each row and radius.
%
% A degree's estimate goes wrong in two ways. Its quadrature sum cancels,
% which the same sum over absolute values bounds; this is what spoils
% degrees with a small share of S_n far from the focal set. Or the
% spherical expansion behind it stops converging, as high degrees do near
% the focal set; those estimates are not rounding errors and grow by
% orders of magnitude from one degree to the next. Correct estimates
% agree, so each is charged its rounding bound plus its distance from the
% nearer neighbouring degree. (A small eigenvector entry is not itself a
% fault: the entries are accurate relative to their size, and near the
% focal set the lowest degrees, with the smallest entries, are the best.)
table=reshape(table,neta,nb*degrees);
estimates=reshape(Wt*table,nr,nb,degrees)./I2rows;
score=eps*reshape(absWt*abs(table),nr,nb,degrees)./abs(I2rows);
if degrees>1
    gap=abs(diff(estimates,1,3));
    edge=inf(nr,nb);
    score=score+min(cat(3,edge,gap),cat(3,gap,edge));
end
[~,best]=min(score,[],3);
pick=(1:nr).'+nr*(0:nb-1)+nr*nb*(best-1);
end

function [product,dtable]=radial_tables(X,E,ST,d,m,c,sigma,natural,wantDerivative,kind)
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
if kind==1
    J=bessel_orders(orders,argument);
else
    J=neumann_orders(orders,argument);
end
[Pn,Pnext]=legendre_degrees(d,cosine,m,sine);
Jn=J(:,index);
product=Jn.*conj(Pn);
if ~wantDerivative
    dtable=[];
    return
end
dJ=c.^2.*X.*(d.*Jn./argument.^2-J(:,index+1)./argument);
angularDerivative=sqrt((1-m+d).*(d+m+1).*(2*d+1)./(2*d+3));
% X*(X^2-sigma)*dP/dX, without dividing by X^2-sigma and multiplying back.
XdP=sigma.*c.^2.*E.*X.*((-1-d).*E.*X.*Pn+ ...
    angularDerivative.*argument.*Pnext./c)./argument.^2;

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

function J=bessel_orders(orders,z)
% Spherical Bessel functions j by downward recurrence, which is stable for
% them, seeded with the library values at the two highest orders. Where
% those seeds would underflow, the library evaluates every order.
J=zeros(numel(z),numel(orders));
J(:,end-1:end)=sbesselj(orders(end-1:end),z);
for j=numel(orders)-1:-1:2
    J(:,j-1)=((2*orders(j)+1)./z).*J(:,j)-J(:,j+1);
end
weak=~(abs(J(:,end))>1e-250);
if any(weak)
    J(weak,:)=sbesselj(orders,z(weak));
end
end
