function [xyz,nxyz,w,PQRS]=rbc_surface(d,hbc,match_points);
% rbc_surface - quadrature points on the profile of the ADDA red blood cell
%               (-shape rbc) for stmatrix_surface_ebcm.
%
% usage:
% [xyz,nxyz,w]=rbc_surface(d,[h/d,b/d,c/d],match_points);
%
% The surface is the biconcave disc defined in the ADDA manual for its
% "rbc" shape, symmetric about the z-axis and the xy-plane:
%   rho^4 + 2S rho^2 z^2 + z^4 + P rho^2 + Q z^2 + R = 0,  rho^2 = x^2 + y^2.
% P, Q, R and S follow from the diameter d, the maximum width h, the
% minimum width b (at the centre) and the diameter c at the maximum width.
% The same three ratios give the ADDA option: -shape rbc <h/d> <b/d> <c/d>.
% This file uses no ADDA source code: the coefficients are solved here from
% the defining conditions. For ADDA see https://github.com/adda-team/adda
% and M. A. Yurkin and A. G. Hoekstra, J. Quant. Spectrosc. Radiat.
% Transfer 112, 2234-2247 (2011).
%
% The profile is parameterised by t in [0,pi] with rho = d/2*sin(t), which
% keeps the vertical rim smooth for Gauss-Legendre quadrature.
%
% where,
% d            - diameter.
% hbc          - [h/d, b/d, c/d] with h>b>=0 and 0<c<1.
% match_points - number of Gauss-Legendre points on the profile.
%
% outputs,
% xyz  - [N x 3] profile points at phi=0.
% nxyz - [N x 3] outward normal times the area factor |dr/dt x dr/dphi|.
% w    - [N x 1] quadrature weights in t.
% PQRS - [P,Q,R,S] for a unit diameter.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

hd=hbc(1);
bd=hbc(2);
cd=hbc(3);
assert(hd>bd,'RBC is not biconcave: the maximum width h must exceed b.');
assert(bd>=0,'The minimum width b must be non-negative.');
assert(cd>0 && cd<1,'c/d must lie in (0,1).');

% coefficients for unit diameter from the four conditions that define the
% shape, with F the left side of the surface equation:
%   F(d/2,0)=0      the rim lies on the surface,
%   F(0,b/2)=0      the centre has width b,
%   F(c/2,h/2)=0    the widest point lies on the surface,
%   dF/drho=0 at (c/2,h/2), so the width is a maximum there.
% They are linear in [P,Q,R,S].
ra=1/2;
zb=bd/2;
rc=cd/2;
zh=hd/2;
conditions=[ra^2,0,1,0;
    0,zb^2,1,0;
    rc^2,zh^2,1,2*rc^2*zh^2;
    1,0,0,2*zh^2];
PQRS=(conditions\-[ra^4;zb^4;rc^4+zh^4;2*rc^2]).';
P=PQRS(1);
Q=PQRS(2);
S=PQRS(4);

% z^2 is the larger root of z^4+B z^2+C=0. C=(rho^2-a^2)(rho^2+a^2+P)
% vanishes at the rim rho=a, so write z^2=(a-rho)*hz with hz smooth, and
% a-rho=sin(pi/4-t/2)^2.
a=1/2;
syms t real;
rho=sin(t)/2;
Bq=2*S*rho^2+Q;
Cq=(rho^2-a^2)*(rho^2+a^2+P);
hz=2*(a+rho)*(rho^2+a^2+P)/(Bq+sqrt(Bq^2-4*Cq));
z=sin(sym(pi)/4-t/2)*sqrt(hz);

frho=matlabFunction(d*[rho,diff(rho,t)],'vars',t);
fz=matlabFunction(d*[z,diff(z,t)],'vars',t);

[tn,w]=gausslegendreroot(match_points,[0,pi]);
tn=tn(:);
w=w(:);

rr=frho(tn);
zz=fz(tn);
% the root must stay real and positive along the whole profile.
assert(all(abs(imag([rr(:);zz(:)]))==0) && all(real(zz(tn<pi/2,1))>0), ...
    'These parameters do not give a closed biconcave profile.');

xyz=[rr(:,1),0*tn,zz(:,1)];
% dr/dt x dr/dphi at phi=0 is (-rho dz/dt, 0, rho drho/dt), outward.
nxyz=[-rr(:,1).*zz(:,2),0*tn,rr(:,1).*rr(:,2)];
