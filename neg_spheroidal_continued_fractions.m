function F=neg_spheroidal_continued_fractions(isProlate,c,m,lambda,nd,tol)
% neg_spheroidal_continued_fractions - outputs the UNNORMALISED continued
% 								fraction d_{(-nd),n}^m(c)/d_{(-nd+2),n}^m(c) 
%								correponding to the eigenvalue of spheroidal 
%								mode n,m,c.
% note d_{-nd,n}^{m}/d_{-nd+2,n}^{m} -> d_{-r,n}^{m}/d_{-r+2,n}^{m} in Flammer.
%
% USAGE:
%
% F=neg_spheroidal_continued_fractions(isProlate,c,m,lambda,nd,tol);
%
% F 		- d_{(-nd),n}^m(c)/d_{(-nd+2),n}^m(c)
% isProlate - true/false
% c         - half interfocal distance.
% m			- azimuthal symmetry.
% lambda    - known eigenvalue, or a vector of them (one fraction each).
% nd        - target fraction n-mode.
% tol       - set tolerance.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if nargin<6
    tol=1e-15;
end

sigma_c=2*isProlate-1;

lambda=lambda(:).'; % a row: one fraction per column
lambda=lambda+sigma_c.*c^2; %to put back into offset form.

r=nd-abs(m); %algorithm was confusing me so I re-defined to match flammer.

sigma=mod(r+1,2);
sgn=(1-2*sigma);

%mathematica to the rescue.
xarg=@(k) (sigma_c.*c^2*(1-2*k+2*m-r)*(2-2*k+2*m-r))/((-1+2*m+2*(2-2*k-r))*(1+2*m+2*(2-2*k-r)))*(sigma_c.*c^2*(1-2*k-r)*(2-2*k-r))/((1+2*m+2*(-2*k-r))*(3+2*m+2*(-2*k-r))); %A*C
yarg=@(x,k) -lambda+(sigma_c.*c^2*(-1-2*m^2+2*(-2*k+m-r)*(1-2*k+m-r)))/((-1+2*m+2*(-2*k-r))*(3+2*m+2*(-2*k-r)))+(-2*k+m-r)*(1-2*k+m-r); %B

xarg_0=@(k) (sigma_c.*c^2*(1-2*k+2*m-r)*(2-2*k+2*m-r))/((-1+2*m+2*(2-2*k-r))*(1+2*m+2*(2-2*k-r))); %A

if r==2*m+1+sigma
%     disp('special case')
%     xarg_0=@(k) sgn*c^2/((r-3*sigma+2*k+2).*(r-2+2*k-3*sigma+2));
    xarg_0=@(k) sigma_c.*sgn*c^2/((r+1*sigma+2*k-2).*(r-4+2*k+1*sigma)); %A otherwise for problematic case.
end
x=zeros(1,length(lambda)); % one column per eigenvalue

[F,err]=continued_fractions_helper_neg(xarg,xarg_0,yarg,x,tol);
F_previous=F(1,:);

% A fraction that stopped on a NaN returns its last finite estimate.
failed=isnan(err);
F=F(2,:);
if any(failed)
    F(failed)=F_previous(failed);
    warning('Continued fraction did not converge (is nan)... outputting last result.')
end

end

function [F,err]=continued_fractions_helper_neg(xarg,xarg_0,yarg,x,tol);
% Each column is an independent fraction. A column stops updating once it
% converges (or produces a NaN), so it receives exactly the terms it would
% receive if it were evaluated alone.
x=x(:)';

P=zeros(3,length(x));
Q=zeros(3,length(x));

k=-1;
P(1,:)=1;
Q(1,:)=0;

k=k;
P(2,:)=0; %usually this would be the "offset term"... no offset for recursion.
Q(2,:)=1;

k=k+1;
P(3,:)=yarg(x,k).*P(2,:)-xarg_0(k)*P(1,:);
Q(3,:)=yarg(x,k).*Q(2,:)-xarg_0(k)*Q(1,:);

F=P(2:3,:)./Q(2:3,:);
active=abs(F(2,:)-F(1,:))>abs(F(2,:))*tol & ~any(isnan(F),1);
result=F;

while any(active)
    
    P(1:2,:)=P(2:3,:);
    Q(1:2,:)=Q(2:3,:);
    k=k+1;
    P(3,:)=(yarg(x,k).*P(2,:)-xarg(k)*P(1,:)); %negative ratio
    Q(3,:)=(yarg(x,k).*Q(2,:)-xarg(k)*Q(1,:));
    F=P(2:3,:)./Q(2:3,:);
    result(:,active)=F(:,active);
    
    active=active & abs(F(2,:)-F(1,:))>abs(F(2,:))*tol & ~any(isnan(F),1);
end
F=result;

err=abs(F(2,:)-F(1,:))./abs(F(2,:));

end
