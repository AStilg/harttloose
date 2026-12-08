function [M,N,M2,N2,M3,N3,Norm,eigenvalues]=spheroidalvwf(isProlate,n,m,c,xi,eta,phi,htype);
% spheroidalvwf - compute the "unnormalised" vector spheroidal wavefunctions
% 				  of kinds (3), (4), (1) (corresponding to VSWF: 1,2,3).
%
% usage:
%
% [M,N]=spheroidalvwf(isProlate,n,m,c,xi,eta,phi,htype)
%
% [M,N]=spheroidalvwf(isProlate,n,m,c,allcoordinates,htype)
%
% [M,N,M2,M2,M3,M3]=spheroidalvwf(isProlate,n,m,c,xi,eta,phi)
%
% n, m        -- radial and azimuthal modes equal length arrays ok.
% c           -- interfocal number (not c/k)
% xi,eta, phi -- coordinates, vectors of N points.
% htype       -- 1: incoming, 2: outgoing, 3: regular (default: 3)
%
% allcoordinates -- is [N x (3,4,5)] which can also include sqrt(xi.^2-sigma)
% and sqrt(1-eta.^2) respectively.
%
% output:
%
% M,N,M2,N2,M3,N3 - if n,m are scalar then: outputs are [N x 3]. if n,m are
%					arrays then: [length(n) x 3N].
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

n=n(:).';
m=m(:).';

assert(length(n)==length(m), 'n must be same length as m.')

sigma=2*(isProlate)-1;

if nargin<8
    htype=0;
end

if nargin==6
    htype=eta;
end

if nargin<=6
    if size(xi,2)==3
        phi=xi(:,3);
        eta=xi(:,2);
        xi=xi(:,1);
    elseif size(xi,2)==4
        xi_f=xi(:,4);
        phi=xi(:,3);
        eta=xi(:,2);
        xi=xi(:,1);
    elseif size(xi,2)==5
        eta_f=xi(:,5);
        xi_f=xi(:,4);
        phi=xi(:,3);
        eta=xi(:,2);
        xi=xi(:,1);
    end
end

xi=xi(:);
xi(xi<isProlate+1e-15)=isProlate+1e-15; %no divide by zero hack.
eta=eta(:);
eta=min(max(eta,-1),1); % coordinate conversions can round past the poles
phi=phi(:);

assert(and(length(xi)==length(eta),length(eta)==length(phi)), 'Coordinates: xi, eta, phi must be same size.')

if ~exist('eta_f','var')
    eta_f=sqrt((1-eta).*(1+eta));
end

if ~exist('xi_f','var')
    if isProlate
        xi_f=sqrt(-1+xi).*sqrt(1+xi);
    else
        xi_f=sqrt(1+xi.^2);
    end
end

eta2_f=eta_f.^2;

if isProlate
    xieta2_f=(xi-eta).*(xi+eta);
    xieta_f=sqrt(xieta2_f);
else
    xieta2_f=(xi.^2+eta.^2);
    xieta_f=sqrt(xieta2_f);
end
xi2_f=xi_f.^2;

% Near the focal set the assembly of regular fields from S and R cancels
% terms of size 1/(xi^2-sigma*eta^2) (the focal ring of oblate, the foci of
% prolate spheroids) and 1/sqrt(xi^2-1) (the prolate focal segment). There,
% regular fields are also evaluated as their finite expansion in spherical
% vector wavefunctions, which has no such singularity, and whichever form
% amplifies rounding less is kept (see regular_spherical below).
amplification=1./xieta2_f;
if isProlate
    amplification=max(amplification,1./xi_f);
end
spherical_points=find(amplification>1e2);
if c==0
    spherical_points=[];
end
spherical_weights=cell(1,length(m));

% determine what's needed.
% find unique abs(m)...
nmax=max(n);
parities=mod(n+m,2); %1 for odd.

[uniq_m]=unique(abs(m));

R1nm=zeros(length(m),length(xi));
dR1nm=R1nm; % xi*(xi^2-sigma)*dR1/dxi
R2nm=R1nm;
dR2nm=R1nm; % xi*(xi^2-sigma)*dR2/dxi
Snm=R1nm;
dSnm=R1nm;
dphiSnm=R1nm;
eigenvalues=zeros(1,length(m)); %won't need to rotate.
Norm=zeros(1,length(m));

for ii=1:length(uniq_m)
    
    find_um=find(abs(m)==uniq_m(ii));
    parities_for_m=unique(parities(find_um));
    for jj=1:length(parities_for_m);
        find_parity=find(parities_for_m(jj)==parities(find_um));
        %vector of modes:
        
        nd=uniq_m(ii)+parities_for_m(jj)+2*[0:size(R1nm,1)-1]';
        indx=(n(find_um(find_parity))-parities_for_m(jj)-abs(m(find_um(find_parity))))/2+1;
        
        [Snmt,dSnmt,dphiSnmt,eigenvaluest,Normt]=spheroidalS1(isProlate,nmax+mod(nmax+uniq_m(ii),2)+parities_for_m(jj),uniq_m(ii),c,eta,true); %
        Snm(find_um(find_parity),:)=Snmt(indx,:);
        dSnm(find_um(find_parity),:)=dSnmt(indx,:);
        dphiSnm(find_um(find_parity),:)=dphiSnmt(indx,:);
        eigenvalues(find_um(find_parity))=eigenvaluest(indx);
        Norm(find_um(find_parity))=Normt(indx);

        if ~isempty(spherical_points)
            % Spheroidal mode n is sum_r i^(r-n) U(n,r) times the spherical
            % mode r, with U the coefficients spheroidalS1 uses.
            [Ut,rt]=spheroidal_u_coefficients(isProlate,parities_for_m(jj),uniq_m(ii),c,ceil(nmax+mod(nmax+uniq_m(ii),2)+parities_for_m(jj)+abs(c)+15));
            for kk=1:length(indx)
                weights=(1i).^(rt.'-n(find_um(find_parity(kk)))).*Ut(indx(kk),:);
                keep=rt.'>0 & abs(weights)>1e-18*max(abs(weights));
                spherical_weights{find_um(find_parity(kk))}=[rt(keep),weights(keep).'];
            end
        end
        
        % Radial derivatives are carried in the natural form
        % xi*(xi^2-sigma)*dR/dxi, which stays accurate near the focal set.
        [R1nmt,dR1nmt]=spheroidalR1(isProlate,nmax+mod(nmax+uniq_m(ii),2)+parities_for_m(jj),uniq_m(ii),c,[xi,xi_f],true,'natural');
        
        R1nm(find_um(find_parity),:)=R1nmt(indx,:);
        dR1nm(find_um(find_parity),:)=dR1nmt(indx,:);
        
        if htype<3
            %as this part is SLOW, we will only calculate for unique values
            %of xi
            [uxi,~,ic]=unique(xi);
            % Only degrees through nmax are used, so ask the quadrature
            % behind spheroidalR2 for those rows alone rather than all of
            % them (spheroidalR2(...,true,'natural') with the same N).
            n_through=nmax+mod(nmax+uniq_m(ii),2)+parities_for_m(jj);
            N2=ceil(n_through+abs(double(c))+15);
            [U2,r2,lambda2]=spheroidal_u_coefficients(isProlate,parities_for_m(jj),uniq_m(ii),c,N2);
            [R2nmt,dR2nmt]=spheroidal_radial_quadrature(2,isProlate,U2,r2,r2,find(r2<=n_through), ...
                uniq_m(ii),c,uxi(:).',N2,true,true,false,false,lambda2);
            
            R2nm(find_um(find_parity),:)=R2nmt(indx,ic);
            dR2nm(find_um(find_parity),:)=dR2nmt(indx,ic);
        end
    end
    
end

%error check.
if length(n)==1
	Snm=Snm.';
	dSnm=dSnm.';
	dphiSnm=dphiSnm.';

	R1nm=R1nm.';
	dR1nm=dR1nm.';
	if htype<3
		R2nm=R2nm.';
		dR2nm=dR2nm.';
    end
else
	n=n';
	m=m';
    
    xi=xi.';
    eta=eta.';
    phi=phi.';
    
    xi_f=xi_f.';
    xi2_f=xi2_f.';
    
    eta_f=eta_f.';
    eta2_f=eta2_f.';
    
    xieta_f=xieta_f.';
    xieta2_f=xieta2_f.';
    
    eigenvalues=eigenvalues.';
    Norm=Norm.';
end

% Geometry and angular functions shared by every field kind.
geometry=struct('sigma',sigma,'c',c,'m',m,'sm',sign(m),'xi',xi,'eta',eta, ...
    'eta_f',eta_f,'eta2_f',eta2_f,'xi_f',xi_f,'xi2_f',xi2_f, ...
    'xieta_f',xieta_f,'xieta2_f',xieta2_f,'S',Snm,'dS',dSnm,'dpS',dphiSnm, ...
    'lambda',eigenvalues);
phase=repmat((sign(m)).^m.*exp(1i*m.*phi),[1,3]);

if and(nargout<3,~ismember(htype,1:3))
    error('htype must be 1, 2 or 3 when fewer than three outputs are requested.')
end

% Every field is linear in (R,D): build the regular part and the R2 part
% once and combine them.
[Mreg,Nreg]=vwf_fields(R1nm,dR1nm,geometry,phase,phase);
if ~isempty(spherical_points)
    [Mreg,Nreg]=regular_spherical(isProlate,c,n,m,spherical_weights, ...
        xi(spherical_points),eta(spherical_points),phi(spherical_points), ...
        xi_f(spherical_points),eta_f(spherical_points),xieta2_f(spherical_points), ...
        amplification(spherical_points),spherical_points,Mreg,Nreg);
end
if htype~=3
    [Mout,Nout]=vwf_fields(R2nm,dR2nm,geometry,phase,phase);
end

if or(nargout<3,htype>0)
    switch htype
        case 1
            M=Mreg+1i*Mout;
            N=Nreg+1i*Nout;
        case 2
            M=Mreg-1i*Mout;
            N=Nreg-1i*Nout;
        case 3
            M=Mreg;
            N=Nreg;
    end
    M2=0;
    N2=0;
    M3=0;
    N3=0;
else
    M=Mreg+1i*Mout;
    N=Nreg+1i*Nout;
    M2=Mreg-1i*Mout;
    % N of the second kind carries the phase (-sign(m)).^m, which is
    % (-1)^m times the phase of the others.
    N2=(-1).^m.*(Nreg-1i*Nout);
    M3=Mreg;
    N3=Nreg;
end

end

function [M,N]=regular_spherical(isProlate,c,n,m,weights,xi,eta,phi,xi_f,eta_f,xieta2_f,amplification,points,M,N)
% Regular fields at the given points from their expansion in regular
% spherical vector wavefunctions, sum_r w_r*sqrt(r(r+1))*[M_r,N_r], rotated
% to spheroidal components. Each (mode, point) keeps the expansion when its
% rounding amplification, sum|terms|/|field|, is below that of the
% spheroidal assembly (about 1/(xi^2-sigma*eta^2), or 1/sqrt(xi^2-1) on
% the prolate focal segment).
sigma=2*isProlate-1;
xi=xi(:); eta=eta(:); phi=phi(:); xi_f=xi_f(:); eta_f=eta_f(:);
xieta2_f=xieta2_f(:); amplification=amplification(:).';
np=length(xi);
modes=length(n);

% Spherical coordinates (radius in units of c/k) and the rotation from
% (r,theta) to (xi,eta) components, all as products of positive factors.
radius=sqrt(xi_f.^2.*eta_f.^2+xi.^2.*eta.^2);
theta=atan2(xi_f.*eta_f,xi.*eta);
a=(xi.*xi_f./(sqrt(xieta2_f).*radius)).';
b=(sigma.*eta.*eta_f./(sqrt(xieta2_f).*radius)).';

degrees=cell(modes,1); orders=degrees; values=degrees; rows=degrees;
for k=1:modes
    degrees{k}=weights{k}(:,1);
    values{k}=weights{k}(:,2);
    orders{k}=m(k)*ones(size(degrees{k}));
    rows{k}=k*ones(size(degrees{k}));
end
[pairs,~,where]=unique([vertcat(degrees{:}),vertcat(orders{:})],'rows');
W=sparse(vertcat(rows{:}),where,vertcat(values{:}),modes,size(pairs,1));

[Ms,Ns]=vswf_vector(pairs(:,1),pairs(:,2),c*radius,theta,phi,3);
scale=sqrt(pairs(:,1).*(pairs(:,1)+1));
Ms=Ms.*scale;
Ns=Ns.*scale;

block=@(F,j) F(:,(j-1)*np+(1:np));
rotate=@(F) [a.*block(F,1)+b.*block(F,2), b.*block(F,1)-a.*block(F,2), block(F,3)];
Fm=W*Ms;
Fn=W*Ns;
largest=@(F) max(max(abs(block(F,1)),abs(block(F,2))),abs(block(F,3)));
terms=max(largest(abs(W)*abs(Ms)),largest(abs(W)*abs(Ns)));
field=max(largest(Fm),largest(Fn));
use=terms<amplification.*field;
Fm=rotate(Fm);
Fn=rotate(Fn);

for j=1:3
    if modes==1
        % a single mode is laid out [points x 3]
        M(points(use),j)=Fm(1,(j-1)*np+find(use));
        N(points(use),j)=Fn(1,(j-1)*np+find(use));
    else
        % modes are rows, components are blocks of point columns
        columns=(j-1)*size(M,2)/3+points;
        current=M(:,columns); replacement=block(Fm,j);
        current(use)=replacement(use); M(:,columns)=current;
        current=N(:,columns); replacement=block(Fn,j);
        current(use)=replacement(use); N(:,columns)=current;
    end
end
end

function [M,N]=vwf_fields(R,D,g,phaseM,phaseN)
% M and N for one radial function R and its natural derivative
% D=xi*(xi^2-sigma)*dR/dxi. Terms singular at the focal set or on the axis
% are written so that the vanishing factors (xi^2-sigma, 1-eta^2) multiply
% rather than appear as differences.
sigma=g.sigma; c=g.c; m=g.m; sm=g.sm; xi=g.xi; eta=g.eta;
eta_f=g.eta_f; eta2_f=g.eta2_f; xi_f=g.xi_f; xi2_f=g.xi2_f;
xieta_f=g.xieta_f; xieta2_f=g.xieta2_f;
S=g.S; dS=g.dS; dpS=g.dpS; lambda=g.lambda;

dR=D+(3*xi.^2-sigma).*R; % d/dxi(xi(xi^2-sigma)R)
dxiR=D./(xi.*xi2_f);

M=[sigma.*(1i.*m.*eta.*S.*R)./(xi_f.*xieta_f), ...
    -sm.*(1i.*xi.*dpS.*R)./xieta_f, ...
    xi_f.*(xi.*dS.*R-eta_f.*sigma.*eta.*S.*dxiR)./xieta2_f].*phaseM;

% m*xi*dpS*R*(1/(xi^2-sigma)-1/(xi^2-sigma*eta^2))/sqrt(1-eta^2), with the
% difference of reciprocals taken exactly; it vanishes on the axis.
polarTerm=sigma.*m.*xi.*sm.*dpS.*R.*eta_f./(xi2_f.*xieta2_f);
% (xi^2+sigma*eta^2*(1+eta^2-3*sigma*xi^2))/(xi^2-sigma*eta^2), likewise.
fcoef=2*sigma.*eta.^2.*eta2_f./xieta2_f+(1-3*eta.^2);

N=[(sigma.*(fcoef.*S+eta.*eta_f.*dS)./xieta2_f.*dxiR - ...
    xi.*(2*sigma.*eta./xieta2_f.*eta_f.*dS-(sigma.*c.^2.*eta2_f+lambda).*S).*R./xieta2_f + ...
    polarTerm).*xi_f./xieta_f, ...
    ((dS.*(-2*xi.^2.*xi2_f./xieta2_f.*R+dR)./xieta2_f) - ...
    sigma.*eta.*eta_f.*S.*(-2.*D./xieta2_f+(sigma.*m.^2./xi2_f-c.^2.*xi2_f+lambda).*R)./xieta2_f + ...
    sigma.*m.*eta.*R.*sm.*dpS./xi2_f)./xieta_f, ...
    1i*((sm.*dpS.*(xieta2_f.*R+D)+sigma.*m.*eta.*R.*dS)./xieta2_f./xi_f)].*phaseN/c;
end
