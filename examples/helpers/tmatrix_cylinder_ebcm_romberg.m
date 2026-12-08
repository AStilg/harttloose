function [T,R,RgQ,Q]=tmatrix_cylinder_ebcm_romberg(nmax,k_medium,k_particle,wh,absOrders);
% tmatrix_cylinder_ebcm - computes EBCM T-matrix for cylinders using
%                         romberg integration (it seems faster)
%
% usage:
% [T,R,RgQ,Q]=tmatrix_cylinder_ebcm_romberg(nmax,k_medium,k_particle,wh);
%
% Optional absOrders selects |m| blocks. Omitted orders have zero entries
% in the usual full-size indexing. The default computes all orders.
%
% where,
% nmax       - the number of "radial" basis functions to terminate. Found using
%              Wiscombe or Brock condition.
% k_medium   - wave number in the medium.
% k_particle - wave number in the particle.
% wh         - [width,height]
%
% T         - T-matrix
% R         - external reg-to-internal reg matrix.
%
% this code is needed to generate example outputs.
% 
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

ac=wh/2;

% nmax=10;
% ac=[1,1.001]/2;
% k_medium=2*pi;
% k_particle=2*pi*1.2;

nmaxs=nmax;
if numel(nmaxs)==1
    nmaxs=[nmax,nmax];
end
nmax=max(nmaxs);
if nargin<5
    absOrders=0:nmax;
end
validateattributes(absOrders,{'numeric'},{'vector','integer','nonnegative','<=',nmax,'nonempty'});
absOrders=unique(absOrders(:).');

syms theta phi real;
syms r real positive;
rv=r*[sin(theta)*cos(phi),sin(theta)*sin(phi),cos(theta)];

r1=subs(rv,r,ac(2)/cos(theta));
der1=diff(r1,theta);
dpr1=diff(r1,phi);
cp1=simplify(cross(der1,dpr1),'Steps',100);
% subs(subs(cp1,eta,.7),phi,0)

r2=subs(rv,r,ac(1)/sin(theta)/cos(phi));
der2=diff(r2,theta);
dpr2=diff(r2,phi);
cp2=simplify(cross(der2,dpr2));

r3=subs(rv,r,-ac(2)/cos(theta));
der3=diff(r3,theta);
dpr3=diff(r3,phi);
cp3=simplify(cross(der3,dpr3),'Steps',100);

% thetasol=isolate(r3(1)==r2(1),theta);


thetax = mod(atan2(ac(1),ac(2))+2*pi,2*pi);


% thetax-double(vpa(simplify(rhs(subs(thetasol,[phi],[0]))),16))
% c=1e-5;
ranges=[0,thetax];
ranges=[ranges;[ranges(2),pi-ranges(2)];[pi-ranges(2),pi]];

% create match points
match_points=2*(2*nmax+2)+10000;
match_points_pow2=round(log(match_points)/log(2));
match_points=2^(match_points_pow2)+1;

etan=zeros(match_points,size(ranges,1));

for ii=1:size(etan,2)
    etan(:,ii)=linspace(ranges(ii,1),ranges(ii,2),match_points)';
end

%% 1
fxyz1=matlabFunction(r1(1:2),'vars',[theta,phi]);
xyz1=fxyz1((etan(:,1)),0*etan(:,1));
xyz1(:,3)=double(r1(3));

fcp1=matlabFunction(cp1(3),'vars',[theta,phi]);
nxyz1=[0,0,1].*fcp1((etan(:,1)),0*etan(:,1));
%% 2
fxyz2=matlabFunction(r2(2:3),'vars',[theta,phi]); %simplify didn't work...
xyz2=fxyz2((etan(:,2)),0*etan(:,2));
xyz2=[double(r2(1))*ones(size(xyz2,1),1),xyz2];

fcp2=matlabFunction(cp2(1),'vars',[theta,phi]);
nxyz2=[1,0,0].*fcp2((etan(:,2)),0*etan(:,2));
%% 3
fxyz3=matlabFunction(r3(1:2),'vars',[theta,phi]); %simplify didn't work...
xyz3=fxyz3((etan(:,3)),0*etan(:,3));
xyz3(:,3)=double(r3(3));

fcp3=matlabFunction(cp3(3),'vars',[theta,phi]);
nxyz3=[0,0,1].*fcp3((etan(:,3)),0*etan(:,3));
%%


[nxrtp,rtp]=xyzv2rtpv([nxyz1;nxyz2;nxyz3],[xyz1;xyz2;xyz3]);
etan=etan(:);

% % plotting to check normals.
% figure(4)
% plot(xyz1(:,1),xyz1(:,3));
% hold on
% plot(xyz2(:,1),xyz2(:,3));
% plot(xyz3(:,1),xyz3(:,3));
% 
% plot((xyz1(:,1)+nxyz1(:,1).*[0,1])',(xyz1(:,3)+nxyz1(:,3).*[0,1])');
% hold on
% plot((xyz2(:,1)+nxyz2(:,1).*[0,1])',(xyz2(:,3)+nxyz2(:,3).*[0,1])');
% plot((xyz3(:,1)+nxyz3(:,1).*[0,1])',(xyz3(:,3)+nxyz3(:,3).*[0,1])');
% hold off
% %%
% 
% figure(5)
% plot(etan(:),rtp)
% 
% pause

%% all coordinates have been determined.

[n,m]=combined_index((1:nmax*(nmax+2)).');
active=find(ismember(abs(m),absOrders));
n=n(active);
m=m(active);

% Store each mode contiguously for the repeated surface integrals.
[M1,N1,~,~,M,N]=vswf_vector(n,m,k_medium*rtp(:,1),rtp(:,2),rtp(:,3));
[M3,N3]=vswf_vector(n,m,k_particle*rtp(:,1),rtp(:,2),rtp(:,3),3);
% The original surface product conjugates only the external field.
M1=M1';
N1=N1';
M=M';
N=N';
M3=M3.';
N3=N3.';
orders=unique(m).';
lci=nmax*(nmax+2);
Q=sparse(2*lci,2*lci);
RgQ=Q;
T=Q;
R=Q;
for k=1:length(orders)
    rows=find(m==orders(k));
    count=length(rows);
    dest=[active(rows);active(rows)+lci];
    % Rotation fixes m. Reflection fixes degree parity within each
    % polarization and reverses it across polarizations.
    parity=mod([n(rows);n(rows)+1],2);
    mask=parity==parity.';
    if orders(k)==0
        mask(1:count,count+1:end)=false;
        mask(count+1:end,1:count)=false;
    end
    % Each allowed parity uses just two of the four cross products.
    % Keep the Romberg summation order for the ill-conditioned tall cylinder.
    q=zeros(2*count);
    rgq=q;
    for i=1:count
        mi=reshape(M3(:,rows(i)),[],3);
        ni=reshape(N3(:,rows(i)),[],3);
        for j=1:count
            col=rows(j);
            if mask(j,i)
                q([j,j+count],[i,i+count])=integral_pair(nxrtp,rtp(:,2), ...
                    ni,mi,M1(:,col),N1(:,col),k_medium,k_particle,true);
                rgq([j,j+count],[i,i+count])=integral_pair(nxrtp,rtp(:,2), ...
                    ni,mi,M(:,col),N(:,col),k_medium,k_particle,true);
            elseif mask(j+count,i)
                q([j,j+count],[i,i+count])=integral_pair(nxrtp,rtp(:,2), ...
                    mi,ni,M1(:,col),N1(:,col),k_medium,k_particle,false);
                rgq([j,j+count],[i,i+count])=integral_pair(nxrtp,rtp(:,2), ...
                    mi,ni,M(:,col),N(:,col),k_medium,k_particle,false);
            end
        end
    end
    Q(dest,dest)=conj(1i*q/2/pi);
    RgQ(dest,dest)=conj(1i*rgq/2/pi);
    for col=1:length(dest)
        block=dest(mask(:,col));
        % Retain the original tall least-squares rank threshold.
        if nargout>=2
            rhs=zeros(2*lci,1);
            rhs(dest(col))=1;
            R(block,dest(col))=-(Q(:,block)\rhs);
        end
        T(dest(col),block)=-(Q(block,:).'\RgQ(dest(col),:).').';
    end
end

if nargin<5
    T=full(T);
    if nargout>=2
        R=full(R);
    end
end

function q=integral_pair(normal,theta,A,B,M,N,km,kp,diagonal)
first=ndotxietaphicross_romberg(normal,A,reshape(M,[],3),theta,3);
second=ndotxietaphicross_romberg(normal,B,reshape(N,[],3),theta,3);
x=km*(kp*first+km*second);
y=km*(kp*second+km*first);
if diagonal
    q=[x,0;0,y];
else
    q=[0,-x;-y,0];
end
