function [T,R,c,RgQ,Q]=stmatrix_surface_ebcm(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,zmirror);
% stmatrix_surface_ebcm - computes EBCM sT-matrix for any axisymmetric
%                         surface given by quadrature points on its profile.
%
% usage:
% [sT,sR,c_d,sRgQ,sQ]=stmatrix_surface_ebcm(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w);
% [sT,sR,c_d,sRgQ,sQ]=stmatrix_surface_ebcm(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,zmirror);
%
% Optional absOrders selects |m| blocks. Omitted orders have zero entries
% in the usual full-size indexing. The default computes all orders.
% Optional zmirror (default false) uses mirror symmetry in the xy-plane.
% Set it true only for a surface symmetric under z -> -z, which halves the
% coupled blocks. True for an asymmetric surface gives a wrong T silently.
%
% NOTE: the profile is sampled in the xz-plane (phi=0, x>=0) by a parameter
% t along the generating curve. The azimuthal integral is done exactly. The
% focal set of the spheroidal coordinates (the line |z|<=c for prolate, the
% disc rho<=c for oblate) must lie strictly inside the surface.
%
% where,
% nmax       - the number of "radial" basis functions to terminate.
% k_medium   - wave number in the medium.
% k_particle - wave number in the particle.
% isProlate  - true/false, the spheroidal coordinate system.
% c          - interfocal distance (length units of xyz, not c*k).
% xyz        - [N x 3] profile points at phi=0.
% nxyz       - [N x 3] outward normal times the area factor |dr/dt x dr/dphi|.
% w          - [N x 1] quadrature weights in t.
%
% outputs,
% sT    - Tmatrix.
% sR    - external regular to internal regular matrix.
% c_d   - interfocal distance (as given).
% sRgQ  - regular internal-to-regular external couplings
% sQ    - regular internal-to-outgoing external couplings
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if nargin<9
    absOrders=0:nmax;
end
if nargin<10
    zmirror=false;
end
validateattributes(nmax,{'numeric'},{'scalar','integer','positive'});
validateattributes(absOrders,{'numeric'},{'vector','integer','nonnegative','<=',nmax,'nonempty'});
absOrders=unique(absOrders(:).');
validateattributes(xyz,{'numeric'},{'real','finite','ncols',3});
validateattributes(nxyz,{'numeric'},{'real','finite','size',size(xyz)});
w=w(:);
validateattributes(w,{'numeric'},{'real','finite','numel',size(xyz,1)});
assert(all(xyz(:,1)>=0) && all(abs(xyz(:,2))<=1e-12*max(abs(xyz(:)))), ...
    'Profile points must lie in the xz-plane with x>=0 (phi=0).');

% normals to spheroidal components. dS is the quadrature weight alone, the
% area factor is carried by the normal.
[nxepv,xep]=xyzv2xietaphiv(isProlate,c,nxyz,xyz);
dS=w;

%% all coordinates have been determined.

[n,m]=combined_index((0:nmax*(nmax+2)).');
active=find(ismember(abs(m),absOrders));
n=n(active);
m=m(active);

[M1,N1,~,~,M,N]=spheroidalvwf(isProlate,n,m,k_medium*c,xep(:,1:3));
[M3,N3,~,~,~,~]=spheroidalvwf(isProlate,n,m,k_particle*c,xep(:,1:3),3);

uniq_n=0:nmax;
%positive m;
J11=zeros(length(uniq_n),length(uniq_n),nmax+1);
J22=J11;
J12=J11;
J21=J11;
RgJ11=J11;
RgJ22=J11;
RgJ12=J11;
RgJ21=J11;
mJ11=J11;
mJ12=J11;
mJ21=J11;
mJ22=J11;
mRgJ11=J11;
mRgJ12=J11;
mRgJ21=J11;
mRgJ22=J11;

for ii=1:length(uniq_n)
    find_ni=find(n==ii-1);
    for jj=1:length(uniq_n)
        find_nj=find(n==jj-1);
        for kk=absOrders(absOrders<=min(ii-1,jj-1))
            i_indx=find(m(find_ni)==kk);
            j_indx=find(m(find_nj)==-kk);

            J11(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(M1(find_nj(j_indx),:).',[],3),dS);
            J22(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(N1(find_nj(j_indx),:).',[],3),dS);
            J12(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(N1(find_nj(j_indx),:).',[],3),dS);
            J21(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(M1(find_nj(j_indx),:).',[],3),dS);

            RgJ11(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(M(find_nj(j_indx),:).',[],3),dS);
            RgJ22(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(N(find_nj(j_indx),:).',[],3),dS);
            RgJ12(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(N(find_nj(j_indx),:).',[],3),dS);
            RgJ21(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(M(find_nj(j_indx),:).',[],3),dS);
        end
    end
end

for ii=1:length(uniq_n)
    find_ni=find(n==ii-1);
    for jj=1:length(uniq_n)
        find_nj=find(n==jj-1);
        for kk=absOrders(absOrders<=min(ii-1,jj-1))
            i_indx=find(m(find_ni)==-kk);
            j_indx=find(m(find_nj)==kk);

            mJ11(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(M1(find_nj(j_indx),:).',[],3),dS);
            mJ22(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(N1(find_nj(j_indx),:).',[],3),dS);
            mJ12(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(N1(find_nj(j_indx),:).',[],3),dS);
            mJ21(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(M1(find_nj(j_indx),:).',[],3),dS);

            mRgJ11(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(M(find_nj(j_indx),:).',[],3),dS);
            mRgJ22(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(N(find_nj(j_indx),:).',[],3),dS);
            mRgJ12(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(N(find_nj(j_indx),:).',[],3),dS);
            mRgJ21(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(M(find_nj(j_indx),:).',[],3),dS);
        end
    end
end
%%
Q11=sparse((nmax*(nmax+2)+1),(nmax*(nmax+2)+1));
Q21=Q11;
Q12=Q11;
Q22=Q11;
RgQ11=Q11;
RgQ21=Q11;
RgQ12=Q11;
RgQ22=Q11;
for m=absOrders
    ci=combined_index([m:nmax]',m)+1;
    [CI,CJ]=ndgrid(ci,ci);
    Q11_index_map=sub2ind((nmax*(nmax+2)+1)*[1,1],CI(:),CJ(:));

    Q11(Q11_index_map)=(-1).^m.*k_medium*(k_particle*J21([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*J12([m:nmax]+1,[m:nmax]+1,m+1));
    Q21(Q11_index_map)=(-1).^m.*k_medium*(k_particle*J22([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*J11([m:nmax]+1,[m:nmax]+1,m+1));
    Q12(Q11_index_map)=(-1).^m.*k_medium*(k_particle*J11([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*J22([m:nmax]+1,[m:nmax]+1,m+1));
    Q22(Q11_index_map)=(-1).^m.*k_medium*(k_particle*J12([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*J21([m:nmax]+1,[m:nmax]+1,m+1));

    RgQ11(Q11_index_map)=(-1).^m.*k_medium*(k_particle*RgJ21([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*RgJ12([m:nmax]+1,[m:nmax]+1,m+1));
    RgQ21(Q11_index_map)=(-1).^m.*k_medium*(k_particle*RgJ22([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*RgJ11([m:nmax]+1,[m:nmax]+1,m+1));
    RgQ12(Q11_index_map)=(-1).^m.*k_medium*(k_particle*RgJ11([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*RgJ22([m:nmax]+1,[m:nmax]+1,m+1));
    RgQ22(Q11_index_map)=(-1).^m.*k_medium*(k_particle*RgJ12([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*RgJ21([m:nmax]+1,[m:nmax]+1,m+1));
    if m>0
        Q11_index_map2=sub2ind((nmax*(nmax+2)+1)*[1,1],CI(:)-2*m,CJ(:)-2*m);
        Q11(Q11_index_map2)=(-1).^m.*k_medium*(k_particle*mJ21([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*mJ12([m:nmax]+1,[m:nmax]+1,m+1));
        Q21(Q11_index_map2)=(-1).^m.*k_medium*(k_particle*mJ22([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*mJ11([m:nmax]+1,[m:nmax]+1,m+1));
        Q12(Q11_index_map2)=(-1).^m.*k_medium*(k_particle*mJ11([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*mJ22([m:nmax]+1,[m:nmax]+1,m+1));
        Q22(Q11_index_map2)=(-1).^m.*k_medium*(k_particle*mJ12([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*mJ21([m:nmax]+1,[m:nmax]+1,m+1));

        RgQ11(Q11_index_map2)=(-1).^m.*k_medium*(k_particle*mRgJ21([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*mRgJ12([m:nmax]+1,[m:nmax]+1,m+1));
        RgQ21(Q11_index_map2)=(-1).^m.*k_medium*(k_particle*mRgJ22([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*mRgJ11([m:nmax]+1,[m:nmax]+1,m+1));
        RgQ12(Q11_index_map2)=(-1).^m.*k_medium*(k_particle*mRgJ11([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*mRgJ22([m:nmax]+1,[m:nmax]+1,m+1));
        RgQ22(Q11_index_map2)=(-1).^m.*k_medium*(k_particle*mRgJ12([m:nmax]+1,[m:nmax]+1,m+1)+k_medium*mRgJ21([m:nmax]+1,[m:nmax]+1,m+1));
    end
end
%% solve each coupled block of modes.

Tu=sparse(2*(nmax*(nmax+2)+1),2*(nmax*(nmax+2)+1));
R=Tu;

Qu=-2i*pi*[Q11,Q12;Q21,Q22];
RgQu=-2i*pi*[RgQ11,RgQ12;RgQ21,RgQ22];
MC=mode_couplings_spheroidal(nmax,[inf,zmirror]);

mode_index=[1:nmax*(nmax+2)];
n=floor(sqrt(mode_index));
N2=sparse(mode_index,mode_index,n.*(n+1));

UNUd=spherical_to_spheroidal(isProlate,k_medium*c,N2);
UUNNUU=blkdiag(UNUd,UNUd);
UiNUd=spherical_to_spheroidal(isProlate,k_medium*c,inv(N2));
UUiNNUU=blkdiag(UiNUd,UiNUd);

Q=MC.*(UUiNNUU*Qu);
RgQ=MC.*(UUiNNUU*RgQu);

for ii=[active;active+size(Q11,2)].'
    jvec=find(MC(:,ii));
    R(jvec,ii)=-(Qu(jvec,jvec)\UUNNUU(jvec,ii));
end

Qut=Qu.';
RgQut=RgQu.';

for ii=[active;active+size(Q11,2)].'
    ivec=find(MC(ii,:));
    Tu(ii,ivec)=-(Qut(ivec,ivec)\RgQut(ivec,ii)).';
end

T=UUiNNUU*Tu*UUNNUU;
