function [Qu,RgQu,active]=surface_ebcm_integrals(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,refXYZ,refNormal)
% Assemble unnormalised outgoing and regular EBCM surface integrals.
% With a reference profile the two surfaces must use the same parameter
% nodes and weights. Subtract their oriented fluxes node by node before
% summation. The two normals each include their own surface area factor.
% You must obtain/distribute a copy of the LICENSE with any derivations of this
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

paired=nargin==11;
if paired
    assert(isequal(size(xyz),size(refXYZ),size(refNormal)), ...
        'Reference points and normals must match the target profile size.');
    xyz=[xyz;refXYZ];
    nxyz=[nxyz;refNormal];
    w=[w(:);w(:)];
end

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

            J11(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(M1(find_nj(j_indx),:).',[],3),dS,paired);
            J22(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(N1(find_nj(j_indx),:).',[],3),dS,paired);
            J12(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(N1(find_nj(j_indx),:).',[],3),dS,paired);
            J21(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(M1(find_nj(j_indx),:).',[],3),dS,paired);

            RgJ11(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(M(find_nj(j_indx),:).',[],3),dS,paired);
            RgJ22(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(N(find_nj(j_indx),:).',[],3),dS,paired);
            RgJ12(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(N(find_nj(j_indx),:).',[],3),dS,paired);
            RgJ21(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(M(find_nj(j_indx),:).',[],3),dS,paired);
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

            mJ11(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(M1(find_nj(j_indx),:).',[],3),dS,paired);
            mJ22(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(N1(find_nj(j_indx),:).',[],3),dS,paired);
            mJ12(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(N1(find_nj(j_indx),:).',[],3),dS,paired);
            mJ21(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(M1(find_nj(j_indx),:).',[],3),dS,paired);

            mRgJ11(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(M(find_nj(j_indx),:).',[],3),dS,paired);
            mRgJ22(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(N(find_nj(j_indx),:).',[],3),dS,paired);
            mRgJ12(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(M3(find_ni(i_indx),:).',[],3),reshape(N(find_nj(j_indx),:).',[],3),dS,paired);
            mRgJ21(jj,ii,kk+1)=ndotxietaphicross(nxepv,reshape(N3(find_ni(i_indx),:).',[],3),reshape(M(find_nj(j_indx),:).',[],3),dS,paired);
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
Qu=-2i*pi*[Q11,Q12;Q21,Q22];
RgQu=-2i*pi*[RgQ11,RgQ12;RgQ21,RgQ22];
end
