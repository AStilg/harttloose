function [T,R,c,RgQ,Q]=stmatrix_surface_ebcm(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,zmirror,sources,nmax_test);
% stmatrix_surface_ebcm - computes EBCM sT-matrix for any axisymmetric
%                         surface given by quadrature points on its profile.
%
% usage:
% [sT,sR,c_d,sRgQ,sQ]=stmatrix_surface_ebcm(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w);
% [sT,sR,c_d,sRgQ,sQ]=stmatrix_surface_ebcm(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,zmirror);
% [sT,~,c_d]=stmatrix_surface_ebcm(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,zmirror,sources,nmax_test);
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
% NOTE: EBCM expands the internal field in regular waves about the origin.
% On a concave surface such as the biconcave cell in example_rbc, the
% internal field continued outside the particle is singular in the dimple,
% so that series diverges on the surface and the T-matrix does not converge
% with nmax: at d=16 and nmax=62 the Bessel-beam intensity differs from
% point matching by 18%. More quadrature or precision does not help.
%
% Optional sources adds outgoing internal-wave sources on the axis outside
% the particle, one row [z, a, order] each: centre z, focal disc (oblate) or
% line (prolate) half-size a, and the highest degree. They carry the
% singular part of the internal field, which then converges. Each source
% and its focal set must lie outside the particle; for the cell, a small
% disc in the dimple well (between the centre and rim heights) works. With
% zmirror each source is used with its mirror image, so give z>0 only. The
% null-field equations are then tested to degree nmax_test (default
% nmax+2*sum(orders)+8) and solved by scaled least squares, and only sT
% and c_d are returned (the other outputs are empty). Keep the orders near
% 8: larger orders and nmax well above ka2nmax degrade slowly.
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
% optional inputs,
% absOrders - |m| blocks to compute.
% zmirror   - true for a surface symmetric under z -> -z.
% sources   - [K x 3] rows [z, a, order] of axis sources outside the particle.
% nmax_test - highest degree of the null-field tests when sources are given.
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
if nargin<11
    sources=[];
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

if ~isempty(sources)
    validateattributes(sources,{'numeric'},{'real','finite','ncols',3});
    if nargin<12
        nmax_test=nmax+2*sum(sources(:,3))+8;
    end
    T=sourced_ebcm(nmax,nmax_test,k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,zmirror,sources);
    R=[];
    RgQ=[];
    Q=[];
    return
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
end


function T=sourced_ebcm(nmax,nmax_test,k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,zmirror,sources)
% null-field equations with the internal field as regular waves about the
% origin plus outgoing waves from the axis sources, solved per m (and
% mirror parity) by scaled least squares.
w=w(:);
mirrored=xyz.*[1,1,-1];
test=cartesian_fields(isProlate,c,k_medium*c,nmax_test,absOrders,xyz,1);
regular=cartesian_fields(isProlate,c,k_medium*c,nmax,absOrders,xyz,3);
internal=cartesian_fields(isProlate,c,k_particle*c,nmax,absOrders,xyz,3);
for s=1:size(sources,1)
    shift=[0,0,sources(s,1)];
    source(s)=cartesian_fields(isProlate,sources(s,2),k_particle*sources(s,2),sources(s,3),absOrders,xyz-shift,1); %#ok<AGROW>
    if zmirror
        image_source(s)=cartesian_fields(isProlate,sources(s,2),k_particle*sources(s,2),sources(s,3),absOrders,mirrored-shift,1); %#ok<AGROW>
    end
end
[UUNNUU,~]=normalisation(isProlate,k_medium*c,nmax_test);
[~,UUiNNUU]=normalisation(isProlate,k_medium*c,nmax);

total=nmax*(nmax+2);
total_test=nmax_test*(nmax_test+2);
T=sparse(2*(total+1),2*(total+1));
for m=[-absOrders(absOrders>0),absOrders]
    rows=mode_rows(nmax,m);
    test_rows=mode_rows(nmax_test,m);
    % the incident modes in the test layout
    in_test=combined_index((abs(m):nmax).',m)+1;
    in_test=[in_test;in_test+total_test+1];
    out_parity=mirror_parity(nmax,m);
    test_parity=mirror_parity(nmax_test,m);
    if zmirror
        parities=[0,1];
        eigenvalue=mirror_eigenvalues(isProlate,c,k_particle*c,m,xyz,mirrored);
    else
        out_parity(:)=0;
        test_parity(:)=0;
        parities=0;
    end
    for p=parities
        % origin columns: E=M with H=k N, and E=N with H=k M.
        [E,H]=paired(internal,m,k_particle);
        keep=mirror_parity(nmax,m)==p | ~zmirror;
        E=pick(E,keep);
        H=pick(H,keep);
        for s=1:size(sources,1)
            [Es,Hs]=paired(source(s),m,k_particle);
            if zmirror
                % even or odd under z -> -z: add the mirror image, whose
                % curl changes sign.
                [Ei,Hi]=paired(image_source(s),m,k_particle);
                l=eigenvalue(p+1);
                Es=combine(Es,reflect(Ei),l);
                Hs=combine(Hs,reflect(Hi),-l);
            end
            E=join(E,Es);
            H=join(H,Hs);
        end
        Q=null_field(E,H,test,m,k_medium,w,nxyz);
        RgQ=null_field(E,H,regular,m,k_medium,w,nxyz);
        Q=Q(test_parity==p,:);
        RgQ=RgQ(out_parity==p,:);
        B=full(UUNNUU(test_rows(test_parity==p),in_test(out_parity==p)));

        % equilibrate rows and columns, then truncated svd.
        live=any(Q,1);
        Q=Q(:,live);
        RgQ=RgQ(:,live);
        r=1./max(abs(Q),[],2);
        scale=1./max(abs(Q.*r),[],1);
        [U,S,V]=svd((Q.*r).*scale,'econ');
        sv=diag(S);
        keep=sv>1e-14*sv(1);
        X=scale.'.*(V(:,keep)*((U(:,keep)'*(B.*r))./sv(keep)));
        T(rows(out_parity==p),rows(out_parity==p))=-UUiNNUU(rows(out_parity==p),rows(out_parity==p))*(RgQ*X);
    end
end
end

function Q=null_field(E,H,F,m,k_medium,w,nxyz)
% rows: tests of order -m, M then N by degree, labelled as order m.
modes=sorted_modes(F,m*(-1));
M=pick(F.M,modes);
N=pick(F.N,modes);
Q=-2i*pi*(-1)^abs(m)*k_medium*[flux(H,M,w,nxyz)+k_medium*flux(E,N,w,nxyz);
    flux(H,N,w,nxyz)+k_medium*flux(E,M,w,nxyz)];
end

function J=flux(A,B,w,nxyz)
% J(j,i)=-sum w n.(A_i x B_j), the sign of the left-handed (xi,eta,phi)
% frame that ndotxietaphicross carries in the integrals above.
wx=(w.*nxyz(:,1)).';
wy=(w.*nxyz(:,2)).';
wz=(w.*nxyz(:,3)).';
J=-(B{3}*(wx.*A{2}).'-B{2}*(wx.*A{3}).'+B{1}*(wy.*A{3}).'-B{3}*(wy.*A{1}).'+B{2}*(wz.*A{1}).'-B{1}*(wz.*A{2}).');
end

function [E,H]=paired(F,m,k)
modes=sorted_modes(F,m);
E=join(pick(F.M,modes),pick(F.N,modes));
H=join(pick(F.N,modes),pick(F.M,modes));
H={k*H{1},k*H{2},k*H{3}};
end

function eigenvalue=mirror_eigenvalues(isProlate,c,kc,m,xyz,mirrored)
% sign of each parity class under E(x) -> P E(Mx), from an M mode of odd n.
n=abs(m)+mod(abs(m)+1,2);
[~,xietaphi]=xyzv2xietaphiv(isProlate,c,0*xyz,xyz);
[~,image_points]=xyzv2xietaphiv(isProlate,c,0*mirrored,mirrored);
% one mode comes back as [points x 3]; make it one row.
F=to_cartesian(isProlate,c,reshape(spheroidalvwf(isProlate,n,m,kc,xietaphi(:,1:3),3),1,[]),xietaphi);
G=reflect(to_cartesian(isProlate,c,reshape(spheroidalvwf(isProlate,n,m,kc,image_points(:,1:3),3),1,[]),image_points));
odd=sign(real(sum(conj(F{1}).*G{1}+conj(F{2}).*G{2}+conj(F{3}).*G{3})));
eigenvalue=[-odd,odd];
end

function V=reflect(V)
V={V{1},V{2},-V{3}};
end

function V=combine(A,B,l)
V={A{1}+l*B{1},A{2}+l*B{2},A{3}+l*B{3}};
end

function V=join(A,B)
V={[A{1};B{1}],[A{2};B{2}],[A{3};B{3}]};
end

function V=pick(V,rows)
V={V{1}(rows,:),V{2}(rows,:),V{3}(rows,:)};
end

function modes=sorted_modes(F,m)
modes=find(F.m==m);
[~,order]=sort(F.n(modes));
modes=modes(order);
end

function F=cartesian_fields(isProlate,c,kc,nmax,absOrders,xyz,htype)
% wavefunctions at the profile points in x,y,z components; htype 1 is the
% outgoing field of the toolbox's EBCM, 3 is regular.
[n,m]=combined_index((0:nmax*(nmax+2)).');
keep=ismember(abs(m),absOrders);
F.n=n(keep);
F.m=m(keep);
[~,xietaphi]=xyzv2xietaphiv(isProlate,c,0*xyz,xyz);
[M,N]=spheroidalvwf(isProlate,F.n,F.m,kc,xietaphi(:,1:3),htype);
F.M=to_cartesian(isProlate,c,M,xietaphi);
F.N=to_cartesian(isProlate,c,N,xietaphi);
end

function V=to_cartesian(isProlate,c,A,xietaphi)
points=size(xietaphi,1);
modes=size(A,1);
spread=@(v) repmat(v.',modes,1);
[xv,yv,zv]=xietaphiv2xyzv(isProlate,c,A(:,1:points),A(:,points+1:2*points),A(:,2*points+1:end), ...
    spread(xietaphi(:,1)),spread(xietaphi(:,2)),spread(xietaphi(:,3)));
V={reshape(xv,modes,points),reshape(yv,modes,points),reshape(zv,modes,points)};
end

function rows=mode_rows(nmax,m)
total=nmax*(nmax+2);
rows=combined_index((abs(m):nmax).',m)+1;
rows=[rows(:);rows(:)+total+1];
end

function parity=mirror_parity(nmax,m)
n=(abs(m):nmax).';
parity=[mod(n,2);mod(n+1,2)];
end

function [UUNNUU,UUiNNUU]=normalisation(isProlate,kc,nmax)
mode_index=1:nmax*(nmax+2);
n=floor(sqrt(mode_index));
N2=sparse(mode_index,mode_index,n.*(n+1));
UNUd=spherical_to_spheroidal(isProlate,kc,N2);
UUNNUU=blkdiag(UNUd,UNUd);
UiNUd=spherical_to_spheroidal(isProlate,kc,inv(N2));
UUiNNUU=blkdiag(UiNUd,UiNUd);
end
