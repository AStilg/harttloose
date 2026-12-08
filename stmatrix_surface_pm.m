function [T,c,residual]=stmatrix_surface_pm(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,zmirror,nmax_internal,tol);
% stmatrix_surface_pm - computes sT-matrix for any axisymmetric surface by
%                       least-squares point matching of the surface fields.
%
% usage:
% [sT,c_d,residual]=stmatrix_surface_pm(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w);
% [sT,c_d,residual]=stmatrix_surface_pm(nmax,k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,zmirror,nmax_internal,tol);
%
% The scattered field is expanded in outgoing and the internal field in
% regular spheroidal vector wavefunctions. Tangential E and H are matched
% at the profile points in the least-squares sense, weighted by area, for
% each m. The columns are scaled before the solve: the outgoing columns are
% many orders of magnitude larger than the regular ones, and unscaled they
% make the solve rank deficient. This works for smooth concave surfaces such
% as the red blood cell, where stmatrix_surface_ebcm stops converging as the
% particle grows. Edges converge slowly, so prefer EBCM for cylinders.
%
% Optional absOrders selects |m| blocks. Omitted orders have zero entries
% in the usual full-size indexing. The default computes all orders.
% Optional zmirror (default false) uses mirror symmetry in the xy-plane:
% each parity is matched on the upper half of the profile only. Set it true
% only for a profile symmetric under z -> -z.
% Optional nmax_internal (default nmax+8) truncates the internal field.
% Optional tol (default 1e-14) drops singular values below tol times the
% largest when solving.
%
% NOTE: least squares needs more modes than EBCM for the same accuracy:
% start near ka2nmax+30 and check convergence. The focal set (the line
% |z|<=c for prolate, the disc rho<=c for oblate) must lie strictly inside
% the surface, and the profile needs more points than unknowns.
%
% where,
% nmax          - the number of "radial" basis functions to terminate.
% k_medium      - wave number in the medium.
% k_particle    - wave number in the particle.
% isProlate     - true/false, the spheroidal coordinate system.
% c             - interfocal distance (length units of xyz, not c*k).
% xyz           - [N x 3] profile points at phi=0.
% nxyz          - [N x 3] outward normal times the area factor |dr/dt x dr/dphi|.
% w             - [N x 1] quadrature weights in t.
%
% outputs,
% sT       - Tmatrix.
% c_d      - interfocal distance (as given).
% residual - relative boundary condition residual of each solve.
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
    nmax_internal=nmax+8;
end
if nargin<12
    tol=1e-14;
end
validateattributes(nmax,{'numeric'},{'scalar','integer','positive'});
validateattributes(nmax_internal,{'numeric'},{'scalar','integer','positive'});
validateattributes(absOrders,{'numeric'},{'vector','integer','nonnegative','<=',nmax,'nonempty'});
absOrders=unique(absOrders(:).');
validateattributes(xyz,{'numeric'},{'real','finite','ncols',3});
validateattributes(nxyz,{'numeric'},{'real','finite','size',size(xyz)});
w=w(:);
validateattributes(w,{'numeric'},{'real','finite','numel',size(xyz,1)});
assert(all(xyz(:,1)>=0) && all(abs(xyz(:,2))<=1e-12*max(abs(xyz(:)))), ...
    'Profile points must lie in the xz-plane with x>=0 (phi=0).');

if zmirror
    upper=xyz(:,3)>0;
    xyz=xyz(upper,:);
    nxyz=nxyz(upper,:);
    w=w(upper);
end

% tangential directions: along the profile and phi (y at phi=0). rows are
% weighted so the least squares is the surface integral of the mismatch.
area=sqrt(sum(nxyz.^2,2));
normal=nxyz./area;
tangent=[-normal(:,3),0*area,normal(:,1)];
row_weight=sqrt(w.*area);

outgoing=cartesian_fields(isProlate,c,k_medium*c,nmax,absOrders,xyz,1);
internal=cartesian_fields(isProlate,c,k_particle*c,nmax_internal,absOrders,xyz,3);
incident=cartesian_fields(isProlate,c,k_medium*c,nmax,absOrders,xyz,3);

total=nmax*(nmax+2);
T=sparse(2*(total+1),2*(total+1));
residual=[];

for m=[-absOrders(absOrders>0),absOrders]
    rows=mode_rows(nmax,m);
    out_parity=mirror_parity(nmax,m);
    in_parity=mirror_parity(nmax_internal,m);
    if zmirror
        parities=[0,1];
    else
        out_parity(:)=0;
        in_parity(:)=0;
        parities=0;
    end
    for p=parities
        scattered=surface_rows(outgoing,m,out_parity==p,1,tangent,row_weight);
        A=[scattered,-surface_rows(internal,m,in_parity==p,k_particle/k_medium,tangent,row_weight)];
        B=-surface_rows(incident,m,out_parity==p,1,tangent,row_weight);

        % scale the columns, then solve by truncated svd.
        scale=1./max(abs(A),[],1);
        [U,S,V]=svd(A.*scale,'econ');
        s=diag(S);
        keep=s>tol*s(1);
        X=scale.'.*(V(:,keep)*((U(:,keep)'*B)./s(keep)));
        residual(end+1)=norm(A*X-B)/norm(B);

        T(rows(out_parity==p),rows(out_parity==p))=X(1:size(scattered,2),:);
    end
end

end


function R=surface_rows(F,m,selected,k_ratio,tangent,row_weight)
% columns: coefficients of M (E=M, H~k N) then N (E=N, H~k M) of order m,
% by n. rows: E and H along the profile and along phi at each point. H is
% in units of the medium wave number.
modes=find(F.m==m);
[~,order]=sort(F.n(modes));
modes=modes(order);
along=@(V) tangent(:,1).*V{1}(modes,:).'+tangent(:,3).*V{3}(modes,:).';
around=@(V) V{2}(modes,:).';
EM=[along(F.M);around(F.M)];
EN=[along(F.N);around(F.N)];
R=[EM,EN;k_ratio*EN,k_ratio*EM];
R=repmat(row_weight,4,1).*R(:,selected);
end

function F=cartesian_fields(isProlate,c,kc,nmax,absOrders,xyz,htype)
% wavefunctions of the chosen kind at the profile points in x,y,z
% components. htype 1 is the outgoing field that spheroidalvwf_farfield and
% stmatrix_surface_ebcm use; htype 3 is regular.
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
% A is [modes x 3*points] in xi, eta, phi components.
points=size(xietaphi,1);
modes=size(A,1);
spread=@(v) repmat(v.',modes,1);
[xv,yv,zv]=xietaphiv2xyzv(isProlate,c,A(:,1:points),A(:,points+1:2*points),A(:,2*points+1:end), ...
    spread(xietaphi(:,1)),spread(xietaphi(:,2)),spread(xietaphi(:,3)));
V={reshape(xv,modes,points),reshape(yv,modes,points),reshape(zv,modes,points)};
end

function rows=mode_rows(nmax,m)
% full-size indices of the M then N modes of order m. spheroidal modes
% start at n=|m|, so m=0 has an n=0 mode.
total=nmax*(nmax+2);
rows=combined_index((abs(m):nmax).',m)+1;
rows=[rows(:);rows(:)+total+1];
end

function parity=mirror_parity(nmax,m)
% z-mirror parity class: n for M modes, n+1 for N modes, whatever c is.
n=(abs(m):nmax).';
parity=[mod(n,2);mod(n+1,2)];
end
