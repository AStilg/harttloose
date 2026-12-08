function [deltaQ,deltaRgQ]=rbc_shell_integrals(nmax,k,kp,c,xyz,normal,w,refXYZ,nz)
% Signed shell between two mirror-symmetric graphs with matching radii and
% parameter nodes. For |m|=1, integrate only z>0 and retain mirror-allowed
% matrix entries. normal(:,3) dt = rho d(rho) on this half of the profile.
% div(A x B) = B.curl(A) - A.curl(B). In each Q coupling the mixed
% k*kp terms cancel, leaving (kp^2-k^2) times a bilinear field product.
% The (xi,eta,phi) frame is left-handed, reversing the surface flux sign.
total=(nmax+1)^2;
deltaQ=sparse(2*total,2*total);
deltaRgQ=deltaQ;
top=xyz(:,3)>0;
height=xyz(top,3)-refXYZ(top,3);
if all(height==0)
    return
end
[zeta,wz]=gausslegendreroot(nz,[0,1]);
weight=2*w(top).*normal(top,3).*height;
coords=xyz(top,:);
degree=(1:nmax).';
degrees=[degree;degree];
orders=[-ones(nmax,1);ones(nmax,1)];
parity=mod([degree;degree+1],2);
allowed=parity==parity.';
for iz=1:nz
    coords(:,3)=refXYZ(top,3)+zeta(iz)*height;
    xep=xyz2xietaphi(false,c,coords);
    [Mo,No,~,~,Mr,Nr]=spheroidalvwf(false,degrees,orders,k*c,xep(:,1:3));
    [Mi,Ni]=spheroidalvwf(false,degrees,orders,kp*c,xep(:,1:3),3);
    dv=repmat((weight*wz(iz)).',1,3);
    for m=[-1,1]
        inner=orders==m;
        outer=orders==-m;
        interior=([Mi(inner,:);Ni(inner,:)].*dv).';
        factor=2i*pi*(-1)^m*k*(kp-k)*(kp+k);
        rows=combined_index(degree,m)+1;
        rows=[rows;rows+total];
        deltaQ(rows,rows)=deltaQ(rows,rows)+factor*allowed.*([Mo(outer,:);No(outer,:)]*interior);
        deltaRgQ(rows,rows)=deltaRgQ(rows,rows)+factor*allowed.*([Mr(outer,:);Nr(outer,:)]*interior);
    end
end
end
