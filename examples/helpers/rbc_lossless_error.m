function err=rbc_lossless_error(sT,isProlate,kc,nmax,nmax_check)
% largest relative energy imbalance, sum_i |T_ij|^2 + Re T_jj, over the
% |m|=1 columns of the spherical T-matrix with n<=nmax_check.
total=nmax*(nmax+2);
[n,m]=combined_index((1:total).');
spherical=find(abs(m)==1);
[~,m0]=combined_index((0:total).');
spheroidal=find(abs(m0)==1);
I=speye(total);
P=spherical_to_spheroidal(isProlate,kc,I(:,spherical),nmax,true);
I=speye(total+1);
Q=spheroidal_to_spherical(isProlate,kc,I(:,spheroidal),nmax,true);
P=P(spheroidal,:);
Q=Q(spherical,:);
both=[spheroidal;spheroidal+total+1];
T=blkdiag(Q,Q)*full(sT(both,both))*blkdiag(P,P);
columns=find([n(spherical);n(spherical)]<=nmax_check);
scattered=sum(abs(T(:,columns)).^2,1);
extinct=-real(diag(T(columns,columns))).';
err=max(abs(scattered-extinct)./max(extinct,1e-3*max(extinct)));
end
