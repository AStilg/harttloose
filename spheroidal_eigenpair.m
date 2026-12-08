function [lambda,u,degree]=spheroidal_eigenpair(isProlate,n,m,c,precision)
% spheroidal_eigenpair - computes one real spheroidal separation eigenvalue
%                        and its Legendre coefficients in variable
%                        precision.
%
% usage:
% [lambda,u,degree]=spheroidal_eigenpair(isProlate,n,m,c)
%
% or
%
% [lambda,u,degree]=spheroidal_eigenpair(isProlate,n,m,c,precision)
%
% e.g. [lambda,u,degree]=spheroidal_eigenpair(true,240,12,200,50)
%
% isProlate - true/false.
% n, m      - mode degree and azimuthal order.
% c         - real interfocal number. pass an exact symbolic c to keep more
%             than double input precision.
% precision - decimal digits (absolute accuracy near zero). default: 50.
%
% lambda - eigenvalue in the shifted convention of spheroidal_u_coefficients.
% u      - unit row vector of coefficients.
% degree - column of degrees |m|+mod(n-|m|,2):2:degree(end).
%
% NOTE: lambda and u are variable-precision numbers (Symbolic Math
% Toolbox). Set digits(precision) for later arithmetic on them.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

if nargin<5
    precision=50;
end
validateattributes(isProlate,{'logical','numeric'},{'scalar','binary'});
validateattributes(n,{'numeric'},{'scalar','integer','nonnegative','finite'});
n=double(n);
validateattributes(m,{'numeric'},{'scalar','integer','finite','>=',-n,'<=',n});
validateattributes(precision,{'numeric'},{'scalar','integer','>=',2,'finite'});
precision=double(precision);
if ~(isnumeric(c)||isa(c,'sym'))||~isscalar(c)||~isreal(c)||~isfinite(double(c))
    error('spheroidal_eigenpair:parameter','c must be a finite real scalar.')
end
if ~isa(c,'sym')
    c=sym(c,'f'); % preserve the supplied floating-point value exactly
end
previous=digits(precision+20);
restore_digits=onCleanup(@() digits(previous));
m=abs(double(m));
first=m+mod(n-m,2);
mode=(n-first)/2+1;
q=vpa((2*double(isProlate)-1)*c^2);
if q==0
    degree=(first:2:n).';
    u=vpa(sym(double(degree.'==n)),precision);
    lambda=vpa(sym(n)*(n+1),precision);
    return
end

% for the orthonormal Legendre basis, multiplication by eta connects l
% to l+1 with coefficient sqrt(((l+1)^2-m^2)/((2l+1)(2l+3))).
% applying it twice gives the diagonal and the two off-diagonals.
count=mode+max(16,ceil(abs(double(c))/4));
tol=vpa(sym(10)^(-precision-2));
for extension=1:12
    degree=first+2*(0:count-1).';
    l=vpa(degree);
    eta2=@(j) ((j+1-m).*(j+1+m))./((2*j+1).*(2*j+3));
    diagonal=l.*(l+1)+q.*(eta2(l-1)+eta2(l)-1);
    off=q.*sqrt(eta2(l).*eta2(l+1));
    % off(end) couples the finite block to the first omitted degree.
    band=diag(double(off(1:end-1)),1);
    [vectors,values]=eig(diag(double(diagonal))+band+band.','vector');
    [sorted,order]=sort(values);
    [~,pivot]=max(abs(vectors(:,order(mode))));
    lambda=vpa(sym(sorted(mode),'f'));
    gap=min(diff(sorted(max(1,mode-1):mode+1)));
    clear vectors band

    % match the two endpoint solutions at a large coefficient. With both
    % normalized to one there, the derivative of the matching residual
    % (J-lambda I)*u at the pivot is -sum(u.^2).
    for iteration=1:12
        left=endpoint_solution(diagonal(1:pivot),off(1:pivot-1),lambda);
        right=endpoint_solution(flipud(diagonal(pivot:end)), ...
                                  flipud(off(pivot:end-1)),lambda);
        v=[left/left(end); flipud(right(1:end-1))/right(end)];
        mismatch=diagonal(pivot)-lambda;
        if pivot>1
            mismatch=mismatch+off(pivot-1)*v(pivot-1);
        end
        if pivot<count
            mismatch=mismatch+off(pivot)*v(pivot+1);
        end
        norm2=sum(v.^2);
        target=tol*min(max(1,abs(lambda)),gap);
        if abs(mismatch)<=target
            break
        end
        lambda=lambda+mismatch/norm2;
    end
    if abs(mismatch)>target
        error('spheroidal_eigenpair:refinement','Eigenvalue refinement did not converge.')
    end
    % at c=0 the coefficient at n is +1. Continuing that phase to real
    % c fixes the sign of the lowest-degree coefficient, even when tiny.
    v=v*(sign(v(1))*sign(q)^(mode-1))/sqrt(norm2);
    if abs(off(end)*v(end))<=target
        residual=(diagonal-lambda).*v+[0;off(1:end-1).*v(1:end-1)] ...
            +[off(1:end-1).*v(2:end);0];
        % the Jacobi oscillation count identifies the requested branch.
        % change the off-diagonal sign to negative before counting nodes.
        signs=double(sign(v)).*(-double(sign(q))).^(0:count-1).';
        signs=signs(signs~=0);
        if sqrt(sum(residual.^2))>target||nnz(diff(signs))~=mode-1
            error('spheroidal_eigenpair:residual','The requested eigenpair failed its residual or mode-index check.')
        end
        lambda=vpa(lambda,precision);
        u=vpa(v.',precision);
        return
    end
    count=count+max(16,ceil(count/3));
end
error('spheroidal_eigenpair:truncation','The Legendre tail did not converge.')
end

function v=endpoint_solution(diagonal,off,lambda)
% propagate [v(k+1);v(k)] from [1;0] by the three-term recurrence.
% prefix products evaluate all transfer matrices in logarithmically many
% vectorized symbolic operations. No division by an eigenvector entry.
one=vpa(sym(1));
if isempty(off)
    v=one;
    return
end
a=(lambda-diagonal(1:end-1))./off;
b=-[0;off(1:end-1)]./off;
c=repmat(one,size(a));
d=0*c;
stride=1;
while stride<length(a)
    i=stride+1:length(a);
    j=i-stride;
    aa=a(i).*a(j)+b(i).*c(j);
    bb=a(i).*b(j)+b(i).*d(j);
    cc=c(i).*a(j)+d(i).*c(j);
    dd=c(i).*b(j)+d(i).*d(j);
    a(i)=aa; b(i)=bb; c(i)=cc; d(i)=dd;
    stride=2*stride;
end
v=[one;a];
end
