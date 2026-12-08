function [T,T2]=cylinder_pm_blocks(incident,scattered,internal,n,m,active,modeCount,singleRhs)
% Assemble one coefficient matrix per cylinder symmetry block. singleRhs
% selects a separate least-squares solve for each incident column.
% active maps each sampled field to the combined index for its polarization.
%
% This file is part of HARTTloose. See LICENSE for redistribution terms.
dest=[active;active+modeCount];
polarization=[zeros(size(n));ones(size(n))];
order=[m;m];
parity=mod([n+m;n+m]+polarization,2);
[~,~,group]=unique([order,parity,(order==0).*polarization],'rows');
T=sparse(2*modeCount,2*modeCount);
T2=T;
for k=1:max(group)
    block=find(group==k);
    lhs=[scattered(:,block),internal(:,block)];
    if singleRhs
        % The nearly rank-deficient spherical system is sensitive to the
        % rounding differences between single and multiple RHS solves.
        for col=block.'
            coeff=lhs\incident(:,col);
            T(dest(block),dest(col))=coeff(1:numel(block));
            T2(dest(block),dest(col))=coeff(numel(block)+1:end);
        end
    else
        coeff=lhs\incident(:,block);
        T(dest(block),dest(block))=coeff(1:numel(block),:);
        T2(dest(block),dest(block))=coeff(numel(block)+1:end,:);
    end
end
