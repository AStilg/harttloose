function [T,T2]=cylinder_pm_blocks(incident,scattered,internal,n,m,active,mode_count,single_rhs)
% cylinder_pm_blocks - solves the point-matching system of a cylinder one
%                      symmetry block at a time.
%
% usage:
% [T,T2]=cylinder_pm_blocks(incident,scattered,internal,n,m,active,mode_count,single_rhs)
%
% incident, scattered, internal - sampled fields, one column per mode.
% n, m       - mode degree and order of each column.
% active     - combined index of each column within a polarization.
% mode_count - modes per polarization in the output.
% single_rhs - true solves each incident column separately.
%
% outputs,
% T  - scattered coefficients.
% T2 - internal coefficients.
%
% You must obtain/distribute a copy of the LICENSE with any derivations of this 
% file along with the following message.
%
% Author: Alexander Stilgoe (a.stilgoe@uq.edu.au)
% Copyright (C) The University of Queensland.
% This file is part of HARTTloose.
% The LICENSE can be obtained at: https://github.com/AStilg/harttloose/blob/main/LICENSE

dest=[active;active+mode_count];
polarization=[zeros(size(n));ones(size(n))];
order=[m;m];
parity=mod([n+m;n+m]+polarization,2);
[~,~,group]=unique([order,parity,(order==0).*polarization],'rows');
T=sparse(2*mode_count,2*mode_count);
T2=T;
for k=1:max(group)
    block=find(group==k);
    lhs=[scattered(:,block),internal(:,block)];
    % outgoing columns are far larger than regular ones: scale them, or
    % backslash drops the small columns as rank deficient.
    scale=1./max(abs(lhs),[],1);
    lhs=lhs.*scale;
    if single_rhs
        % the nearly rank-deficient spherical system is sensitive to the
        % rounding differences between single and multiple RHS solves.
        for col=block.'
            coeff=scale.'.*(lhs\incident(:,col));
            T(dest(block),dest(col))=coeff(1:length(block));
            T2(dest(block),dest(col))=coeff(length(block)+1:end);
        end
    else
        coeff=scale.'.*(lhs\incident(:,block));
        T(dest(block),dest(block))=coeff(1:length(block),:);
        T2(dest(block),dest(block))=coeff(length(block)+1:end,:);
    end
end
