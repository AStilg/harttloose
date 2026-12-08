function results=compare_spheroid_smarties(orders)
% Compare the example's scattered field with its saved SMARTIES solution.
% From testing/ run compare_spheroid_smarties([48 56]) for an order sweep.
% Both errors are relative 2-norms. Intensity uses the example's 1000 angles.

root=fileparts(fileparts(mfilename('fullpath')));
examples=fullfile(root,'examples');
old_path=path;
restore_path=onCleanup(@() path(old_path));
addpath(root,fullfile(root,'provided'),fullfile(examples,'helpers'));
data=load(fullfile(examples,'example_spheroid_data.mat'),'T_sm','ab');
k=2*pi;
ac=[2 8];
if nargin==0
    orders=ceil(mean(ka2nmax(1.2*k*ac)));
end

% each polarization occupies its own contiguous block in the saved arrays.
count=size(data.T_sm,1)/2;
validateattributes(orders,{'numeric'},{'vector','nonempty','integer','positive', ...
    '<=',round(sqrt(count+1)-1)});
beam=reshape(data.ab,[],2);
beam=beam(1:count,:);
reference=reshape(data.T_sm*beam(:),count,2);
% axial symmetry conserves m. Keep every outgoing degree for each incident m.
[degree,m]=combined_index((1:count).');
active=ismember(m,unique(m(any(beam~=0,2))));
n=degree(active);
eta=linspace(-1,1,1000).';
[M,N]=spheroidalvwf_farfield(true,n,m(active),1e-100,inf(size(eta)),eta,zeros(size(eta)),1);
M=(M./sqrt(n.*(n+1))).';
N=(N./sqrt(n.*(n+1))).';
intensity=@(q) sum(abs(reshape(2*(M*q(active,1)+N*q(active,2)),[],3)).^2,2);
reference_intensity=intensity(reference);

% higher orders can produce many rank warnings, one per incident mode.
old_warnings=warning;
restore_warnings=onCleanup(@() warning(old_warnings));
warning('off','MATLAB:rankDeficientMatrix');
warning('off','MATLAB:nearlySingularMatrix');
methods=["Spherical PM"; "Spheroidal PM"; "Spheroidal PM (scaled)"; "Spheroidal EBCM"];
method_count=length(methods);
result_count=method_count*length(orders);
results=table(repelem(orders(:),method_count,1),repmat(methods,length(orders),1), ...
    zeros(result_count,1),zeros(result_count,1), ...
    'VariableNames',{'Order','Method','CoefficientError','IntensityError'});
for j=1:length(orders)
    order=orders(j);
    rows=1:order*(order+2);
    incident=beam(rows,:);
    T=tmatrix_spheroid_pm(order,k,1.2*k,ac);
    scattered=cell(method_count,1);
    scattered{1}=reshape(T*incident(:),[],2);
    clear T

    [T,~,c,regular,outgoing,internal]=stmatrix_spheroid_pm(order,k,1.2*k,ac);
    s_incident=spherical_to_spheroidal(true,k*c,incident,order,true);
    scattered{2}=reshape(T*s_incident(:),[],2);
    clear T
    scattered{3}=scaled_pm(regular,outgoing,internal,s_incident,order);
    clear regular outgoing internal

    T=stmatrix_spheroid_ebcm(order,k,1.2*k,ac);
    scattered{4}=reshape(T*s_incident(:),[],2);
    clear T
    for method=1:method_count
        % missing degrees in the trial solution contribute zero to the full field.
        q=zeros(count,2);
        if method==1
            q(rows,:)=scattered{method};
        else
            q(rows,:)=spheroidal_to_spherical(true,k*c,scattered{method},order,true);
        end
        row=(j-1)*method_count+method;
        results.CoefficientError(row)=norm(q-reference,'fro')/norm(reference,'fro');
        results.IntensityError(row)=norm(intensity(q)-reference_intensity)/norm(reference_intensity);
    end
end
end

function scattered=scaled_pm(regular,outgoing,internal,incident,order)
% use the same PM equations and symmetry blocks, scaling each unknown to
% give its boundary column unit norm. Only this beam's blocks are required.
coupling=mode_couplings_spheroidal(order,[inf 1]);
pending=incident(:)~=0;
scattered=zeros(size(incident));
while any(pending)
    cols=find(coupling(:,find(pending,1)));
    boundary=[outgoing(:,cols),internal(:,cols)];
    scale=vecnorm(boundary);
    scale(scale==0)=1;
    rhs=regular(:,cols)*incident(cols);
    coefficients=((boundary./scale)\rhs)./scale.';
    scattered(cols)=coefficients(1:length(cols));
    pending(cols)=false;
end
end
