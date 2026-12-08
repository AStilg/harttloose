function [results,geometry,defect,corrections]=analyse_rbc_ebcm(d,profile,focalFit,nodes,ebcmOrders,shellNodes)
% Compare EBCM with point matching for the lossless Bessel-beam example.
% From examples, run small=analyse_rbc_ebcm(2); large=analyse_rbc_ebcm(16);
% Use analyse_rbc_ebcm(16,"spheroid") for a smooth control with the same
% diameter, maximum thickness, refractive index, focal radius and beam.
% Pattern errors are relative 2-norms on example_rbc's uniform cos(theta)
% grid in the phi=0 plane. The finest PM order supplies the reference.
% EnergyError uses the run_test column balance for spherical |m|=1 modes
% through ceil(pi*d). MinRcond is the smallest reciprocal condition estimate
% of the four signed-m/parity blocks of the transposed EBCM solve matrix.
% GridChange compares half and full node counts at fixed EBCM order.
% The table includes both PM orders so reference convergence can be checked.
% focalFit is "height" (default) or "dimple". Both reference spheroids
% pass through the rim. Their polar semi-axis is half the maximum or
% central thickness respectively. The RBC profile is identical in both runs.
% The PM reference for the RBC always uses the original height fit.
% geometry compares heights at equal cylindrical radius. RMS uses RBC
% surface area weights when profile='rbc'. MaxXiDiff measures departure
% from the reference spheroid's constant xi=polarRadius/c.
% Request defect to assemble its Q0 and measure Q0.'\(Q-Q0).' on the
% actual solve blocks. MaxDefectNorm is the maximum induced 1-norm and
% MinPreRcond is the worst rcond of Q0.'\Q.'. Solves use unscaled blocks.
% Request corrections to solve the exact reference-plus-deviation equation.
% Optional shellNodes adds direct integration over the intervening volume
% using that many Gauss-Legendre nodes in z at each profile radius.
% BackwardError
% is the worst columnwise normwise residual against the ordinary RBC equations.
% DirectPatternChange is relative to the ordinary EBCM intensity pattern.
% Supply an even nodes count to refine EBCM quadrature independently. PM
% always uses the example's node count so its reference pattern stays fixed.
% Optionally select EBCM truncation orders, e.g. (16,'rbc','dimple',6400,62).
if nargin==0
    d=2;
end
if nargin<2
    profile="rbc";
end
if nargin<3
    focalFit="height";
end
if nargin<6
    shellNodes=[];
else
    validateattributes(shellNodes,{'numeric'},{'scalar','integer','positive','finite'});
end
profile=validatestring(profile,{'rbc','spheroid'});
focalFit=validatestring(focalFit,{'height','dimple'});
validateattributes(d,{'numeric'},{'real','finite','scalar','positive'});
here=fileparts(mfilename('fullpath'));
addpath(fileparts(here),fullfile(fileparts(here),'provided'),fullfile(here,'helpers'));

k=2*pi;
hbc=[0.3281,0.1036,0.7002];
polarRadius=hbc(1)*d/2;
if strcmp(focalFit,'dimple')
    polarRadius=hbc(2)*d/2;
end
[isProlate,c]=aspect_ratio_to_conk([d/2;polarRadius]);
pmC=c;
if strcmp(profile,'rbc')
    [~,pmC]=aspect_ratio_to_conk([d/2;hbc(1)*d/2]);
end
pmNodes=2*ceil(100*max(d,2));
if nargin<4
    nodes=pmNodes;
end
validateattributes(nodes,{'numeric'},{'scalar','real','finite','integer','even','>=',4});
[xyz,normal,w]=surface(profile,d,hbc,nodes,polarRadius);
if nodes==pmNodes
    pmXYZ=xyz;
    pmNormal=normal;
    pmW=w;
else
    [pmXYZ,pmNormal,pmW]=surface(profile,d,hbc,pmNodes,polarRadius);
end
[xyzHalf,normalHalf,wHalf]=surface(profile,d,hbc,nodes/2,polarRadius);
[refXYZ,refNormal]=surface('spheroid',d,hbc,nodes,polarRadius);
xep=xyz2xietaphi(isProlate,c,xyz);
heightDifference=(xyz(:,3)-refXYZ(:,3))/d;
area=w.*vecnorm(normal,2,2);
geometry=table(c/d,polarRadius/d,max(abs(heightDifference)), ...
    sqrt(sum(area.*heightDifference.^2)/sum(area)),max(abs(xep(:,1)-polarRadius/c)), ...
    'VariableNames',{'FocalRadiusOverD','PolarRadiusOverD','MaxHeightDiffOverD','RmsHeightDiffOverD','MaxXiDiff'});
base=ka2nmax(pi*d);
pmOrders=base+[62,46];
if nargin<5
    ebcmOrders=[ceil(pi*d),base+[0,8,16,24]];
end
validateattributes(ebcmOrders,{'numeric'},{'vector','integer','positive','finite','nonempty'});
ebcmOrders=ebcmOrders(:).';
orders=[pmOrders,ebcmOrders];
count=numel(orders);
results=table(repmat(string(profile),count,1),repmat(d,count,1), ...
    [repmat("PM",2,1);repmat("EBCM",count-2,1)],orders.', ...
    repmat(nodes,count,1),nan(count,1),nan(count,1),nan(count,1),nan(count,1), ...
    'VariableNames',{'Profile','Diameter','Solver','Nmax','Nodes','PatternError','EnergyError','MinRcond','GridChange'});
results.FocalRadius=[repmat(pmC,2,1);repmat(c,count-2,1)];
results.Nodes(1:2)=pmNodes;
if nargout>=3
    defect=table(ebcmOrders.',nan(count-2,1),nan(count-2,1),nan(count-2,1), ...
        'VariableNames',{'Nmax','MinRefRcond','MaxDefectNorm','MinPreRcond'});
end

if nargout>=4
    correctionRows=cell(numel(ebcmOrders),1);
end

% MATLAB can issue the same warning for every right-hand side of one
% block. Report its conditioning once per order and restore caller settings.
oldWarning=warning('off','MATLAB:nearlySingularMatrix');
restoreWarning=onCleanup(@() warning(oldWarning));
for row=1:count
    nmax=orders(row);
    kc=k*results.FocalRadius(row);
    if results.Solver(row)=="PM"
        T=stmatrix_surface_pm(nmax,k,1.05*k,isProlate,pmC,pmXYZ,pmNormal,pmW,1,true);
    else
        [T,~,~,~,~,Qu,system]=stmatrix_surface_ebcm(nmax,k,1.05*k,isProlate,c,xyz,normal,w,1,true);
        Q0=[];
        if nargout>=3
            if strcmp(profile,'spheroid')
                Q0=Qu;
                RgQ0=system.RgQu;
            else
                [Q0,RgQ0]=surface_ebcm_integrals(nmax,k,1.05*k,isProlate,c,refXYZ,refNormal,w,1);
            end
        end
        blocks=mode_blocks(nmax);
        [results.MinRcond(row),metrics]=block_condition(Qu,blocks,Q0);
        if nargout>=3
            defect{row-numel(pmOrders),2:end}=metrics;
        end
        halfT=stmatrix_surface_ebcm(nmax,k,1.05*k,isProlate,c,xyzHalf,normalHalf,wHalf,1,true);
    end

    [n,m]=combined_index((0:(nmax+1)^2-1).');
    active=find(abs(m)==1);
    both=[active;active+(nmax+1)^2];
    eta=linspace(-1,1,1000).';
    [M,N]=spheroidalvwf_farfield(isProlate,n(active),m(active),kc,inf(size(eta)),eta,zeros(size(eta)),1);
    [a,b]=bsc_bessel_spheroidal(isProlate,kc,nmax,pi/4,0,[1,0]);
    far=[M.',N.'];
    incident=[a(active);b(active)];
    pattern=@(matrix) sum(abs(reshape(far*(matrix(both,both)*incident),[],3)).^2,2);
    intensity=pattern(T);
    if row==1
        reference=intensity;
    end
    results.PatternError(row)=norm(intensity-reference)/norm(reference);
    results.EnergyError(row)=rbc_lossless_error(T,isProlate,kc,nmax,ceil(pi*d));
    if results.Solver(row)=="EBCM"
        results.GridChange(row)=norm(pattern(halfT)-intensity)/norm(intensity);
        if nargout>=4
            [deltaQ,deltaRgQ]=surface_ebcm_integrals(nmax,k,1.05*k,isProlate,c,xyz,normal,w,1,refXYZ,refNormal);
            deltaQs={Qu-Q0,deltaQ};
            deltaRgQs={system.RgQu-RgQ0,deltaRgQ};
            names=["assembled";"paired flux"];
            if ~isempty(shellNodes)
                [deltaQs{3},deltaRgQs{3}]=rbc_shell_integrals(nmax,k,1.05*k,c,xyz,normal,w,refXYZ,shellNodes);
                names(3)="shell integral";
            end
            [matrices,summary]=correction_solutions(Qu,system,Q0,RgQ0,deltaQs,deltaRgQs,names,blocks);
            summary.Nmax(:)=nmax;
            summary.PatternError(1)=results.PatternError(row);
            summary.EnergyError(1)=results.EnergyError(row);
            for variant=1:numel(matrices)
                testPattern=pattern(matrices{variant});
                summary.PatternError(variant+1)=norm(testPattern-reference)/norm(reference);
                summary.EnergyError(variant+1)=rbc_lossless_error(matrices{variant},isProlate,kc,nmax,ceil(pi*d));
                summary.DirectPatternChange(variant+1)=norm(testPattern-intensity)/norm(intensity);
            end
            correctionRows{row-numel(pmOrders)}=summary;
        end
    end
end
if nargout>=4
    corrections=vertcat(correctionRows{:});
end
end

function [xyz,normal,w]=surface(profile,d,hbc,nodes,b)
if strcmp(profile,'rbc')
    [xyz,normal,w]=rbc_surface(d,hbc,nodes);
else
    [t,w]=gausslegendreroot(nodes,[0,pi]);
    rho=(d/2)*sin(t);
    xyz=[rho,zeros(size(t)),b*cos(t)];
    normal=rho.*[b*sin(t),zeros(size(t)),(d/2)*cos(t)];
end
end

function blocks=mode_blocks(nmax)
degree=(1:nmax).';
blocks=cell(2,2);
for signIndex=1:2
    m=2*signIndex-3;
    active=combined_index(degree,m)+1;
    for parity=0:1
        take=mod(degree,2)==parity;
        blocks{signIndex,parity+1}=[active(take);active(~take)+(nmax+1)^2];
    end
end
end

function [worst,metrics]=block_condition(Qu,blocks,Q0)
worst=inf;
metrics=[inf,0,inf];
for i=1:numel(blocks)
    block=blocks{i};
    A=full(Qu(block,block).');
    worst=min(worst,rcond(A));
    if ~isempty(Q0)
        A0=full(Q0(block,block).');
        metrics(1)=min(metrics(1),rcond(A0));
        metrics(2)=max(metrics(2),norm(A0\(A-A0),1));
        metrics(3)=min(metrics(3),rcond(A0\A));
    end
end
end

function [matrices,summary]=correction_solutions(Q,system,Q0,RgQ0,deltaQs,deltaRgQs,names,blocks)
% A X = B with A = Q.' and B = -RgQ.'. Each column is a right-hand side.
% X = X0 + Y; (A0 + D) Y = F - D X0, where D = delta A, F = delta B.
method=["ordinary";reshape([names,names+" + preconditioner"].',[],1)];
count=numel(method);
summary=table(zeros(count,1),method,nan(count,1),nan(count,1),zeros(count,1),zeros(count,1), ...
    'VariableNames',{'Nmax','Method','PatternError','EnergyError','DirectPatternChange','BackwardError'});
matrices=repmat({sparse(size(Q,1),size(Q,2))},count-1,1);
for i=1:numel(blocks)
    block=blocks{i};
    A=Q(block,block).';
    B=-system.RgQu(block,block).';
    A0=Q0(block,block).';
    B0=-RgQ0(block,block).';
    refSolve=decomposition(A0,'lu');
    X0=refSolve\B0;
    backward=block_residual(A,B,system.Tu(block,block).');
    summary.BackwardError(1)=max(summary.BackwardError(1),backward);
    for assembly=1:numel(names)
        D=deltaQs{assembly}(block,block).';
        F=-deltaRgQs{assembly}(block,block).';
        rhs=F-D*X0;
        Y=(A0+D)\rhs;
        K=speye(size(A0))+(refSolve\D);
        preY=K\(refSolve\rhs);
        solutions={X0+Y,X0+preY};
        for solve=1:2
            variant=2*(assembly-1)+solve;
            X=solutions{solve};
            matrices{variant}(block,block)=X.';
            backward=block_residual(A,B,X);
            summary.BackwardError(variant+1)=max(summary.BackwardError(variant+1),backward);
        end
    end
end
for variant=1:numel(matrices)
    matrices{variant}=system.left*matrices{variant}*system.right;
end
end

function err=block_residual(A,B,X)
den=norm(A,inf)*max(abs(X),[],1)+max(abs(B),[],1);
den(den==0)=1;
err=full(max(max(abs(A*X-B),[],1)./den));
end
