% example_rbc.m
%
% Scattering by a red blood cell: the ADDA biconcave shape (-shape rbc) with
% the mean Evans-Fung cell, solved by EBCM (stmatrix_surface_ebcm) with a
% source pair in the dimples. The far-field patterns for increasing nmax
% show the convergence.
%
% NOTE: plain EBCM does not converge for this cell: the internal field is
% singular in the dimples, outside the particle, so its series about the
% origin diverges on the surface. Outgoing internal-field sources on the
% axis in the dimple wells carry that singularity. Remove the sources
% argument to see plain EBCM stall (d=2) or fail (d=16).
% stmatrix_surface_pm also converges here, but needs about twice the nmax.
%
% The same particle and beam in ADDA (diameter 2, wavelength 1):
% ./adda -m 1.05 0 -shape rbc 0.3281 0.1036 0.7002 -size 2 -lambda 1 -beam besselCS 0 45 -store_scat_grid -scat_matr ampl
%
% Run analyse_rbc_ebcm(d) to compare EBCM against this beam pattern, check
% lossless energy balance and vary quadrature independently of nmax.
% analyse_rbc_ebcm(d,"spheroid") repeats the sweep on a smooth oblate
% spheroid of the same diameter and maximum thickness.
% [r,g,q]=analyse_rbc_ebcm(d,"rbc","dimple") measures the geometric and
% EBCM matrix deviations from a spheroid tangent to the dimple and rim.

addpath ../ ../provided/ ./helpers/

%all distance units are \lambda.
k_medium=2*pi;
n_relative=1.05;
k_particle=k_medium*n_relative;

% Evans-Fung mean cell as ADDA ratios [h/d, b/d, c/d], scaled to diameter d.
hbc=[0.3281,0.1036,0.7002];
d=16;
match_points=200*max(d,2);

% interfocal distance of the spheroid with the cell's diameter and maximum
% width. Its focal disc lies inside the cell.
[isProlate,c]=aspect_ratio_to_conk([d/2;hbc(1)*d/2]);

[xyz,nxyz,w]=rbc_surface(d,hbc,match_points);

% Axial symmetry decouples m. Only these blocks contribute to this beam.
% The cell is also symmetric under z -> -z.
l=0;
zmirror=true;
absOrders=unique(abs(l+[-1,1]));

% one source and its mirror image: on the axis between the dimple (b/2)
% and the rim top (h/2), with a small focal disc, up to degree 8.
sources=[0.1125*d,d/160,8];

nmax0=ka2nmax(pi*d);
nmaxs=nmax0+[4,8,12];

sT=cell(length(nmaxs),1);
for ii=1:length(nmaxs)
    nmaxs(ii)
    sT{ii}=stmatrix_surface_ebcm(nmaxs(ii),k_medium,k_particle,isProlate,c,xyz,nxyz,w,absOrders,zmirror,sources);
end

%% far field of a Bessel beam, as in example_cylinder.

angl=pi/4;
pol=[1,0];

eta=linspace(-1,1,1000)';
xi=inf*ones(size(eta));
phi=zeros(size(eta));
th=acos(eta);

sI_sca=zeros(numel(eta),length(nmaxs));
for ii=1:length(nmaxs)
    snmax1=nmaxs(ii);

    [sn,sm]=meshgrid([0:snmax1],l+[-1,1]);
    sn=sn(:);
    sm=sm(:);

    remel=find(sn<abs(sm));

    sn(remel)=[];
    sm(remel)=[];
    indexing=combined_index(sn(:),sm(:))+1;

    [sMff,sNff]=spheroidalvwf_farfield(isProlate,sn,sm,k_medium*c,xi,eta,phi,1);

    [sa,sb]=bsc_bessel_spheroidal(isProlate,k_medium*c,snmax1,angl,l,pol);

    spq=[sT{ii}(indexing,indexing),sT{ii}(indexing,indexing+end/2);sT{ii}(indexing+end/2,indexing),sT{ii}(indexing+end/2,indexing+end/2)]*[sa(indexing);sb(indexing)];

    sI_sca(:,ii)=sum(abs(reshape([sMff(1:length(spq)/2,:).',sNff(1:length(spq)/2,:).']*spq,[],3)).^2,2);
end

% change of each pattern from the one at the largest nmax.
for ii=1:length(nmaxs)-1
    disp(['nmax=' num2str(nmaxs(ii)) ': relative change from nmax=' num2str(nmaxs(end)) ': ' ...
        num2str(norm(sI_sca(:,ii)-sI_sca(:,end))/norm(sI_sca(:,end)),'%.1e')]);
end

%% plot

figure(2021)
clf
subplot(1,2,1)
plot([xyz(:,1);-flipud(xyz(:,1))],[xyz(:,3);flipud(xyz(:,3))],'k','linewidth',2)
hold on
plot(c*[-1,1],[0,0],'r','linewidth',2)
plot([0,0],sources(1)*[1,-1],'b*')
hold off
axis equal
grid on
xlabel('x [\lambda]');
ylabel('z [\lambda]');
legend('cell profile','focal disc','sources','location','southoutside')

subplot(1,2,2)
lntyp={'-',':','--','-.'};
for ii=1:length(nmaxs)
    semilogy(th*180/pi,sI_sca(:,ii),'linestyle',lntyp{ii},'linewidth',1+(ii==length(nmaxs)))
    hold on
end
yl=ylim;
ylim([1e-5,1]*10^(ceil(log10(yl(2)))))
xlim([0,180])
plot(180-45*[1,1],ylim,'color',[.4,.4,.4])
hold off
grid on
xlabel('angle around y-axis');
ylabel('scattered radiant power [arb]');
legend(arrayfun(@(n) ['sEBCM with dimple sources, nmax=' num2str(n)],nmaxs,'UniformOutput',false),'location','southwest')

% exportgraphics(gcf,'rbcscattering.pdf')
