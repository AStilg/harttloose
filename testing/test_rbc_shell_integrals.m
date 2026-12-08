function test_rbc_shell_integrals()
% Verify the signed shell identity for both material couplings and all
% four |m|=1 mirror blocks, independently of a particular incident beam.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(root,fullfile(root,'provided'),fullfile(root,'examples','helpers'));
d=2;
hbc=[0.3281,0.1036,0.7002];
b=d*hbc(2)/2;
[~,c]=aspect_ratio_to_conk([d/2;b]);
k=2*pi;
kp=k*1.05;
nmax=5;
nodes=3200;
[xyz,normal,w]=rbc_surface(d,hbc,nodes);
[t,~]=gausslegendreroot(nodes,[0,pi]);
rho=d/2*sin(t);
refXYZ=[rho,zeros(size(t)),b*cos(t)];
refNormal=rho.*[b*sin(t),zeros(size(t)),d/2*cos(t)];

[zeroQ,zeroRgQ]=rbc_shell_integrals(nmax,k,kp,c,refXYZ,refNormal,w,refXYZ,16);
assert(nnz(zeroQ)==0 && nnz(zeroRgQ)==0);
[deltaQ,deltaRgQ]=surface_ebcm_integrals(nmax,k,kp,false,c,xyz,normal,w,1,refXYZ,refNormal);
[shellQ,shellRgQ]=rbc_shell_integrals(nmax,k,kp,c,xyz,normal,w,refXYZ,16);
n=(1:nmax).';
for m=[-1,1]
    active=combined_index(n,m)+1;
    for p=0:1
        take=mod(n,2)==p;
        block=[active(take);active(~take)+(nmax+1)^2];
        Q=deltaQ(block,block);
        RgQ=deltaRgQ(block,block);
        assert(norm(shellQ(block,block)-Q,'fro')<1e-9*norm(Q,'fro'));
        assert(norm(shellRgQ(block,block)-RgQ,'fro')<1e-9*norm(RgQ,'fro'));
    end
end
end
