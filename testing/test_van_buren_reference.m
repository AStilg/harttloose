function [worst,errors]=test_van_buren_reference(tolerance)
% test_van_buren_reference - compares spheroidalR1 and spheroidalR2 with
% quad-precision values from A. L. Van Buren's prolate_swf, oblate_swf,
% complex_prolate_swf and complex_oblate_swf (Fortran, MIT licence,
% github.com/mathieuandspheroidalwavefunctions), stored in
% van_buren_reference.mat.
%
% usage:
% worst=test_van_buren_reference          % report only
% worst=test_van_buren_reference(1e-10)   % also assert
%
% Errors are measured against the local size of the oscillating function,
% hypot(|R|,|dR|/(|c|*xi*(xi^2-sigma))), so that zeros of R do not count.
% Derivatives use the natural form xi*(xi^2-sigma)*dR/dxi, scaled by
% |c|*xi*(xi^2-sigma). Rows whose reference is outside double range, or
% that the reference code itself rates below 16 digits, are skipped.
%
% worst is a table of the largest error for each case; errors has one row
% per reference value.

here=fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..'),fullfile(here,'..','provided'));
data=load(fullfile(here,'van_buren_reference.mat'),'reference');
ref=data.reference;

R1=nan(height(ref),1); dR1=R1; R2=R1; dR2=R1;
[groups,~,which]=unique(ref(:,{'prolate','c','m'}),'rows','stable');
for g=1:height(groups)
    rows=find(which==g);
    isProlate=groups.prolate(g); c=groups.c(g); m=groups.m(g);
    if isreal(c) || imag(c)==0, c=real(c); end
    [xi,~,radius]=unique(ref.xi(rows));
    for parity=0:1
        sel=rows(mod(ref.n(rows)-m,2)==parity);
        if isempty(sel), continue; end
        top=max(ref.n(sel));
        [a,da]=spheroidalR1(isProlate,top,m,c,xi(:),true,'natural');
        [b,db]=spheroidalR2(isProlate,top,m,c,xi(:).',true,'natural');
        k=(ref.n(sel)-m-parity)/2+1;
        col=radius(ismember(rows,sel));
        R1(sel)=a(sub2ind(size(a),k,col));
        dR1(sel)=da(sub2ind(size(da),k,col));
        R2(sel)=b(sub2ind(size(b),k,col));
        dR2(sel)=db(sub2ind(size(db),k,col));
    end
end

span=ref.xi.*(ref.xi.^2+1);
span(ref.prolate)=ref.xi(ref.prolate).*ref.xi_minus_1(ref.prolate).*(ref.xi_minus_1(ref.prolate)+2);
scale=abs(ref.c).*span;
envelope1=hypot(abs(ref.R1),abs(ref.dR1)./scale);
envelope2=hypot(abs(ref.R2),abs(ref.dR2)./scale);

errors=ref(:,{'prolate','c','m','n','xi','digits'});
errors.R1=abs(R1-ref.R1)./envelope1;
errors.dR1=abs(dR1-ref.dR1)./(scale.*envelope1);
errors.R2=abs(R2-ref.R2)./envelope2;
errors.dR2=abs(dR2-ref.dR2)./(scale.*envelope2);
errors.R1_relative=abs(R1./ref.R1-1);
errors.R2_relative=abs(R2./ref.R2-1);
usable=ref.digits>=16 & isfinite(envelope1) & isfinite(envelope2) & envelope1>0 & envelope2>0;
names={'R1','dR1','R2','dR2'};
for k=1:length(names)
    errors.(names{k})(~usable)=NaN;
end

key=errors(:,{'prolate','c','m','xi'});
[cases,~,which]=unique(key,'rows','stable');
worst=cases;
for k=1:length(names)
    worst.(names{k})=accumarray(which,errors.(names{k}),[],@(v) max([v;0],[],'omitnan'));
end
worst.skipped=accumarray(which,~usable);

families={'oblate','prolate'};
for isComplex=[false,true]
    for isProlate=[false,true]
        pick=worst.prolate==isProlate & (imag(worst.c)~=0)==isComplex;
        if ~any(pick), continue; end
        label=families{isProlate+1};
        if isComplex, label=['complex ' label]; end
        fprintf('%-16s R1 %.1e  dR1 %.1e  R2 %.1e  dR2 %.1e  (%d values skipped)\n',label, ...
            max(worst.R1(pick)),max(worst.dR1(pick)),max(worst.R2(pick)),max(worst.dR2(pick)), ...
            sum(worst.skipped(pick)));
    end
end

if nargin>0
    largest=max([worst.R1,worst.dR1,worst.R2,worst.dR2],[],2);
    bad=worst(largest>tolerance,:);
    assert(isempty(bad),'%d reference cases exceed %.1e; worst %.1e.',height(bad),tolerance,max(largest));
end
end
