function test_spheroidal_eigenpair
% Selected-mode variable precision checks. Requires Symbolic Math Toolbox.
oldDigits = digits(70);
cleanup = onCleanup(@() digits(oldDigits));

% Independent 90-digit Sturm bisection and shifted inverse iteration.
% The first three references agree at 275 and 370 rows. The last used 1120.
cases = [1 240 12 200; 0 241 12 200; 1 400 151 350; 1 1000 1 1000];
eigenvalues = ["38645.126930520999395592831198997998911993115907953723627571"; ...
               "79226.904310348080645415221679673932621132190690570036434398"; ...
               "90631.526196899873073306464232251820596552311976575935620174"; ...
               "532863.889221095543225046607345824869849767564122911532469791"];
central = ["0.071764738778585494410591061598864859868736550330529719583766"; ...
           "0.079480986815384783743951762294902043299151111773862287087825"; ...
           "0.025120136111884594564254398842206135407487470220355419990856"; ...
           "0.058907619330964634813292287150588156676628385657054318255058"];
for j = 1:size(cases,1)
    a = cases(j,:);
    [lambda,u,l] = spheroidal_eigenpair(a(1),a(2),a(3),a(4),50);
    assert(abs(lambda/sym(eigenvalues(j))-1) < sym('1e-49'))
    assert(abs(u(l==a(2))/sym(central(j))-1) < sym('1e-49'))
    assert(abs(sum(u.^2)-1) < sym('1e-49') && digits==70)
end

% Exact input, shifted convention, and the spherical limit.
c = 2*sym(pi)*sqrt(sym(60));
lambda = spheroidal_eigenpair(true,0,0,c,45);
assert(abs(lambda-sym('-2320.7896676664971604106966855414883171115918766')) < sym('1e-41'))
[lambda,u,l] = spheroidal_eigenpair(false,9,-2,0,50);
assert(lambda==90 && isequal(double(u),double(l.'==9)))

% Independent Legendre recurrence and Miller Bessel sum at 90 digits.
S = spheroidalS1(true,240,12,200,0.375,false,50);
R = spheroidalR1(true,240,12,200,1.5,false,'natural',50);
assert(abs(S-0.27971151194572102213) < 2e-15)
assert(abs(R-0.0049034508585790323932) < 2e-16)

% The selected row in R2 must retain its original degree and integral column.
xi = [1.3;2];
for prolate = [false,true]
    [r,dr] = spheroidalR1(prolate,9,2,5,xi,false,'natural',35);
    [s,ds] = spheroidalR2(prolate,9,2,5,xi,false,'natural',35);
    assert(max(abs((r.*ds-dr.*s)./(xi.'/5)-1)) < 1e-11)
end
end
