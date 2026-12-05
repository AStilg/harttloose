function test_spherical_transforms
% Check spherical vector transforms against Cartesian projections and limits.
r = [0.1; 0.8; 1; 2; 10];
t = [0.2; 1.1; 1.7; 2.5; 3.0];
p = [0.3; -0.4; 1.2; 2.4; -3.1];
field = [r+1i*t, t-1i*r, p+2i];
horizontal = field(:,1).*sin(t) + field(:,2).*cos(t);
cartField = [horizontal.*cos(p) - field(:,3).*sin(p), ...
             horizontal.*sin(p) + field(:,3).*cos(p), ...
             field(:,1).*cos(t) - field(:,2).*sin(t)];
cartPoints = [r.*sin(t).*cos(p), r.*sin(t).*sin(p), r.*cos(t)];

for prolate = [false,true]
    [v,x] = rtpv2xietaphiv(prolate,1,field,[r,t,p]);
    [expected,coords] = xyzv2xietaphiv(prolate,1,cartField,cartPoints);
    assert(max(abs(v-expected),[],'all') < 1e-13)
    assert(max(abs(x-coords),[],'all') < 1e-14)
    [back,points] = xietaphiv2rtpv(prolate,1,v,x);
    assert(max(abs(back-field),[],'all') < 1e-13)
    assert(max(abs(points-[r,t,p]),[],'all') < 1e-13)

    [a,b,c] = rtpv2xietaphiv(prolate,1,field(:,1).',field(:,2).', ...
        field(:,3).',r.',t.',p.');
    assert(isequal([a,b,c],v))
    [a,b,c] = xietaphiv2rtpv(prolate,1,a.',b.',c.',x(:,1).',x(:,2).',p.');
    assert(isequal([a,b,c],back))

    % A radial vector outside either pole points towards increasing xi.
    pole = [2 0 0; 2 pi 0];
    unit = [1 0 0; 1 0 0];
    [v,x] = rtpv2xietaphiv(prolate,1,unit,pole);
    assert(isequal(v,unit))
    assert(isequal(xietaphiv2rtpv(prolate,1,unit,x),unit))

    % Exact singularities use the axial basis at a focus and the outward
    % cylindrical basis at the rim. At the origin theta selects the frame.
    if prolate
        singularPoints = [1 0 0; 0 pi/2 0];
    else
        singularPoints = [1 pi/2 0; 0 0 0];
    end
    v = rtpv2xietaphiv(prolate,1,unit,singularPoints);
    assert(max(abs(v-unit),[],'all') < 1e-14)

    % At large radius the polar projection is sigma*sin(t)*cos(t)/r^2
    % to leading order. Subtracting unit-vector projections loses it.
    v = rtpv2xietaphiv(prolate,1,[1 0 0],[1e10 pi/4 0]);
    assert(abs(v(2)/((2*prolate-1)*5e-21)-1) < 1e-14)
end

% At r == conk the two elliptic factors coincide, even arbitrarily near
% a focus where xi and eta can both round to one.
angle = 1e-20;
x = rtp2xietaphi(true,1,[1 angle 0]);
assert(all(abs(x(4:5)/sqrt(sin(angle))-1) < 1e-14))
for focalLength = [1e-310,1e250]
    scaled = rtp2xietaphi(true,focalLength,[focalLength angle 0]);
    assert(isequal(scaled,x))
end
[v,~] = rtpv2xietaphiv(true,1,[1 0 0],[1 angle 0]);
assert(max(abs(v(1:2)-1/sqrt(2))) < 1e-14)
[back,points] = xietaphiv2rtpv(true,1,v,x);
assert(max(abs(back-[1 0 0])) < 1e-14 && abs(points(2)/angle-1) < 1e-14)

% The two sides of the oblate focal disk have opposite eta and positive xi.
t = pi/2 + [-1e-12; 0; 1e-12];
r = 0.5*ones(3,1);
x = rtp2xietaphi(false,1,[r,t,zeros(3,1)]);
assert(all(x([1 3],1) > 0) && x(2,1) == 0)
assert(isequal(sign(x(:,2)),[1;1;-1]))
assert(max(abs(abs(x(:,2))-sqrt(3)/2)) < 1e-14)
assert(all(abs(x([1 3],1).*x([1 3],2)./(r([1 3]).*cos(t([1 3])))-1) < 1e-14))
end
