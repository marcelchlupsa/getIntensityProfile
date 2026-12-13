function img = centeredScan(scan,output)
% Return a centered, perpendicular-plane view for visual inspection only.
% Input is the number in the filename. Pixels outside the mask are NaN.
arguments
    scan (1,1) double {mustBeInteger,mustBeInRange(scan,94,126)}
    output (1,1) string = "results"
end
c = load(fullfile(output,'calibration.mat'),'geometry','mask','dark40','g');
a = load(sprintf('cache/dark_after_%06d.edf.ge5.mat',scan),'avg');
net = a.avg-c.dark40;
net(~c.mask) = NaN;
L = c.geometry.distance_mm/c.geometry.pitch_mm;
u = c.g(3:4);
z = sqrt(1-sum(u.^2));
[x,y] = meshgrid((1:2048)-1024.5);
% Invert the symmetric projection sqrt(I-u*u') and perspective scale.
frac = (u(1)*x+u(2)*y)/(z*(1+z));
vx = x+u(1)*frac;
vy = y+u(2)*frac;
den = 1-(u(1)*vx+u(2)*vy)/L;
img = interp2(net,c.g(1)+vx./den,c.g(2)+vy./den,'linear',NaN);
end
