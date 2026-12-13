function r = ringRadius(x,y,g,L)
% Detector axes are column right, row down, and z along the beam.
% g = [beam column, beam row, beam dot column axis, beam dot row axis].
% L is the sample-to-beam-intercept distance expressed in pixels.
dx = x-g(1);
dy = y-g(2);
dz = g(3)*dx + g(4)*dy;
r = sqrt(max(0,dx.^2+dy.^2-dz.^2))./(1+dz/L);
end
