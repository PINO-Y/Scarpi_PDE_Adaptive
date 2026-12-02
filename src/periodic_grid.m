function [X, Y, K2] = periodic_grid(beta, nx, ny, Lx, Ly)

x = (0:nx-1) * (Lx / nx);
y = (0:ny-1) * (Ly / ny);
[X, Y] = ndgrid(x, y);

kx = [0:nx/2, -nx/2+1:-1] * (2*pi / Lx);
ky = [0:ny/2, -ny/2+1:-1] * (2*pi / Ly);
[KX, KY] = ndgrid(kx, ky);
K2 = KX.^2 + KY.^2;
K2 = K2.^(beta/2);
end
