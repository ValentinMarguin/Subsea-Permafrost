
% MARGUIN_PLOT_PHYSICAL_PROPERTIES
% 2D spatial distribution of the physical properties
% for a prescribed ice saturation and surface porosity.
%
% Valentin Marguin

clear
close all
clc

% Parameters

ice = 0;
phi0 = 0.35;

% [Depth, Thickness]
layers = [-10,  50; %n°1
          -85,  40; %n°2
          -250, 40];%n°3

% 2D domain

x = 0:200:161e3;
z = -350:1:0;

[X,Z] = meshgrid(x,z);

% Initialization

perm_x = zeros(size(X));
perm_y = zeros(size(X));

Kxx = zeros(size(X));
Kyy = zeros(size(X));

thermal_x = zeros(size(X));
thermal_y = zeros(size(X));

salt_x = zeros(size(X));
salt_y = zeros(size(X));

radius = zeros(size(X));
deltaTf = zeros(size(X));

% Physical properties

for i = 1:length(z)
    for j = 1:length(x)

        x_value = X(i,j);
        z_value = Z(i,j);

        % Permeability
        perm = marguin_permeability(x_value,z_value,...
                                    ice,phi0,layers);

        perm_x(i,j) = perm(1,1);
        perm_y(i,j) = perm(2,2);

        % Thermal properties
        [kay_t,K] = marguin_thermal_diffusivity(...
                    x_value,z_value,ice,phi0,layers);

        Kxx(i,j) = K(1,1);
        Kyy(i,j) = K(2,2);

        thermal_x(i,j) = kay_t(1,1);
        thermal_y(i,j) = kay_t(2,2);

        % Salt diffusivity
        kappa = marguin_salt_diffusivity(...
                x_value,z_value,ice,phi0,layers);

        salt_x(i,j) = kappa(1,1);
        salt_y(i,j) = kappa(2,2);

        % Pore radius and freezing temperature
        [radius(i,j),deltaTf(i,j)] = ...
            marguin_pore_radius(x_value,z_value,layers);

    end
end

% Figure

%figure('Color','w','Position',[100 50 1400 1100])

% Horizontal permeability
subplot(5,2,1)
imagesc(x/1e3,z,log10(perm_x))
axis xy
colorbar
caxis([-18 -10])
title('log_{10}(k_{xx}) [m^2]')

% Vertical permeability
subplot(5,2,2)
imagesc(x/1e3,z,log10(perm_y))
axis xy
colorbar
caxis([-18 -10])
title('log_{10}(k_{yy}) [m^2]')

% Horizontal thermal conductivity
subplot(5,2,3)
imagesc(x/1e3,z,Kxx)
axis xy
colorbar
caxis([1 3])
title('K_{xx} [W m^{-1} K^{-1}]')

% Vertical thermal conductivity
subplot(5,2,4)
imagesc(x/1e3,z,Kyy)
axis xy
colorbar
caxis([1 3])
title('K_{yy} [W m^{-1} K^{-1}]')

% Horizontal thermal diffusivity
subplot(5,2,5)
imagesc(x/1e3,z,thermal_x)
axis xy
colorbar
caxis([4e-7 1.2e-6])
title('\kappa_{T,xx} [m^2 s^{-1}]')

% Vertical thermal diffusivity
subplot(5,2,6)
imagesc(x/1e3,z,thermal_y)
axis xy
colorbar
caxis([4e-7 1.2e-6])
title('\kappa_{T,yy} [m^2 s^{-1}]')

% Horizontal salt diffusivity
subplot(5,2,7)
imagesc(x/1e3,z,log10(salt_x))
axis xy
colorbar
caxis([-11.5 -9])
title('log_{10}(D_{xx}) [m^2 s^{-1}]')

% Vertical salt diffusivity
subplot(5,2,8)
imagesc(x/1e3,z,log10(salt_y))
axis xy
colorbar
caxis([-11.5 -9])
title('log_{10}(D_{yy}) [m^2 s^{-1}]')

% Pore radius
subplot(5,2,9)
imagesc(x/1e3,z,radius)
axis xy
colorbar
caxis([0 2000])
title('Pore radius [nm]')

% Freezing temperature depression
subplot(5,2,10)
imagesc(x/1e3,z,deltaTf)
axis xy
colorbar
caxis([-0.7 0])
title('\Delta T_f [°C]')

% Figure settings

for i = 1:10

    subplot(5,2,i)

    xlabel('Distance [km]')
    ylabel('Depth [m]')

    xlim([0 161])
    ylim([-350 0])

    set(gca,'FontSize',11)
    box on

end

colormap(jet)

sgtitle(['Physical properties - S_i = ',num2str(ice)])