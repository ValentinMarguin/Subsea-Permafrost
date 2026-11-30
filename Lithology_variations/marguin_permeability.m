function [perm, permRaw] = marguin_permeability(x_value, z_value, ice, phi0, layers)
% Darcy permeability perm and unregularised permeability permRaw [m^2].
% x_value and z_value are mesh coordinates in m. ice is pore-ice saturation (0 to 1).
% Optional inputs are surface porosity phi0 and three rows [profondeur, epaiseur] in m.

if nargin < 4 || isempty(phi0)
    phi0 = 0.35;
end
if nargin < 5 || isempty(layers)
    epaiseur = 50;
    profondeur = -10;
    epaiseur2 = 40;
    profondeur2 = -85;
    epaiseur3 = 40;
    profondeur3 = -250;
else
    profondeur = layers(1,1);
    epaiseur = layers(1,2);
    profondeur2 = layers(2,1);
    epaiseur2 = layers(2,2);
    profondeur3 = layers(3,1);
    epaiseur3 = layers(3,2);
end

phi = phi0 * exp(-2e-4 * abs(z_value));
phi4 = phi - ice*phi;
reduction = (phi4/phi0)^14;   % Critical porosity = 0

perm0x = 1e-11;
perm0y = 1e-15;
log_clay = log10(1e-17);

% Background sediment
if ice > 0
    perm_carmanx = perm0x * reduction;
    perm_carmany = perm0y * reduction;
else
    perm_carmanx = (perm0x - 1e-13)*reduction + 1e-13;
    perm_carmany = (perm0y - 1e-17)*reduction + 1e-17;
end

% Shallow clay
if z_value > profondeur - epaiseur && z_value < profondeur - 20
    if x_value > 0 && x_value < 70e3
        y0 = (profondeur - epaiseur + profondeur - 20)/2;
        differenceY = epaiseur/2;
        Ga = marguin_gauss(0, 0, y0, differenceY, log10(perm0x), log_clay, 0, z_value);
        perm_carmanx = 10^Ga * reduction;
        Ga = marguin_gauss(0, 0, y0, differenceY, log10(perm0y), log_clay, 0, z_value);
        perm_carmany = 10^Ga * reduction;
    end
end

% Sand lenses
if z_value > profondeur - epaiseur - 20 && z_value < profondeur
    if x_value > 80e3 && x_value < 155e3
        X_center = [110e3, 120e3, 130e3, 140e3, 150e3];
        Z_center = -45;
        differenceX = 3.5e3;
        differenceY = (epaiseur + 20)/1.5;
        amplitude_x = log10(perm0x) - log_clay;
        amplitude_y = log10(perm0y) - log_clay;
        Ga = 0;
        Ga2 = 0;
        for i = 1:length(X_center)
            Ga = Ga + marguin_gauss(X_center(i), differenceX, Z_center, differenceY, ...
                0, amplitude_x, x_value, z_value);
            Ga2 = Ga2 + marguin_gauss(X_center(i), differenceX, Z_center, differenceY, ...
                0, amplitude_y, x_value, z_value);
        end
        perm_carmanx = 10^(log_clay + Ga) * reduction;
        perm_carmany = 10^(log_clay + Ga2) * reduction;
    end
end

% Sand channels
if z_value > -50 && z_value < -10
    if (x_value > 158e3 && x_value < 159e3) || (x_value > 160e3 && x_value < 161e3)
        perm_carmanx = perm0x * reduction;
        perm_carmany = perm_carmanx;
    end
end

% Middle clay
if z_value > profondeur2 - epaiseur2 && z_value < profondeur2
    if (x_value > 0 && x_value < 90e3) || (x_value > 100e3 && x_value < 155e3)
        y0 = profondeur2 - epaiseur2/2;
        differenceY = epaiseur2/2;
        Ga = marguin_gauss(0, 0, y0, differenceY, log10(perm0x), log_clay, 0, z_value);
        perm_carmanx = 10^Ga * reduction;
        Ga = marguin_gauss(0, 0, y0, differenceY, log10(perm0y), log_clay, 0, z_value);
        perm_carmany = 10^Ga * reduction;
    end
end

% Deep clay
if z_value > profondeur3 - epaiseur3 && z_value < profondeur3
    if (x_value > 0 && x_value < 110e3) || (x_value > 120e3 && x_value < 140e3)
        y0 = profondeur3 - epaiseur3/2;
        differenceY = epaiseur3/2;
        Ga = marguin_gauss(0, 0, y0, differenceY, log10(perm0x), log_clay, 0, z_value);
        perm_carmanx = 10^Ga * reduction;
        Ga = marguin_gauss(0, 0, y0, differenceY, log10(perm0y), log_clay, 0, z_value);
        perm_carmany = 10^Ga * reduction;
    end
end

permRaw = [perm_carmanx, 0; 0, perm_carmany];

% Minimum permeability added to ensure numerical stability
perm = permRaw + 1e-19*eye(2);

end
