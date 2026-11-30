function [kappa, exponent] = marguin_salt_diffusivity(x_value, z_value, ice, phi0, layers)
% Salt diffusivity kappa [m^2/s] and porosity exponents [horizontal, vertical].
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

m_x = 1;
m_y = 2;

% Shallow clay
if z_value > profondeur - epaiseur && z_value < profondeur - 20
    if x_value > 0 && x_value < 70e3
        y0 = (profondeur - epaiseur + profondeur - 20)/2;
        differenceY = epaiseur/2;
        m_x = marguin_gauss(0, 0, y0, differenceY, 1, 4, 0, z_value);
        m_y = marguin_gauss(0, 0, y0, differenceY, 2, 4, 0, z_value);
    end
end

% Sand channels
if z_value > -50 && z_value < -10
    if (x_value > 158e3 && x_value < 159e3) || (x_value > 160e3 && x_value < 161e3)
        m_x = 1;
        m_y = 1;
    end
end

% Sand lenses
if z_value > profondeur - epaiseur - 20 && z_value < profondeur
    if x_value > 80e3 && x_value < 155e3
        X_center = [110e3, 120e3, 130e3, 140e3, 150e3];
        Z_center = -45;
        differenceX = 3.5e3;
        differenceY = (epaiseur + 20)/1.5;
        Ga = 0;
        Ga2 = 0;
        for i = 1:length(X_center)
            Ga = Ga + marguin_gauss(X_center(i), differenceX, Z_center, differenceY, ...
                0, 3, x_value, z_value);
            Ga2 = Ga2 + marguin_gauss(X_center(i), differenceX, Z_center, differenceY, ...
                0, 2, x_value, z_value);
        end
        m_x = 4 - Ga;
        m_y = 4 - Ga2;
    end
end

% Middle clay
if z_value > profondeur2 - epaiseur2 && z_value < profondeur2
    if (x_value > 0 && x_value < 90e3) || (x_value > 100e3 && x_value < 155e3)
        y0 = profondeur2 - epaiseur2/2;
        differenceY = epaiseur2/2;
        m_x = marguin_gauss(0, 0, y0, differenceY, 1, 4, 0, z_value);
        m_y = marguin_gauss(0, 0, y0, differenceY, 2, 4, 0, z_value);
    end
end

% Deep clay
if z_value > profondeur3 - epaiseur3 && z_value < profondeur3
    if (x_value > 0 && x_value < 110e3) || (x_value > 120e3 && x_value < 140e3)
        y0 = profondeur3 - epaiseur3/2;
        differenceY = epaiseur3/2;
        m_x = marguin_gauss(0, 0, y0, differenceY, 1, 4, 0, z_value);
        m_y = marguin_gauss(0, 0, y0, differenceY, 2, 4, 0, z_value);
    end
end

Dm = 1.47e-9;                 % Molecular salt diffusivity [m^2/s]
phi = phi0 * exp(-2e-4 * abs(z_value));
phi4 = phi - ice*phi;         % Liquid porosity
kappa = [Dm*phi4^m_x, 0; 0, Dm*phi4^m_y];
end
