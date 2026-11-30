function [rayons, deltaTf] = marguin_pore_radius(x_value, z_value, layers)
% Pore radius rayons [nm] and freezing-point shift deltaTf [deg C]. Tf = Tf0 + deltaTf.
% x_value and z_value are mesh coordinates in m. Each optional layer row is [profondeur, epaiseur].

if nargin < 3 || isempty(layers)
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

rayons = 1000;                % Background pore radius [nm]
deltaTf = 0;

% Shallow clay
if z_value > profondeur - epaiseur && z_value < profondeur - 20
    if x_value > 0 && x_value < 70e3
        y0 = (profondeur - epaiseur + profondeur - 20)/2;
        differenceY = 15;          % Gaussian scale for pore radius in this layer [m]
        rayons = marguin_gauss(0, 0, y0, differenceY, 200, 75, 0, z_value);
        deltaTf = deltaTf - 51.9/rayons;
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
        for i = 1:length(X_center)
            Ga = Ga + marguin_gauss(X_center(i), differenceX, Z_center, differenceY, ...
                0, 1000 - 75, x_value, z_value);
        end
        rayons = 75 + Ga;
        deltaTf = deltaTf - 51.9/rayons;
    end
end

% Sand channels
if z_value > -50 && z_value < -10
    if (x_value > 158e3 && x_value < 159e3) || (x_value > 160e3 && x_value < 161e3)
        rayons = 2000;
    end
end

% Middle clay
if z_value > profondeur2 - epaiseur2 && z_value < profondeur2
    if (x_value > 0 && x_value < 90e3) || (x_value > 100e3 && x_value < 155e3)
        y0 = profondeur2 - epaiseur2/2;
        differenceY = epaiseur2/2;
        rayons = marguin_gauss(0, 0, y0, differenceY, 200, 75, 0, z_value);
        deltaTf = deltaTf - 51.9/rayons;
    end
end

% Deep clay
if z_value > profondeur3 - epaiseur3 && z_value < profondeur3
    if (x_value > 0 && x_value < 110e3) || (x_value > 120e3 && x_value < 140e3)
        y0 = profondeur3 - epaiseur3/2;
        differenceY = epaiseur3/2;
        rayons = marguin_gauss(0, 0, y0, differenceY, 200, 75, 0, z_value);
        deltaTf = deltaTf - 51.9/rayons;
    end
end
end
