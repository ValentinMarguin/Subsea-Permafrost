function Ga = marguin_gauss(x0, differenceX, y0, differenceY, ...
                             value_max, value_min, x, y)
%MARGUIN_GAUSS Gaussian transition between lithological properties.
%   Ga = marguin_gauss(x0, differenceX, y0, differenceY, ...
%                      value_max, value_min, x, y)
%
%   x0, y0        Centre of the Gaussian in the model coordinates.
%   differenceX,  Horizontal and vertical length-scale parameters, in the
%   differenceY   same units as x and y. Zero suppresses that direction.
%   value_max     Background value away from the centre.
%   value_min     Value at the centre. It can exceed the background value.
%   x, y          Coordinates where the property is evaluated.
%
%   At a single point, a pair of property values can be passed to return
%   the horizontal and vertical components. For one scalar property, x and
%   y can also be arrays of the same size.
%
%   The half-amplitude distance along either active axis equals two thirds
%   of its length-scale parameter. Use log10 values for permeability.
%
%   Original Gaussian parameterisation by Valentin Marguin.

if differenceX == 0
    gaussianX = zeros(size(x));
else
    sigmaX = (2 * differenceX / 3) / sqrt(2 * log(2));
    gaussianX = (x - x0).^2 ./ (2 * sigmaX.^2);
end

if differenceY == 0
    gaussianY = zeros(size(y));
else
    sigmaY = (2 * differenceY / 3) / sqrt(2 * log(2));
    gaussianY = (y - y0).^2 ./ (2 * sigmaY.^2);
end

amplitude = value_max - value_min;
Ga = value_max - amplitude .* exp(-(gaussianX + gaussianY));
end
