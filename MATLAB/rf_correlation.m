function R = rf_correlation(r, model, corrL, nDim, extra)
% Exact correlation R(r) of the models of rf_spectrum, with the same definition of corrL.
r = r / corrL;
switch lower(model)
    case 'gaussian'
        R = exp(-pi * r.^2);
    case 'exponential'
        R = exp(-2*r);
    case 'karman'
        nu = 0.5; if isfield(extra, 'nu'); nu = extra.nu; end
        z = max(2*sqrt(pi) * exp(gammaln(nu + 0.5) - gammaln(nu)) * r, 1e-10);
        R = 2^(1 - nu) / gamma(nu) * z.^nu .* besselk(nu, z);
        R(r == 0) = 1;
        R(z > 600) = 0;
    case 'powerlaw'
        R = 1 ./ (1 + (pi*r/2).^2).^2;
    case 'lowpass'
        a = [pi, 4, 1.5*pi];
        u = max(a(nDim) * r, 1e-3); % R = 1 - O(1e-7) below
        switch nDim
            case 1; R = sin(u) ./ u;
            case 2; R = 2*besselj(1, u) ./ u;
            case 3; R = 3*(sin(u) - u.*cos(u)) ./ u.^3;
        end
    case {'triangular', 'cos', 'monodisperse'} % numerical transform of the spectrum
        n = 4000;
        switch lower(model)
            case 'triangular'; a = [2*pi, 6, 2*pi]; kmax = a(nDim);
            case 'cos';        kmax = 4*pi;
            otherwise;         kmax = 100*pi*corrL/extra.D; n = 12000;
        end
        k  = ((1:n) - 0.5) / n * kmax;
        w  = rf_spectrum(k/corrL, model, corrL, nDim, extra) .* k.^(nDim-1);
        kr = max(r(:) * k, 1e-8);
        switch nDim
            case 1; b = cos(kr);
            case 2; b = besselj(0, kr);
            case 3; b = sin(kr) ./ kr;
        end
        R = reshape(b * w' / sum(w), size(r));
    otherwise
        error('rf_correlation: unknown model %s', model);
end
end
