function Sk = rf_spectrum(k, model, corrL, nDim, extra)
% Spectrum S(k) of the correlation models (up to a constant), as in set_SkVec of the Fortran.
% corrL is twice the integral of the correlation from 0 to infinity, in 1D, 2D and 3D.
% extra.nu: Hurst exponent of the 'karman' model (0.5 if absent).
% Two models have no such corrL:
%   'cos'          isotropic waves of wavelength corrL (narrow band of 15 %, only in MATLAB)
%   'monodisperse' spheres of diameter extra.D, volume fraction extra.eta, extra.use_vw (true if
%                  absent) for the Verlet-Weis correction in 3D. corrL is not used.
if strcmpi(model, 'monodisperse'); Sk = monodisperse(k, nDim, extra); return; end
k = k * corrL;
switch lower(model)
    case 'gaussian'
        Sk = exp(-k.^2 / (4*pi));
    case {'exponential', 'karman'}
        nu = 0.5;
        if strcmpi(model, 'karman') && isfield(extra, 'nu'); nu = extra.nu; end
        a = 2*sqrt(pi) * exp(gammaln(nu + 0.5) - gammaln(nu));
        Sk = (1 + (k/a).^2).^(-nu - nDim/2);
    case 'powerlaw'
        q = 2*k/pi;
        switch nDim
            case 1; Sk = (1 + q) .* exp(-q);
            case 2; q = max(q, 1e-8); Sk = q .* besselk(1, q);
            case 3; Sk = exp(-q);
        end
    case 'lowpass'
        a = [pi, 4, 1.5*pi];
        Sk = double(k <= a(nDim));
    case 'triangular'
        a = [2*pi, 6, 2*pi];
        Sk = max(0, 1 - k/a(nDim));
    case 'cos'
        Sk = exp(-0.5 * ((k/(2*pi) - 1)/0.15).^2);
    otherwise
        error('rf_spectrum: unknown model %s', model);
end
end

function Sk = monodisperse(k, nDim, extra)
% Form factor of one sphere x structure factor (Percus-Yevick)
D = extra.D; eta = extra.eta;
use_vw = true; if isfield(extra, 'use_vw'); use_vw = extra.use_vw; end
k = max(k, 1e-2/D); % the series below lose precision near 0, where S is flat
u = k*D/2;
switch nDim
    case 1
        Sk = (sin(u)./u).^2 .* (1 - eta^2) ./ (1 - 2*eta*cos(k*D) + eta^2);
    case 2
        j  = besselj(1, 2*u) ./ u;
        c  = -2*pi*(D/2)^2 * j .* ((1 + eta) - 3*eta*j/2) / (1 - eta)^3;
        Sk = (2*besselj(1, u)./u).^2 .* max(1e-8, 1 ./ (1 - eta/(pi*(D/2)^2) * c));
    case 3
        use_vw = use_vw && eta > 0.05;
        ew = eta; if use_vw; ew = eta*(1 - eta/16); end
        Dw = D*(ew/eta)^(1/3);
        x  = k*Dw;
        l1 = (1 + 2*ew)^2 / (1 - ew)^4;
        l2 = -(1 + ew/2)^2 / (1 - ew)^4;
        c  = -4*pi./k.^3 .* ( l1*(sin(x) - x.*cos(x)) ...
             + 6*ew*l2*(2*x.*sin(x) - (x.^2 - 2).*cos(x) - 2)./x ...
             + ew*l1/2*((4*x.^3 - 24*x).*sin(x) - (x.^4 - 12*x.^2 + 24).*cos(x) + 24)./x.^3 );
        c(x < 0.05) = -4*pi*Dw^3*(l1/3 + 6*ew*l2/4 + ew*l1/12);
        St = 1 ./ (1 - 6*ew/(pi*Dw^3)*c);
        if use_vw % tail A/r*exp(-mu*(r-D))*cos(mu*(r-D)) for r > D
            gpy = (1 + ew/2)/(1 - ew)^2;
            A   = D*((1 - eta/2)/(1 - eta)^3 - gpy);
            mu  = 24*A/(ew*gpy)/D^2;
            den = 4*mu^4 + k.^4;
            dh  = 4*pi*A./k .* (sin(k*D).*mu.*(2*mu^2 + k.^2) + cos(k*D).*k.^3) ./ den;
            St  = St + 6*eta/(pi*D^3)*dh;
        end
        Sk = (3*(sin(u) - u.*cos(u))./u.^3).^2 .* max(1e-8, St);
end
end
