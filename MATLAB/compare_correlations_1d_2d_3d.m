%% =========================================================================
% COMPARE_CORRELATIONS_1D_2D_3D.M
% Measurement, Analysis and Validation of Spatial Correlation Functions in 1D, 2D and 3D
%
% This script computes the empirical spatial autocorrelation function from
% random fields (1D, 2D and 3D) and compares it quantitatively and
% visually with the analytical formulations of the models:
%   1. Gaussian (cm_GAUSSIAN)
%   2. Cosine (cm_COS)
%   3. von Karman (cm_KARMAN) - Fractal with Hurst exponent nu
%   4. Exponential (cm_EXPONENTIAL)
%   5. Power Law (cm_POWERLAW)
%   6. Low-Pass / Sinc (cm_LOWPASS)
%   7. Triangular (cm_TRIANGULAR)
%   8. Monodisperse Spheres (cm_MONODISPERSE) - Percus-Yevick / Verlet-Weis
%
% Measurement Methodology:
%   - Unbiased estimator via FFT (Wiener-Khinchin) with double zero-padding
%     to avoid aliasing / artificial circular periodicity.
%   - Isotropic measurement via radial average in 2D and spherical shells in 3D.
%   - Directional decomposition (X, Y, Z axes and diagonals) to assess
%     the degree of spatial isotropy.
%   - Metrics: RMSE, coefficient of determination R^2, maximum error and
%     empirical correlation length (r at R(r)=1/e).
%
% =========================================================================

clear; close all; clc;

%% 0. Global Settings and Model Selection
fprintf('=========================================================================\n');
fprintf('   AUTOCORRELATION MEASUREMENT AND VALIDATION SYSTEM (1D, 2D, 3D)       \n');
fprintf('=========================================================================\n\n');

% Test options:
% Available models: 'gaussian', 'exponential', 'karman', 'cos', 'powerlaw', 'lowpass', 'triangular', 'monodisperse'
model_1d = 'exponential';
model_2d = 'karman';
model_3d = 'monodisperse';

% Physical parameters of the fields:
corrL_1d = 2.0;    % Correlation length in 1D
corrL_2d = 3.0;    % Correlation length in 2D
corrL_3d = 2.5;    % Correlation length in 3D

% Additional model-specific parameters:
extra_1d.nu = 0.5;                % Hurst exponent for von Karman
extra_2d.nu = 0.7;                % Hurst exponent for von Karman
extra_3d.eta = 0.30;              % Packing fraction (Monodisperse)
extra_3d.D   = 1.5;               % Sphere diameter (Monodisperse)
extra_3d.use_vw = true;           % Verlet-Weis correction

% Size of the test grids:
N1 = 2048;  L1 = 40.0;            % 1D: 2048 points, domain [0, 40]
N2 = 256;   L2 = 30.0;            % 2D: 256 x 256 points, domain [0, 30]^2
N3 = 64;    L3 = 20.0;            % 3D: 64 x 64 x 64 points, domain [0, 20]^3

dx1 = L1 / N1;
dx2 = L2 / N2; dy2 = L2 / N2;
dx3 = L3 / N3; dy3 = L3 / N3; dz3 = L3 / N3;

%% 1. DATA GENERATION OR LOADING

% --- 1.1 1D Field ---
fprintf('-> Generating 1D field (%s, corrL = %.2f, N = %d)...\n', model_1d, corrL_1d, N1);
u1d = generate_synthetic_rf(1, N1, L1, model_1d, corrL_1d, extra_1d);

% --- 1.2 2D Field ---
% Check whether real data saved on disk exists; otherwise generate
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir); script_dir = pwd; end
mat2d_file = fullfile(script_dir, 'random_fields_data.mat');

if exist(mat2d_file, 'file') && false % Change to true to load the saved file
    fprintf('-> Loading 2D field from file %s...\n', mat2d_file);
    loaded_data = load(mat2d_file);
    u2d = loaded_data.field_gaussian;
    N2 = size(u2d, 1);
    dx2 = double(loaded_data.Lx) / N2; dy2 = double(loaded_data.Ly) / size(u2d, 2);
    model_2d = 'gaussian'; corrL_2d = 1.0;
else
    fprintf('-> Generating 2D field (%s, corrL = %.2f, N = %dx%d)...\n', model_2d, corrL_2d, N2, N2);
    u2d = generate_synthetic_rf(2, N2, L2, model_2d, corrL_2d, extra_2d);
end

% --- 1.3 3D Field ---
fprintf('-> Generating 3D field (%s, corrL = %.2f, N = %dx%dx%d)...\n', model_3d, corrL_3d, N3, N3, N3);
u3d = generate_synthetic_rf(3, N3, L3, model_3d, corrL_3d, extra_3d);


%% =========================================================================
%% 2. AUTOCORRELATION MEASUREMENT IN 1D
%% =========================================================================
fprintf('\n-------------------------------------------------------------------------\n');
fprintf(' 1. 1D AUTOCORRELATION MEASUREMENT AND VALIDATION\n');
fprintf('-------------------------------------------------------------------------\n');

max_lag_1d = round(N1 / 4); % Evaluate up to 1/4 of the domain for high sampling reliability
[r1d, R1d_emp] = measure_correlation_1d(u1d, dx1, max_lag_1d);

% Theoretical curve
R1d_theo = rf_correlation(r1d, model_1d, corrL_1d, 1, extra_1d);
R1d_theo = R1d_theo(:);
R1d_emp  = R1d_emp(:);

% Error metrics
rmse_1d = sqrt(mean((R1d_emp - R1d_theo).^2));
r2_1d   = 1 - sum((R1d_emp - R1d_theo).^2) / sum((R1d_emp - mean(R1d_emp)).^2);
max_err_1d = max(abs(R1d_emp - R1d_theo));
l_emp_1d  = estimate_correlation_length(r1d, R1d_emp);
l_theo_1d = estimate_correlation_length(r1d, R1d_theo);

fprintf('  Model 1D: %s\n', upper(model_1d));
fprintf('  RMSE:                 %.4e\n', rmse_1d);
fprintf('  R^2 (Determination):    %.4f\n', r2_1d);
fprintf('  Max Absolute Error:   %.4e\n', max_err_1d);
fprintf('  Theoretical Length (1/e): %.3f | Measured (1/e): %.3f\n', l_theo_1d, l_emp_1d);


%% =========================================================================
%% 3. AUTOCORRELATION MEASUREMENT IN 2D (Radial Average and Directional Cuts)
%% =========================================================================
fprintf('\n-------------------------------------------------------------------------\n');
fprintf(' 2. 2D AUTOCORRELATION MEASUREMENT AND VALIDATION\n');
fprintf('-------------------------------------------------------------------------\n');

max_lag_2d = round(N2 / 3);
[r2d, R2d_radial, R2d_map, lags_x2, lags_y2, cuts_2d] = measure_correlation_2d(u2d, dx2, dy2, max_lag_2d);

R2d_theo   = rf_correlation(r2d, model_2d, corrL_2d, 2, extra_2d);
R2d_theo   = R2d_theo(:);
R2d_radial = R2d_radial(:);

rmse_2d = sqrt(mean((R2d_radial - R2d_theo).^2));
r2_2d   = 1 - sum((R2d_radial - R2d_theo).^2) / sum((R2d_radial - mean(R2d_radial)).^2);
max_err_2d = max(abs(R2d_radial - R2d_theo));
l_emp_2d  = estimate_correlation_length(r2d, R2d_radial);
l_theo_2d = estimate_correlation_length(r2d, R2d_theo);

fprintf('  Model 2D: %s\n', upper(model_2d));
fprintf('  RMSE (Radial Average):  %.4e\n', rmse_2d);
fprintf('  R^2 (Determination):    %.4f\n', r2_2d);
fprintf('  Max Absolute Error:   %.4e\n', max_err_2d);
fprintf('  Theoretical Length (1/e): %.3f | Measured (1/e): %.3f\n', l_theo_2d, l_emp_2d);


%% =========================================================================
%% 4. AUTOCORRELATION MEASUREMENT IN 3D (Spherical Average and Cuts)
%% =========================================================================
fprintf('\n-------------------------------------------------------------------------\n');
fprintf(' 3. 3D AUTOCORRELATION MEASUREMENT AND VALIDATION\n');
fprintf('-------------------------------------------------------------------------\n');

max_lag_3d = round(N3 / 3);
[r3d, R3d_spherical, cuts_3d, slice_center_3d, lags_x3, lags_y3] = measure_correlation_3d(u3d, dx3, dy3, dz3, max_lag_3d);

R3d_theo      = rf_correlation(r3d, model_3d, corrL_3d, 3, extra_3d);
R3d_theo      = R3d_theo(:);
R3d_spherical = R3d_spherical(:);

rmse_3d = sqrt(mean((R3d_spherical - R3d_theo).^2));
r2_3d   = 1 - sum((R3d_spherical - R3d_theo).^2) / sum((R3d_spherical - mean(R3d_spherical)).^2);
max_err_3d = max(abs(R3d_spherical - R3d_theo));
l_emp_3d  = estimate_correlation_length(r3d, R3d_spherical);
l_theo_3d = estimate_correlation_length(r3d, R3d_theo);

fprintf('  Model 3D: %s\n', upper(model_3d));
fprintf('  RMSE (Spherical Average): %.4e\n', rmse_3d);
fprintf('  R^2 (Determination):    %.4f\n', r2_3d);
fprintf('  Max Absolute Error:   %.4e\n', max_err_3d);
fprintf('  Theoretical Length (1/e): %.3f | Measured (1/e): %.3f\n', l_theo_3d, l_emp_3d);


%% =========================================================================
%% 5. COMPLETE GRAPHICAL VISUALIZATION
%% =========================================================================

% Modern color palette
c_emp = [0.0, 0.45, 0.74];   % Dark blue
c_theo = [0.85, 0.33, 0.1];  % Vibrant orange
c_res = [0.47, 0.67, 0.19];  % Moss green
c_cut1 = [0.49, 0.18, 0.56]; % Purple
c_cut2 = [0.93, 0.69, 0.13]; % Golden yellow

% -------------------------------------------------------------------------
% FIGURE 1: 1D VALIDATION
% -------------------------------------------------------------------------
fig1 = figure('Name', '1D Correlation Validation', 'Color', 'w', ...
       'Units', 'normalized', 'Position', [0.05, 0.52, 0.42, 0.38]);

subplot(2, 2, [1, 2]);
x_coords = (0:N1-1)*dx1;
plot(x_coords, u1d, 'Color', [0.2, 0.2, 0.2], 'LineWidth', 1.0);
grid on; box on;
title(sprintf('1D Random Field (%s, L = %.1f)', upper(model_1d), corrL_1d), 'FontWeight', 'bold');
xlabel('Position x'); ylabel('u(x)');
xlim([0, min(L1, 20)]);

subplot(2, 2, 3);
plot(r1d, R1d_emp, 'o-', 'Color', c_emp, 'LineWidth', 1.2, 'MarkerSize', 4, 'DisplayName', 'Empirical (FFT)');
hold on;
plot(r1d, R1d_theo, '--', 'Color', c_theo, 'LineWidth', 2.0, 'DisplayName', 'Exact Theory');
yline(exp(-1), ':', 'Color', [0.5 0.5 0.5], 'DisplayName', 'R = 1/e');
grid on; box on;
xlabel('Lag Distance r'); ylabel('Autocorrelation R(r)');
title(sprintf('1D Autocorrelation (R^2 = %.3f, RMSE = %.2e)', r2_1d, rmse_1d), 'FontWeight', 'bold');
legend('Location', 'northeast');
xlim([0, max(r1d)]); ylim([-0.2, 1.05]);

subplot(2, 2, 4);
plot(r1d, R1d_emp - R1d_theo, '-', 'Color', c_res, 'LineWidth', 1.5);
grid on; box on;
xlabel('Lag Distance r'); ylabel('Residual [R_{emp} - R_{theo}]');
title('Correlation Residual Error', 'FontWeight', 'bold');
yline(0, '--k');
xlim([0, max(r1d)]);


% -------------------------------------------------------------------------
% FIGURE 2: 2D VALIDATION
% -------------------------------------------------------------------------
fig2 = figure('Name', '2D Correlation Validation', 'Color', 'w', ...
       'Units', 'normalized', 'Position', [0.50, 0.52, 0.45, 0.38]);

subplot(2, 2, 1);
imagesc((0:N2-1)*dx2, (0:N2-1)*dy2, u2d);
axis image; colormap(subplot(2,2,1), viridis_fallback()); colorbar;
title(sprintf('2D Field (%s, L = %.1f)', upper(model_2d), corrL_2d), 'FontWeight', 'bold');
xlabel('x'); ylabel('y');

subplot(2, 2, 2);
imagesc(lags_x2, lags_y2, R2d_map);
axis image; colormap(subplot(2,2,2), jet_fallback()); colorbar;
title('2D Map R(\Delta x, \Delta y)', 'FontWeight', 'bold');
xlabel('\Delta x'); ylabel('\Delta y');

subplot(2, 2, 3);
plot(r2d, R2d_radial, 'o-', 'Color', c_emp, 'LineWidth', 1.2, 'MarkerSize', 4, 'DisplayName', 'Radial Average');
hold on;
plot(r2d, R2d_theo, '--', 'Color', c_theo, 'LineWidth', 2.0, 'DisplayName', 'Exact Theory');
yline(exp(-1), ':', 'Color', [0.5 0.5 0.5], 'DisplayName', 'R = 1/e');
grid on; box on;
xlabel('Lag Radius r'); ylabel('Autocorrelation R(r)');
title(sprintf('Radial Average (R^2 = %.3f)', r2_2d), 'FontWeight', 'bold');
legend('Location', 'northeast');
xlim([0, max(r2d)]); ylim([-0.2, 1.05]);

subplot(2, 2, 4);
plot(r2d, R2d_theo, 'k--', 'LineWidth', 1.8, 'DisplayName', 'Theory');
hold on;
plot(cuts_2d.r_x, cuts_2d.R_x, '-', 'Color', c_emp, 'LineWidth', 1.2, 'DisplayName', 'X Cut (\Delta y=0)');
plot(cuts_2d.r_y, cuts_2d.R_y, '-.', 'Color', c_cut1, 'LineWidth', 1.2, 'DisplayName', 'Y Cut (\Delta x=0)');
plot(cuts_2d.r_diag, cuts_2d.R_diag, ':', 'Color', c_cut2, 'LineWidth', 1.5, 'DisplayName', 'Diagonal (45^\circ)');
grid on; box on;
xlabel('Lag Radius r'); ylabel('R(r)');
title('Isotropy Test (Cuts)', 'FontWeight', 'bold');
legend('Location', 'northeast');
xlim([0, max(r2d)]); ylim([-0.2, 1.05]);


% -------------------------------------------------------------------------
% FIGURE 3: 3D VALIDATION
% -------------------------------------------------------------------------
fig3 = figure('Name', '3D Correlation Validation', 'Color', 'w', ...
       'Units', 'normalized', 'Position', [0.20, 0.06, 0.55, 0.40]);

subplot(1, 3, 1);
% Central slices of the 3D volume
slice_z = round(N3/2);
imagesc((0:N3-1)*dx3, (0:N3-1)*dy3, u3d(:,:,slice_z));
axis image; colormap(subplot(1,3,1), viridis_fallback()); colorbar;
title(sprintf('Central Z Slice of 3D Field\n(%s)', upper(model_3d)), 'FontWeight', 'bold');
xlabel('x'); ylabel('y');

subplot(1, 3, 2);
imagesc(lags_x3, lags_y3, slice_center_3d);
axis image; colormap(subplot(1,3,2), jet_fallback()); colorbar;
title('Central Slice R_{3D}(\Delta x, \Delta y, 0)', 'FontWeight', 'bold');
xlabel('\Delta x'); ylabel('\Delta y');

subplot(1, 3, 3);
plot(r3d, R3d_spherical, 'o-', 'Color', c_emp, 'LineWidth', 1.4, 'MarkerSize', 4, 'DisplayName', 'Spherical Average');
hold on;
plot(r3d, R3d_theo, '--', 'Color', c_theo, 'LineWidth', 2.0, 'DisplayName', 'Exact Theory');
plot(cuts_3d.r_x, cuts_3d.R_x, ':', 'Color', c_cut1, 'LineWidth', 1.1, 'DisplayName', 'X Axis');
plot(cuts_3d.r_y, cuts_3d.R_y, '-.', 'Color', c_cut2, 'LineWidth', 1.1, 'DisplayName', 'Y Axis');
plot(cuts_3d.r_z, cuts_3d.R_z, '--', 'Color', [0.3 0.6 0.3], 'LineWidth', 1.1, 'DisplayName', 'Z Axis');
grid on; box on;
xlabel('Lag Radius r'); ylabel('Autocorrelation R(r)');
title(sprintf('3D Spherical Average\n(R^2 = %.3f, RMSE = %.2e)', r2_3d, rmse_3d), 'FontWeight', 'bold');
legend('Location', 'northeast');
xlim([0, max(r3d)]); ylim([-0.25, 1.05]);

fprintf('\n>>> Graphical validation completed successfully! (3 figures open)\n\n');


%% =========================================================================
%% AUXILIARY AUTOCORRELATION MEASUREMENT FUNCTIONS
%% =========================================================================

function [r, R_emp] = measure_correlation_1d(u, dx, max_lag)
    % Measures the 1D autocorrelation function using an unbiased FFT
    u = u(:);
    N = length(u);
    if nargin < 3 || isempty(max_lag)
        max_lag = floor(N / 2);
    end
    
    u_cent = u - mean(u);
    var_u = mean(u_cent.^2);
    if var_u < 1e-12; var_u = 1.0; end
    
    % Double zero-padding to avoid circular periodicity
    nfft = 2 * N;
    U = fft(u_cent, nfft);
    R_full = real(ifft(abs(U).^2));
    
    % Unbiased estimator: normalizes by the effective number of pairs at each lag
    lags = (0:max_lag)';
    weights = N - lags;
    
    R_emp = (R_full(1:max_lag+1) ./ weights) / var_u;
    r = lags * dx;
end

function [r, R_radial, R_map, lags_x, lags_y, cuts] = measure_correlation_2d(u, dx, dy, max_lag)
    % Measures the 2D autocorrelation matrix and its isotropic radial average
    [Nx, Ny] = size(u);
    if nargin < 4 || isempty(max_lag)
        max_lag = min(floor(Nx/2), floor(Ny/2));
    end
    
    u_cent = u - mean(u(:));
    var_u = mean(u_cent(:).^2);
    if var_u < 1e-12; var_u = 1.0; end
    
    nfft_x = 2 * Nx;
    nfft_y = 2 * Ny;
    
    U = fft2(u_cent, nfft_x, nfft_y);
    R_full = real(fftshift(ifft2(abs(U).^2)));
    
    % Coordinates and triangular overlap weights
    cx = Nx + 1;
    cy = Ny + 1;
    
    lag_x_idx = -max_lag:max_lag;
    lag_y_idx = -max_lag:max_lag;
    
    [LX, LY] = meshgrid(lag_x_idx, lag_y_idx);
    W = (Nx - abs(LX)) .* (Ny - abs(LY));
    W(W <= 0) = 1;
    
    R_map = R_full(cy + lag_y_idx, cx + lag_x_idx) ./ (W * var_u);
    
    lags_x = lag_x_idx * dx;
    lags_y = lag_y_idx * dy;
    
    % Radial average over rings
    [X_dist, Y_dist] = meshgrid(lags_x, lags_y);
    Dist = sqrt(X_dist.^2 + Y_dist.^2);
    
    [r, R_radial] = rf_radial_average(Dist, R_map, min(dx, dy), max_lag);

    % Directional cuts
    idx_zero_y = find(lag_y_idx == 0);
    idx_zero_x = find(lag_x_idx == 0);
    
    cuts.r_x = lags_x(lags_x >= 0);
    cuts.R_x = R_map(idx_zero_y, lag_x_idx >= 0);
    
    cuts.r_y = lags_y(lags_y >= 0);
    cuts.R_y = R_map(lag_y_idx >= 0, idx_zero_x)';
    
    diag_lags = 0:max_lag;
    cuts.r_diag = diag_lags * sqrt(dx^2 + dy^2);
    cuts.R_diag = zeros(size(diag_lags));
    for d = 1:length(diag_lags)
        cuts.R_diag(d) = R_map(idx_zero_y + diag_lags(d), idx_zero_x + diag_lags(d));
    end
end

function [r, R_spherical, cuts, slice_center, lags_x, lags_y] = measure_correlation_3d(u, dx, dy, dz, max_lag)
    % Measures the 3D autocorrelation and computes the average over spherical shells
    [Nx, Ny, Nz] = size(u);
    if nargin < 5 || isempty(max_lag)
        max_lag = min([floor(Nx/2), floor(Ny/2), floor(Nz/2)]);
    end
    
    u_cent = u - mean(u(:));
    var_u = mean(u_cent(:).^2);
    if var_u < 1e-12; var_u = 1.0; end
    
    nfft = [2*Nx, 2*Ny, 2*Nz];
    U = fftn(u_cent, nfft);
    R_full = real(fftshift(fftn(abs(U).^2))) / prod(nfft); % Inverse via normalized fftn
    
    cx = Nx + 1; cy = Ny + 1; cz = Nz + 1;
    
    lag_x = -max_lag:max_lag;
    lag_y = -max_lag:max_lag;
    lag_z = -max_lag:max_lag;
    
    [LX, LY, LZ] = meshgrid(lag_x, lag_y, lag_z);
    W = (Nx - abs(LX)) .* (Ny - abs(LY)) .* (Nz - abs(LZ));
    W(W <= 0) = 1;
    
    sub_R = R_full(cy + lag_y, cx + lag_x, cz + lag_z);
    sub_R = sub_R ./ (W * var_u);
    
    % Central slice in the Z = 0 plane
    slice_center = sub_R(:, :, max_lag + 1);
    lags_x = lag_x * dx;
    lags_y = lag_y * dy;
    
    % 3D distances for the spherical average
    Dist3D = sqrt((LX * dx).^2 + (LY * dy).^2 + (LZ * dz).^2);
    
    [r, R_spherical] = rf_radial_average(Dist3D, sub_R, min([dx, dy, dz]), max_lag);

    % 3D cuts
    pos_idx = max_lag + 1;
    cuts.r_x = (0:max_lag) * dx;
    cuts.R_x = squeeze(sub_R(pos_idx, pos_idx:end, pos_idx));
    
    cuts.r_y = (0:max_lag) * dy;
    cuts.R_y = squeeze(sub_R(pos_idx:end, pos_idx, pos_idx))';
    
    cuts.r_z = (0:max_lag) * dz;
    cuts.R_z = squeeze(sub_R(pos_idx, pos_idx, pos_idx:end));
end


%% =========================================================================
%% FAST SPECTRAL RANDOM FIELD GENERATOR FOR TESTING
%% =========================================================================

function u = generate_synthetic_rf(nDim, N, L, model_name, corrL, extra)
    % Generates an isotropic random field via the spectral filtering method
    dx = L / N;
    dk = 2.0 * pi / L;
    
    switch nDim
        case 1
            kx = (0:N-1)';
            kx(kx > N/2) = kx(kx > N/2) - N;
            k_mag = abs(kx) * dk;
            
            % Evaluate the theoretical spectrum S(k)
            Sk = rf_spectrum(k_mag, model_name, corrL, nDim, extra);
            
            % Linear filtering of real Gaussian white noise
            white_noise = randn(N, 1);
            U_k = fft(white_noise) .* sqrt(Sk(:));
            u = real(ifft(U_k));
            
        case 2
            kx = (0:N-1); kx(kx > N/2) = kx(kx > N/2) - N;
            ky = (0:N-1); ky(ky > N/2) = ky(ky > N/2) - N;
            [KX, KY] = meshgrid(kx, ky);
            K_mag = sqrt(KX.^2 + KY.^2) * dk;
            
            Sk = rf_spectrum(K_mag, model_name, corrL, nDim, extra);
            
            white_noise = randn(N, N);
            U_k = fft2(white_noise) .* sqrt(Sk);
            u = real(ifft2(U_k));
            
        case 3
            kx = (0:N-1); kx(kx > N/2) = kx(kx > N/2) - N;
            [KX, KY, KZ] = meshgrid(kx, kx, kx);
            K_mag = sqrt(KX.^2 + KY.^2 + KZ.^2) * dk;
            
            Sk = rf_spectrum(K_mag, model_name, corrL, nDim, extra);
            
            white_noise = randn(N, N, N);
            U_k = fftn(white_noise) .* sqrt(Sk);
            u = real(ifftn(U_k));
    end
    
    % Normalization to zero mean and unit variance
    u = u - mean(u(:));
    std_u = std(u(:));
    if std_u > 1e-12; u = u / std_u; end
end

function l = estimate_correlation_length(r, R)
    % Estimates the correlation length where R(r) reaches 1/e (~0.3679)
    target = exp(-1);
    idx = find(R <= target, 1, 'first');
    if isempty(idx) || idx == 1
        l = NaN;
    else
        % Fine linear interpolation
        r1 = r(idx-1); r2 = r(idx);
        R1 = R(idx-1); R2 = R(idx);
        l = r1 + (target - R1) * (r2 - r1) / (R2 - R1);
    end
end

function cmap = viridis_fallback()
    % Modern blue-green-yellow colormap
    try
        cmap = viridis(256);
    catch
        cmap = parula(256);
    end
end

function cmap = jet_fallback()
    cmap = jet(256);
end
