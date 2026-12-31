%% =========================================================================
% TEST_CONVERGENCE_RATES.M
% Convergence Study of the Empirical Autocorrelation via the Law of Large Numbers
%
% Checks whether the RMSE of the autocorrelation function decays proportionally to:
%                   RMSE ~ 1 / sqrt(N)
% as predicted by the Central Limit Theorem and the Ergodic Theorem.
%
% Tests in 1D, 2D and 3D by varying the sample size / number of realizations
% by factors of 4 (e.g., N/4, N, 4*N or M = 1, 4, 16, 64 realizations).
% =========================================================================

clear; close all; clc;

fprintf('=========================================================================\n');
fprintf('  CONVERGENCE STUDY OF THE AUTOCORRELATION ESTIMATOR (1D, 2D, 3D)       \n');
fprintf('  Validation of the asymptotic rate: RMSE ~ 1 / sqrt(N) (CLT)           \n');
fprintf('=========================================================================\n\n');

%% 1. 1D CONVERGENCE: Varying the Domain Length L (or Number of Points N)
fprintf('--- 1. 1D CONVERGENCE (Exponential Model, \\ell = 2.0) ---\n');
model_1d = 'exponential';
corrL_1d = 2.0;
extra_1d.nu = 0.5;

% Domain size factors: L = 20, 80, 320 (factors of 4!)
% N = 1024, 4096, 16384 (same spacing dx = 20/1024)
dx1 = 20.0 / 1024;
factors_1d = [0.25, 1.0, 4.0, 16.0];
N_base_1d = 2048;
N_list_1d = round(N_base_1d * factors_1d);
rmse_1d = zeros(size(N_list_1d));
r2_1d   = zeros(size(N_list_1d));

% Fix the seed for reproducibility
rng(42);

for idx = 1:length(N_list_1d)
    N = N_list_1d(idx);
    L = N * dx1;
    
    % Average of independent runs to smooth the variance of the error estimator
    n_runs = 5;
    rmse_runs = zeros(n_runs, 1);
    
    for r = 1:n_runs
        u = generate_rf_1d(N, L, model_1d, corrL_1d, extra_1d);
        max_lag = round(N / 8);
        [r_lags, R_emp] = measure_corr_1d(u, dx1, max_lag);
        R_theo = rf_correlation(r_lags, model_1d, corrL_1d, 1, extra_1d);
        rmse_runs(r) = sqrt(mean((R_emp(:) - R_theo(:)).^2));
    end
    rmse_1d(idx) = mean(rmse_runs);
    fprintf('  N = %5d (factor %5.2f): RMSE = %.4e\n', N, factors_1d(idx), rmse_1d(idx));
end

% Log-log decay rate:
p_1d = polyfit(log(factors_1d), log(rmse_1d), 1);
slope_1d = p_1d(1);
fprintf('  >> Observed 1D convergence rate: N^(%.3f) [Theory: N^(-0.500)]\n\n', slope_1d);


%% 2. 2D CONVERGENCE: Varying the Sampled Area (L^2 with factors of 4)
fprintf('--- 2. 2D CONVERGENCE (von Karman Model, \\ell = 2.5) ---\n');
model_2d = 'karman';
corrL_2d = 2.5;
extra_2d.nu = 0.6;

% N = 64, 128, 256 (Areas N^2 = 4096, 16384, 65536 -> factors of 4 in area!)
N_list_2d = [64, 128, 256];
area_factors_2d = (N_list_2d / 128).^2; % [0.25, 1.0, 4.0]
dx2 = 20.0 / 128;
rmse_2d = zeros(size(N_list_2d));

for idx = 1:length(N_list_2d)
    N = N_list_2d(idx);
    L = N * dx2;
    
    n_runs = 4;
    rmse_runs = zeros(n_runs, 1);
    for r = 1:n_runs
        u = generate_rf_2d(N, L, model_2d, corrL_2d, extra_2d);
        max_lag = round(N / 4);
        [r_lags, R_radial] = measure_corr_2d(u, dx2, dx2, max_lag);
        R_theo = rf_correlation(r_lags, model_2d, corrL_2d, 2, extra_2d);
        rmse_runs(r) = sqrt(mean((R_radial(:) - R_theo(:)).^2));
    end
    rmse_2d(idx) = mean(rmse_runs);
    fprintf('  N = %3dx%3d (Area x %4.2f): RMSE = %.4e\n', N, N, area_factors_2d(idx), rmse_2d(idx));
end

p_2d = polyfit(log(area_factors_2d), log(rmse_2d), 1);
slope_2d = p_2d(1);
fprintf('  >> 2D convergence rate (vs Area): Area^(%.3f) [Theory: Area^(-0.500)]\n\n', slope_2d);


%% 3. 3D CONVERGENCE: Ensemble Average / Volume (M = 1, 4, 16 realizations)
fprintf('--- 3. 3D CONVERGENCE (Monodisperse Model, diameter D = 1.5, \\eta = 0.30) ---\n');
model_3d = 'monodisperse';
corrL_3d = 2.0;
extra_3d.D = 1.5;
extra_3d.eta = 0.30;
extra_3d.use_vw = true;

N3 = 48;
L3 = 16.0;
dx3 = L3 / N3;
max_lag_3d = round(N3 / 4);

% By the Law of Large Numbers, the mean of M independent realizations
% should have a standard deviation that decays exactly as 1 / sqrt(M)
M_list = [1, 4, 16];
rmse_3d = zeros(size(M_list));

% Generate a pool of 16 3D realizations
n_total_realiz = 16;
fprintf('  Generating a pool of %d 3D realizations of size %dx%dx%d...\n', n_total_realiz, N3, N3, N3);
R_cube_pool = cell(n_total_realiz, 1);

for m = 1:n_total_realiz
    u = generate_rf_3d(N3, L3, model_3d, corrL_3d, extra_3d);
    [r3d, R_sph] = measure_corr_3d(u, dx3, dx3, dx3, max_lag_3d);
    R_cube_pool{m} = R_sph(:);
end

R3d_exact = rf_correlation(r3d, model_3d, corrL_3d, 3, extra_3d);
% The fields have only the wavenumbers of the mesh (4.5 points per sphere). This error does not
% decrease with M, so the reference is the exact correlation of the fields on this mesh.
kx = (0:N3-1); kx(kx > N3/2) = kx(kx > N3/2) - N3;
[KX, KY, KZ] = meshgrid(kx, kx, kx);
R_mesh = real(ifftn(rf_spectrum(sqrt(KX.^2 + KY.^2 + KZ.^2) * 2*pi/L3, model_3d, corrL_3d, 3, extra_3d)));
[~, R3d_theo] = rf_radial_average(sqrt(KX.^2 + KY.^2 + KZ.^2) * dx3, R_mesh / R_mesh(1), dx3, max_lag_3d);
R3d_theo = R3d_theo(:);
fprintf('  Error of the mesh (not statistical): RMSE = %.4e\n', sqrt(mean((R3d_theo - R3d_exact(:)).^2)));

for idx = 1:length(M_list)
    M = M_list(idx);
    % Mean of M realizations; the error is averaged over all the groups of M of the pool
    pool = reshape([R_cube_pool{:}], numel(R3d_theo), M, []);
    err  = reshape(mean(pool, 2), numel(R3d_theo), []) - R3d_theo;
    rmse_3d(idx) = mean(sqrt(mean(err.^2, 1)));
    fprintf('  Ensemble M = %2d realizations (factor x%2d): RMSE = %.4e\n', M, M, rmse_3d(idx));
end

p_3d = polyfit(log(M_list), log(rmse_3d), 1);
slope_3d = p_3d(1);
fprintf('  >> 3D convergence rate (vs M): M^(%.3f) [Theory: M^(-0.500)]\n\n', slope_3d);


%% 4. CONVERGENCE PLOT AND COMPARISON WITH 1/sqrt(N)
fig = figure('Name', 'Validation of the Law of Large Numbers (1/sqrt(N))', ...
             'Color', 'w', 'Units', 'normalized', 'Position', [0.1, 0.1, 0.8, 0.45]);

% --- Subplot 1: 1D ---
subplot(1, 3, 1);
loglog(factors_1d, rmse_1d, 'o-', 'Color', [0.0 0.45 0.74], 'LineWidth', 2.0, 'MarkerSize', 8, 'DisplayName', 'Measured RMSE');
hold on;
% 1/sqrt(N) reference line
ref_1d = rmse_1d(2) * (factors_1d / factors_1d(2)).^(-0.5);
loglog(factors_1d, ref_1d, '--k', 'LineWidth', 1.5, 'DisplayName', 'Theory ~ N^{-0.5}');
grid on; box on;
xlabel('Sample Size Factor N / N_0'); ylabel('Autocorrelation RMSE');
title(sprintf('1D: Rate = N^{%.2f}\n(Theory = N^{-0.50})', slope_1d), 'FontWeight', 'bold');
legend('Location', 'northeast');

% --- Subplot 2: 2D ---
subplot(1, 3, 2);
loglog(area_factors_2d, rmse_2d, 's-', 'Color', [0.85 0.33 0.1], 'LineWidth', 2.0, 'MarkerSize', 8, 'DisplayName', 'Measured RMSE');
hold on;
ref_2d = rmse_2d(2) * (area_factors_2d / area_factors_2d(2)).^(-0.5);
loglog(area_factors_2d, ref_2d, '--k', 'LineWidth', 1.5, 'DisplayName', 'Theory ~ Area^{-0.5}');
grid on; box on;
xlabel('Sampled Area Factor A / A_0'); ylabel('Autocorrelation RMSE');
title(sprintf('2D: Rate = Area^{%.2f}\n(Theory = Area^{-0.50})', slope_2d), 'FontWeight', 'bold');
legend('Location', 'northeast');

% --- Subplot 3: 3D ---
subplot(1, 3, 3);
loglog(M_list, rmse_3d, '^-', 'Color', [0.47 0.67 0.19], 'LineWidth', 2.0, 'MarkerSize', 8, 'DisplayName', 'Measured RMSE');
hold on;
ref_3d = rmse_3d(1) * (M_list / M_list(1)).^(-0.5);
loglog(M_list, ref_3d, '--k', 'LineWidth', 1.5, 'DisplayName', 'Theory ~ M^{-0.5}');
grid on; box on;
xlabel('Number of Realizations M (Ensemble)'); ylabel('Autocorrelation RMSE');
title(sprintf('3D: Rate = M^{%.2f}\n(Theory = M^{-0.50})', slope_3d), 'FontWeight', 'bold');
legend('Location', 'northeast');

saveas(fig, 'convergence_clt_verification.png');
fprintf('Figure saved successfully: convergence_clt_verification.png\n');


%% =========================================================================
%% CONCISE AUXILIARY FUNCTIONS
%% =========================================================================

function [r, R_emp] = measure_corr_1d(u, dx, max_lag)
    u = u(:) - mean(u);
    N = length(u);
    var_u = mean(u.^2);
    U = fft(u, 2*N);
    R_full = real(ifft(abs(U).^2));
    lags = (0:max_lag)';
    weights = N - lags;
    R_emp = (R_full(1:max_lag+1) ./ weights) / var_u;
    r = lags * dx;
end

function [r, R_radial] = measure_corr_2d(u, dx, dy, max_lag)
    [Nx, Ny] = size(u);
    u = u - mean(u(:));
    var_u = mean(u(:).^2);
    U = fft2(u, 2*Nx, 2*Ny);
    R_full = real(fftshift(ifft2(abs(U).^2)));
    cx = Nx + 1; cy = Ny + 1;
    lag_x = -max_lag:max_lag; lag_y = -max_lag:max_lag;
    [LX, LY] = meshgrid(lag_x, lag_y);
    W = (Nx - abs(LX)) .* (Ny - abs(LY)); W(W <= 0) = 1;
    R_map = R_full(cy + lag_y, cx + lag_x) ./ (W * var_u);
    [X_d, Y_d] = meshgrid(lag_x * dx, lag_y * dy);
    Dist = sqrt(X_d.^2 + Y_d.^2);
    [r, R_radial] = rf_radial_average(Dist, R_map, min(dx, dy), max_lag);
end

function [r, R_sph] = measure_corr_3d(u, dx, dy, dz, max_lag)
    [Nx, Ny, Nz] = size(u);
    u = u - mean(u(:));
    var_u = mean(u(:).^2);
    nfft = [2*Nx, 2*Ny, 2*Nz];
    U = fftn(u, nfft);
    R_full = real(fftshift(fftn(abs(U).^2))) / prod(nfft);
    cx = Nx + 1; cy = Ny + 1; cz = Nz + 1;
    lag_x = -max_lag:max_lag;
    [LX, LY, LZ] = meshgrid(lag_x, lag_x, lag_x);
    W = (Nx - abs(LX)) .* (Ny - abs(LY)) .* (Nz - abs(LZ)); W(W <= 0) = 1;
    sub_R = R_full(cy + lag_x, cx + lag_x, cz + lag_x) ./ (W * var_u);
    Dist3D = sqrt((LX * dx).^2 + (LY * dy).^2 + (LZ * dz).^2);
    [r, R_sph] = rf_radial_average(Dist3D, sub_R, min([dx, dy, dz]), max_lag);
end

function u = generate_rf_1d(N, L, model, corrL, extra)
    dk = 2.0 * pi / L;
    kx = (0:N-1)'; kx(kx > N/2) = kx(kx > N/2) - N;
    k_mag = abs(kx) * dk;
    Sk = rf_spectrum(k_mag, model, corrL, 1, extra);
    u = real(ifft(fft(randn(N, 1)) .* sqrt(Sk)));
    u = (u - mean(u)) / std(u);
end

function u = generate_rf_2d(N, L, model, corrL, extra)
    dk = 2.0 * pi / L;
    kx = (0:N-1); kx(kx > N/2) = kx(kx > N/2) - N;
    [KX, KY] = meshgrid(kx, kx);
    K_mag = sqrt(KX.^2 + KY.^2) * dk;
    Sk = rf_spectrum(K_mag, model, corrL, 2, extra);
    u = real(ifft2(fft2(randn(N, N)) .* sqrt(Sk)));
    u = (u - mean(u(:))) / std(u(:));
end

function u = generate_rf_3d(N, L, model, corrL, extra)
    dk = 2.0 * pi / L;
    kx = (0:N-1); kx(kx > N/2) = kx(kx > N/2) - N;
    [KX, KY, KZ] = meshgrid(kx, kx, kx);
    K_mag = sqrt(KX.^2 + KY.^2 + KZ.^2) * dk;
    Sk = rf_spectrum(K_mag, model, corrL, 3, extra);
    u = real(ifftn(fftn(randn(N, N, N)) .* sqrt(Sk)));
    u = (u - mean(u(:))) / std(u(:));
end
