clear
clc
%% ============================================================
%  1D Diffusion of nsAA Through a Hydrogel (No Consumption)
%
%  This script models diffusion only using Fick's second law:
%
%      dC/dt = D * d2C/dx2
%
%  where:
%      C(x,t) = nsAA concentration
%      D      = diffusion coefficient
%
%  Assumptions:
%   - diffusion occurs only in the x direction (long axis of gel)
%   - no cellular uptake / no reaction / no growth term
%   - no-flux boundaries at both ends of the gel
%   - nsAA starts in a short plug region at the beginning of the gel
%
%  Units:
%   - distance: micrometers (um) internally, plotted in mm
%   - time: seconds (s) internally, plotted in hr
%   - diffusion coefficient: um^2/s
%   - concentration: uM internally, plotted in mM
%
%  IMPORTANT:
%   - The code automatically computes the initial plug concentration
%     from the volume of 50 mM nsAA that you inoculate.
%   - The code also estimates the position where concentration first
%     drops below a chosen biological threshold (for example 0.1 mM).
%% ============================================================
%% ---------------- USER INPUTS ----------------
% Total gel length (THIS SETS THE X-AXIS LENGTH)
L_um = 20000;          % um  <-- CHANGE THIS (20 mm = 20000 um)
% Diffusion coefficient for nsAA
% Using tyrosine-in-water value from the paper
D_um2_s = 505;         % um^2/s
% ---- Geometry of the INITIAL PLUG REGION ----
% This is the region from x = 0 to x = a_um that initially contains nsAA.
% The concentration in this region is calculated from inoculation volume.
a_um = 75;           % um, plug length along x  <-- CHANGE THIS if needed
plug_width_um = 2000;  % um, plug width           <-- CHANGE THIS if needed
plug_thick_um = 2000;  % um, plug thickness       <-- CHANGE THIS if needed
% ---- nsAA inoculation ----
% Stock concentration is fixed at 100 mM, but inoculated volume can vary.
nsAA_stock_mM = 100;    % mM
nsAA_volume_uL = 0.3;  % uL  <-- CHANGE THIS each time you dose
% ---- Biological threshold concentration ----
% Example: 0.1 mM threshold for growth/support
threshold_mM = 0.1;    % mM  <-- CHANGE THIS if needed
threshold_uM = threshold_mM * 1000;
% Simulation time
tf_hr = 48;            % hr  <-- CHANGE THIS if needed
tf_s = tf_hr * 3600;   % seconds
% Time and space discretization
Nt = 250;              % number of output time points
Nx = 200;              % number of spatial positions
tspan = linspace(0, tf_s, Nt);
xmesh = linspace(0, L_um, Nx);
%% ---------------- CALCULATE INITIAL PLUG CONCENTRATION ----------------
% Plug volume in um^3
Vplug_um3 = a_um * plug_width_um * plug_thick_um;
% Convert um^3 to uL
% 1 uL = 1e9 um^3
Vplug_uL = Vplug_um3 / 1e9;
% Initial plug concentration from mass conservation
% C0_plug (mM) = stock concentration (mM) * added volume (uL) / plug volume (uL)
C0_plug_mM = nsAA_stock_mM * nsAA_volume_uL / Vplug_uL;
% Convert mM to uM for internal calculations
C0_plug_uM = C0_plug_mM * 1000;
% Display result in command window
fprintf('Initial plug volume = %.3f uL\n', Vplug_uL);
fprintf('Initial plug concentration = %.3f mM (%.1f uM)\n', C0_plug_mM, C0_plug_uM);
fprintf('Biological threshold = %.3f mM (%.1f uM)\n', threshold_mM, threshold_uM);
%% ---------------- SOLVE PDE ----------------
% pdepe solves equations of the form:
%   c(x,t,u,du/dx) * du/dt = d/dx( f(x,t,u,du/dx) ) + s(x,t,u,du/dx)
%
% For Fick's second law:
%   dC/dt = D * d2C/dx2
%
% This becomes:
%   c = 1
%   f = D * dC/dx
%   s = 0
m = 0;   % Cartesian 1D slab
sol = pdepe(m, ...
   @(x,t,u,DuDx) pdefun_diffusion_only(x,t,u,DuDx,D_um2_s), ...
   @(x) icfun_diffusion_only(x,a_um,C0_plug_uM), ...
   @(xl,ul,xr,ur,t) bcfun_diffusion_only(xl,ul,xr,ur,t), ...
   xmesh, tspan);
% Extract concentration solution
C = sol(:,:,1);   % concentration in uM
%% ---------------- THRESHOLD POSITION CALCULATION ----------------
% For each time point, estimate the first x-position where C drops below
% the chosen biological threshold.
%
% Interpretation:
%   - For x smaller than this position, concentration is >= threshold
%   - Beyond this position, concentration is < threshold
%
% This gives an estimate of how far into the gel the nsAA concentration
% remains above a biologically relevant value.
threshold_position_um = NaN(length(tspan),1);
for i = 1:length(tspan)
   C_profile = C(i,:);
   % Find the first point where concentration drops below threshold
   idx_below = find(C_profile < threshold_uM, 1, 'first');
   if isempty(idx_below)
       % Concentration is above threshold everywhere in the gel
       threshold_position_um(i) = L_um;
   elseif idx_below == 1
       % Concentration is already below threshold at the very start
       threshold_position_um(i) = 0;
   else
       % Linearly interpolate between the point above threshold
       % and the first point below threshold for a smoother estimate
       x1 = xmesh(idx_below - 1);
       x2 = xmesh(idx_below);
       c1 = C_profile(idx_below - 1);
       c2 = C_profile(idx_below);
       % Interpolate x such that C(x) = threshold_uM
       x_thresh = x1 + (threshold_uM - c1) * (x2 - x1) / (c2 - c1);
       threshold_position_um(i) = x_thresh;
   end
end
%% ---------------- PLOTS ----------------
% Times to display as concentration-vs-distance curves
t_plot_hr = [9, 12, 18, 24, 48];
t_plot_hr = t_plot_hr(t_plot_hr <= tf_hr);
t_plot_s = t_plot_hr * 3600;
% Plot 1: Absolute concentration vs distance (in mM)
figure(1)
clf
hold on
for k = 1:length(t_plot_s)
   [~, idx] = min(abs(tspan - t_plot_s(k)));
   % Convert uM -> mM for plotting
   plot(xmesh/1000, C(idx,:)/1000, 'LineWidth', 1.5)
end
hold off
xlabel('Distance along Granular Hydrogel (mm)')
ylabel('nsAA Concentration (mM)')
title('Diffusion of nsAA Through Granular Hydrogel')
legend(compose('t = %.0f hr', t_plot_hr), 'Location', 'northeast')
xlim([0 L_um/1000])
% Add horizontal biological threshold line
hold on
yline(threshold_mM, 'k--', 'LineWidth', 1.2, ...
   'Label', sprintf('Minimum Concentration = %.2f mM', threshold_mM), ...
   'LabelHorizontalAlignment', 'left', ...
   'HandleVisibility', 'off');   % <-- this removes "data1"
hold off
ylim([0 1])
% Plot 2: Normalized concentration vs distance
figure(2)
clf
hold on
for k = 1:length(t_plot_s)
   [~, idx] = min(abs(tspan - t_plot_s(k)));
   plot(xmesh/1000, C(idx,:) / C0_plug_uM, 'LineWidth', 1.5)
end
hold off
xlabel('Distance along Granular Hydrogel, x (mm)')
ylabel('Normalized concentration, C/C_0')
title('Normalized nsAA Diffusion Profiles')
legend(compose('t = %.0f hr', t_plot_hr), 'Location', 'northeast')
xlim([0 L_um/1000])
% Plot 3: Estimated diffusion length over time
% Approximate diffusion length scale: sqrt(2Dt)
diffusion_length_um = sqrt(2 * D_um2_s * tspan);
figure(3)
clf
plot(tspan/3600, diffusion_length_um/1000, 'LineWidth', 1.5)
xlabel('Time (hr)')
ylabel('Estimated diffusion length (mm)')
title('Estimated Diffusion Length vs Time: sqrt(2Dt)')
% Plot 4: Threshold position vs time
figure(4)
clf
plot(tspan/3600, threshold_position_um/1000, 'LineWidth', 1.5)
xlabel('Time (hr)')
ylabel(sprintf('Position where C drops below %.2f mM (mm)', threshold_mM))
title('Threshold Penetration Distance vs Time')
xlim([0 tf_hr])
ylim([0 L_um/1000])
%% ---------------- OPTIONAL: PRINT THRESHOLD POSITIONS ----------------
fprintf('\nThreshold position summary:\n');
for k = 1:length(t_plot_s)
   [~, idx] = min(abs(tspan - t_plot_s(k)));
   fprintf('t = %5.1f hr --> threshold position = %7.3f mm\n', ...
       tspan(idx)/3600, threshold_position_um(idx)/1000);
end
%% ============================================================
%  LOCAL FUNCTIONS
%% ============================================================
function [c,f,s] = pdefun_diffusion_only(~,~,u,DuDx,D)
   % PDE function for diffusion only
   %
   % Equation:
   %   dC/dt = D * d2C/dx2
   %
   % In pdepe form:
   %   c * du/dt = d/dx(f) + s
   c = 1;
   f = D * DuDx;
   s = 0;
end
function u0 = icfun_diffusion_only(x,a_um,C0_plug_uM)
   % Initial condition:
   % nsAA is initially present only in the plug region at the beginning
   % of the gel:
   %
   %   C(x,0) = C0_plug_uM   for 0 <= x <= a_um
   %   C(x,0) = 0            for a_um < x <= L
   if x <= a_um
       u0 = C0_plug_uM;
   else
       u0 = 0;
   end
end
function [pl,ql,pr,qr] = bcfun_diffusion_only(~,~,~,~,~)
   % No-flux boundary conditions:
   %   dC/dx = 0 at x = 0
   %   dC/dx = 0 at x = L
   %
   % In pdepe:
   %   p + q*f = 0
   % For no flux:
   %   p = 0, q = 1
   pl = 0;
   ql = 1;
   pr = 0;
   qr = 1;
end

