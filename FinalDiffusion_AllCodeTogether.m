clear
clc
%% ============================================================
%  Producer Growth + Localized nsAA Diffusion + Utilizer Growth
%  + Utilizer Glucose Diffusion + Carrying Capacity
%
%  This script models:
%      1) producer biomass growth, Xp
%      2) producer feed substrate consumption, Sf
%      3) producer nsAA production rate, Rprod
%      4) nsAA diffusion through the hydrogel, So(x,t)
%      5) utilizer glucose diffusion + depletion, Sf2(x,t)
%      6) utilizer biomass growth with carrying capacity, Xu(x,t)
%
%  IMPORTANT ASSUMPTIONS:
%      - producer exists only in the plug region from x = 0 to x = a
%      - producer biomass is uniform inside the plug
%      - nsAA is produced only in the plug region
%      - nsAA diffuses in the x direction only
%      - utilizer exists throughout the gel initially
%      - utilizer has its own glucose pool Sf2, separate from producer Sf
%      - utilizer growth depends on whichever is more limiting:
%            nsAA (So) or utilizer glucose (Sf2)
%      - nsAA is NOT consumed
%      - Sf2 IS consumed
%      - Xu does not diffuse
%      - Sf2 DOES diffuse
%      - Xu has a carrying capacity Xu_max
%
%  Units:
%      time: hr
%      x: um
%      D: um^2/hr
%      Xp, Xu: mg/L
%      Sf, Sf2: mg/L
%      So: mg/L internally, converted to mM for plotting
%% ============================================================
%% ---------------- USER INPUTS ----------------
% Time range
t0 = 0;
tf = 48;                         % hr
trange = linspace(t0, tf, 400);
% Spatial range
L_um = 20000;                    % total hydrogel length (um)
a_um = 2000;                     % producer plug length (um)
Nx = 100;
xmesh = linspace(0, L_um, Nx);
% Diffusion coefficients
Dso_um2_hr  = 505 * 3600;        % nsAA diffusion (um^2/hr)
Dsf2_um2_hr = 600 * 3600;        % utilizer glucose diffusion (um^2/hr)
% Producer parameters
ump  = 0.90;                     % hr^-1
Ksf  = 0.5;                      % mg/L
kdp  = 0.15;                     % hr^-1
Yxsf = 0.4;                      % mgX/mgS
Ysox = 0.125;                    % nsAA production coefficient
% Utilizer parameters
umu   = 0.88;                    % hr^-1
Kso   = 5.8566;                    % mg/L
kdu   = 0.2;                     % hr^-1
Ksf2  = 0.5;                     % mg/L
Yxsf2 = 0.4;                     % mgX/mgS
% Carrying capacity for utilizer biomass
Xu_max = 400;                    % mg/L  <-- TUNABLE
% Molecular weight of nsAA for mg/L -> mM conversion
MW_nsAA = 195.22;                % g/mol
% Optional threshold
threshold_mM = 0.03;
threshold_mgL = threshold_mM * MW_nsAA;
% Initial conditions
Xp0  = 2.5;                      % mg/L
Sf0  = 500;                     % mg/L
Xu0  = 2.5;                      % mg/L
Sf20 = 10000;                     % mg/L
producer0 = [Xp0; Sf0];
%% ---------------- SOLVE PRODUCER ODE SYSTEM ----------------
[t_ode, y_ode] = ode45(@(t,variable)solveProducerODEs(t, variable, ump, Ksf, kdp, Yxsf), ...
                      trange, producer0);
Xp = y_ode(:,1);
Sf = y_ode(:,2);
Rprod = zeros(size(t_ode));
for i = 1:length(t_ode)
   if Sf(i) > 0
       ugp = ump * Sf(i) / (Ksf + Sf(i));
       Rprod(i) = Xp(i) * Ysox * ugp;
   else
       Rprod(i) = 0;
   end
end
%% ---------------- SOLVE PDE SYSTEM ----------------
% u(1) = So  (nsAA concentration)
% u(2) = Sf2 (utilizer glucose pool)
% u(3) = Xu  (utilizer biomass)
m = 0;
sol = pdepe(m, ...
   @(x,t,u,DuDx)pdefun(x,t,u,DuDx,Dso_um2_hr,Dsf2_um2_hr,a_um,t_ode,Rprod,umu,Kso,kdu,Ksf2,Yxsf2,Xu_max), ...
   @(x)icfun(x,Sf20,Xu0), ...
   @(xl,ul,xr,ur,t)bcfun(xl,ul,xr,ur,t), ...
   xmesh, trange);
So  = sol(:,:,1);      % mg/L
Sf2 = sol(:,:,2);      % mg/L
Xu  = sol(:,:,3);      % mg/L
So_mM = So / MW_nsAA;
%% ---------------- THRESHOLD POSITION CALCULATION ----------------
threshold_position_um = NaN(length(trange),1);
for i = 1:length(trange)
   So_profile = So(i,:);
   idx_below = find(So_profile < threshold_mgL, 1, 'first');
   if isempty(idx_below)
       threshold_position_um(i) = L_um;
   elseif idx_below == 1
       threshold_position_um(i) = 0;
   else
       x1 = xmesh(idx_below - 1);
       x2 = xmesh(idx_below);
       c1 = So_profile(idx_below - 1);
       c2 = So_profile(idx_below);
       threshold_position_um(i) = x1 + (threshold_mgL - c1) * (x2 - x1) / (c2 - c1);
   end
end
%% ---------------- PLOTS ----------------
t_plot_hr = [0, 9, 12, 18, 24, 30, 36, 48];
t_plot_hr = t_plot_hr(t_plot_hr <= tf);
% Plot 1: Producer biomass vs time
figure(1)
clf
plot(t_ode, Xp, 'r-', 'LineWidth', 1.5)
xlim([0 tf])
xlabel('Time (hr)')
ylabel('Producer biomass, Xp (mg/L)')
title('Producer Biomass vs Time')
% Plot 2: Producer substrate vs time
figure(2)
clf
plot(t_ode, Sf, 'b-', 'LineWidth', 1.5)
xlim([0 tf])
xlabel('Time (hr)')
ylabel('Producer substrate, Sf (mg/L)')
title('Producer Feed Substrate vs Time')
% Plot 3: Producer nsAA production rate vs time
figure(3)
clf
plot(t_ode, Rprod, 'm-', 'LineWidth', 1.5)
xlim([0 tf])
xlabel('Time (hr)')
ylabel('nsAA production rate (mg/L/hr)')
title('Producer nsAA Production Rate vs Time')
% Plot 4: nsAA concentration vs distance
figure(4)
clf
hold on
cmap = parula(256);
cmap = cmap(1:200,:);   % remove yellow end
colors = interp1(1:size(cmap,1), cmap, linspace(1,size(cmap,1), length(t_plot_hr)));
for k = 1:length(t_plot_hr)
   [~, idx] = min(abs(trange - t_plot_hr(k)));
   plot(xmesh/1000, So_mM(idx,:), 'LineWidth', 1.5, ...
       'Color', colors(k,:))
end
hold off
xlabel('Distance along Granular Hydrogel, x (mm)')
ylabel('nsAA concentration, So (mM)')
title('nsAA Diffusion from Localized Producer Plug')
legend(compose('t = %.0f hr', t_plot_hr), 'Location', 'northeast')
xlim([0 L_um/1000])
hold on
yline(threshold_mM, 'k--', 'LineWidth', 1.2, ...
   'Label', sprintf('Minimum Concentration = %.2f mM', threshold_mM), ...
   'LabelHorizontalAlignment', 'left', ...
   'HandleVisibility', 'off');
hold off
% Plot 5: Utilizer glucose vs distance
figure(5)
clf
hold on
cmap = parula(256);
cmap = cmap(1:200,:);   % remove yellow end
colors = interp1(1:size(cmap,1), cmap, linspace(1,size(cmap,1), length(t_plot_hr)));
for k = 1:length(t_plot_hr)
   [~, idx] = min(abs(trange - t_plot_hr(k)));
   plot(xmesh/1000, Sf2(idx,:), 'LineWidth', 1.5, ...
       'Color', colors(k,:))
end
hold off
xlabel('Distance along Granular Hydrogel, x (mm)')
ylabel('Utilizer glucose pool, Sf2 (mg/L)')
title('Utilizer Glucose vs Distance')
legend(compose('t = %.0f hr', t_plot_hr), 'Location', 'northeast')
xlim([0 L_um/1000])
% Plot 6: Utilizer biomass vs distance
figure(6)
clf
hold on
cmap = parula(256);
cmap = cmap(1:200,:);   % remove yellow end
colors = interp1(1:size(cmap,1), cmap, linspace(1,size(cmap,1), length(t_plot_hr)));
for k = 1:length(t_plot_hr)
   [~, idx] = min(abs(trange - t_plot_hr(k)));
   plot(xmesh/1000, Xu(idx,:), 'LineWidth', 1.5, ...
       'Color', colors(k,:))
end
hold off
xlabel('Distance along Granular Hydrogel, x (mm)')
ylabel('Utilizer Biomass, Xu (mg/L)')
title('Utilizer Biomass vs Distance')
legend(compose('t = %.0f hr', t_plot_hr), 'Location', 'northeast')
xlim([0 L_um/1000])
% Plot 7: Final utilizer biomass profile
figure(7)
clf
plot(xmesh/1000, Xu(end,:), 'k-', 'LineWidth', 1.5)
xlabel('Distance along Granular Hydrogel, x (mm)')
ylabel('Final utilizer biomass, Xu (mg/L)')
title(sprintf('Final Utilizer Biomass Profile at t = %.1f hr', tf))
xlim([0 L_um/1000])
% Plot 8: Threshold penetration distance vs time
figure(8)
clf
plot(trange, threshold_position_um/1000, 'LineWidth', 1.5)
xlim([0 tf])
ylim([0 L_um/1000])
xlabel('Time (hr)')
ylabel(sprintf('Position where So drops below %.2f mM (mm)', threshold_mM))
title('nsAA Threshold Penetration Distance vs Time')
%% ============================================================
%  LOCAL FUNCTIONS
%% ============================================================
function dsolveODEs = solveProducerODEs(~, variable, ump, Ksf, kdp, Yxsf)
   Xp = variable(1);
   Sf = variable(2);
   if Sf < 1e-10
       Sf = 0;
   end
   if Sf > 0
       ugp = ump * Sf / (Ksf + Sf);
       unp = ugp - kdp;
       dXpdt = Xp * unp;
   else
       dXpdt = Xp * ((ump * Sf / Ksf) - kdp);
   end
   if Sf > 0
       dSfdt = -(dXpdt) / Yxsf;
   else
       dSfdt = 0;
   end
   dsolveODEs = [dXpdt; dSfdt];
end
function [c,f,s] = pdefun(x,t,u,DuDx,Dso_um2_hr,Dsf2_um2_hr,a_um,t_ode,Rprod,umu,Kso,kdu,Ksf2,Yxsf2,Xu_max)
   So = u(1);
   Sf2 = u(2);
   Xu = u(3);
   if So < 0
       So = 0;
   end
   if Sf2 < 0
       Sf2 = 0;
   end
   if Xu < 0
       Xu = 0;
   end
   R_t = interp1(t_ode, Rprod, t, 'linear', 'extrap');
   if x <= a_um
       H = 1;
   else
       H = 0;
   end
   phi_so  = So  / (Kso + So);
   phi_sf2 = Sf2 / (Ksf2 + Sf2);
   phi_lim = min(phi_so, phi_sf2);
   mu_u = umu * phi_lim;
   dXudt = Xu * (mu_u - kdu) * (1 - Xu / Xu_max);
   dSf2dt = -(Xu * mu_u) / Yxsf2;
   c = [1; 1; 1];
   f = [Dso_um2_hr * DuDx(1);
        Dsf2_um2_hr * DuDx(2);
        0];
   s = [R_t * H;
        dSf2dt;
        dXudt];
end
function u0 = icfun(~, Sf20, Xu0)
   So0 = 0;
   u0 = [So0; Sf20; Xu0];
end
function [pl,ql,pr,qr] = bcfun(~,~,~,~,~)
   pl = [0; 0; 0];
   ql = [1; 1; 1];
   pr = [0; 0; 0];
   qr = [1; 1; 1];
end

