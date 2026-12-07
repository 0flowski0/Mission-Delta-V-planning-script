% Estimate of main engine propellant for a spacecraft servicing a LEO hub orbiting
% at a height of 400km, with an inclination of 0 to 25 degrees.
% Thrusters (last 200 m before docking and attitude control) are sized at the end:
% their HTP is carried on board, so the main engine has to push it.
clear
clc

M0 = 11402; % Mass of the Spacecraft without propellant [Kg] (see excel spreadsheet)
g0 = 9.80665; % Standard gravitational acceleration [m/s^2]
Isp = 285; % Specific impulse estimation with HTP + Ethanol engine [s]
Isp_cons = 275; % Conservative specific impulse, used for the final result [s]
F = 2000; % Thrust with one of the two 2 kN engines out [N]
M_est = 12650; % First guess of the mass at separation, used for losses [Kg]
gmol_eth = 46; % Molar mass of ethanol [g/mol]
gmol_pxd = 34; % Molar mass of Hydrogen Peroxide [g/mol]

%% Balancing the reaction:
% Assuming 90% pure HTP:
gmol_HTP = gmol_pxd / 0.90; % HTP needed to have a mol of H2O2 [g/mol]
% Balancing the combustion reaction of 6(H2O2) + C2H5OH, we'll need 6 mols of HTP for each mol of ethanol
TOT_HTP = gmol_HTP * 6; % total mass of 90% HTP for combustion [g]
sto_mass_rateo = TOT_HTP / gmol_eth; % stoichiometric combustion rateo []

%sto_mass_rateo = 5; %USE TO OVERRIDE

%% Level 1: Hohmann transfer and de-orbit
% The vinci engine of the upper stage of an ariane 64 brings the craft on a stable orbit at 250km
% (Ariane 6 user's manual: 20000 kg on a 250 km circular orbit)
muEarth = 398600.4418; % Earth's gravitational parameter [km^3/s^2]
rEarth = 6378.137; % Earth's mean radius [km]
r_i = rEarth + 300; % Initial parking orbit [Km]
r_f = rEarth + 400; % Target orbit [Km]

% Hohmann transfer from the parking orbit to the target orbit
a_h1 = (r_f + r_i) / 2;
v_i = sqrt(muEarth / r_i);
v_f = sqrt(muEarth / r_f);
v_p_1 = sqrt(muEarth * (2 / r_i - 1 / a_h1));
v_a_1 = sqrt(muEarth * (2 / r_f - 1 / a_h1));
dV_h1 = abs(v_p_1 - v_i) * 1000; % First burn [m/s]
dV_h2 = abs(v_f - v_a_1) * 1000; % Second burn [m/s]

% Launching from Kourou, orbit plane rotation are left to the launcher's engines

% De-orbiting manouver: from 400km to a perigee of 50km over Earth's surface

r_deorbit = rEarth + 50; % Perigee radius after de-orbiting [km]
a_deorbit = (r_f + r_deorbit) / 2;
v_deorbit_insertion = sqrt(muEarth * (2 / r_f - 1 / a_deorbit));
dV_deorbit = abs(v_f - v_deorbit_insertion) * 1000; % De-orbit maneuver [m/s]

deltaV_1 = dV_h1 + dV_h2 + dV_deorbit; % Ideal delta V [m/s]

%% Level 2: finite burn and drag losses
n_i = sqrt(muEarth / r_i^3); %Mean motion on the parking orbit [rad/s]
n_f = sqrt(muEarth / r_f^3); %Mean motion on the target orbit [rad/s]

% Finite burn: the engine fires for minutes, covering an arc theta = n * t_burn.
% Loss ~ dV * theta^2 / 48 (checked with a numerical integration)
t_h1 = M_est * dV_h1 / F; % Burn times [s]
t_h2 = M_est * dV_h2 / F;
t_deorbit = M0 * exp(dV_deorbit / (Isp * g0)) * dV_deorbit / F;
dV_finite = dV_h1 * (n_i * t_h1)^2 / 48 + dV_h2 * (n_f * t_h2)^2 / 48 + dV_deorbit * (n_f * t_deorbit)^2 / 48; % [m/s]

% Drag on the parking orbit while waiting for the right phase with the hub (worst case: one full turn)
Cd = 2.2; % Drag coefficient []
A = pi * 4^2 / 4; % Frontal area of a 4 m capsule [m^2]
rho = 1.2e-10; % Air density at 250 km, high solar activity [kg/m^3]
t_phasing = 2 * pi / (n_i - n_f); % Phasing time [s]
dV_drag = 0.5 * rho * (v_i * 1000)^2 * Cd * A / M_est * t_phasing; % [m/s]

deltaV_2 = deltaV_1 + dV_finite + dV_drag;

%% Level 3: launcher injection errors
% Ariane 6 user's manual, injection accuracy for SSO (1 sigma), taken at 3 sigma
da = 3 * 2.5e3; % Semi-major axis error [m]
de = 3 * 3.5e-4; % Eccentricity error []
di = 3 * 0.04 * pi / 180; % Inclination error [rad]
dOm = 3 * 0.03 * pi / 180; % Ascending node error [rad]
inc = 25; % Hub inclination, worst case [deg]

dV_a = n_i * da / 2; % [m/s]
dV_e = v_i * 1000 * de / 2; % [m/s]
dV_i = v_i * 1000 * di; % [m/s]
dV_Om = v_i * 1000 * sind(inc) * dOm; % [m/s]
dV_inj = sqrt(dV_a^2 + dV_e^2) + sqrt(dV_i^2 + dV_Om^2); % In plane + out of plane [m/s]
% J2 nodal drift during phasing is not paid, as it is compensated by choosing the launch time

deltaV_3 = deltaV_2 + dV_inj;

%% Level 4: operational manoeuvres (Clohessy-Wiltshire estimate, about 2x margin)
dV_rdv = 15; %Rendezvous up to 200 m from the hub [m/s]
dV_cam = 10; %Collision avodance and new approach [m/s]

deltaV_4 = deltaV_3 + dV_rdv + dV_cam;

%% Level 5: 10% margin on delta V
deltaV_5 = deltaV_4 * 1.10;

%% Calculation of fuel needed for thrusters
% Assuming monopropellant HTP used in thrusters, conservative Isp (160 s nominal)
Isp_thr = 150; % [s]

% Attitude control (requirement of the challenge)
T = 1200; % Total Torque needed on each axis [Nm]
t = 100;  % Total service time of thrusters around each axis [s]
d = 2; % Distance of thrusters from CoM [m]
F_thr = T / d; % Force needed from each thruster set [N]
I_tot = F_thr * t * 3; % Total Impulse, considering 3 rotation axis [Ns]
m_att = I_tot / (Isp_thr * g0) * 1.15; % Attitude propellant with 15% margin [Kg]

% Translation in the last 200 m, docking and undocking (Clohessy-Wiltshire estimate, about 2x margin)
dV_prox = 10 * 1.10; % Proximity delta V with 10% margin [m/s]
m_tr = M_est * (exp(dV_prox / (Isp_thr * g0)) - 1); % Translation propellant [Kg]

% Residuals (3%) and HTP decomposition (2%)
M_rcs = (m_att + m_tr) * 1.05; % Total HTP loaded for thrusters [Kg]
% Conservative: all of it is considered on board until the de-orbit
M_end = M0 + M_rcs; % Mass after the last main engine burn, without main engine propellant [Kg]

%% Fuel consumption for Main Engine:
% Compute propellant mass using the Tsiolkovsky rocket equation
prop = @(dV, I) M_end * (exp(dV / (I * g0)) - 1); % Propellant for a given delta V and Isp [Kg]

% Level 6: conservative Isp, residuals (3%) and HTP decomposition (2%), carried until the end
k_unus = 0.03 + 0.02 * sto_mass_rateo / (sto_mass_rateo + 1); % Unusable fraction of the usable propellant []
massRatio = exp(deltaV_5 / (Isp_cons * g0));
M_prop = M_end * (massRatio - 1) / (1 - k_unus * (massRatio - 1)); % Usable propellant [Kg]

M_oxidizer_ME = M_prop / (sto_mass_rateo + 1) * sto_mass_rateo; % 90% HTP (Oxidizer) [Kg]
M_fuel_ME = M_prop / (sto_mass_rateo + 1); % Ethanol (Fuel) [Kg]
M_HTP = M_oxidizer_ME * 1.05; % HTP loaded, with residuals and decomposition [Kg]
M_eth = M_fuel_ME * 1.03; % Ethanol loaded, with residuals [Kg]
M_prop_tot = M_HTP + M_eth; % Total main engine propellant [Kg]
M_init = M_end + M_prop_tot; % Mass at separation [Kg]

%% TOTALE E STAMPA
fprintf('Level 1 - Hohmann (%.1f + %.1f) + de-orbit (%.1f): %.1f m/s, %.0f kg\n', dV_h1, dV_h2, dV_deorbit, deltaV_1, prop(deltaV_1, Isp));
fprintf('Level 2 - finite burn (%.1f) + drag (%.1f): %.1f m/s, %.0f kg\n', dV_finite, dV_drag, deltaV_2, prop(deltaV_2, Isp));
fprintf('Level 3 - injection errors (%.1f): %.1f m/s, %.0f kg\n', dV_inj, deltaV_3, prop(deltaV_3, Isp));
fprintf('Level 4 - rendezvous (%.0f) + collision avoidance (%.0f): %.1f m/s, %.0f kg\n', dV_rdv, dV_cam, deltaV_4, prop(deltaV_4, Isp));
fprintf('Level 5 - 10%% margin: %.1f m/s, %.0f kg\n', deltaV_5, prop(deltaV_5, Isp));
fprintf('Level 6 - Isp %d s, residuals: %.1f m/s, %.0f kg\n\n', Isp_cons, deltaV_5, M_prop_tot);

fprintf('HTP oxidizer (Main Engine): %.1f kg\n', M_HTP);
fprintf('Ethanol fuel (Main Engine): %.1f kg\n', M_eth);
fprintf('Total propellant for Main Engine: %.1f kg\n', M_prop_tot);
fprintf('HTP needed for thrusters: %.1f kg (attitude %.1f + translation %.1f, + 5%% residuals)\n', M_rcs, m_att, m_tr);
fprintf('Total HTP needed on board: %.1f kg\n', M_HTP + M_rcs);
fprintf('Total mass of propellant: %.1f kg\n', M_prop_tot + M_rcs);
fprintf('Estimated weight of spacecraft at separation: %.1f kg\n', M_init);