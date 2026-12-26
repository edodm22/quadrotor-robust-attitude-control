%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%                                                         %%%%%%%%%
%%%%%%%%%            AEROSPACE CONTROL SYSTEMS                    %%%%%%%%%
%%%%%%%%%                  A.A. 2025-2026                         %%%%%%%%%
%%%%%%%%%                                                         %%%%%%%%%
%%%%%%%%%     Robust multivariable control of the lateral/        %%%%%%%%%
%%%%%%%%%       longitudinal dynamics of a multirotor UAV         %%%%%%%%%
%%%%%%%%%                                                         %%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Main script using Object-Oriented Programming (OOP) architecture
clear; 
close all; 
clc;

% 1. Initial Data Definition (Nominal Parameters & 3-Sigma Uncertainties)
input_data.g = 9.81;           % Gravity [m/s^2]

% --- LATERAL DYNAMICS ---
% Stability Derivatives (Nominal & 3*sigma percentage)
input_data.lat.Y_v_nom = -0.1068;   input_data.lat.Y_v_unc = 3 * 4;     % [1/s]
input_data.lat.Y_p_nom = -0.1192;   input_data.lat.Y_p_unc = 3 * 2;     % [m/(s rad)]
input_data.lat.L_p_nom = 2.6478;    input_data.lat.L_p_unc = 3 * 2;     % [1/s]

% Control Derivatives (Nominal & 3*sigma percentage)
input_data.lat.Y_d_nom = 10.1647;   input_data.lat.Y_d_unc = 3 * 1.5;   % [m/s^2]
input_data.lat.L_d_nom = 450.7085;  input_data.lat.L_d_unc = 3 * 1;     % [rad/s^2]

% --- LONGITUDINAL DYNAMICS ---
% Stability Derivatives (Nominal & 3*sigma percentage)
input_data.lon.X_u_nom = -0.1068;   input_data.lon.X_u_unc = 3 * 4;     % [1/s]
input_data.lon.X_q_nom = 0.1192;    input_data.lon.X_q_unc = 3 * 2;     % [m/(s rad)]
input_data.lon.M_q_nom = -2.6478;   input_data.lon.M_q_unc = 3 * 2;     % [1/s]

% Control Derivatives (Nominal & 3*sigma percentage)
input_data.lon.X_d_nom = -10.1647;  input_data.lon.X_d_unc = 3 * 1.5;   % [m/s^2]
input_data.lon.M_d_nom = 450.7085;  input_data.lon.M_d_unc = 3 * 1;     % [rad/s^2]

% Design Requirements (Task 1)
input_data.req.omega_n = 10;   % Natural frequency [rad/s]
input_data.req.xi = 0.9;       % Damping ratio
% Coupling Parameters
input_data.coupling.psi_max_deg = 15; % Maximum coupling angle bounds [deg]

% TUNING Parameters for Wp and Wq - LATERAL

% The nominal-performance weight function is defined as:

%  Wp(s) = [s/M + wb]/[s + A*wb]

% and it is used as an upper bound on the sensitivity
% function S(s)

input_data.tune_lat.A = 1e-4;
%$A$ (steady-state error bound): derived from the accuracy specifications.
%  For the drone to hold the roll angle without drift, a very small
% steady-state error is needed (integral-like action). For
% this reason it is almost always set to very small values such as
% $A = 10^{-4}$ or $10^{-3}$.

input_data.tune_lat.M = 1.7;
%$M$ (sensitivity peak): represents the robustness margin
% and the maximum allowed overshoot. A large value
% of $M$ allows more aggressive but less stable responses.
% In aeronautics, to prevent the drone from becoming oscillatory,
%  the sensitivity is empirically required never to exceed $6$ dB,
%  which mathematically translates into a value of $M$ between
% $1.5$ and $2.0$ (here $M = 1.7$).

input_data.tune_lat.w_tau = 37;
% $\omega_\tau$ (actuator bandwidth):
% represents the physical limit beyond which the quadrotor's
% brushless motors are physically unable
% to respond (or where sensor noise becomes too large).
%  It is often obtained from motor datasheets or bench tests.
%  Values between $30$ and $50$ rad/s are typical for drones of
% this size.

% The weight Wq(s) limits the control sensitivity Q(s), bounding
% the motor acceleration and the required control effort;
% it is imposed as:

% Wq(s) = alpha* [s + wr*e-3]/[s + wr]

% $\alpha$ (limiting static gain): derived purely analytically.
%  If the requirement states that for a $10^\circ$ step
% (about $0.174$ rad) the command must not exceed $0.05$,
% the high-frequency gain of the weight is set to cut
% exactly that amplitude.

input_data.tune_lat.wb_wn_ratio = 0.58;
%$\omega_b$ (performance bandwidth): derived directly from the rise-time
%  and speed specifications. The project requires dynamics
% equivalent to a second-order system with $\omega_n = 10$ rad/s and $\xi = 0.9$.
%  Using the classical second-order approximations,
% the required bandwidth $\omega_b$ is usually a fraction
% of the natural frequency $\omega_n$ (typically between $50\%$ and
% $80\%$). Here it is set to $58\%$ (wb_wn_ratio = 0.58),
% giving $\omega_b = 5.8$ rad/s.

input_data.tune_lat.k = 0.78;
%$k$ (safety factor): a simple "relaxation" parameter.
%  Since the $H_\infty$ optimisation is extremely rigid, cutting
% exactly at $0.05$ can sometimes make the problem infeasible.
% A factor $k$ (such as $0.78$ or $0.97$) slightly raises or
% lowers the weight curve until the algorithm converges.
% Tuning Parameters for Wp and Wq - LONGITUDINAL
input_data.tune_lon.A = 1e-4;
input_data.tune_lon.M = 1.7;
input_data.tune_lon.w_tau = 48;
input_data.tune_lon.wb_wn_ratio = 0.58;
input_data.tune_lon.k = 0.97;

% =========================================================================
% AUTOMATIC H-INFINITY WEIGHTS OPTIMIZATION
% =========================================================================
% 1. Instantiate the optimization class, passing the data structure.
%    The 'tune_lat' and 'tune_lon' values defined above are used as x0.
optimizer = HinfTuningOptimizer(input_data);

% 2. Run the optimization for both axes. The method overwrites the
%    'input_data' structure with the optimal parameter vectors it finds.
input_data = optimizer.run_optimization();
% =========================================================================
%%
% 2. System Initialization (Object Creation)
sys = MultirotorControlSystem(input_data);

% 3. Run Analysis
sys = sys.build_models();                       % Build Uncertain and Nominal Plants
sys = sys.analyze_nominal_models();             % Extract Nominal Poles/Zeros (Task 1)
sys = sys.synthesize_nominal_controllers();     % H_inf Synthesis (Task 1)
sys = sys.simulate_task1();                     % Time-domain Validation (Task 1)
sys = sys.analyze_robustness();
sys = sys.analyze_coupling_robustness();
sys = sys.simulate_montecarlo();


% 4. Results Generation
sys.print_report();
sys.plot_task1_results();
sys.plot_task2_results();
sys.plot_task3_results();
sys.plot_task4_results();
sys.plot_task5_results();