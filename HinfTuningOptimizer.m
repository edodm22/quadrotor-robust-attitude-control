classdef HinfTuningOptimizer < handle
    % HINFTUNINGOPTIMIZER Automates the tuning of weights for H-infinity synthesis
    %
    % This class formulates a constrained non-linear optimization problem to find
    % the optimal parameters [A, M, w_tau, wb_wn_ratio, k] for the H-inf weights.
    % 
    % The optimization guarantees:
    % 1. gamma < 1 (Ensures S < 1/Wp and Q < 1/Wq analytically)
    % 2. max(delta) <= 0.05 (Control effort limitation)
    % 3. wn_dominant >= 10 (Closed loop natural frequency)
    % 4. xi_dominant >= 0.9 (Closed loop damping ratio)
    % 5. Settling Time <= Ideal Settling Time
    
    properties
        params       % Project parameters struct (from main)
    end
    
    properties (Access = private)
        % Cache to avoid running hinfstruct twice per iteration (obj and nonlcon)
        cache_x
        cache_gamma
        cache_c
        cache_details % Stores metrics for the final print report
    end
    
    methods
        function obj = HinfTuningOptimizer(input_data)
            % CONSTRUCTOR: Initialize with the main parameter struct
            obj.params = input_data;
            obj.cache_x = [];
            obj.cache_details = [];
        end
        
        function optimized_params = run_optimization(obj)
            % RUN_OPTIMIZATION: Executes the tuning for both axes
            fprintf('\n===============================================================\n');
            fprintf('       STARTING H-INFINITY WEIGHTS OPTIMIZATION                  \n');
            fprintf('===============================================================\n');
            
            optimized_params = obj.params; % Initialize output with current data
            
            % Setup optimization options (Interior-Point with Feasibility Mode)
            opts = optimoptions('fmincon', ...
                'Algorithm', 'interior-point', ...
                'Display', 'iter-detailed', ...
                'StepTolerance', 1e-5, ...
                'MaxFunctionEvaluations', 500, ...
                'EnableFeasibilityMode', true, ...
                'SubproblemAlgorithm', 'cg');
            
            [lb, ub] = obj.get_bounds();
            
            % --- LATERAL AXIS OPTIMIZATION ---
            fprintf('\n--- Optimizing LATERAL Axis Weights ---\n');
            x0_lat = obj.extract_x0(obj.params.tune_lat);
            
            % Clear cache before starting new optimization
            obj.cache_x = []; 
            obj.cache_details = [];
            
            % Anonymous functions mapping to our evaluation method
            obj_fun_lat = @(x) obj.objective_function(x, 'lat');
            con_fun_lat = @(x) obj.constraint_function(x, 'lat');
            
            % Run fmincon
            x_opt_lat = fmincon(obj_fun_lat, x0_lat, [], [], [], [], lb, ub, con_fun_lat, opts);
            optimized_params.tune_lat = obj.pack_x(x_opt_lat);
            
            % Evaluate one last time to get the exact final metrics and print
            [~, ~, details_lat] = obj.evaluate_design(x_opt_lat, 'lat');
            obj.print_optimization_report('LATERAL', x_opt_lat, details_lat);
            
            % --- LONGITUDINAL AXIS OPTIMIZATION ---
            fprintf('\n--- Optimizing LONGITUDINAL Axis Weights ---\n');
            x0_lon = obj.extract_x0(obj.params.tune_lon);
            
            % Clear cache before starting new optimization
            obj.cache_x = []; 
            obj.cache_details = [];
            
            obj_fun_lon = @(x) obj.objective_function(x, 'lon');
            con_fun_lon = @(x) obj.constraint_function(x, 'lon');
            
            % Run fmincon
            x_opt_lon = fmincon(obj_fun_lon, x0_lon, [], [], [], [], lb, ub, con_fun_lon, opts);
            optimized_params.tune_lon = obj.pack_x(x_opt_lon);
            
            % Evaluate one last time to get the exact final metrics and print
            [~, ~, details_lon] = obj.evaluate_design(x_opt_lon, 'lon');
            obj.print_optimization_report('LONGITUDINAL', x_opt_lon, details_lon);
            
            fprintf('\nOptimization Complete!\n');
            fprintf('===============================================================\n');
        end
    end
    
    methods (Access = private)
        function J = objective_function(obj, x, axis_type)
            % OBJECTIVE_FUNCTION: We aim to minimize the H-infinity norm (gamma)
            [gamma, ~, ~] = obj.evaluate_design(x, axis_type);
            J = gamma;
        end
        
        function [c, ceq] = constraint_function(obj, x, axis_type)
            % CONSTRAINT_FUNCTION: Returns non-linear constraints c(x) <= 0
            [~, c, ~] = obj.evaluate_design(x, axis_type);
            ceq = []; % No equality constraints
        end
        
        function [gamma, c, details] = evaluate_design(obj, x, axis_type)
            % EVALUATE_DESIGN: Core method. Runs hinfstruct and evaluates all metrics.
            % Uses caching to avoid redundant hinfstruct calls during fmincon steps.
            
            % 1. Cache Check
            if ~isempty(obj.cache_x) && norm(x - obj.cache_x) < 1e-8
                gamma = obj.cache_gamma;
                c = obj.cache_c;
                details = obj.cache_details;
                return;
            end
            
            % 2. Extract parameters from optimization vector x
            tune_opts = obj.pack_x(x);
            
            % 3. Build Nominal Plant for the specified axis
            g = obj.params.g;
            s = tf('s');
            
            if strcmp(axis_type, 'lat')
                A_nom = [obj.params.lat.Y_v_nom, obj.params.lat.Y_p_nom, g; 
                         0, obj.params.lat.L_p_nom, 0; 
                         0, 1, 0];
                B_nom = [obj.params.lat.Y_d_nom; obj.params.lat.L_d_nom; 0];
                ang_name = '\phi'; rate_name = 'p'; cmd_name = '\delta_{lat}';
            else
                A_nom = [obj.params.lon.X_u_nom, obj.params.lon.X_q_nom, -g; 
                         0, obj.params.lon.M_q_nom, 0; 
                         0, 1, 0];
                B_nom = [obj.params.lon.X_d_nom; obj.params.lon.M_d_nom; 0];
                ang_name = '\theta'; rate_name = 'q'; cmd_name = '\delta_{lon}';
            end
            C_nom = [0, 1, 0; 0, 0, 1]; 
            D_nom = [0; 0];
            
            sys_nom = ss(A_nom, B_nom, C_nom, D_nom);
            sys_nom.u = cmd_name;
            sys_nom.y = {rate_name, ang_name};
            
            % 4. Build Tunable Controllers
            R_ang = tunablePID(['R_' ang_name(2:end)], 'P');
            R_ang.u = ['e_' ang_name(2:end)];
            R_ang.y = [rate_name '_0'];
            
            R_rate = tunablePID2(['R_' rate_name], 'PID');
            R_rate.c.Value = 0; R_rate.c.Free = false;
            R_rate.b.Value = 1; R_rate.b.Free = false;
            R_rate.Tf.Value = 0.02; R_rate.Tf.Free = false;
            R_rate.u = {[rate_name '_0'], rate_name};
            R_rate.y = {cmd_name};
            
            SumOuter = sumblk(sprintf('e_%s = %s_0 - %s', ang_name(2:end), ang_name, ang_name));
            
            % 5. Build Weights
            omega_n = obj.params.req.omega_n;
            omega_b = omega_n * tune_opts.wb_wn_ratio; 
            
            W_p = (s/tune_opts.M + omega_b)/(s + tune_opts.A*omega_b);
            W_p.u = ['e_' ang_name(2:end)];
            W_p.y = 'z_1';

            alpha = tune_opts.k * deg2rad(20) / 0.05; 
            W_q = alpha*(s + tune_opts.w_tau*1e-3)/(s + tune_opts.w_tau);
            W_q.u = cmd_name;
            W_q.y = 'z_2';
            
            % 6. Connect and Synthesize
            CL0 = connect(R_rate, R_ang, sys_nom, SumOuter, W_p, W_q, ...
                [ang_name '_0'], {'z_1', 'z_2'}, {cmd_name, ['e_' ang_name(2:end)], ang_name}); 
            
            % RandomStart at 0 to get deterministic output
            opt = hinfstructOptions('Display', 'off', 'RandomStart', 0); 
            
            try
                [CL_tuned, gamma_synth, ~] = hinfstruct(CL0, opt);
                
                % 7. Extract Systems for Requirements Check
                Q = getIOTransfer(CL_tuned, [ang_name '_0'], cmd_name);
                F_actual = getIOTransfer(CL_tuned, [ang_name '_0'], ang_name);
                
                % --- Check Control Effort ---
                t = linspace(0, 6, 2000);
                u_deg = 0*(t<=1) + 10*(t>1 & t<=3) - 10*(t>3 & t<=5) + 0*(t>5);
                u_rad = deg2rad(u_deg);
                [y_q, ~] = lsim(Q, u_rad, t);
                max_delta = max(abs(y_q));
                
                % --- Check Natural Frequency and Damping ---
                [Wn_poles, Z_poles, P_poles] = damp(F_actual);
                
                idx_complex = find(abs(imag(P_poles)) > 1e-3);
                if isempty(idx_complex)
                    wn_dom = min(Wn_poles);
                    xi_dom = 1.0;
                else
                    [~, idx_dom] = max(real(P_poles(idx_complex))); 
                    wn_dom = Wn_poles(idx_complex(idx_dom));
                    xi_dom = Z_poles(idx_complex(idx_dom));
                end
                
                % --- Check Settling Time ---
                F_ideal = omega_n^2 / (s^2 + 2*s*obj.params.req.xi*omega_n + omega_n^2);
                step_actual = stepinfo(F_actual);
                step_ideal = stepinfo(F_ideal);
                
                % 8. Assign Objective and Constraints
                gamma = gamma_synth;
                
                c = zeros(5,1);
                c(1) = gamma - 0.99;                             % Gamma < 1 
                c(2) = max_delta - 0.05;                         % Max effort <= 0.05
                c(3) = 10.0 - wn_dom;                            % Wn >= 10
                c(4) = 0.90 - xi_dom;                            % Xi >= 0.9
                c(5) = step_actual.SettlingTime - step_ideal.SettlingTime; % Settling Time
                
                % Populate Details for Reporting
                details.gamma = gamma;
                details.max_delta = max_delta;
                details.wn = wn_dom;
                details.xi = xi_dom;
                details.st = step_actual.SettlingTime;
                details.st_ideal = step_ideal.SettlingTime;
                
            catch
                
                gamma = 50 + norm(x);
                c = (50 + norm(x)) * ones(5,1);
                details.gamma = gamma;
                details.max_delta = inf;
                details.wn = 0;
                details.xi = 0;
                details.st = inf;
                details.st_ideal = 0;
            end
            
            % 9. Update Cache
            obj.cache_x = x;
            obj.cache_gamma = gamma;
            obj.cache_c = c;
            obj.cache_details = details;
        end
        
        function print_optimization_report(~, axis_name, x_opt, details)
            % PRINT_OPTIMIZATION_REPORT: Formats and prints the final check
            
            fprintf('\n>>> %s Optimized Values: A=%.4e, M=%.4f, w_tau=%.4f, wb_wn_ratio=%.4f, k=%.4f\n', ...
                axis_name, x_opt(1), x_opt(2), x_opt(3), x_opt(4), x_opt(5));
            fprintf('    [Final Conditions Check]\n');
            
            % Gamma Check
            if details.gamma < 1, res = 'PASSED'; else, res = 'FAILED'; end
            fprintf('    Gamma           : %.4f (< 1)           -> %s\n', details.gamma, res);
            
            % Wn Check
            if details.wn >= 10, res = 'PASSED'; else, res = 'FAILED'; end
            fprintf('    Dom. Oscillating Wn  : %.4f (>= 10)   -> %s\n', details.wn, res);
            
            % Xi (Damping) Check
            if details.xi >= 0.9, res = 'PASSED'; else, res = 'FAILED'; end
            fprintf('    Dom. Oscillating Xi  : %.4f (>= 0.9)  -> %s\n', details.xi, res); 
            
            % Control Effort Check
            if details.max_delta <= 0.05, res = 'PASSED'; else, res = 'FAILED'; end
            fprintf('    Max Delta       : %.4f (<= 0.05)       -> %s\n', details.max_delta, res);
            
            % Settling Time Check
            if details.st <= details.st_ideal, res = 'PASSED'; else, res = 'FAILED'; end
            fprintf('    Settling Time   : %.4f (<= %.4f)       -> %s\n', details.st, details.st_ideal, res);
        end
        
        function x0 = extract_x0(~, tune_opts)
            % EXTRACT_X0: Converts the struct into an array for the optimizer
            x0 = [tune_opts.A, tune_opts.M, tune_opts.w_tau, tune_opts.wb_wn_ratio, tune_opts.k];
        end
        
        function tune_opts = pack_x(~, x)
            % PACK_X: Converts the optimizer array back to the struct format
            tune_opts.A = x(1);
            tune_opts.M = x(2);
            tune_opts.w_tau = x(3);
            tune_opts.wb_wn_ratio = x(4);
            tune_opts.k = x(5);
        end
        
        function [lb, ub] = get_bounds(~)
            % GET_BOUNDS: Defines the physical/logical limits for the tuning parameters
            % Variables order: [A, M, w_tau, wb_wn_ratio, k]
            lb = [1e-6,  1.1,  10,   0.2,  0.1];
            ub = [1e-1,  4.0,  150,  2.0,  3.0];
        end
    end
end