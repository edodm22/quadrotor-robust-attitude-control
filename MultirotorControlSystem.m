classdef MultirotorControlSystem
% MULTIROTORCONTROLSYSTEM Manages modelling, synthesis, and analysis
    
    properties
        params          % Plant nominal parameters and requirements
        model_lat_unc   % Uncertain state-space model (Lateral)
        model_lon_unc   % Uncertain state-space model (Longitudinal)
        model_lat_nom   % Nominal state-space model (Lateral)
        model_lon_nom   % Nominal state-space model (Longitudinal)
        control_lat     % Controllers and closed-loop systems (Lateral)
        control_lon     % Controllers and closed-loop systems (Longitudinal)
        results         % Storage for analysis results and step infos
    end
    
    methods
        function obj = MultirotorControlSystem(input)
            % CONSTRUCTOR: Initializes class data
            obj.params = input;
        end
        
        function obj = build_models(obj)
            % BUILD_MODELS: Constructs the uncertain SS models and extracts nominals
            g = obj.params.g;
            
            % =========================================================
            % --- LATERAL DYNAMICS ---
            % =========================================================
            % 1. Define Uncertain Parameters (ureal)
            Y_v = ureal('Y_v', obj.params.lat.Y_v_nom, 'Perc', obj.params.lat.Y_v_unc);
            Y_p = ureal('Y_p', obj.params.lat.Y_p_nom, 'Perc', obj.params.lat.Y_p_unc);
            L_p = ureal('L_p', obj.params.lat.L_p_nom, 'Perc', obj.params.lat.L_p_unc);
            Y_d = ureal('Y_d', obj.params.lat.Y_d_nom, 'Perc', obj.params.lat.Y_d_unc);
            L_d = ureal('L_d', obj.params.lat.L_d_nom, 'Perc', obj.params.lat.L_d_unc);
            
            % 2. State-Space Matrices Assembly
            A_lat = [Y_v, Y_p, g; 
                     0,   L_p, 0; 
                     0,   1,   0];
            B_lat = [Y_d; L_d; 0];
            C_lat = [0, 1, 0; 0, 0, 1]; 
            D_lat = [0; 0];
            
            % 3. Create Uncertain System (uss)
            sys_lat = ss(A_lat, B_lat, C_lat, D_lat);
            sys_lat.u = '\delta_{lat}';
            sys_lat.y = {'p', '\phi'};
            obj.model_lat_unc = sys_lat;
            
            % 4. Extract Nominal System (ss)
            sys_lat_nom = sys_lat.NominalValue;
            sys_lat_nom.u = '\delta_{lat}';
            sys_lat_nom.y = {'p', '\phi'};
            obj.model_lat_nom = sys_lat_nom;
            
            % =========================================================
            % --- LONGITUDINAL DYNAMICS ---
            % =========================================================
            % 1. Define Uncertain Parameters (ureal)
            X_u = ureal('X_u', obj.params.lon.X_u_nom, 'Perc', obj.params.lon.X_u_unc);
            X_q = ureal('X_q', obj.params.lon.X_q_nom, 'Perc', obj.params.lon.X_q_unc);
            M_q = ureal('M_q', obj.params.lon.M_q_nom, 'Perc', obj.params.lon.M_q_unc);
            X_d = ureal('X_d', obj.params.lon.X_d_nom, 'Perc', obj.params.lon.X_d_unc);
            M_d = ureal('M_d', obj.params.lon.M_d_nom, 'Perc', obj.params.lon.M_d_unc);
            
            % 2. State-Space Matrices Assembly
            A_lon = [X_u, X_q, -g; 
                     0,   M_q,  0; 
                     0,   1,    0];
            B_lon = [X_d; M_d; 0];
            C_lon = [0, 1, 0; 0, 0, 1]; 
            D_lon = [0; 0];
            
            % 3. Create Uncertain System (uss)
            sys_lon = ss(A_lon, B_lon, C_lon, D_lon);
            sys_lon.u = '\delta_{lon}';
            sys_lon.y = {'q', '\theta'};
            obj.model_lon_unc = sys_lon;
            
            % 4. Extract Nominal System (ss)
            sys_lon_nom = sys_lon.NominalValue;
            sys_lon_nom.u = '\delta_{lon}';
            sys_lon_nom.y = {'q', '\theta'};
            obj.model_lon_nom = sys_lon_nom;
        end
        
        function obj = analyze_nominal_models(obj)
            % ANALYZE_NOMINAL_MODELS: Extracts poles, transmission zeros, structural
            % properties (controllability/observability) and the hidden-mode (pole/zero
            % cancellation) information for both nominal axes (Task 1).

            % =========================================================
            % --- LATERAL ---
            % =========================================================
            obj.results.task1.lat.poles_nom = pole(obj.model_lat_nom);
            obj.results.task1.lat.zeros_nom = tzero(obj.model_lat_nom);

            A_lat = obj.model_lat_nom.A; B_lat = obj.model_lat_nom.B; C_lat = obj.model_lat_nom.C;
            n_lat = size(A_lat, 1);

            % Structural properties of the nominal realization (A, B, C)
            ctrb_rank_lat = rank(ctrb(A_lat, B_lat));
            obsv_rank_lat = rank(obsv(A_lat, C_lat));
            obj.results.task1.lat.n_states        = n_lat;
            obj.results.task1.lat.ctrb_rank       = ctrb_rank_lat;
            obj.results.task1.lat.obsv_rank       = obsv_rank_lat;
            obj.results.task1.lat.is_controllable = (ctrb_rank_lat == n_lat);
            obj.results.task1.lat.is_observable   = (obsv_rank_lat == n_lat);

            % Hidden (unobservable) modes via the observability staircase form.
            % obsvf places the unobservable block first (top-left): its eigenvalues are
            % exactly the pole/zero cancellations of the input-output transfer function.
            [Abar_lat, ~, ~, ~, K_lat] = obsvf(A_lat, B_lat, C_lat);
            n_unobs_lat = n_lat - sum(K_lat);
            if n_unobs_lat > 0
                hidden_lat = eig(Abar_lat(1:n_unobs_lat, 1:n_unobs_lat));
            else
                hidden_lat = [];
            end
            obj.results.task1.lat.hidden_modes          = hidden_lat;
            % A cancellation is critical only if it hides an unstable (RHP) mode
            obj.results.task1.lat.cancellation_critical = any(real(hidden_lat) >= 0);
            obj.results.task1.lat.cancel_label          = 'v (Y_v)';

            % =========================================================
            % --- LONGITUDINAL ---
            % =========================================================
            obj.results.task1.lon.poles_nom = pole(obj.model_lon_nom);
            obj.results.task1.lon.zeros_nom = tzero(obj.model_lon_nom);

            A_lon = obj.model_lon_nom.A; B_lon = obj.model_lon_nom.B; C_lon = obj.model_lon_nom.C;
            n_lon = size(A_lon, 1);

            ctrb_rank_lon = rank(ctrb(A_lon, B_lon));
            obsv_rank_lon = rank(obsv(A_lon, C_lon));
            obj.results.task1.lon.n_states        = n_lon;
            obj.results.task1.lon.ctrb_rank       = ctrb_rank_lon;
            obj.results.task1.lon.obsv_rank       = obsv_rank_lon;
            obj.results.task1.lon.is_controllable = (ctrb_rank_lon == n_lon);
            obj.results.task1.lon.is_observable   = (obsv_rank_lon == n_lon);

            [Abar_lon, ~, ~, ~, K_lon] = obsvf(A_lon, B_lon, C_lon);
            n_unobs_lon = n_lon - sum(K_lon);
            if n_unobs_lon > 0
                hidden_lon = eig(Abar_lon(1:n_unobs_lon, 1:n_unobs_lon));
            else
                hidden_lon = [];
            end
            obj.results.task1.lon.hidden_modes          = hidden_lon;
            obj.results.task1.lon.cancellation_critical = any(real(hidden_lon) >= 0);
            obj.results.task1.lon.cancel_label          = 'u (X_u)';
        end
        
               function obj = synthesize_nominal_controllers(obj)
            % SYNTHESIZE_NOMINAL_CONTROLLERS: Executes structured H-inf synthesis (Task 1)
            
            % lateral parameters
            obj.control_lat = obj.tune_axis(obj.model_lat_nom, '\phi', 'p', '\delta_{lat}', obj.params.tune_lat);
            
            % longitudinal parameters
            obj.control_lon = obj.tune_axis(obj.model_lon_nom, '\theta', 'q', '\delta_{lon}', obj.params.tune_lon);
        end
        
                function obj = simulate_task1(obj)
            % SIMULATE_TASK1: Validates time-domain requirements for both axes (Task 1)
            
            % Step Info (Actual Closed-Loop Performance)
            obj.results.task1.lat.step_info = stepinfo(obj.control_lat.F_actual);
            obj.results.task1.lon.step_info = stepinfo(obj.control_lon.F_actual);
            
            % Step Info (Ideal Target Performance for Reference)
            obj.results.task1.lat.step_info_ideal = stepinfo(obj.control_lat.F);
            obj.results.task1.lon.step_info_ideal = stepinfo(obj.control_lon.F);
            
            % Second-order equivalence metrics on F_actual (link to Task 5)
            wn_r = obj.params.req.omega_n; 
            xi_r = obj.params.req.xi;
            wb_req_v = wn_r * sqrt((1 - 2*xi_r^2) + sqrt(4*xi_r^4 - 4*xi_r^2 + 2));
            os_req_v = 100 * exp(-pi*xi_r / sqrt(1 - xi_r^2));
            obj.results.task1.lat.wb_req = wb_req_v; 
            obj.results.task1.lat.os_req = os_req_v;
            obj.results.task1.lon.wb_req = wb_req_v; 
            obj.results.task1.lon.os_req = os_req_v;
            obj.results.task1.lat.wb_actual = bandwidth(obj.control_lat.F_actual);
            obj.results.task1.lon.wb_actual = bandwidth(obj.control_lon.F_actual);
            obj.results.task1.lat.OS_actual = obj.results.task1.lat.step_info.Overshoot;
            obj.results.task1.lon.OS_actual = obj.results.task1.lon.step_info.Overshoot;

            % Dominant complex poles extraction for F_actual: wn, xi
            [Wn_lat, Z_lat, P_lat] = damp(obj.control_lat.F_actual);
            idx_comp_lat = find(abs(imag(P_lat)) > 1e-3);
            if isempty(idx_comp_lat)
                wn_lat_dom = min(Wn_lat);
                xi_lat_dom = 1.0;
            else
                [~, idx_dom_lat] = max(real(P_lat(idx_comp_lat)));
                wn_lat_dom = Wn_lat(idx_comp_lat(idx_dom_lat));
                xi_lat_dom = Z_lat(idx_comp_lat(idx_dom_lat));
            end
            obj.results.task1.lat.wn_actual = wn_lat_dom;
            obj.results.task1.lat.xi_actual = xi_lat_dom;

            [Wn_lon, Z_lon, P_lon] = damp(obj.control_lon.F_actual);
            idx_comp_lon = find(abs(imag(P_lon)) > 1e-3);
            if isempty(idx_comp_lon)
                wn_lon_dom = min(Wn_lon);
                xi_lon_dom = 1.0;
            else
                [~, idx_dom_lon] = max(real(P_lon(idx_comp_lon)));
                wn_lon_dom = Wn_lon(idx_comp_lon(idx_dom_lon));
                xi_lon_dom = Z_lon(idx_comp_lon(idx_dom_lon));
            end
            obj.results.task1.lon.wn_actual = wn_lon_dom;
            obj.results.task1.lon.xi_actual = xi_lon_dom;

            % Control Effort Simulation (10 deg Doublet over 6 seconds)
            t = linspace(0, 6, 1e4);
            u_deg = 0*(t<=1) + 10*(t>1 & t<=3) - 10*(t>3 & t<=5) + 0*(t>5);
            u_rad = deg2rad(u_deg);
            
            % Lateral simulation
            [y_q_lat, ~] = lsim(obj.control_lat.Q, u_rad, t);
            obj.results.task1.lat.max_delta = max(abs(y_q_lat));
            
            % Longitudinal simulation
            [y_q_lon, ~] = lsim(obj.control_lon.Q, u_rad, t);
            obj.results.task1.lon.max_delta = max(abs(y_q_lon));

            % =========================================================
            % LOOP MARGINS (classical robustness on the loop function L)
            % =========================================================
            % L_actual = (1 - S_actual)/S_actual is the actual outer-loop transfer at the
            % angle-error node. The 'margin' function returns gain/phase margins and the
            % associated crossover frequencies, giving a first robust-stability/performance
            % assessment before the formal mu-analysis of Task 3.
            axes_lbl = {'lat', 'lon'};
            ctrls    = {obj.control_lat, obj.control_lon};
            plants   = {obj.model_lat_nom, obj.model_lon_nom};
            for i = 1:2
                ax = axes_lbl{i};
                [Gm, Pm, Wcg, Wcp] = margin(ctrls{i}.L_actual);

                obj.results.task1.(ax).GM  = Gm;    % gain margin (absolute)
                obj.results.task1.(ax).PM  = Pm;    % phase margin [deg]
                obj.results.task1.(ax).Wc  = Wcp;   % gain-crossover frequency (|L| = 1) [rad/s]
                obj.results.task1.(ax).Wcg = Wcg;   % phase-crossover frequency [rad/s]

                % Explicitly isolate the open-loop RHP (unstable) pole(s), if any.
                % The crossover Wc must exceed the RHP pole so the loop can stabilize it.
                p = pole(plants{i});
                p_unstable   = p(real(p) > 0);
                has_unstable = ~isempty(p_unstable);
                obj.results.task1.(ax).p_unstable    = p_unstable;
                obj.results.task1.(ax).has_unstable  = has_unstable;
                obj.results.task1.(ax).wc_gt_unstable = has_unstable && (Wcp > max(p_unstable));
            end
        end
        
        function print_report(obj)
            % PRINT_REPORT: Outputs structured textual results to the command window
            fprintf('\n===============================================================\n');
            fprintf('       AEROSPACE CONTROL SYSTEMS - PROJECT REPORT                \n');
            fprintf('===============================================================\n');
            
            axes = {'lat', 'lon'};
            names = {'LATERAL AXIS', 'LONGITUDINAL AXIS'};
            ctrls = {obj.control_lat, obj.control_lon};
            
            % -----------------------------------------------------------------
            % TASK 1: NOMINAL MODELLING AND DESIGN
            % -----------------------------------------------------------------
            fprintf('\n###############################################################\n');
            fprintf('###   TASK 1: NOMINAL MODELLING AND DESIGN                  ###\n');
            fprintf('###############################################################\n');
            
            for i = 1:2
                ax = axes{i};
                res1 = obj.results.task1.(ax);
                
                fprintf('\n--- %s ---\n', names{i});
                
               fprintf('[Controller Synthesis & Requirements]\n');
                fprintf('  H_inf Gamma (Max)        : %.4f\n', ctrls{i}.gamma);
                fprintf('  Rise Time                : %.4f [s]\n', res1.step_info.RiseTime);
                
                % Settling Time Verification
                fprintf('[Settling Time Verification]\n');
                fprintf('  Settling Time            : %.4f [s] (Ideal: %.4f [s])\n', res1.step_info.SettlingTime, res1.step_info_ideal.SettlingTime);
                if res1.step_info.SettlingTime <= res1.step_info_ideal.SettlingTime
                    fprintf('  Settling Time Check      : PASSED\n');
                else
                    fprintf('  Settling Time Check      : FAILED\n');
                end
                
                % Dominant poles of F_actual: wn, xi
                fprintf('[Dominant Poles of F_actual: wn, xi]\n');
                fprintf('  Nat. freq. wn (F_actual) : %.4f rad/s  (req >= %.2f)  -->  %s\n', ...
                        res1.wn_actual, obj.params.req.omega_n, obj.pass_str(res1.wn_actual >= obj.params.req.omega_n));
                fprintf('  Damping    xi (F_actual) : %.4f        (req >= %.2f)  -->  %s\n', ...
                        res1.xi_actual, obj.params.req.xi, obj.pass_str(res1.xi_actual >= obj.params.req.xi));
                fprintf('  Bandwidth wb (F_actual)  : %.4f rad/s  (descriptive I/O, ref >= %.4f)\n', ...
                        res1.wb_actual, res1.wb_req);
                fprintf('  Overshoot OS (F_actual)  : %.4f %%      (descriptive I/O, ref <= %.4f)\n', ...
                        res1.OS_actual, res1.os_req);

                % Control Effort Verification
                fprintf('[Control Effort Verification]\n');
                fprintf('  Max Control Effort           : %.4f (Limit: 0.05)\n', res1.max_delta);
                if res1.max_delta <= 0.05
                    fprintf('  Effort Limitation Check  : PASSED\n');
                else
                    fprintf('  Effort Limitation Check  : FAILED\n');
                end

                % Structural Properties (controllability / observability)
                fprintf('\n[Structural Properties (Nominal)]\n');
                fprintf('  States                   : %d\n', res1.n_states);
                fprintf('  Controllability rank     : %d/%d  -> %s\n', res1.ctrb_rank, res1.n_states, ...
                        obj.bool_str(res1.is_controllable, 'Fully controllable', 'NOT fully controllable'));
                fprintf('  Observability rank       : %d/%d  -> %s\n', res1.obsv_rank, res1.n_states, ...
                        obj.bool_str(res1.is_observable, 'Fully observable', 'NOT fully observable'));

                % Pole/zero cancellation (hidden / unobservable modes)
                fprintf('\n[Pole/Zero Cancellation]\n');
                if isempty(res1.hidden_modes)
                    fprintf('  Hidden modes             : none (minimal realization)\n');
                else
                    for h = 1:numel(res1.hidden_modes)
                        fprintf('  Hidden mode              : s = %+.4f  [%s mode]\n', ...
                                real(res1.hidden_modes(h)), res1.cancel_label);
                    end
                    if res1.cancellation_critical
                        fprintf('  Assessment               : *** CRITICAL *** (hides an unstable mode)\n');
                    else
                        fprintf('  Assessment               : STABLE -> NON-CRITICAL cancellation\n');
                    end
                end

                % Loop margins from the loop function L (classical robustness)
                fprintf('\n[Loop Margins (margin on L)]\n');
                fprintf('  Gain Margin              : %.4f [dB]\n', 20*log10(res1.GM));
                fprintf('  Phase Margin             : %.4f [deg]\n', res1.PM);
                fprintf('  Crossover Frequency Wc   : %.4f [rad/s]\n', res1.Wc);
                if res1.has_unstable
                    fprintf('  RHP pole                 : %.4f [rad/s]\n', max(res1.p_unstable));
                    if res1.wc_gt_unstable
                        fprintf('  Wc > RHP pole Check      : PASSED (loop can stabilize the RHP pole)\n');
                    else
                        fprintf('  Wc > RHP pole Check      : FAILED (insufficient bandwidth)\n');
                    end
                else
                    fprintf('  Wc > RHP pole Check      : N/A (no open-loop RHP pole)\n');
                end
            end
                
            %-----------------------------------------------------------------
            % TASK 2: UNCERTAIN MODELLING
            % -----------------------------------------------------------------
            fprintf('\n###############################################################\n');
            fprintf('###   TASK 2: UNCERTAIN MODELLING                           ###\n');
            fprintf('###############################################################\n');
            
            unc_models = {obj.model_lat_unc, obj.model_lon_unc};
            
            for i = 1:2
                fprintf('\n--- %s ---\n', names{i});
                
                % 1. Uncertain Model Properties
                fprintf('[Uncertain Model Architecture]\n');
                % Extract uncertain parameters dynamically from the uss object
                unc_params = fieldnames(unc_models{i}.Uncertainty);
                fprintf('  Parametric Uncertainty (3*sigma): %d parameters detected\n', length(unc_params));
                fprintf('  Uncertain Variables             : ');
                for p = 1:length(unc_params)
                    fprintf('%s ', unc_params{p});
                end
                fprintf('\n');
                
                % 2. Robust Analysis Summary
                fprintf('\n[Robust Analysis Summary]\n');
                fprintf('  Poles Distribution              : See Task 2 Pole-Zero Map\n');
                fprintf('  Zeros Distribution              : See Task 2 Pole-Zero Map\n');
                fprintf('  Frequency Response (Bode)       : See Task 2 Bode Diagram\n');
                fprintf('  Time Response (Step)            : See Task 2 Step Response\n');
            end

            % -----------------------------------------------------------------
            % TASK 3: ROBUSTNESS ANALYSIS
            % -----------------------------------------------------------------
            fprintf('\n###############################################################\n');
            fprintf('###   TASK 3: ROBUSTNESS ANALYSIS                           ###\n');
            fprintf('###############################################################\n');
            
            for i = 1:2
                ax = axes{i};
                res3 = obj.results.task3.(ax);
                
                fprintf('\n--- %s ---\n', names{i});
                fprintf('[Structured Uncertainty (P-Delta Form)]\n');
                % Count number of parameters in the Delta block
                delta_size = size(res3.Delta, 1);
                fprintf('  Delta Block Size         : %d x %d\n', delta_size, delta_size);
                
                fprintf('\n[Robust Stability (RS) Verification]\n');
                % Sufficient (conservative) Small Gain condition first, then structured mu
                fprintf('  SGT sufficient cond.     : max sigma(M11) = %.4f  (conservative, mu <= sigma)\n', res3.SGT_norm);
                fprintf('  Condition                : max(mu(M(jw))) < 1\n');
                fprintf('  RS Peak mu Value         : %.4f  (tightened via D-scaling)\n', res3.RS_norm);

                if res3.RS_norm < 1
                    fprintf('  RS Check                 : PASSED (No redesign needed)\n');
                else
                    fprintf('  RS Check                 : FAILED (Redesign required!)\n');
                end
            end
             % -----------------------------------------------------------------
            % TASK 4: ROBUSTNESS TO COUPLING
            % -----------------------------------------------------------------
            fprintf('\n###############################################################\n');
            fprintf('###   TASK 4: ROBUSTNESS TO COUPLING                        ###\n');
            fprintf('###############################################################\n');
            
            if isfield(obj.results, 'task4')
                res4 = obj.results.task4;
                fprintf('\n[MIMO Coupled Structured Uncertainty (P-Delta Form)]\n');
                delta_size_cpl = size(res4.Delta, 1);
                fprintf('  Delta Block Size         : %d x %d\n', delta_size_cpl, delta_size_cpl);
                
                fprintf('\n[Coupled Robust Stability (RS) Verification]\n');
                % Sufficient (conservative) Small Gain condition first, then structured mu
                fprintf('  SGT sufficient cond.     : max sigma(M11) = %.4f  (conservative, mu <= sigma)\n', res4.SGT_norm);
                if res4.SGT_norm < 1
                    fprintf('  SGT Check                : PASSED\n');
                else
                    fprintf('  SGT Check                : FAILED (too conservative under coupled/repeated uncertainty)\n');
                end
                fprintf('  Condition                : max(mu(M(jw))) < 1\n');
                fprintf('  Coupled RS Peak mu Value : %.4f  (tightened via D-scaling)\n', res4.RS_norm);

                if res4.RS_norm < 1
                    fprintf('  RS Check                 : PASSED (System is robust to coupling)\n');
                else
                    fprintf('  RS Check                 : FAILED (Coupling destabilizes the system)\n');
                end

                % Nominal closed-loop consistency check on the M22 block
                if isfield(res4, 'M22_consistent')
                    fprintf('\n[Nominal Closed-Loop Consistency (M22 vs Task-1 F_actual)]\n');
                    fprintf('  Note: at nominal (Delta=0 => psi=0 => identity coupling) the loop\n');
                    fprintf('        decouples, so M22 should equal diag(F_actual_lat, F_actual_lon)\n');
                    fprintf('        with ~zero off-diagonals.\n');
                    fprintf('  ||M22(1,1) - F_actual_lat||_inf : %.3e\n', res4.M22_err_lat);
                    fprintf('  ||M22(2,2) - F_actual_lon||_inf : %.3e\n', res4.M22_err_lon);
                    fprintf('  Max off-diagonal coupling       : %.3e\n', res4.M22_offdiag);
                    if res4.M22_consistent
                        fprintf('  Consistency Check               : PASSED\n');
                    else
                        fprintf('  Consistency Check               : FAILED\n');
                    end
                end
            end
            fprintf('\n===============================================================\n');

            % -----------------------------------------------------------------
            % TASK 5: MONTE CARLO VALIDATION
            % -----------------------------------------------------------------
            if isfield(obj.results,'task5')
                fprintf('\n###############################################################\n'); fprintf('###   TASK 5: MONTE CARLO VALIDATION                        ###\n'); fprintf('###############################################################\n');
            
                res5 = obj.results.task5;
                N = res5.N;
                EFFORT_LIMIT = 0.05;          % control-effort limit [-]
                PASS_FRACTION = 95;           % required compliance percentage

                % Shared control-effort and cross-coupling data
                max_u_all  = [res5.runs.max_u]';
                cpl_th_all = [res5.runs.max_theta_cpl]';
                cpl_ph_all = [res5.runs.max_phi_cpl]';
                valid_u = isfinite(max_u_all);
                u_ok = sum(max_u_all(valid_u) <= EFFORT_LIMIT)/sum(valid_u)*100;

                wb_req = res5.req.wb; os_req = res5.req.os;
                wn_req = res5.req.wn; xi_req = res5.req.xi;

                fprintf('\n  Number of Iterations     : %d  (converged: %s, max RSEM = %.3g)\n', N, string(res5.convergence.converged), res5.convergence.metric(end));

                fprintf('\n[Control Effort  max|u|  (shared, worst over both axes)]\n');
                fprintf('  Limit                    : %.2f [-]\n', EFFORT_LIMIT);
                fprintf('  Min / Max observed       : %.5f / %.5f\n', min(max_u_all(valid_u)), max(max_u_all(valid_u)));
                fprintf('  Mean +/- Std             : %.5f +/- %.5f\n', mean(max_u_all(valid_u)), std(max_u_all(valid_u)));
                fprintf('  P(max|u| <= %.2f)        : %.2f %%  -->  %s\n', EFFORT_LIMIT, u_ok, obj.pass_str(u_ok > PASS_FRACTION));

                % Per-axis requirement compliance. wn/xi are extracted from a balanced
                % 2nd-order reduction of the closed loop (see second_order_metrics): these
                % are the requirement-facing metrics and carry the PASS/FAIL gate. wb/os are
                % reported as descriptive input-output metrics only (no gate); they are no
                % longer a reparametrisation of wn/xi.
                ax_tags   = {'lat', 'lon'};
                ax_titles = {'LATERAL (phi0 -> phi)', 'LONGITUDINAL (theta0 -> theta)'};
                ax_pass = [true, true];
                for a = 1:2
                    S = [res5.runs.(ax_tags{a})];
                    wb_all = [S.wb]'; os_all = [S.os]'; wn_all = [S.wn]'; xi_all = [S.xi]'; ts_all = [S.ts]';
                    vwb = isfinite(wb_all); vos = isfinite(os_all); vwn = isfinite(wn_all); vxi = isfinite(xi_all); vts = isfinite(ts_all);
                    wn_ok = sum(wn_all(vwn) >= wn_req)/sum(vwn)*100;
                    xi_ok = sum(xi_all(vxi) >= xi_req)/sum(vxi)*100;

                    fprintf('\n--- %s --- (2nd-order equivalent, balanced reduction)\n', ax_titles{a});
                    fprintf('  Nat. freq. wn [rad/s]    : mean %.4f, min %.4f  (req >= %.2f)  P = %.2f %%  -->  %s\n', ...
                            mean(wn_all(vwn)), min(wn_all(vwn)), wn_req, wn_ok, obj.pass_str(wn_ok > PASS_FRACTION));
                    fprintf('  Damping    xi [-]        : mean %.4f, min %.4f  (req >= %.2f)  P = %.2f %%  -->  %s\n', ...
                            mean(xi_all(vxi)), min(xi_all(vxi)), xi_req, xi_ok, obj.pass_str(xi_ok > PASS_FRACTION));
                    fprintf('  Bandwidth wb [rad/s]     : mean %.4f, min %.4f   (descriptive I/O, ref >= %.4f)\n', ...
                            mean(wb_all(vwb)), min(wb_all(vwb)), wb_req);
                    fprintf('  Overshoot OS [%%]         : mean %.4f, max %.4f   (descriptive I/O, ref <= %.4f)\n', ...
                            mean(os_all(vos)), max(os_all(vos)), os_req);
                    fprintf('  Settling t_s [s]         : mean %.4f, max %.4f   (descriptive only)\n', ...
                            mean(ts_all(vts)), max(ts_all(vts)));
                    ax_pass(a) = (wn_ok > PASS_FRACTION) && (xi_ok > PASS_FRACTION);
                end

                fprintf('\n[Cross-Coupling Peak]\n');
                fprintf('  Max |theta| (phi cmd)    : %.4f deg\n', rad2deg(max(cpl_th_all)));
                fprintf('  Max |phi|   (theta cmd)  : %.4f deg\n', rad2deg(max(cpl_ph_all)));

                all_pass = (u_ok > PASS_FRACTION) && all(ax_pass);
                fprintf('\n  OVERALL MC CHECK         : %s\n', obj.pass_str(all_pass));
            end
        end

        function plot_task1_results(obj)
            % =========================================================
            % PART A: NOMINAL PLANT ANALYSIS (PLANT ANALYSIS)
            % =========================================================

            % 1. PLANT STEP RESPONSE: Nominal Open-Loop (Lateral)
            figure('Name', 'Task 1: Nominal Plant Step Response (Lateral)');
            step(obj.model_lat_nom);
            title('Nominal Open-Loop Step Response: Lateral Dynamics');
            grid on;

            % 2. PLANT STEP RESPONSE: Nominal Open-Loop (Longitudinal)
            figure('Name', 'Task 1: Nominal Plant Step Response (Longitudinal)');
            step(obj.model_lon_nom);
            title('Nominal Open-Loop Step Response: Longitudinal Dynamics');
            grid on;

            % 3. PLANT BODE DIAGRAM: Nominal Open-Loop (Lateral)
            figure('Name', 'Task 1: Nominal Plant Bode (Lateral)');
            bode(obj.model_lat_nom);
            title('Nominal Open-Loop Bode Diagram: Lateral Dynamics');
            grid on;

            % 4. PLANT BODE DIAGRAM: Nominal Open-Loop (Longitudinal)
            figure('Name', 'Task 1: Nominal Plant Bode (Longitudinal)');
            bode(obj.model_lon_nom);
            title('Nominal Open-Loop Bode Diagram: Longitudinal Dynamics');
            grid on;

            % 5. POLE-ZERO MAP: Nominal Open-Loop Plant (Lateral Dynamics)
            figure('Name', 'Task 1: Nominal Pole-Zero Map (Lateral)');
            pzplot(obj.model_lat_nom);
            title('Nominal Open-Loop Pole-Zero Map: Lateral Dynamics');
            grid on;

            % 6. POLE-ZERO MAP: Nominal Open-Loop Plant (Longitudinal Dynamics)
            figure('Name', 'Task 1: Nominal Pole-Zero Map (Longitudinal)');
            pzplot(obj.model_lon_nom);
            title('Nominal Open-Loop Pole-Zero Map: Longitudinal Dynamics');
            grid on;

            % =========================================================
            % PART B: CONTROLLER SYNTHESIS VERIFICATION (CLOSED-LOOP)
            % =========================================================

            % 7. STEP RESPONSE PLOT (Actual vs Target)
            figure('Name', 'Task 1: Closed-Loop Step Responses');
            step(obj.control_lat.F_actual, 'b', obj.control_lon.F_actual, 'r--'); % Actual responses
            hold on;
            
            % Extract ideal target data and plot manually to set LineWidth
            [y_F, t_F] = step(obj.control_lat.F); 
            plot(t_F, y_F, 'k:', 'LineWidth', 1.5); 
            
            title('Closed-Loop Step Responses: Actual vs Ideal Model');
            legend('Lateral Actual (\phi)', 'Longitudinal Actual (\theta)', 'Target Model (F)', 'Location', 'best');
            grid on; hold off;

            % 8. CLOSED-LOOP BODE PLOTS (complementary sensitivity F: Actual vs Target)
            figure('Name', 'Task 1: Bode Plots (Closed-Loop F)');
            bode(obj.control_lat.F_actual, 'b', obj.control_lon.F_actual, 'r--');
            hold on;
            bode(obj.control_lat.F, 'k:');
            title('Closed-Loop Bode Plots (F): Actual vs Target');
            legend('Lateral (Actual)', 'Longitudinal (Actual)', 'Target Model (F)', 'Location', 'best');
            grid on; hold off;

            % 9. CONTROL EFFORT VERIFICATION
            t = linspace(0, 6, 1e4);
            % Doublet Generation (+/- 10 degrees)
            u_deg = 0*(t<=1) + 10*(t>1 & t<=3) - 10*(t>3 & t<=5) + 0*(t>5);
            u_rad = deg2rad(u_deg);
            
            % Simulation
            [y_q_lat, ~] = lsim(obj.control_lat.Q, u_rad, t);
            [y_q_lon, ~] = lsim(obj.control_lon.Q, u_rad, t);

            figure('Name', 'Task 1: Control Effort');
            hold on;
            p1 = plot(t, y_q_lat, 'b', 'LineWidth', 1.2);
            p2 = plot(t, y_q_lon, 'r--', 'LineWidth', 1.2);
            y1 = yline(0.05, 'k-', 'LineWidth', 1.5);
            yline(-0.05, 'k-', 'LineWidth', 1.5, 'HandleVisibility', 'off'); % Hide from legend
            p3 = plot(t, u_rad, 'k:', 'LineWidth', 1.2);
            
            title('Control Effort for 10 deg Doublet');
            xlabel('Time [s]'); ylabel('Control Action (\delta)');
            legend([p1, p2, y1, p3], 'Lateral (\delta_{lat})', 'Longitudinal (\delta_{lon})', 'Limits \pm0.05', 'Doublet Input [rad]', 'Location', 'best');
            grid on; hold off;

            % 10. BODE PLOT: Sensitivity (S) vs 1/Wp
            % After the fmincon weight optimisation the two axes carry DIFFERENT
            % weights, so each S is compared against its OWN limit curve.
            figure('Name', 'Task 1: Nominal Performance (S vs 1/Wp)');
            bodemag(obj.control_lat.S_actual, 'b'); hold on;
            bodemag(obj.control_lon.S_actual, 'r--');
            bodemag(1/obj.control_lat.W_p, 'k');
            bodemag(1/obj.control_lon.W_p, 'k-.');
            title('Actual Sensitivity S(s) vs Inverse Performance Weight 1/W_p(s)');
            legend('S Lateral (Actual)', 'S Longitudinal (Actual)', ...
                   'Limit 1/W_p (Lat)', 'Limit 1/W_p (Lon)', 'Location', 'best');
            grid on; hold off;

            % 11. BODE PLOT: Control Effort (Q) vs 1/Wq
            % Same rationale as plot 10: per-axis limit curves (weights differ).
            figure('Name', 'Task 1: Control Effort Limitation (Q vs 1/Wq)');
            bodemag(obj.control_lat.Q, 'b'); hold on;
            bodemag(obj.control_lon.Q, 'r--');
            bodemag(1/obj.control_lat.W_q, 'k');
            bodemag(1/obj.control_lon.W_q, 'k-.');
            title('Control Sensitivity Q(s) vs Inverse Control Weight 1/W_q(s)');
            legend('Q Lateral', 'Q Longitudinal', ...
                   'Limit 1/W_q (Lat)', 'Limit 1/W_q (Lon)', 'Location', 'best');
            grid on; hold off;

            % 12. STABILITY MARGINS: Loop Function L (Lateral)
            % 'margin' draws the open-loop Bode of L_lat and auto-annotates the gain/phase
            % margins and their crossover frequencies in the figure title.
            figure('Name', 'Task 1: Stability Margins (Lateral Loop L_{lat})');
            margin(obj.control_lat.L_actual);
            grid on;

            % 13. STABILITY MARGINS: Loop Function L (Longitudinal)
            figure('Name', 'Task 1: Stability Margins (Longitudinal Loop L_{lon})');
            margin(obj.control_lon.L_actual);
            grid on;
        end
        
        function plot_task2_results(obj)
            % PLOT_TASK2_RESULTS: Generates robust analysis plots for Task 2
            % passing directly the uss objects to the plotting functions.
            
            % =========================================================
            % --- LATERAL DYNAMICS PLOTS ---
            % =========================================================
            
            % 1. Step Response (Lateral)
            figure('Name', 'Task 2: Uncertain Step Response (Lateral)');
            step(obj.model_lat_unc);
            hold on;
            step(obj.model_lat_nom);
            grid on;
            title('Step Response: Lateral');
            legend('Uncertain model', 'Nominal model', 'Location', 'best');
            
            % 2. Pole-Zero Map (Lateral)
            figure('Name', 'Task 2: Uncertain Pole-Zero Map (Lateral)');
            pzplot(obj.model_lat_unc);
            hold on;
            pzplot(obj.model_lat_nom);
            grid on;
            title('Pole-Zero Map: Lateral');
            legend('Uncertain model', 'Nominal model', 'Location', 'best');
            
            % 3. Bode Diagram (Lateral)
            figure('Name', 'Task 2: Uncertain Bode Diagram (Lateral)');
            bode(obj.model_lat_unc);
            hold on;
            bode(obj.model_lat_nom);
            grid on;
            title('Bode Diagram: Lateral');
            legend('Uncertain model', 'Nominal model', 'Location', 'best');
            
            % =========================================================
            % --- LONGITUDINAL DYNAMICS PLOTS ---
            % =========================================================
            
            % 4. Step Response (Longitudinal)
            figure('Name', 'Task 2: Uncertain Step Response (Longitudinal)');
            step(obj.model_lon_unc);
            hold on;
            step(obj.model_lon_nom);
            grid on;
            title('Step Response: Longitudinal');
            legend('Uncertain model', 'Nominal model', 'Location', 'best');
            
            % 5. Pole-Zero Map (Longitudinal)
            figure('Name', 'Task 2: Uncertain Pole-Zero Map (Longitudinal)');
            pzplot(obj.model_lon_unc);
            hold on;
            pzplot(obj.model_lon_nom);
            grid on;
            title('Pole-Zero Map: Longitudinal');
            legend('Uncertain model', 'Nominal model', 'Location', 'best');
            
            % 6. Bode Diagram (Longitudinal)
            figure('Name', 'Task 2: Uncertain Bode Diagram (Longitudinal)');
            bode(obj.model_lon_unc);
            hold on;
            bode(obj.model_lon_nom);
            grid on;
            title('Bode Diagram: Longitudinal');
            legend('Uncertain model', 'Nominal model', 'Location', 'best');
        end
           
        function obj = analyze_robustness(obj)
            % ANALYZE_ROBUSTNESS: Performs Task 3 robust stability (RS) analysis
            % by extracting the generalized plant P and Delta first, naming the 
            % uncertainty channels, closing the loop to obtain M11, and computing mu.

            omega = logspace(-2, 3, 500); % Frequency grid for mu-analysis

            % =========================================================
            % --- LATERAL ---
            % =========================================================
            % 1. Extract P (open-loop generalized plant) and Delta using lftdata
            [P_lat, Delta_lat, BlkStruct_lat] = lftdata(obj.model_lat_unc);
            
            % 2. Identify the number of uncertainty channels
            n_delta_lat = size(Delta_lat, 1);
            
            % 3. MATLAB leaves uncertainty I/O channels unnamed (''). 
            % We must explicitly name them so 'connect' can route them.
            in_delta_lat = cell(n_delta_lat, 1);
            out_delta_lat = cell(n_delta_lat, 1);
            for k = 1:n_delta_lat
                in_delta_lat{k} = sprintf('w_lat_%d', k);  % Input to P (from Delta)
                out_delta_lat{k} = sprintf('z_lat_%d', k); % Output from P (to Delta)
            end
            % Assign the generated names to the first n_delta channels
            P_lat.InputName(1:n_delta_lat) = in_delta_lat;
            P_lat.OutputName(1:n_delta_lat) = out_delta_lat;

            % 4. Rebuild the Closed-Loop System (M11 block directly)
            SumOuter_lat = sumblk('e_phi = \phi_0 - \phi');
            
            % Add \phi_0 to the inputs to avoid the MATLAB warning
            inputs_lat = [in_delta_lat; {'\phi_0'}]; 
            
            M_temp_lat = connect(P_lat, obj.control_lat.R_rate, obj.control_lat.R_ang, ...
                                 SumOuter_lat, inputs_lat, out_delta_lat);
                                 
            % Extract only the uncertainty-related columns (the M11 block)
            M11_lat = M_temp_lat(:, 1:n_delta_lat);

            % 5a. Sufficient (conservative) RS condition via the Small Gain Theorem.
            % The maximum singular value is an unstructured upper bound on mu
            % (mu <= sigma_max). If max_w sigma_max(M11) < 1 then RS holds, but the test
            % ignores the structure of Delta and is therefore very conservative.
            sv_lat = sigma(M11_lat, omega);   % rows = singular values vs frequency
            max_sv_lat = sv_lat(1, :);        % first row = maximum singular value
            SGT_lat = max(max_sv_lat);
            obj.results.task3.lat.SGT_norm = SGT_lat;

            % 5b. Less-conservative RS via the Structured Singular Value (mu).
            % mussv with the 's' flag optimizes the D-scalings, tightening the upper
            % bound towards the exact (structure-aware) mu.
            M_lat_freq = frd(M11_lat, omega);
            mu_bounds_lat = mussv(M_lat_freq, BlkStruct_lat, 's');

            % Extract the peak of the mu upper bound (absolute value)
            [RS_mu_lat, ~] = max(mu_bounds_lat.ResponseData(1,1,:));

            % Save Data
            obj.results.task3.lat.M = M11_lat;
            obj.results.task3.lat.Delta = Delta_lat;
            obj.results.task3.lat.mu_bounds = mu_bounds_lat;
            obj.results.task3.lat.RS_norm = RS_mu_lat;
            obj.results.task3.lat.omega = omega;

            % =========================================================
            % --- LONGITUDINAL ---
            % =========================================================
            % 1. Extract P (open-loop generalized plant) and Delta using lftdata
            [P_lon, Delta_lon, BlkStruct_lon] = lftdata(obj.model_lon_unc);
            
            % 2. Identify the number of uncertainty channels
            n_delta_lon = size(Delta_lon, 1);
            
            % 3. Name the uncertainty channels for the longitudinal axis
            in_delta_lon = cell(n_delta_lon, 1);
            out_delta_lon = cell(n_delta_lon, 1);
            for k = 1:n_delta_lon
                in_delta_lon{k} = sprintf('w_lon_%d', k);
                out_delta_lon{k} = sprintf('z_lon_%d', k);
            end
            P_lon.InputName(1:n_delta_lon) = in_delta_lon;
            P_lon.OutputName(1:n_delta_lon) = out_delta_lon;

            % 4. Rebuild the Closed-Loop System (M11 block directly)
            SumOuter_lon = sumblk('e_theta = \theta_0 - \theta');
            
            % Add \theta_0 to the inputs to avoid the MATLAB warning
            inputs_lon = [in_delta_lon; {'\theta_0'}];
            
            M_temp_lon = connect(P_lon, obj.control_lon.R_rate, obj.control_lon.R_ang, ...
                                 SumOuter_lon, inputs_lon, out_delta_lon);
                                 
            % Extract only the uncertainty-related columns (the M11 block)
            M11_lon = M_temp_lon(:, 1:n_delta_lon);

            % 5a. Sufficient (conservative) RS condition via the Small Gain Theorem
            % (maximum singular value, mu <= sigma_max).
            sv_lon = sigma(M11_lon, omega);
            max_sv_lon = sv_lon(1, :);
            SGT_lon = max(max_sv_lon);
            obj.results.task3.lon.SGT_norm = SGT_lon;

            % 5b. Less-conservative RS via the Structured Singular Value (mu, D-scaled).
            M_lon_freq = frd(M11_lon, omega);
            mu_bounds_lon = mussv(M_lon_freq, BlkStruct_lon, 's');

            % Extract the peak of the mu upper bound (absolute value)
            [RS_mu_lon, ~] = max(mu_bounds_lon.ResponseData(1,1,:));

            % Save Data
            obj.results.task3.lon.M = M11_lon;
            obj.results.task3.lon.Delta = Delta_lon;
            obj.results.task3.lon.mu_bounds = mu_bounds_lon;
            obj.results.task3.lon.RS_norm = RS_mu_lon;
            obj.results.task3.lon.omega = omega;
        end
        
        function plot_task3_results(obj)
            % PLOT_TASK3_RESULTS: Generates plots for Structured Uncertainty (P-Delta)
            % and Robust Stability (mu) checks in dB scale.
            
            res3_lat = obj.results.task3.lat;
            res3_lon = obj.results.task3.lon;
            
            figure('Name', 'Task 3: Robust Stability (\mu - Analysis)');
            
            % Extract and convert bounds to decibels (dB)
            mu_ub_lat_db = 20 * log10(squeeze(res3_lat.mu_bounds.ResponseData(1,1,:)));
            mu_lb_lat_db = 20 * log10(squeeze(res3_lat.mu_bounds.ResponseData(1,2,:)));
            
            mu_ub_lon_db = 20 * log10(squeeze(res3_lon.mu_bounds.ResponseData(1,1,:)));
            mu_lb_lon_db = 20 * log10(squeeze(res3_lon.mu_bounds.ResponseData(1,2,:)));
            
            % =========================================================
            % --- LATERAL MU-PLOT ---
            % =========================================================
            subplot(2,1,1);
            semilogx(res3_lat.omega, mu_ub_lat_db, 'b', 'LineWidth', 1.5); hold on;
            semilogx(res3_lat.omega, mu_lb_lat_db, 'r--', 'LineWidth', 1.2);
            yline(0, 'k-', 'LineWidth', 1.5, 'Label', 'RS Limit (0 dB)');
            
            title('Robust Stability: Lateral (\mu_\Delta(M(j\omega)) < 0 dB)');
            xlabel('Frequency [rad/s]');
            ylabel('Magnitude [dB]');
            legend('\mu Upper Bound', '\mu Lower Bound', 'Location', 'northwest');
            grid on;
            xlim([10^-1, 10^2]);
            
            % =========================================================
            % --- LONGITUDINAL MU-PLOT ---
            % =========================================================
            subplot(2,1,2);
            semilogx(res3_lon.omega, mu_ub_lon_db, 'b', 'LineWidth', 1.5); hold on;
            semilogx(res3_lon.omega, mu_lb_lon_db, 'r--', 'LineWidth', 1.2);
            yline(0, 'k-', 'LineWidth', 1.5, 'Label', 'RS Limit (0 dB)');
            
            title('Robust Stability: Longitudinal (\mu_\Delta(M(j\omega)) < 0 dB)');
            xlabel('Frequency [rad/s]');
            ylabel('Magnitude [dB]');
            legend('\mu Upper Bound', '\mu Lower Bound', 'Location', 'northwest');
            grid on;
            xlim([10^-1, 10^2]);
        end
                   

        function obj = analyze_coupling_robustness(obj)
            % ANALYZE_COUPLING_ROBUSTNESS: Performs Task 4 robust stability (RS) analysis
            % taking into account the longitudinal/lateral coupling via the rotation matrix.
            % Uses explicit LFT extraction to prevent 'connect' routing failures with uss objects.
            
            omega = logspace(-2, 3, 500); % Frequency grid for mu-analysis
            
            % 1. Define the uncertain coupling parameter (psi)
            psi_max = obj.params.coupling.psi_max_deg;
            psi = ureal('psi', 0, 'Range', deg2rad([-psi_max, psi_max]));
            
             % 2. Build the Coupling Matrix Block
            % To avoid conservatism and preserve the correlation of the single 
            % uncertainty parameter, we use Taylor expansion for 15 deg (0.26 rad):
            % sin(psi) approx psi         (Error ~ 1%)
            % cos(psi) approx 1 - psi^2/2 (Error ~ 0.02%)
            C_matrix = [1 - 0.5*psi^2,  psi; 
                       -psi,            1 - 0.5*psi^2];
      
            Coupling_unc = ss(C_matrix); % This becomes a uss object
            
            % =========================================================
            % 2. EXTRACT GENERALIZED PLANTS (P) & NAME UNCERTAINTY CHANNELS
            % =========================================================
            % We extract P and Delta directly to avoid 'connect' dropping unnamed channels
            
            % --- LATERAL DYNAMICS ---
            [P_lat, Delta_lat, BlkStruct_lat] = lftdata(obj.model_lat_unc);
            n_delta_lat = size(Delta_lat, 1);
            
            in_w_lat = cell(n_delta_lat, 1); out_z_lat = cell(n_delta_lat, 1);
            for k = 1:n_delta_lat
                in_w_lat{k}  = sprintf('w_lat_%d', k);
                out_z_lat{k} = sprintf('z_lat_%d', k);
            end
            P_lat.InputName(1:n_delta_lat) = in_w_lat;
            P_lat.OutputName(1:n_delta_lat) = out_z_lat;
            % Rename external input to match coupling output
            P_lat.InputName{n_delta_lat + 1} = 'u_{lat}'; 
            P_lat.OutputName(n_delta_lat+1:end) = {'p', '\phi'};
            
            % --- LONGITUDINAL DYNAMICS ---
            [P_lon, Delta_lon, BlkStruct_lon] = lftdata(obj.model_lon_unc);
            n_delta_lon = size(Delta_lon, 1);
            
            in_w_lon = cell(n_delta_lon, 1); out_z_lon = cell(n_delta_lon, 1);
            for k = 1:n_delta_lon
                in_w_lon{k}  = sprintf('w_lon_%d', k);
                out_z_lon{k} = sprintf('z_lon_%d', k);
            end
            P_lon.InputName(1:n_delta_lon) = in_w_lon;
            P_lon.OutputName(1:n_delta_lon) = out_z_lon;
            % Rename external input to match coupling output
            P_lon.InputName{n_delta_lon + 1} = 'u_{lon}'; 
            P_lon.OutputName(n_delta_lon+1:end) = {'q', '\theta'};
            
            % --- COUPLING MATRIX ---
            [P_cpl, Delta_cpl, BlkStruct_cpl] = lftdata(Coupling_unc);
            n_delta_cpl = size(Delta_cpl, 1);
            
            in_w_cpl = cell(n_delta_cpl, 1); out_z_cpl = cell(n_delta_cpl, 1);
            for k = 1:n_delta_cpl
                in_w_cpl{k}  = sprintf('w_cpl_%d', k);
                out_z_cpl{k} = sprintf('z_cpl_%d', k);
            end
            P_cpl.InputName(1:n_delta_cpl) = in_w_cpl;
            P_cpl.OutputName(1:n_delta_cpl) = out_z_cpl;
            % Assign explicit external names to the coupling block
            P_cpl.InputName(n_delta_cpl+1:end) = {'\delta_{lon}', '\delta_{lat}'};
            P_cpl.OutputName(n_delta_cpl+1:end) = {'u_{lon}', 'u_{lat}'};
            
            % =========================================================
            % 3. REBUILD THE FULL MIMO CLOSED-LOOP SYSTEM (M11 Block)
            % =========================================================
            SumOuter_lat = sumblk('e_phi = \phi_0 - \phi');
            SumOuter_lon = sumblk('e_theta = \theta_0 - \theta');
            
            % Aggregate all uncertainty I/O channels for the M block
            all_w_inputs = [in_w_lat; in_w_lon; in_w_cpl];
            all_z_outputs = [out_z_lat; out_z_lon; out_z_cpl];
            
            % Combine uncertainty inputs with system reference inputs
            connect_inputs = [all_w_inputs; {'\phi_0'; '\theta_0'}];

            % Append the physical attitude outputs so the partitioned M also exposes the
            % nominal reference-to-output map (the M22 block) for the consistency check.
            connect_outputs = [all_z_outputs; {'\phi'; '\theta'}];

            M_temp = connect(P_lat, P_lon, P_cpl, ...
                             obj.control_lat.R_rate, obj.control_lat.R_ang, ...
                             obj.control_lon.R_rate, obj.control_lon.R_ang, ...
                             SumOuter_lat, SumOuter_lon, ...
                             connect_inputs, connect_outputs);

            % Extract the M11 block (mapping from all 'w' to all 'z').
            % Rows are sliced explicitly because M_temp now carries two extra outputs.
            n_delta_tot = n_delta_lat + n_delta_lon + n_delta_cpl;
            M11_full = M_temp(1:n_delta_tot, 1:n_delta_tot);

            % Assemble the total Delta and Block Structure
            Delta_tot = blkdiag(Delta_lat, Delta_lon, Delta_cpl);
            BlkStruct_tot = [BlkStruct_lat; BlkStruct_lon; BlkStruct_cpl];
            
            % =========================================================
            % 4. CALCULATE ROBUST STABILITY VIA STRUCTURED SINGULAR VALUE
            % =========================================================
            % 4a. Sufficient (conservative) RS condition via the Small Gain Theorem on the
            % full coupled M11. With the repeated/coupled psi uncertainty this unstructured
            % bound is expected to be hugely conservative (>> 1), in contrast with the
            % structured mu below: this gap is precisely what justifies the mu-analysis.
            sv_full = sigma(M11_full, omega);
            max_sv_full = sv_full(1, :);
            SGT_cpl = max(max_sv_full);
            obj.results.task4.SGT_norm = SGT_cpl;

            % 4b. Less-conservative structured RS via the Structured Singular Value (mu).
            M_cpl_freq = frd(M11_full, omega);
            mu_bounds_full = mussv(M_cpl_freq, BlkStruct_tot, 's');

            % Extract the peak of the mu upper bound
            [RS_mu_cpl, ~] = max(mu_bounds_full.ResponseData(1,1,:));

            % =========================================================
            % 5. NOMINAL CLOSED-LOOP CONSISTENCY CHECK (M22 block)
            % =========================================================
            % At nominal (Delta = 0  =>  psi = 0  =>  identity coupling) the loop fully
            % decouples, so the reference-to-output map M22 must equal
            % diag(F_actual_lat, F_actual_lon) with vanishing off-diagonal coupling.
            % Channels are extracted BY NAME to stay immune to the lon-first internal
            % ordering of the coupling block.
            F_lat_cl = M_temp('\phi',   '\phi_0');     % lateral  nominal closed loop
            F_lon_cl = M_temp('\theta', '\theta_0');   % longitudinal nominal closed loop
            cpl_a    = M_temp('\phi',   '\theta_0');   % cross term  (theta_0 -> phi)
            cpl_b    = M_temp('\theta', '\phi_0');     % cross term  (phi_0   -> theta)
            M22_tot  = [F_lat_cl, cpl_a; cpl_b, F_lon_cl];

            % Compare against the Task-1 closed-loop transfer functions F_actual
            M22_err_lat = norm(minreal(tf(F_lat_cl) - tf(obj.control_lat.F_actual)), inf);
            M22_err_lon = norm(minreal(tf(F_lon_cl) - tf(obj.control_lon.F_actual)), inf);
            M22_offdiag = max(norm(cpl_a, inf), norm(cpl_b, inf));
            M22_consistent = (M22_err_lat < 1e-3) && (M22_err_lon < 1e-3) && (M22_offdiag < 1e-3);

            % 6. Save Data
            obj.results.task4.M = M11_full;
            obj.results.task4.Delta = Delta_tot;
            obj.results.task4.mu_bounds = mu_bounds_full;
            obj.results.task4.RS_norm = RS_mu_cpl;
            obj.results.task4.omega = omega;
            obj.results.task4.M22 = M22_tot;
            obj.results.task4.M22_err_lat = M22_err_lat;
            obj.results.task4.M22_err_lon = M22_err_lon;
            obj.results.task4.M22_offdiag = M22_offdiag;
            obj.results.task4.M22_consistent = M22_consistent;
        end

        function plot_task4_results(obj)
            % PLOT_TASK4_RESULTS: Generates plots for the MIMO Coupled Robust Stability 
            % (\mu) check in dB scale (Task 4).
            
            res4 = obj.results.task4;
            
            figure('Name', 'Task 4: Robust Stability with Coupling (\mu - Analysis)');
            
            % Extract and convert bounds to decibels (dB)
            mu_ub_cpl_db = 20 * log10(squeeze(res4.mu_bounds.ResponseData(1,1,:)));
            mu_lb_cpl_db = 20 * log10(squeeze(res4.mu_bounds.ResponseData(1,2,:)));
            
            % Plotting
            semilogx(res4.omega, mu_ub_cpl_db, 'b', 'LineWidth', 1.5); hold on;
            semilogx(res4.omega, mu_lb_cpl_db, 'r--', 'LineWidth', 1.2);
            yline(0, 'k-', 'LineWidth', 1.5, 'Label', 'RS Limit (0 dB)');
            
            title('MIMO Coupled Robust Stability (\mu_\Delta(M(j\omega)) < 0 dB)');
            xlabel('Frequency [rad/s]');
            ylabel('Magnitude [dB]');
            legend('\mu Upper Bound', '\mu Lower Bound', 'Location', 'northwest');
            grid on;
            xlim([10^-1, 10^2]);
        end

        % =================================================================
        % SIMULATE_MONTECARLO  
        % =================================================================
        function obj = simulate_montecarlo(obj)

        % --- Named constants ---
        N_min      = 200;          % minimum samples before the convergence gate is armed
        N_max      = 2000;         % maximum samples
        tol        = 0.005;        % RSEM convergence tolerance on the requirement metrics
        SETTLE_TOL = 0.02;         % 2% settling-time band
        MC_SEED    = 2;           % RNG seed (reproducibility; vary for independent runs)
        T_GRID     = [0, 6, 1000]; % doublet simulation time grid [t0, tend, npts]

        % --- Adaptive sample size: convergence on output-metric statistics ---
        % The loop runs until the Relative Standard Error of the Mean (RSEM) of the
        % requirement-facing metrics {wn, xi} (both axes) and max_u falls below tol.
        rng(MC_SEED, 'twister');
        fprintf('\n--- Adaptive Monte Carlo Simulation (RSEM convergence tol = %.3g) ---\n', tol);

        rng_sample = @(nom, unc3) nom * (1 + (unc3/3/100) * randn);
        psi_max = deg2rad(obj.params.coupling.psi_max_deg);

        % --- Second-order equivalence targets on F(s) from requirements ---
        wb_req = obj.results.task1.lat.wb_req; % From Task 1, bandwidth at -3dB
        os_req = obj.results.task1.lat.os_req; % overshoot

        t_sim = linspace(T_GRID(1), T_GRID(2), T_GRID(3));
        u_rad = deg2rad(0*(t_sim<=1) + 10*(t_sim>1 & t_sim<=3) - 10*(t_sim>3 & t_sim<=5) + 0*(t_sim>5));
        cmd_phi = [u_rad; zeros(size(u_rad))];
        cmd_theta = [zeros(size(u_rad)); u_rad];

        % --- Per-axis metric buffers (lateral phi0->phi, longitudinal theta0->theta) ---
        wb_lat_buf = NaN(N_max,1); ts_lat_buf = NaN(N_max,1); wn_lat_buf = NaN(N_max,1); xi_lat_buf = NaN(N_max,1);
        wb_lon_buf = NaN(N_max,1); ts_lon_buf = NaN(N_max,1); wn_lon_buf = NaN(N_max,1); xi_lon_buf = NaN(N_max,1);
        u_buf    = NaN(N_max,1);   % worst control effort over both axes
        cplT_buf = NaN(N_max,1);   % max |theta| under phi doublet (lon coupling)
        cplP_buf = NaN(N_max,1);   % max |phi|   under theta doublet (lat coupling)
        conv_metric = NaN(N_max,1);

        SumL = sumblk('e_phi   = \phi_0   - \phi');
        SumO = sumblk('e_theta = \theta_0 - \theta');

        h = waitbar(0,'Running adaptive Monte Carlo...'); converged = false; i = 0;
        try
        while i < N_max
            i = i + 1;

            Y_v_i = rng_sample(obj.params.lat.Y_v_nom, obj.params.lat.Y_v_unc); 
            Y_p_i = rng_sample(obj.params.lat.Y_p_nom, obj.params.lat.Y_p_unc);
            L_p_i = rng_sample(obj.params.lat.L_p_nom, obj.params.lat.L_p_unc); 
            Y_d_i = rng_sample(obj.params.lat.Y_d_nom, obj.params.lat.Y_d_unc); 
            L_d_i = rng_sample(obj.params.lat.L_d_nom, obj.params.lat.L_d_unc);
            X_u_i = rng_sample(obj.params.lon.X_u_nom, obj.params.lon.X_u_unc); 
            X_q_i = rng_sample(obj.params.lon.X_q_nom, obj.params.lon.X_q_unc);
            M_q_i = rng_sample(obj.params.lon.M_q_nom, obj.params.lon.M_q_unc); 
            X_d_i = rng_sample(obj.params.lon.X_d_nom, obj.params.lon.X_d_unc); 
            M_d_i = rng_sample(obj.params.lon.M_d_nom, obj.params.lon.M_d_unc);
            psi_i = -psi_max + 2*psi_max*rand;

            sys_lat_i = ss([Y_v_i, Y_p_i, obj.params.g; 0, L_p_i, 0; 0, 1, 0], [Y_d_i; L_d_i; 0],...
                obj.model_lat_nom.C, obj.model_lat_nom.D);
            sys_lat_i.InputName = 'u_lat'; 
            sys_lat_i.OutputName = {'p', '\phi'};
            sys_lon_i = ss([X_u_i, X_q_i, -obj.params.g; 0, M_q_i, 0; 0, 1, 0], [X_d_i; M_d_i; 0],...
                obj.model_lon_nom.C, obj.model_lon_nom.D);
            sys_lon_i.InputName = 'u_lon'; 
            sys_lon_i.OutputName = {'q', '\theta'};

            C_i = ss([cos(psi_i), sin(psi_i); -sin(psi_i), cos(psi_i)]);
            C_i.InputName = {'\delta_{lon}', '\delta_{lat}'}; 
            C_i.OutputName = {'u_lon', 'u_lat'};

            CL_i = connect(obj.control_lat.R_rate, obj.control_lat.R_ang, obj.control_lon.R_rate,...
                           obj.control_lon.R_ang, sys_lat_i, sys_lon_i, C_i, SumL, SumO,...
                           {'\phi_0', '\theta_0'}, {'\phi', '\theta', '\delta_{lat}', '\delta_{lon}'});

            [y_phi, ~]   = lsim(CL_i, cmd_phi,   t_sim);
            [y_theta, ~] = lsim(CL_i, cmd_theta, t_sim);
            
            obj.results.task5.runs(i).y_phi_cmd   = y_phi(:,1:2);
            obj.results.task5.runs(i).u_phi_cmd   = y_phi(:,3:4);
            obj.results.task5.runs(i).y_theta_cmd = y_theta(:,1:2);
            obj.results.task5.runs(i).u_theta_cmd = y_theta(:,3:4);
            
            % --- Control effort (worst over both axes) and cross-coupling peaks ---
            max_u_phi = max(max(abs(y_phi(:,3:4)))); 
            max_u_theta = max(max(abs(y_theta(:,3:4))));
            max_u_i = max(max_u_phi, max_u_theta);
            cpl_theta_i = max(abs(y_phi(:,2)));     % theta coupling, delta_lat command
            cpl_phi_i   = max(abs(y_theta(:,1)));   % phi coupling, delta_lon commanded
            obj.results.task5.runs(i).max_u = max_u_i;
            obj.results.task5.runs(i).max_theta_cpl = cpl_theta_i;
            obj.results.task5.runs(i).max_phi_cpl   = cpl_phi_i;

            % --- Second-order-equivalent metrics for BOTH commanded axes ---
            % Lateral closed loop phi/phi_0 and longitudinal closed loop theta/theta_0.
            mL = obj.second_order_metrics(CL_i('\phi',   '\phi_0'),   t_sim(end), SETTLE_TOL);
            mO = obj.second_order_metrics(CL_i('\theta', '\theta_0'), t_sim(end), SETTLE_TOL);
            obj.results.task5.runs(i).lat = mL;   % .ts .wb .os .xi .wn (lateral)
            obj.results.task5.runs(i).lon = mO;   % .ts .wb .os .xi .wn (longitudinal)

            % --- Running statistics and RSEM convergence gate ---
            wb_lat_buf(i) = mL.wb; ts_lat_buf(i) = mL.ts; wn_lat_buf(i) = mL.wn; xi_lat_buf(i) = mL.xi;
            wb_lon_buf(i) = mO.wb; ts_lon_buf(i) = mO.ts; wn_lon_buf(i) = mO.wn; xi_lon_buf(i) = mO.xi;
            u_buf(i) = max_u_i; cplT_buf(i) = cpl_theta_i; cplP_buf(i) = cpl_phi_i;
            if i >= N_min
                % Gate on the requirement-facing metrics (both axes) + control effort
                G  = [wn_lat_buf(1:i), xi_lat_buf(1:i), wn_lon_buf(1:i), xi_lon_buf(1:i), u_buf(1:i)];
                mu = mean(G,1,'omitnan');
                sd = std(G,0,1,'omitnan');
                conv_metric(i) = max(sd ./ (sqrt(i) * max(abs(mu), eps)));
                if conv_metric(i) <= tol, converged = true; waitbar(1,h); break; end
            end
            waitbar(min(i/N_max,1), h, sprintf('N = %d, max RSEM = %.4g', i, conv_metric(i)));
        end
        catch ME
            close(h); rethrow(ME);
        end
        close(h);

        N_mc = i;
        obj.results.task5.N = N_mc;
        % Requirement targets: (wn,xi) are the gated requirements (balanced 2nd-order equivalent);
        % (wb,os) are stored as descriptive I/O reference values only.
        obj.results.task5.req.wb = wb_req;
        obj.results.task5.req.os = os_req;
        obj.results.task5.req.wn = obj.params.req.omega_n;
        obj.results.task5.req.xi = obj.params.req.xi;
        obj.results.task5.convergence.N_min = N_min;
        obj.results.task5.convergence.N_max = N_max;
        obj.results.task5.convergence.tol = tol;
        obj.results.task5.convergence.converged = converged;
        obj.results.task5.convergence.metric  = conv_metric(1:N_mc);
        % Per-axis convergence buffers (one figure per axis at plot time) + shared/global block
        cnames = {'\omega_b','t_s','\omega_n','\xi'};
        obj.results.task5.convergence.lat.buffers = [wb_lat_buf(1:N_mc), ts_lat_buf(1:N_mc), wn_lat_buf(1:N_mc), xi_lat_buf(1:N_mc)];
        obj.results.task5.convergence.lat.names   = cnames;
        obj.results.task5.convergence.lon.buffers = [wb_lon_buf(1:N_mc), ts_lon_buf(1:N_mc), wn_lon_buf(1:N_mc), xi_lon_buf(1:N_mc)];
        obj.results.task5.convergence.lon.names   = cnames;
        obj.results.task5.convergence.glob.buffers = [u_buf(1:N_mc), cplT_buf(1:N_mc), cplP_buf(1:N_mc)];
        obj.results.task5.convergence.glob.names   = {'max|u|','max|\theta| cpl','max|\phi| cpl'};

        fprintf('Adaptive Monte Carlo selected N = %d samples. Converged: %s. Final max RSEM = %.4g\n', N_mc, string(converged), conv_metric(N_mc));

            % --- Nominal reference (psi = 0, nominal parameters) ---
            obj.results.task5.t = t_sim;

            sys_lat_n = obj.model_lat_nom; 
            sys_lat_n.InputName = 'u_lat';
            sys_lon_n = obj.model_lon_nom; 
            sys_lon_n.InputName = 'u_lon';
            C_nom = ss(eye(2));
            C_nom.InputName  = {'\delta_{lon}', '\delta_{lat}'};
            C_nom.OutputName = {'u_lon', 'u_lat'};

            CL_nom = connect(obj.control_lat.R_rate, obj.control_lat.R_ang, ...
                             obj.control_lon.R_rate, obj.control_lon.R_ang, ...
                             sys_lat_n, sys_lon_n, C_nom, SumL, SumO, ...
                             {'\phi_0', '\theta_0'}, {'\phi', '\theta', '\delta_{lat}', '\delta_{lon}'});
            [y_nom_phi, ~]   = lsim(CL_nom, cmd_phi, t_sim);
            [y_nom_theta, ~] = lsim(CL_nom, cmd_theta, t_sim);

            obj.results.task5.nom.y = y_nom_phi(:, 1:2);
            obj.results.task5.nom.u = y_nom_phi(:, 3:4);
            obj.results.task5.nom.y_phi_cmd = y_nom_phi(:, 1:2);
            obj.results.task5.nom.u_phi_cmd = y_nom_phi(:, 3:4);
            obj.results.task5.nom.y_theta_cmd = y_nom_theta(:, 1:2);
            obj.results.task5.nom.u_theta_cmd = y_nom_theta(:, 3:4);

            fprintf('Monte Carlo completed.\n');
        end

        % =================================================================
        % PLOT_TASK_5_RESULTS  — wn/xi evolution and worst delta
        % =================================================================
        function plot_task5_results(obj)
            if ~isfield(obj.results, 'task5')
                error('Run simulate_montecarlo() first.');
            end

            t    = obj.results.task5.t;
            N    = obj.results.task5.N;
            nomy = obj.results.task5.nom.y;
            nomu = obj.results.task5.nom.u;

            GRAY  = [0.66 0.66 0.66 0.25];   % transparent gray for bundle
            COLB  = [0.15 0.40 0.78];         % blue nominal
            COLR  = [0.78 0.20 0.20];         % red nominal lon

            % Collect per-run data (per axis: lat = phi0->phi, lon = theta0->theta)
            latS = [obj.results.task5.runs.lat];
            lonS = [obj.results.task5.runs.lon];
            axS     = {latS, lonS};
            axName  = {'Lateral (\phi)', 'Longitudinal (\theta)'};
            axCol   = {COLB, COLR};
            convAx  = {obj.results.task5.convergence.lat, obj.results.task5.convergence.lon};
            req     = obj.results.task5.req;            % .wb .os .wn .xi (requirement lines)
            max_u_all = [obj.results.task5.runs.max_u]';
            
            % Local settling time on each doublet transient:
            % t = 1 s:  0 -> +10 deg
            % t = 3 s: +10 -> -10 deg
            % t = 5 s: -10 -> 0 deg
            step_times  = [1 3 5];
            step_amp    = [10 -20 10];
            step_labels = {'0 to +10 deg', '+10 to -10 deg', '-10 to 0 deg'};
            t_window    = 1.0;
            band        = 0.02;
            
            ts_phi_steps   = NaN(N, numel(step_times));
            ts_theta_steps = NaN(N, numel(step_times));
            
            for i = 1:N
                phi_i_deg   = rad2deg(obj.results.task5.runs(i).y_phi_cmd(:,1));
                theta_i_deg = rad2deg(obj.results.task5.runs(i).y_theta_cmd(:,2));
            
                for k = 1:numel(step_times)
                    t0  = step_times(k);
                    idx = (t >= t0) & (t <= t0 + t_window);
                    tau = t(idx) - t0;
            
                    y0_phi = interp1(t, phi_i_deg, t0, 'linear');
                    y_phi_norm = (phi_i_deg(idx) - y0_phi) / step_amp(k);
                    err_phi = abs(y_phi_norm - 1);
                    last_bad_phi = find(err_phi > band, 1, 'last');
            
                    if isempty(last_bad_phi)
                        ts_phi_steps(i,k) = 0;
                    elseif last_bad_phi < numel(tau)
                        ts_phi_steps(i,k) = tau(last_bad_phi + 1);
                    end
            
                    y0_theta = interp1(t, theta_i_deg, t0, 'linear');
                    y_theta_norm = (theta_i_deg(idx) - y0_theta) / step_amp(k);
                    err_theta = abs(y_theta_norm - 1);
                    last_bad_theta = find(err_theta > band, 1, 'last');
            
                    if isempty(last_bad_theta)
                        ts_theta_steps(i,k) = 0;
                    elseif last_bad_theta < numel(tau)
                        ts_theta_steps(i,k) = tau(last_bad_theta + 1);
                    end
                end
            end
            
            combined_ts = [ts_phi_steps ts_theta_steps];
            
            ts_local_all = NaN(N,1);
            for i = 1:N
                finite_i = combined_ts(i, isfinite(combined_ts(i,:)));
                if ~isempty(finite_i)
                    ts_local_all(i) = max(finite_i);
                end
            end
            
            combined_for_max = combined_ts;
            combined_for_max(~isfinite(combined_for_max)) = -Inf;
            [worst_ts_local, lin_idx] = max(combined_for_max(:));
            [idx_worst_ts, col_worst] = ind2sub(size(combined_for_max), lin_idx);
            
            if col_worst <= numel(step_times)
                worst_axis_is_theta = false;
                idx_step_worst = col_worst;
            else
                worst_axis_is_theta = true;
                idx_step_worst = col_worst - numel(step_times);
            end

            % =============================================================
            % FIGURE 1: Attitude tracking for both commanded axes
            % =============================================================
            figure('Name','Task 5: MC Attitude Tracking','NumberTitle','off');
            subplot(2,1,1); hold on; box on; grid on;

            for i = 1:N
                h_mc = plot(t, rad2deg(obj.results.task5.runs(i).y_phi_cmd(:,1)),'Color', GRAY, 'LineWidth', 0.5);
            end
            h_nom = plot(t, rad2deg(obj.results.task5.nom.y_phi_cmd(:,1)),'Color', COLB, 'LineWidth', 2);

            title('Roll Tracking \phi for Roll Doublet \phi_0','Interpreter','tex');
            xlabel('Time [s]');
            ylabel('\phi [deg]');
            ylim([-15 15]);
            legend([h_mc, h_nom], 'MC samples','Nominal','Location','southwest');
            set(gca,'FontSize',10);
            
            subplot(2,1,2); hold on; box on; grid on;
            for i = 1:N
                h_mc = plot(t, rad2deg(obj.results.task5.runs(i).y_theta_cmd(:,2)),'Color', GRAY, 'LineWidth', 0.5);
            end
            h_nom = plot(t, rad2deg(obj.results.task5.nom.y_theta_cmd(:,2)),'Color', COLR, 'LineWidth', 2);

            title('Pitch Tracking \theta for Pitch Doublet \theta_0','Interpreter','tex');
            xlabel('Time [s]');
            ylabel('\theta [deg]');
            ylim([-15 15]);
            legend([h_mc, h_nom], 'MC samples','Nominal','Location','southwest');
            set(gca,'FontSize',10);

            % =============================================================
            % FIGURE 2: Control effort validation for both commanded axes
            % =============================================================
            figure('Name','Task 5: MC Control Effort Requirement','NumberTitle','off');
            
            subplot(2,1,1); hold on; box on; grid on;
            for i = 1:N
                h_mc = plot(t, obj.results.task5.runs(i).u_phi_cmd(:,1),'Color', GRAY, 'LineWidth', 0.5);
            end
            h_nom = plot(t, obj.results.task5.nom.u_phi_cmd(:,1),'Color', COLB, 'LineWidth', 2);

            yline( 0.05,'k-','LineWidth',1.5,'Label','+0.05 limit');
            yline(-0.05,'k-','LineWidth',1.5,'Label','-0.05 limit');

            title('Lateral Control Effort \delta_{lat} for Roll Doublet \phi_0');
            xlabel('Time [s]');
            ylabel('\delta_{lat} [-]');
            legend([h_mc, h_nom], 'MC samples','Nominal','Location','southwest');
            
            subplot(2,1,2); hold on; box on; grid on;
            for i = 1:N
                h_mc = plot(t, obj.results.task5.runs(i).u_theta_cmd(:,2),'Color', GRAY, 'LineWidth', 0.5);
            end
            h_nom = plot(t, obj.results.task5.nom.u_theta_cmd(:,2),'Color', COLR, 'LineWidth', 2);

            yline( 0.05,'k-','LineWidth',1.5,'Label','+0.05 limit');
            yline(-0.05,'k-','LineWidth',1.5,'Label','-0.05 limit');

            title('Longitudinal Control Effort \delta_{lon} for Pitch Doublet \theta_0');
            xlabel('Time [s]');
            ylabel('\delta_{lon} [-]');
            legend([h_mc, h_nom], 'MC samples','Nominal','Location','southwest');

            % =============================================================
            % FIGURE 3: Global histograms (local t_s, control effort) — shared
            % =============================================================
            figure('Name','Task 5: MC Global Distributions','NumberTitle','off');
            ts_ideal = obj.results.task1.lat.step_info_ideal.SettlingTime;

            subplot(1,2,1);
            valid_ts = isfinite(ts_local_all);
            histogram(ts_local_all(valid_ts), 'FaceColor',[0.2 0.6 0.8], 'EdgeColor','w','Normalization','pdf');
            xline(ts_ideal,'r-','LineWidth',1.5,'Label','Ideal t_s');
            title('PDF - Local Settling Time t_s','Interpreter','tex');
            xlabel('Settling Time [s]'); ylabel('Density'); grid on; box on;

            subplot(1,2,2);
            histogram(max_u_all,'FaceColor',[0.8 0.4 0.4],'EdgeColor','w','Normalization','pdf');
            xline(0.05,'r-','LineWidth',1.5,'Label','Limit 0.05');
            title('PDF - Max Control Effort','Interpreter','tex');
            xlabel('max|\delta| [-]'); ylabel('Density'); grid on; box on;

            % =============================================================
            % PER-AXIS DISTRIBUTIONS: wn, xi (requirement) + wb, os (descriptive)
            % wn/xi from the balanced 2nd-order reduction -> smooth ~Gaussian wn,
            % half-Gaussian-like xi. wb/os shown as descriptive input-output metrics.
            % =============================================================
            dist_labs = {'\omega_n [rad/s] (2nd-order eq.)','\xi [-] (2nd-order eq.)','\omega_b [rad/s] (I/O descriptive)','OS [%] (I/O descriptive)'};
            dist_cols = {[0.2 0.5 0.8],[0.6 0.3 0.6],[0.3 0.7 0.3],[0.7 0.5 0.2]};
            for a = 1:2
                S = axS{a};
                dist_data = {[S.wn]', [S.xi]', [S.wb]', [S.os]'};
                dist_reqs = [req.wn, req.xi, req.wb, req.os];
                figure('Name',sprintf('Task 5: Distributions - %s (2nd-order equiv., balanced)', axName{a}),'NumberTitle','off');
                for q = 1:4
                    subplot(2,2,q); hold on; box on; grid on;
                    v = isfinite(dist_data{q}); xq = dist_data{q}(v);
                    histogram(xq, 'FaceColor',dist_cols{q}, 'EdgeColor','w','Normalization','pdf');
                    xline(dist_reqs(q),'r-','LineWidth',1.5,'Label','Req/Ref','LabelVerticalAlignment','bottom');
                    xline(mean(xq),'k--','LineWidth',1.5,'Label',sprintf('Mean = %.3g', mean(xq)));
                    title(sprintf('PDF - %s', dist_labs{q}),'Interpreter','tex');
                    xlabel(dist_labs{q}); ylabel('Density');
                end
                sgtitle(sprintf('%s : wn/xi (2nd-order equivalent, balanced) + wb/os (descriptive)', axName{a}),'Interpreter','tex');
            end

            % =============================================================
            % FIGURE 4: Local settling-time validation per MC sample
            % =============================================================
            valid_ts = isfinite(ts_local_all);
            idx_valid = find(valid_ts);
            
            ts_ideal = obj.results.task1.lat.step_info_ideal.SettlingTime;
            ts_limit = 1.05 * ts_ideal;
            
            if any(valid_ts)
                ts_success_rate = 100 * sum(ts_local_all(valid_ts) <= ts_limit) / sum(valid_ts);
                figure('Name','Task 5: Settling Time Validation','NumberTitle','off');
                subplot(2,1,1); hold on; box on; grid on;
                h_ts = plot(idx_valid, ts_local_all(valid_ts), '.','Color',[0.15 0.40 0.78],'MarkerSize',8,'DisplayName','MC samples');
                h_worst = plot(idx_worst_ts, worst_ts_local, 'rv','MarkerFaceColor','r','MarkerSize',9,'DisplayName',sprintf('Worst local t_s = %.3f s, sample #%d', worst_ts_local, idx_worst_ts));
                yline(ts_ideal, 'k--','LineWidth',1.3,'Label',sprintf('Ideal t_s = %.3f s', ts_ideal));
                yline(ts_limit, 'r-','LineWidth',1.3,'Label',sprintf('Limit 1.05 t_s = %.3f s', ts_limit));
                title(sprintf('Local Settling Time per MC Sample - Success Rate = %.1f%%', ts_success_rate), ...
                      'Interpreter','tex');
                xlabel('Monte Carlo sample index');
                ylabel('Local settling time t_s [s]');
                xlim([1 N]);
                legend([h_ts, h_worst], 'Location','southoutside', 'Orientation','horizontal');
                subplot(2,1,2); hold on; box on; grid on;
                histogram(ts_local_all(valid_ts),'Normalization','pdf','FaceColor',[0.2 0.6 0.8],'EdgeColor','w');
                xline(ts_ideal, 'k--','LineWidth',1.3,'Label','Ideal');
                xline(ts_limit, 'r-','LineWidth',1.3,'Label','Limit');
                title('Local Settling Time Distribution');
                xlabel('Local settling time t_s [s]');
                ylabel('Probability density');
            end

            % =============================================================
            % PER-AXIS PER-SAMPLE: 2nd-order-equivalent wn and xi vs sample index
            % =============================================================
            for a = 1:2
                S = axS{a};
                wn_a = [S.wn]'; xi_a = [S.xi]';
                vwn = isfinite(wn_a); vxi = isfinite(xi_a);
                iwn = find(vwn); ixi = find(vxi);
                figure('Name',sprintf('Task 5: wn and xi per Sample - %s (2nd-order eq.)', axName{a}),'NumberTitle','off');

                subplot(2,1,1); hold on; box on; grid on;
                plot(iwn, wn_a(vwn), '.', 'Color',axCol{a}, 'MarkerSize',6, 'DisplayName','MC samples');
                yline(req.wn, 'r-', 'LineWidth',1.5, 'DisplayName',sprintf('Requirement = %.2f rad/s', req.wn));
                yline(mean(wn_a(vwn)), 'k--', 'LineWidth',1.5, 'DisplayName',sprintf('Mean = %.2f rad/s', mean(wn_a(vwn))));
                [wn_w, lw] = min(wn_a(vwn));
                plot(iwn(lw), wn_w, 'rv','MarkerSize',10,'MarkerFaceColor','r','DisplayName',sprintf('Worst = %.2f rad/s, #%d', wn_w, iwn(lw)));
                title(sprintf('%s : 2nd-order eq. \\omega_n (mean %.2f rad/s)', axName{a}, mean(wn_a(vwn))),'Interpreter','tex');
                xlabel('Sample index'); ylabel('\omega_n [rad/s]'); xlim([1 N]); legend('Location','southoutside','NumColumns',2);

                subplot(2,1,2); hold on; box on; grid on;
                plot(ixi, xi_a(vxi), '.', 'Color',axCol{a}, 'MarkerSize',6, 'DisplayName','MC samples');
                yline(req.xi, 'r-', 'LineWidth',1.5, 'DisplayName',sprintf('Requirement = %.2f', req.xi));
                yline(mean(xi_a(vxi)), 'k--', 'LineWidth',1.5, 'DisplayName',sprintf('Mean = %.3f', mean(xi_a(vxi))));
                [xi_w, lx] = min(xi_a(vxi));
                plot(ixi(lx), xi_w, 'rv','MarkerSize',10,'MarkerFaceColor','r','DisplayName',sprintf('Worst = %.3f, #%d', xi_w, ixi(lx)));
                title(sprintf('%s : 2nd-order eq. \\xi (mean %.3f)', axName{a}, mean(xi_a(vxi))),'Interpreter','tex');
                xlabel('Sample index'); ylabel('\xi [-]'); xlim([1 N]); legend('Location','southoutside','NumColumns',2);
            end

            % =============================================================
            % PER-AXIS CONVERGENCE: running mean (+/-1.96 SEM) and running std
            % (separate figure per axis and per statistic; covers wb, ts, wn, xi)
            % =============================================================
            for a = 1:2
                cvx = convAx{a};
                for cmode = ["mean","std"]
                    figure('Name',sprintf('Task 5: MC Convergence (%s) - %s', cmode, axName{a}),'NumberTitle','off');
                    for m = 1:size(cvx.buffers,2)
                        x = cvx.buffers(:,m); n = (1:numel(x))';
                        rm = arrayfun(@(k) mean(x(1:k),'omitnan'), n);
                        rs = arrayfun(@(k) std(x(1:k),'omitnan'),  n);
                        subplot(2,2,m); hold on; box on; grid on;
                        if cmode == "mean"
                            sem = rs ./ sqrt(n);
                            fill([n; flipud(n)], [rm+1.96*sem; flipud(rm-1.96*sem)], axCol{a}, 'FaceAlpha',0.15, 'EdgeColor','none');
                            plot(n, rm, 'Color',axCol{a}, 'LineWidth',1.5);
                            title(sprintf('Running mean of %s', cvx.names{m}),'Interpreter','tex');
                        else
                            plot(n, rs, 'Color',axCol{a}, 'LineWidth',1.5);
                            title(sprintf('Running std of %s', cvx.names{m}),'Interpreter','tex');
                        end
                        xlabel('Sample index N'); ylabel(cvx.names{m}); xlim([1 numel(x)]);
                    end
                    sgtitle(sprintf('%s : MC convergence (running %s, N = %d)', axName{a}, cmode, N),'Interpreter','tex');
                end
            end

            % =============================================================
            % FIGURE 6: Local transients for roll and pitch settling time
            % =============================================================
            figure('Name','Task 5: Local Settling Time Transients - Roll and Pitch','NumberTitle','off');
            
            ts_ideal_phi = obj.results.task1.lat.step_info_ideal.SettlingTime; ts_ideal_theta = obj.results.task1.lon.step_info_ideal.SettlingTime;
            phi_nom_deg = rad2deg(obj.results.task5.nom.y_phi_cmd(:,1)); theta_nom_deg = rad2deg(obj.results.task5.nom.y_theta_cmd(:,2));
            
            for k = 1:numel(step_times)
                t0 = step_times(k); idx = (t >= t0) & (t <= t0 + t_window); tau = t(idx) - t0;
            
                valid_phi_k = isfinite(ts_phi_steps(:,k));
                idx_phi_k = find(valid_phi_k);
                [worst_phi_ts_k, loc_phi_k] = max(ts_phi_steps(valid_phi_k,k));
                idx_worst_phi_k = idx_phi_k(loc_phi_k);
                valid_theta_k = isfinite(ts_theta_steps(:,k));
                idx_theta_k = find(valid_theta_k);
                [worst_theta_ts_k, loc_theta_k] = max(ts_theta_steps(valid_theta_k,k));
                idx_worst_theta_k = idx_theta_k(loc_theta_k);
            
                subplot(3,2,2*k-1);
                hold on;
                box on;
                grid on;
                phi_worst_deg = rad2deg(obj.results.task5.runs(idx_worst_phi_k).y_phi_cmd(:,1));
                y0_nom_phi = interp1(t, phi_nom_deg, t0, 'linear');
                y0_worst_phi = interp1(t, phi_worst_deg, t0, 'linear');
                phi_nom_norm = (phi_nom_deg(idx) - y0_nom_phi)/step_amp(k);
                phi_worst_norm = (phi_worst_deg(idx) - y0_worst_phi)/step_amp(k);
                plot(tau, phi_nom_norm, 'Color', COLB, 'LineWidth',2.0, 'DisplayName','Nominal \phi');
                plot(tau, phi_worst_norm, 'r-', 'LineWidth',1.8, 'DisplayName',sprintf('Worst \\phi sample #%d', idx_worst_phi_k));
                yline(1.02,'k--','LineWidth',1.0,'DisplayName','2% band');
                yline(0.98,'k--','LineWidth',1.0,'HandleVisibility','off');
                xline(ts_ideal_phi,'k:','LineWidth',1.3,'DisplayName',sprintf('Ideal t_s = %.3f s', ts_ideal_phi));
                xline(worst_phi_ts_k,'r--','LineWidth',1.4,'DisplayName',sprintf('Worst t_s = %.3f s', worst_phi_ts_k));
                title(sprintf('\\phi transient: %s', step_labels{k}), 'Interpreter','tex');
                xlabel('Local time [s]'); ylabel('Normalized \phi [-]');
                ylim([0 1.18]); xlim([0 t_window]); legend('Location','southeast');
            
                subplot(3,2,2*k);
                hold on;
                box on;
                grid on;
                theta_worst_deg = rad2deg(obj.results.task5.runs(idx_worst_theta_k).y_theta_cmd(:,2));
                y0_nom_theta = interp1(t, theta_nom_deg, t0, 'linear');
                y0_worst_theta = interp1(t, theta_worst_deg, t0, 'linear');
                theta_nom_norm = (theta_nom_deg(idx) - y0_nom_theta)/step_amp(k);
                theta_worst_norm = (theta_worst_deg(idx) - y0_worst_theta)/step_amp(k);
                plot(tau, theta_nom_norm, 'Color', COLR, 'LineWidth',2.0, 'DisplayName','Nominal \theta');
                plot(tau, theta_worst_norm, 'r-', 'LineWidth',1.8, 'DisplayName',sprintf('Worst \\theta sample #%d', idx_worst_theta_k));
                yline(1.02,'k--','LineWidth',1.0,'DisplayName','2% band');
                yline(0.98,'k--','LineWidth',1.0,'HandleVisibility','off');
                xline(ts_ideal_theta,'k:','LineWidth',1.3,'DisplayName',sprintf('Ideal t_s = %.3f s', ts_ideal_theta));
                xline(worst_theta_ts_k,'r--','LineWidth',1.4,'DisplayName',sprintf('Worst t_s = %.3f s', worst_theta_ts_k));
                title(sprintf('\\theta transient: %s', step_labels{k}), 'Interpreter','tex');
                xlabel('Local time [s]'); ylabel('Normalized \theta [-]'); ylim([0 1.18]);
                xlim([0 t_window]); legend('Location','southeast');
            end

            % =============================================================
            % CROSS-COUPLING: off-diagonal responses (phi excited by a theta
            % doublet, theta excited by a phi doublet) — pure coupling effects.
            % =============================================================
            figure('Name','Task 5: Cross-Coupling','NumberTitle','off');

            subplot(2,2,1); hold on; box on; grid on;
            for i = 1:N
                h_mc = plot(t, rad2deg(obj.results.task5.runs(i).y_theta_cmd(:,1)), 'Color', GRAY, 'LineWidth',0.5);
            end
            h_nom = plot(t, rad2deg(obj.results.task5.nom.y_theta_cmd(:,1)), 'Color', COLB, 'LineWidth',2);
            title('Coupling on \phi for a pitch doublet \theta_0','Interpreter','tex');
            xlabel('Time [s]'); ylabel('\phi [deg]'); legend([h_mc, h_nom], 'MC samples','Nominal','Location','best');

            subplot(2,2,3); hold on; box on; grid on;
            for i = 1:N
                h_mc = plot(t, rad2deg(obj.results.task5.runs(i).y_phi_cmd(:,2)), 'Color', GRAY, 'LineWidth',0.5);
            end
            h_nom = plot(t, rad2deg(obj.results.task5.nom.y_phi_cmd(:,2)), 'Color', COLR, 'LineWidth',2);
            title('Coupling on \theta for a roll doublet \phi_0','Interpreter','tex');
            xlabel('Time [s]'); ylabel('\theta [deg]'); legend([h_mc, h_nom], 'MC samples','Nominal','Location','best');

            cpl_ph_deg = rad2deg([obj.results.task5.runs.max_phi_cpl]');    % peak |phi| under theta cmd
            cpl_th_deg = rad2deg([obj.results.task5.runs.max_theta_cpl]');  % peak |theta| under phi cmd
            subplot(2,2,2); histogram(cpl_ph_deg,'FaceColor',[0.3 0.5 0.8],'EdgeColor','w','Normalization','pdf');
            title('PDF - peak |\phi| coupling (\theta cmd)','Interpreter','tex'); xlabel('max|\phi| [deg]'); ylabel('Density'); grid on; box on;
            subplot(2,2,4); histogram(cpl_th_deg,'FaceColor',[0.8 0.5 0.3],'EdgeColor','w','Normalization','pdf');
            title('PDF - peak |\theta| coupling (\phi cmd)','Interpreter','tex'); xlabel('max|\theta| [deg]'); ylabel('Density'); grid on; box on;
            sgtitle('Cross-axis coupling under single-axis doublets','Interpreter','tex');
        end
    end
    methods (Access = private)

        function s = pass_str(~, cond)
            if cond
                s = 'PASSED';
            else
                s = '*** FAILED ***';
            end
        end

        % Helper to format a boolean as a custom true/false label
        function s = bool_str(~, cond, true_str, false_str)
            if cond
                s = true_str;
            else
                s = false_str;
            end
        end

        % -----------------------------------------------------------------
        % SECOND_ORDER_METRICS: identify a 2nd-order-EQUIVALENT model of a SISO
        % closed loop F(s) via BALANCED (Hankel) reduction, and read its natural
        % frequency / damping with damp. Returns m.ts (settling, descriptive),
        % m.wb (bandwidth, descriptive), m.os (overshoot, descriptive), and the
        % requirement-facing equivalent m.wn, m.xi.
        %
        % WHY balanced reduction: A balanced
        % 2nd-order reduction is a single, smooth, continuous function of each
        % sample -> unimodal PDFs (Gaussian-like wn, half-Gaussian-like xi).
        %
        % IMPORTANT: the closed loop carries a slow pole/zero NEAR-CANCELLATION
        % (~ -8e-4, the trim/integral mode) whose Hankel singular value is NOT
        % negligible; raw reducespec/balred would keep it and return garbage
        % (e.g. wn ~ 4, xi = 1). We therefore minreal the near-cancellation away
        % first (relative tol 1e-3; the cancellation gap is ~1e-4 while genuine
        % dynamics live at O(1-50) rad/s). The 'false' 3rd argument silences
        % minreal inside the Monte Carlo loop.
        % -----------------------------------------------------------------
        function m = second_order_metrics(~, F, t_end, settle_tol)
            SI = stepinfo(F, 'SettlingTimeThreshold', settle_tol);

            % Settling time (kept descriptive; clamped to the simulation horizon)
            m.ts = SI.SettlingTime;
            if ~isfinite(m.ts) || m.ts >= t_end, m.ts = t_end; end

            % Actual closed-loop bandwidth and overshoot (descriptive I/O metrics)
            m.wb = bandwidth(F);   if ~isfinite(m.wb), m.wb = 0;   end
            m.os = SI.Overshoot;   if ~isfinite(m.os), m.os = Inf; end

            % Equivalent wn, xi via balanced 2nd-order reduction, read from the
            % reduced model's DENOMINATOR  den = [1, 2*xi*wn, wn^2]. Using the
            % characteristic polynomial (not per-pole damping) makes xi a CONTINUOUS
            % function through the critically-damped boundary: xi<1 underdamped,
            % xi>1 overdamped. This avoids an artificial atom at xi=1 that a hard cap
            % would create for every overdamped sample; xi stays positive throughout.
            Fm = minreal(ss(F), 1e-3, false);   % drop slow pole/zero near-cancellation (silent)
            R  = reducespec(Fm, 'balanced');    % balanced truncation by Hankel singular values
            F2 = getrom(R, Order = 2);          % best 2nd-order equivalent model
            [~, den] = tfdata(tf(F2), 'v');     % equivalent characteristic polynomial
            
            if numel(den) >= 3 && den(1) ~= 0 && den(3) > 0
                den  = den / den(1);            % monic
                m.wn = sqrt(den(3));            % natural frequency  = sqrt(prod of poles)
                m.xi = max(den(2) / (2*m.wn), 0);  % damping (continuous through 1, positive)
            else                                % degenerate (order < 2) fallback
                p2 = pole(F2);
                if isempty(p2), m.wn = m.wb; else, m.wn = abs(p2(1)); end
                m.xi = 1;
            end
        end

                function ctrl_data = tune_axis(obj, sys_nom, ang_name, rate_name, cmd_name, tune_opts)
            % TUNE_AXIS: Helper method for generic axis synthesis
            
            s = tf('s');
            omega_n = obj.params.req.omega_n;
            xi_req  = obj.params.req.xi;

            % 1. Controllers Definition (P - PID Cascade)
            R_ang = tunablePID(['R_' ang_name(2:end)], 'P');
            R_ang.u = ['e_' ang_name(2:end)];
            R_ang.y = [rate_name '_0'];
            
            % PI-D Architecture: derivative acts only on feedback (c=0, b=1)
            R_rate = tunablePID2(['R_' rate_name], 'PID');
            R_rate.c.Value = 0; R_rate.c.Free = false;
            R_rate.b.Value = 1; R_rate.b.Free = false;
            R_rate.Tf.Value = 0.02; R_rate.Tf.Free = false;
            R_rate.u = {[rate_name '_0'], rate_name};
            R_rate.y = {cmd_name};
            
            % Outer Summation Node
            SumOuter = sumblk(sprintf('e_%s = %s_0 - %s', ang_name(2:end), ang_name, ang_name));
            
            F_2 = omega_n^2 / (s^2 + 2*s*xi_req*omega_n + omega_n^2);
            S_2 = 1 - F_2;
            
            % 2. Performance and Control Effort Weights
            omega_b = omega_n * tune_opts.wb_wn_ratio; 
            M = tune_opts.M;
            A = tune_opts.A; 
            W_p = (s/M + omega_b)/(s + A*omega_b);
            W_p.u = ['e_' ang_name(2:end)];
            W_p.y = 'z_1';

            % Control effort weight set exactly to the project requirement (0.05)
            target_effort_req = 0.05; 
            k = tune_opts.k;
            alpha = k*deg2rad(20) / target_effort_req; 
            w_tau = tune_opts.w_tau;
            W_q = alpha*(s + w_tau*1e-3)/(s + w_tau);
            W_q.u = cmd_name;
            W_q.y = 'z_2';
            
     
            % 3. Synthesis Execution
            CL0 = connect(R_rate, R_ang, sys_nom, SumOuter, W_p, W_q, ...
                [ang_name '_0'], {'z_1', 'z_2'}, {cmd_name, ['e_' ang_name(2:end)], ang_name}); 
            
            opt = hinfstructOptions('Display', 'off', 'RandomStart', 10);
            [CL_tuned, gamma, ~] = hinfstruct(CL0, opt);
            
            % Data Saving
            ctrl_data.CL_tuned = CL_tuned;
            ctrl_data.gamma = gamma;
            ctrl_data.F = F_2;
            
            % Save Sensitivity and Open-Loop functions for robustness analysis
            ctrl_data.S = S_2;
            ctrl_data.L = (1 - ctrl_data.S) / ctrl_data.S;
            ctrl_data.Q = getIOTransfer(CL_tuned, [ang_name '_0'], cmd_name);
            % Extract the actual response from reference to output for comparison
            ctrl_data.F_actual = getIOTransfer(CL_tuned, [ang_name '_0'], ang_name);
            ctrl_data.S_actual = getIOTransfer(CL_tuned, [ang_name '_0'], ['e_' ang_name(2:end)]);
            ctrl_data.L_actual = (1 - ctrl_data.S_actual) / ctrl_data.S_actual;
            % Save synthesis weights for plotting
            ctrl_data.W_p = W_p;
            ctrl_data.W_q = W_q;
            % Export tuned controller blocks for robust P-Delta analysis
            ctrl_data.R_ang = getBlockValue(CL_tuned, R_ang.Name);
            ctrl_data.R_rate = getBlockValue(CL_tuned, R_rate.Name);
            
            % RESTORE THE I/O NAMES FOR THE ROBUSTNESS CONNECT CALL
            ctrl_data.R_ang.InputName = R_ang.InputName;
            ctrl_data.R_ang.OutputName = R_ang.OutputName;
            
            ctrl_data.R_rate.InputName = R_rate.InputName;
            ctrl_data.R_rate.OutputName = R_rate.OutputName;
        end
    end
end