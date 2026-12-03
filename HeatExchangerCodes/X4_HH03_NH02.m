clc; clear all;

%% -------------------- Cp COEFFICIENTS --------------------
% Cp/R = A + B*T + C*T^2 + D/T^2
% (Values below are the standard Smith/Van Ness/Abbott table values.


coeffs_H2   = {3.249,     0.422E-3,  0,        0.083E+5};
coeffs_N2   = {3.280,     0.593E-3,  0,        0.040E+5};
coeffs_CO   = {3.376,     0.557E-3,  0,       -0.031E+5};
coeffs_H2O  = {3.470,     1.450E-3,  0,        0.121E+5};
coeffs_CH4  = {1.702,     9.081E-3, -2.164E-6, 0};
coeffs_O2   = {3.639, 0.506E-3, 0, -0.227E+5};

R_val = 8.314;       % J/mol-K


%% -------------------- FLOW RATES (kmol/day) -------------------

% COLD STREAM: N_ST08 -> N_ST09  (nitrogen duty, -170 degC -> 27 degC)
n_N2_cold   = 1470.5882;   %  kmol/day
n_O2_cold   = 0.39099;

% HOT STREAM: H_ST09 -> H_ST10  (hydrogen product, 260 degC -> T degC)
n_H2_hot    = 4411.7646;   % <-- FILL IN, kmol/day

n_CO_hot    = 0;     
n_H2O_hot   = 0;    
n_CH4_hot   = 0;     


%% -------------------- TEMPERATURES --------------------

% N_ST08 -> N_ST09 (cold side) -- both fixed
T_cold_in  = -170 + 273.15;      % K
T_cold_out =   27 + 273.15;      % K

% H_ST09 -> H_ST10 (hot side) -- inlet fixed, OUTLET UNKNOWN
% (the N2 duty is not enough to cool H2 all the way to 27 degC, so
% T_hot_out is solved from the energy balance below, not assumed)
T_hot_in   =  260 + 273.15;      % K


%% -------------------- COLD-SIDE HEAT DUTY --------------------
% Sensible heat gained by N2 
Q_N2_cold = n_N2_cold * H_change(T_cold_in,T_cold_out,coeffs_N2{:},R_val);
Q_O2_cold = n_O2_cold * H_change(T_cold_in,T_cold_out, coeffs_O2{:}, R_val);
Q_cold = Q_N2_cold + Q_O2_cold;   


%% -------------------- HOT-SIDE ENERGY BALANCE --------------------
% The cold (N2) side duty is fixed by its own fixed inlet/outlet temps.
% The hot (H2 + residuals) stream must lose exactly Q_cold, i.e.
%   Q_hot + Q_cold = 0
% Since Q_cold (N2 duty) may not be enough to cool H2 down to 27 degC,
% T_hot_out is solved for, not assumed. Search bracket is set wide
% (just above cold inlet up to hot inlet); narrow it if fzero fails to
% bracket a root once real flow/composition values are filled in.

energy_balance = @(T_hot_out) ...
      n_H2_hot  * H_change(T_hot_in,T_hot_out,coeffs_H2{:}, R_val) ...
    + n_CO_hot  * H_change(T_hot_in,T_hot_out,coeffs_CO{:}, R_val) ...
    + n_H2O_hot * H_change(T_hot_in,T_hot_out,coeffs_H2O{:},R_val) ...
    + n_CH4_hot * H_change(T_hot_in,T_hot_out,coeffs_CH4{:},R_val) ...
    + Q_cold;

T_bracket_lo = T_cold_in + 0.1;   % K, just above cold inlet (pinch limit)
T_bracket_hi = T_hot_in;          % K, cannot exceed its own inlet

T_hot_out = fzero(energy_balance,[T_bracket_lo, T_bracket_hi]);


%% -------------------- HOT-SIDE HEAT DUTY (at solved T_hot_out) ------

Q_H2_hot  = n_H2_hot  * H_change(T_hot_in,T_hot_out,coeffs_H2{:}, R_val);
Q_CO_hot  = n_CO_hot  * H_change(T_hot_in,T_hot_out,coeffs_CO{:}, R_val);
Q_H2O_hot = n_H2O_hot * H_change(T_hot_in,T_hot_out,coeffs_H2O{:},R_val);
Q_CH4_hot = n_CH4_hot * H_change(T_hot_in,T_hot_out,coeffs_CH4{:},R_val);

Q_hot = Q_H2_hot + Q_CO_hot + Q_H2O_hot + Q_CH4_hot;


%% -------------------- DISPLAY RESULTS --------------------

fprintf('---------------------------------------------\n');
fprintf('HEAT EXCHANGER: N_ST08-09 <-> H_ST09-10 (N_H02)\n');
fprintf('---------------------------------------------\n');

fprintf('Cold stream: N_ST08 -> N_ST09\n');
fprintf('Cold inlet:  %f degC\n', T_cold_in  - 273.15);
fprintf('Cold outlet: %f degC\n', T_cold_out - 273.15);
fprintf('Heat gained by N2: %E kJ/day\n', Q_N2_cold);
fprintf('TOTAL COLD-SIDE DUTY: %E kJ/day\n', Q_cold);

fprintf('\nHot stream: H_ST09 -> H_ST10\n');
fprintf('Hot inlet:   %f degC\n', T_hot_in  - 273.15);
fprintf('Hot outlet:  %f degC\n', T_hot_out - 273.15);
fprintf('Heat lost by H2:  %E kJ/day\n', Q_H2_hot);
fprintf('Heat lost by CO:  %E kJ/day\n', Q_CO_hot);
fprintf('Heat lost by H2O: %E kJ/day\n', Q_H2O_hot);
fprintf('Heat lost by CH4: %E kJ/day\n', Q_CH4_hot);
fprintf('TOTAL HOT-SIDE DUTY: %E kJ/day\n', Q_hot);

fprintf('\nEnergy balance check (Q_hot + Q_cold, should be ~0):\n');
fprintf('  Imbalance: %E kJ/day\n', Q_hot + Q_cold);


%% ----------- FUNCTION: ENTHALPY CHANGE BY Cp INTEGRAL -----------

function delta_H = H_change(T1,T2,A,B,C,D,R_val)

    % Cp/R = A + B*T + C*T^2 + D/T^2
    % Integral of Cp from T1 to T2

    H_R_T2 = A*T2 + B*T2^2/2 + C*T2^3/3 - D/T2;
    H_R_T1 = A*T1 + B*T1^2/2 + C*T1^3/3 - D/T1;

    delta_H_over_R = H_R_T2 - H_R_T1;

    % Result is J/mol
    delta_H = delta_H_over_R * R_val;

end


%% -------------------- AREA ESTIMATE (LMTD METHOD) --------------------

% Use the cold-side duty as the design duty (should equal Q_hot in
% magnitude once compositions/flows are finalized
Q_design_kJ_day = (Q_cold-Q_hot)/2;               % <-- switch to -Q_hot or average if preferred

% <<< FILL IN: pick U0 based on exchanger type >>>
% Typical starting values (W/m2-K), gas-gas / cryogenic service:
%   Shell-and-tube, gas-gas:           15 - 40
%   Double-pipe, gas-gas:              15 - 50 (better for small duties,
%                                       high pressure, close temp approach)
% Cryogenic N2 (-170 degC) duty like this one commonly favors a
% double-pipe or brazed-aluminum plate-fin design for compactness and
% good performance at low temperature differences; shell-and-tube is
% simpler/cheaper if the required area is large and pressure drop

U0 = 30;   %  W/m2-K

% Convert heat duty from kJ/day to W
Q_W = Q_design_kJ_day * 1000/86400;

% Counter-current temperature differences
% Cold and hot streams are counter-current: hot inlet paired with cold
% outlet, hot outlet paired with cold inlet.
DT1 = (T_hot_in  - 273.15) - (T_cold_out - 273.15);
DT2 = (T_hot_out - 273.15) - (T_cold_in  - 273.15);

% Log-mean temperature difference
DT_lm = (DT2 - DT1)/log(DT2/DT1);

% Required heat-transfer area
A_required = Q_W/(U0*DT_lm);

fprintf('\n---------------------------------------------\n');
fprintf('AREA ESTIMATE\n');
fprintf('---------------------------------------------\n');

fprintf('Heat duty:          %.2f kW\n', Q_W/1000);
fprintf('DT1:                %.2f K\n', DT1);
fprintf('DT2:                %.2f K\n', DT2);
fprintf('LMTD:               %.2f K\n', DT_lm);
fprintf('Assumed U0:         %.2f W/m2-K\n', U0);
fprintf('Required area:      %.2f m2\n', A_required);