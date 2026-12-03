clc; clear all;

%% -------------------- Cp COEFFICIENTS --------------------
% Cp/R = A + B*T + C*T^2 + D/T^2

coeffs_H2   = {3.249,     0.422E-3,  0,          0.083E+5};
coeffs_CO   = {3.376,     0.557E-3,  0,         -0.031E+5};
coeffs_H2O  = {3.470,     1.450E-3,  0,          0.121E+5};
coeffs_N2   = {3.280,     0.593E-3,  0,          0.040E+5};
coeffs_NH3  = {4.200,     2.0E-3,   0,           0};

R_val = 8.314;       % J/mol-K


%% -------------------- FLOW RATES --------------------

% HOT STREAM
n_H2_hot  = 3308.823;
n_CO_hot  = 1102.9412;
n_H2O_hot = 1102.9412;

% COLD STREAM A_ST09
n_N2_cold  = 5882.353;
n_H2_cold  = 17647.058;
n_NH3_cold = 2.944;


%% -------------------- TEMPERATURES --------------------

% Hot stream entering this exchanger
T_hot_in = 778.333691 + 273.15;    % K

% Cold stream: A_ST09
T_cold_in  = 400 + 273.15;        % K
T_cold_out = 450 + 273.15;        % K


%% -------------------- COLD-SIDE HEAT DUTY --------------------
% Heat required to raise A_ST09 from 400 -> 450 degC

Q_N2 = n_N2_cold * ...
       H_change(T_cold_in,T_cold_out,...
                coeffs_N2{:},R_val);

Q_H2 = n_H2_cold * ...
       H_change(T_cold_in,T_cold_out,...
                coeffs_H2{:},R_val);

Q_NH3 = n_NH3_cold * ...
        H_change(T_cold_in,T_cold_out,...
                 coeffs_NH3{:},R_val);

Q_cold = Q_N2 + Q_H2 + Q_NH3;


%% -------------------- HOT-SIDE ENERGY BALANCE --------------------
% Hot stream loses exactly the heat gained by the cold stream.
%
% Q_H2 + Q_CO + Q_H2O + Q_cold = 0

energy_balance = @(T_hot_out) n_H2_hot * H_change(T_hot_in,T_hot_out, coeffs_H2{:},R_val)... 
    + n_CO_hot * H_change(T_hot_in,T_hot_out, coeffs_CO{:},R_val) ...
    + n_H2O_hot * H_change(T_hot_in,T_hot_out, coeffs_H2O{:},R_val) ...
    + Q_cold;


%% -------------------- SOLVE FOR HOT OUTLET TEMPERATURE --------------------

T_hot_out = fzero(energy_balance,[273.15 T_hot_in]);


%% -------------------- HOT-SIDE DUTIES --------------------

Q_H2_hot = n_H2_hot * ...
           H_change(T_hot_in,T_hot_out,...
                    coeffs_H2{:},R_val);

Q_CO_hot = n_CO_hot * ...
           H_change(T_hot_in,T_hot_out,...
                    coeffs_CO{:},R_val);

Q_H2O_hot = n_H2O_hot * ...
            H_change(T_hot_in,T_hot_out,...
                     coeffs_H2O{:},R_val);

Q_hot = Q_H2_hot + Q_CO_hot + Q_H2O_hot;


%% -------------------- RESULTS --------------------

fprintf('---------------------------------------------\n');
fprintf('FINAL-STAGE HEAT EXCHANGER\n');
fprintf('---------------------------------------------\n');

fprintf('Cold stream: A_ST09\n');
fprintf('Cold inlet:  %.2f degC\n', T_cold_in - 273.15);
fprintf('Cold outlet: %.2f degC\n', T_cold_out - 273.15);

fprintf('\nHeat gained by N2:  %E kJ/day\n', Q_N2);
fprintf('Heat gained by H2:  %E kJ/day\n', Q_H2);
fprintf('Heat gained by NH3: %E kJ/day\n', Q_NH3);

fprintf('TOTAL HEAT DUTY:    %E kJ/day\n', Q_cold);
fprintf('                     %.2f kW\n', Q_cold/86400);

fprintf('\nHot stream:\n');
fprintf('Hot inlet:  %.5f degC\n', T_hot_in - 273.15);
fprintf('Hot outlet: %.5f degC\n', T_hot_out - 273.15);

fprintf('\nHeat lost by H2:  %E kJ/day\n', Q_H2_hot);
fprintf('Heat lost by CO:  %E kJ/day\n', Q_CO_hot);
fprintf('Heat lost by H2O: %E kJ/day\n', Q_H2O_hot);

fprintf('TOTAL HOT DUTY:   %E kJ/day\n', Q_hot);


%% ----------- FUNCTION: ENTHALPY CHANGE BY Cp INTEGRAL -----------

function delta_H = H_change(T1,T2,A,B,C,D,R_val)

    % Cp/R = A + B*T + C*T^2 + D/T^2

    H_R_T2 = A*T2 + B*T2^2/2 + C*T2^3/3 - D/T2;

    H_R_T1 = A*T1 + B*T1^2/2 + C*T1^3/3 - D/T1;

    delta_H_over_R = H_R_T2 - H_R_T1;

    % J/mol
    delta_H = delta_H_over_R * R_val;

end

%% Heat exchanger area calculation

% Overall heat-transfer coefficient
U0 = 30;                 % W/m^2-K

% Temperature differences for counter-current flow
DT1 = T_hot_in - T_cold_out;
DT2 = T_hot_out - T_cold_in;

% LMTD
LMTD = (DT1 - DT2)/log(DT1/DT2);

% Heat duty in W
Q_W = Q_cold * 1000/86400;

% Heat-transfer area
Area = Q_W/(U0*LMTD);

fprintf('Hot outlet temperature = %.2f deg C\n', T_hot_out-273.15);
fprintf('Cold-side heat duty = %.2f kW\n', Q_W/1000);
fprintf('DT1 = %.2f K\n', DT1);
fprintf('DT2 = %.2f K\n', DT2);
fprintf('LMTD = %.2f K\n', LMTD);
fprintf('Heat-transfer area = %.2f m^2\n', Area);