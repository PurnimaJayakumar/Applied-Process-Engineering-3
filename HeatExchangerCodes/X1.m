clc; clear all;

%% -------------------- Cp COEFFICIENTS --------------------
% Cp/R = A + B*T + C*T^2 + D/T^2

coeffs_H2   = {3.249,     0.422E-3,  0,        0.083E+5};
coeffs_CO   = {3.376,     0.557E-3,  0,       -0.031E+5};
coeffs_H2O  = {3.470,     1.450E-3,  0,        0.121E+5};
coeffs_CH4  = {1.702,     9.081E-3, -2.164E-6, 0};

R_val = 8.314;       % J/mol-K


%% -------------------- FLOW RATES --------------------
% kmol/day

% COLD STREAM: H_ST04 -> H_ST05
n_H2O_cold = 2205.8823;
n_CH4_cold = 1102.9412;

% HOT STREAM: H_ST06 -> H_ST07
n_H2_hot  = 3308.823;
n_CO_hot  = 1102.9412;
n_H2O_hot = 1102.9412;


%% -------------------- TEMPERATURES --------------------

% H_ST04 -> H_ST05
T_cold_in  = 400 + 273.15;       % K
T_cold_out = 550 + 273.15;       % K

% H_ST06 -> H_ST07
T_hot_in = 900 + 273.15;         % K


%% -------------------- COLD-SIDE HEAT DUTY --------------------
% Calculate sensible heat gained by H2O and CH4

Q_H2O_cold = n_H2O_cold *H_change(T_cold_in,T_cold_out,coeffs_H2O{:},R_val);

Q_CH4_cold = n_CH4_cold * H_change(T_cold_in,T_cold_out,coeffs_CH4{:},R_val);

Q_cold = Q_H2O_cold + Q_CH4_cold;


%% -------------------- HOT-SIDE ENERGY BALANCE --------------------
% The hot stream must lose exactly Q_cold.
%
% Therefore:
%
% Q_hot = Q_H2 + Q_CO + Q_H2O
%
% and we find T_hot_out such that:
%
% Q_hot + Q_cold = 0


energy_balance = @(T_hot_out) n_H2_hot * H_change(T_hot_in,T_hot_out,coeffs_H2{:},R_val)...
    + n_CO_hot * H_change(T_hot_in,T_hot_out,coeffs_CO{:},R_val)...
    + n_H2O_hot * H_change(T_hot_in,T_hot_out,coeffs_H2O{:},R_val) + Q_cold;


%% -------------------- SOLVE FOR H_ST07 TEMPERATURE --------------------
% Temperature must lie between 350 and 900 degC.

T_hot_out = fzero(energy_balance,[350+273.15, 900+273.15]);


%% -------------------- HOT-SIDE HEAT DUTY --------------------

Q_H2_hot = n_H2_hot * ...
    H_change(T_hot_in,T_hot_out,coeffs_H2{:},R_val);

Q_CO_hot = n_CO_hot * ...
    H_change(T_hot_in,T_hot_out,coeffs_CO{:},R_val);

Q_H2O_hot = n_H2O_hot * ...
    H_change(T_hot_in,T_hot_out,coeffs_H2O{:},R_val);

Q_hot = Q_H2_hot + Q_CO_hot + Q_H2O_hot;


%% -------------------- DISPLAY RESULTS --------------------

fprintf('---------------------------------------------\n');
fprintf('HEAT EXCHANGER: H_ST04-05 <-> H_ST06-07\n');
fprintf('---------------------------------------------\n');

fprintf('Cold stream: H_ST04 -> H_ST05\n');
fprintf('Cold inlet:  %f degC\n', T_cold_in - 273.15);
fprintf('Cold outlet: %f degC\n', T_cold_out - 273.15);

fprintf('\nHeat gained by H2O: %E kJ/day\n', Q_H2O_cold);
fprintf('Heat gained by CH4: %E kJ/day\n', Q_CH4_cold);
fprintf('TOTAL HEAT EXCHANGED: %E kJ/day\n', Q_cold);

fprintf('\nHot stream: H_ST06 -> H_ST07\n');
fprintf('Hot inlet:  %f degC\n', T_hot_in - 273.15);
fprintf('Hot outlet: %f degC\n', T_hot_out - 273.15);

fprintf('\nHeat lost by H2:  %E kJ/day\n', Q_H2_hot);
fprintf('Heat lost by CO:  %E kJ/day\n', Q_CO_hot);
fprintf('Heat lost by H2O: %E kJ/day\n', Q_H2O_hot);
fprintf('TOTAL HOT-SIDE DUTY: %E kJ/day\n', Q_hot);


%% ----------- FUNCTION: ENTHALPY CHANGE BY Cp INTEGRAL -----------

function delta_H = H_change(T1,T2,A,B,C,D,R_val)

    % Cp/R = A + B*T + C*T^2 + D/T^2
    %
    % Integral of Cp from T1 to T2

    H_R_T2 = A*T2 + B*T2^2/2 + C*T2^3/3 - D/T2;

    H_R_T1 = A*T1 + B*T1^2/2 + C*T1^3/3 - D/T1;

    delta_H_over_R = H_R_T2 - H_R_T1;

    % Result is J/mol
    delta_H = delta_H_over_R * R_val;

end

%% -------------------- AREA ESTIMATE --------------------

% Estimated overall heat-transfer coefficient
U0 = 30;                 % W/m^2-K, preliminary gas-gas estimate

% Convert heat duty from kJ/day to W
Q_W = Q_cold * 1000/86400;

% Counter-current temperature differences
DT1 = (T_hot_in - 273.15) - (T_cold_out - 273.15);
DT2 = (T_hot_out - 273.15) - (T_cold_in - 273.15);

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