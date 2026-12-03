clc; clear all;

%% -------------------- Cp COEFFICIENTS --------------------
% Cp/R = A + B*T + C*T^2 + D/T^2

coeffs_H2   = {3.249,     0.422E-3,  0,         0.083E+5};
coeffs_CO   = {3.376,     0.557E-3,  0,        -0.031E+5};
coeffs_H2O  = {3.470,     1.450E-3,  0,         0.121E+5};
coeffs_N2   = {3.280,     0.593E-3,  0,         0.040E+5};

R_val = 8.314;       % J/mol-K


%% -------------------- FLOW RATES --------------------

% COLD STREAM: A_ST01 -> A_ST02
n_N2_cold = 4411.765;
n_H2_cold = 1470.588;

% HOT STREAM: H_ST06 -> H_ST07 
n_H2_hot  = 3308.823;
n_CO_hot  = 1102.9412;
n_H2O_hot = 1102.9412;


%% -------------------- TEMPERATURES --------------------

% Cold stream
T_cold_in  = 430 + 273.15;       % K
T_cold_out = 450 + 273.15;       % K

% Hot stream enters at the temperature obtained
% from the previous heat exchanger
T_hot_in = 584.12055 + 273.15;   % K


%% -------------------- COLD-SIDE HEAT DUTY --------------------
% Calculate sensible heat required to heat A_ST01
% from 430 degC to 450 degC.

Q_N2_cold = n_N2_cold * H_change(T_cold_in,T_cold_out, coeffs_N2{:},R_val);

Q_H2_cold = n_H2_cold * H_change(T_cold_in,T_cold_out, coeffs_H2{:},R_val);

Q_cold = Q_N2_cold + Q_H2_cold;


%% -------------------- HOT-SIDE ENERGY BALANCE --------------------
% The hot stream loses the same amount of heat
% that the cold stream gains.
%
% Therefore:
%
% Q_H2 + Q_CO + Q_H2O + Q_cold = 0
%
% We solve this equation for the hot outlet temperature.


energy_balance = @(T_hot_out) n_H2_hot * H_change(T_hot_in,T_hot_out,coeffs_H2{:},R_val)  ...
                 +n_CO_hot * H_change(T_hot_in,T_hot_out,coeffs_CO{:},R_val)  ...
                 +n_H2O_hot * H_change(T_hot_in,T_hot_out, coeffs_H2O{:},R_val)  ...
                   + Q_cold;


%% -------------------- SOLVE FOR HOT OUTLET --------------------

T_hot_out = fzero(energy_balance,...
                  [450+273.15, T_hot_in]);


%% -------------------- HOT-SIDE HEAT DUTY --------------------

Q_H2_hot = n_H2_hot * ...
    H_change(T_hot_in,T_hot_out, coeffs_H2{:},R_val);

Q_CO_hot = n_CO_hot * H_change(T_hot_in,T_hot_out, coeffs_CO{:},R_val);

Q_H2O_hot = n_H2O_hot * H_change(T_hot_in,T_hot_out, coeffs_H2O{:},R_val);

Q_hot = Q_H2_hot + Q_CO_hot + Q_H2O_hot;


%% -------------------- DISPLAY RESULTS --------------------

fprintf('---------------------------------------------\n');
fprintf('SECOND HEAT EXCHANGER\n');
fprintf('---------------------------------------------\n');

fprintf('Cold stream: A_ST01 -> A_ST02\n');
fprintf('Cold inlet:  %f degC\n', T_cold_in - 273.15);
fprintf('Cold outlet: %f degC\n', T_cold_out - 273.15);

fprintf('\nHeat gained by N2:  %E kJ/day\n', Q_N2_cold);
fprintf('Heat gained by H2:  %E kJ/day\n', Q_H2_cold);
fprintf('TOTAL HEAT EXCHANGED: %E kJ/day\n', Q_cold);

fprintf('\nHot stream entering exchanger:\n');
fprintf('Hot inlet:  %f degC\n', T_hot_in - 273.15);
fprintf('Hot outlet: %f degC\n', T_hot_out - 273.15);

fprintf('\nHeat lost by H2:  %E kJ/day\n', Q_H2_hot);
fprintf('Heat lost by CO:  %E kJ/day\n', Q_CO_hot);
fprintf('Heat lost by H2O: %E kJ/day\n', Q_H2O_hot);
fprintf('TOTAL HOT-SIDE DUTY: %E kJ/day\n', Q_hot);


%% -------------------- HEAT EXCHANGER AREA --------------------

% Assume an overall heat-transfer coefficient
U0 = 30;                 % W/m^2-K

% Counter-current temperature differences
DT1 = T_hot_in - T_cold_out;
DT2 = T_hot_out - T_cold_in;


    % Log mean temperature difference
    LMTD = (DT1 - DT2)/log(DT1/DT2);

    % Convert heat duty from kJ/day to W
    Q_W = Q_cold * 1000/86400;

    % Heat-transfer area
    Area = Q_W/(U0*LMTD);


fprintf('\n---------------------------------------------\n');
fprintf('HEAT EXCHANGER AREA ESTIMATE\n');
fprintf('---------------------------------------------\n');

fprintf('U0 = %.2f W/m^2-K\n', U0);
fprintf('DT1 = %.2f K\n', DT1);
fprintf('DT2 = %.2f K\n', DT2);
fprintf('LMTD = %.2f K\n', LMTD);
fprintf('Heat duty = %.2f kW\n', Q_W/1000);
fprintf('Estimated heat-transfer area = %.2f m^2\n', Area);

%% ----------- FUNCTION: ENTHALPY CHANGE BY Cp INTEGRAL ----------- 

function delta_H = H_change(T1,T2,A,B,C,D,R_val) 

% Cp/R = A + B*T + C*T^2 + D/T^2 
% 
% Integrating Cp gives the sensible enthalpy change. 

H_R_T2 = A*T2 + B*T2^2/2 + C*T2^3/3 - D/T2; 

H_R_T1 = A*T1 + B*T1^2/2 + C*T1^3/3 - D/T1; 

delta_H_over_R = H_R_T2 - H_R_T1; 

% Result is J/mol 
delta_H = delta_H_over_R * R_val; 

end