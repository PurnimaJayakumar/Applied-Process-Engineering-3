clc;
clear;
close all;

%% =========================================================
% TWO-STAGE HEATING OF A_ST09
%
% A_ST09(1): -27.5 degC, 210 bar
% A_ST09(2): intermediate temperature
% A_ST09(3): 400 degC, 210 bar
%
% H02 : Ethylene glycol heating
% H03 : High-temperature thermal oil heating
%
% Cp/R = A + B*T + C*T^2 + D/T^2
%% =========================================================

R = 8.314;                  % J/mol-K

%% ---------------------------------------------------------
% 1. Cp COEFFICIENTS
%% ---------------------------------------------------------

coeffs_H2  = {3.249, 0.422E-3, 0, 0.083E+5};
coeffs_N2  = {3.280, 0.593E-3, 0, 0.040E+5};
coeffs_NH3 = {4.200, 2.000E-3, 0, 0};

%% ---------------------------------------------------------
% 2. FLOW RATES OF A_ST09
%    kmol/day -> mol/day
%% ---------------------------------------------------------

n_H2  = 17647.058e3;
n_N2  = 5882.353e3;
n_NH3 = 2.944e3;

%% ---------------------------------------------------------
% 3. BLUE STREAM TEMPERATURES
%% ---------------------------------------------------------

T_A1 = -27.5 + 273.15;      % A_ST09(1), K
T_A2 = 50 + 273.15;        % A_ST09(2), K
T_A3 = 400 + 273.15;        % A_ST09(3), K

P = 210;                    % bar

%% ---------------------------------------------------------
% 4. Cp FUNCTIONS
%% ---------------------------------------------------------

Cp_H2 = @(T) R*(coeffs_H2{1} + ...
                coeffs_H2{2}*T + ...
                coeffs_H2{3}*T.^2 + ...
                coeffs_H2{4}./T.^2);

Cp_N2 = @(T) R*(coeffs_N2{1} + ...
                coeffs_N2{2}*T + ...
                coeffs_N2{3}*T.^2 + ...
                coeffs_N2{4}./T.^2);

Cp_NH3 = @(T) R*(coeffs_NH3{1} + ...
                 coeffs_NH3{2}*T + ...
                 coeffs_NH3{3}*T.^2 + ...
                 coeffs_NH3{4}./T.^2);

%% =========================================================
% H02 : ETHYLENE GLYCOL HEATER
% A_ST09(1) : -27.5 C
% A_ST09(2) : 100 C
%% =========================================================

% Ethylene glycol
Cp_EG = 2500;               % J/kg-K

T_EG_in  = 150 + 273.15;    % K
T_EG_out = 80 + 273.15;     % K

%% ---------------------------------------------------------
% COLD-SIDE DUTY OF H02
%% ---------------------------------------------------------

Q_H2_02 = n_H2 * ...
    H_change(T_A1,T_A2,coeffs_H2{:},R);

Q_N2_02 = n_N2 * ...
    H_change(T_A1,T_A2,coeffs_N2{:},R);

Q_NH3_02 = n_NH3 * ...
    H_change(T_A1,T_A2,coeffs_NH3{:},R);

Q_H02 = Q_H2_02 + Q_N2_02 + Q_NH3_02;

%% ---------------------------------------------------------
% REQUIRED ETHYLENE GLYCOL FLOW RATE
%% ---------------------------------------------------------

m_EG = Q_H02 / ...
       (Cp_EG*(T_EG_in-T_EG_out));

%% =========================================================
% H03 : HIGH-TEMPERATURE THERMAL OIL HEATER
% A_ST09(2) : 100 C
% A_ST09(3) : 400 C
%% =========================================================

Cp_oil = 2500;              % J/kg-K

T_oil_in  = 450 + 273.15;   % K
T_oil_out = 350 + 273.15;   % K

%% ---------------------------------------------------------
% COLD-SIDE DUTY OF H03
%% ---------------------------------------------------------

Q_H2_03 = n_H2 * ...
    H_change(T_A2,T_A3,coeffs_H2{:},R);

Q_N2_03 = n_N2 * ...
    H_change(T_A2,T_A3,coeffs_N2{:},R);

Q_NH3_03 = n_NH3 * ...
    H_change(T_A2,T_A3,coeffs_NH3{:},R);

Q_H03 = Q_H2_03 + Q_N2_03 + Q_NH3_03;

%% ---------------------------------------------------------
% REQUIRED THERMAL OIL FLOW RATE
%% ---------------------------------------------------------

m_oil = Q_H03 / ...
        (Cp_oil*(T_oil_in-T_oil_out));

%% =========================================================
% CONVERT DUTIES TO kW
%% =========================================================

Q_H02_kW = Q_H02/86400/1000;
Q_H03_kW = Q_H03/86400/1000;

%% =========================================================
% HEAT EXCHANGER H02 AREA
% COUNTER-CURRENT FLOW
%% =========================================================

DT1_H02 = T_EG_in - T_A2;
DT2_H02 = T_EG_out - T_A1;

LMTD_H02 = (DT1_H02-DT2_H02)/ ...
           log(DT1_H02/DT2_H02);

% Overall heat-transfer coefficient
U_H02 = 150;                % W/m2-K

Q_H02_W = Q_H02/86400;

Area_H02 = Q_H02_W/(U_H02*LMTD_H02);

%% =========================================================
% HEAT EXCHANGER H03 AREA
%% =========================================================

DT1_H03 = T_oil_in - T_A3;
DT2_H03 = T_oil_out - T_A2;

LMTD_H03 = (DT1_H03-DT2_H03)/ ...
           log(DT1_H03/DT2_H03);

U_H03 = 150;                % W/m2-K

Q_H03_W = Q_H03/86400;

Area_H03 = Q_H03_W/(U_H03*LMTD_H03);

%% =========================================================
% RESULTS
%% =========================================================

fprintf('\n=============================================\n');
fprintf(' TWO-STAGE HEATING OF A_ST09\n');
fprintf('=============================================\n');

fprintf('\nBLUE STREAM\n');
fprintf('Pressure = %.1f bar\n',P);

fprintf('A_ST09(1) = %.2f degC\n',T_A1-273.15);
fprintf('A_ST09(2) = %.2f degC\n',T_A2-273.15);
fprintf('A_ST09(3) = %.2f degC\n',T_A3-273.15);

fprintf('\n=============================================\n');
fprintf(' H02 : ETHYLENE GLYCOL HEATER\n');
fprintf('=============================================\n');

fprintf('Cold inlet       = %.2f degC\n',T_A1-273.15);
fprintf('Cold outlet      = %.2f degC\n',T_A2-273.15);

fprintf('EG inlet         = %.2f degC\n',T_EG_in-273.15);
fprintf('EG outlet        = %.2f degC\n',T_EG_out-273.15);

fprintf('Heat duty        = %.2f kW\n',Q_H02_kW);
fprintf('EG flow          = %.2f kg/s\n',m_EG);
fprintf('EG flow          = %.2f tonne/hr\n',m_EG*3.6);

fprintf('Delta T1         = %.2f K\n',DT1_H02);
fprintf('Delta T2         = %.2f K\n',DT2_H02);
fprintf('LMTD             = %.2f K\n',LMTD_H02);
fprintf('U                = %.2f W/m2-K\n',U_H02);
fprintf('Area H02         = %.2f m2\n',Area_H02);

fprintf('\n=============================================\n');
fprintf(' H03 : HIGH-TEMPERATURE THERMAL OIL HEATER\n');
fprintf('=============================================\n');

fprintf('Cold inlet       = %.2f degC\n',T_A2-273.15);
fprintf('Cold outlet      = %.2f degC\n',T_A3-273.15);

fprintf('Oil inlet        = %.2f degC\n',T_oil_in-273.15);
fprintf('Oil outlet       = %.2f degC\n',T_oil_out-273.15);

fprintf('Heat duty        = %.2f kW\n',Q_H03_kW);
fprintf('Oil flow         = %.2f kg/s\n',m_oil);
fprintf('Oil flow         = %.2f tonne/hr\n',m_oil*3.6);

fprintf('Delta T1         = %.2f K\n',DT1_H03);
fprintf('Delta T2         = %.2f K\n',DT2_H03);
fprintf('LMTD             = %.2f K\n',LMTD_H03);
fprintf('U                = %.2f W/m2-K\n',U_H03);
fprintf('Area H03         = %.2f m2\n',Area_H03);

fprintf('\n=============================================\n');
fprintf(' OVERALL RESULTS\n');
fprintf('=============================================\n');

fprintf('Total heat duty  = %.2f kW\n', ...
        Q_H02_kW + Q_H03_kW);

fprintf('H02 area         = %.2f m2\n',Area_H02);
fprintf('H03 area         = %.2f m2\n',Area_H03);
fprintf('Total area       = %.2f m2\n', ...
        Area_H02+Area_H03);


%% =========================================================
% FUNCTION: ENTHALPY CHANGE
%% =========================================================

function delta_H = H_change(T1,T2,A,B,C,D,R_val)

    % Cp/R = A + B*T + C*T^2 + D/T^2

    H_R_T2 = A*T2 + B*T2^2/2 + ...
             C*T2^3/3 - D/T2;

    H_R_T1 = A*T1 + B*T1^2/2 + ...
             C*T1^3/3 - D/T1;

    delta_H_over_R = H_R_T2 - H_R_T1;

    delta_H = delta_H_over_R * R_val;

end