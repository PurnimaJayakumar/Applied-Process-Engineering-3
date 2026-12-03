clear; clc;

R_val=8.314; % J/mol-K

% Cp/R = A + B*T + C*T^2 + D/T^2
coeffs_H2 = {3.249, 0.422E-3, 0, 0.083E+5};

% H2 stream
n_H2 = 4411.7646; % kmol/day
T_H2_in = 100+273.15; % K
T_H2_out = 27+273.15; % K

% Cold water stream
T_CW_in = 20+273.15; % K
T_CW_out = 30+273.15; % K
Cp_CW = 4.18; % kJ/kg-K

% H2 energy balance
dH_H2 = H_change(T_H2_in,T_H2_out,coeffs_H2{:},R_val);
Q_H2 = n_H2*1000*dH_H2/1000; % kJ/day

% Overall energy balance
energy_balance = @(m_CW) ...
    Q_H2 + m_CW*Cp_CW*(T_CW_out-T_CW_in);

% Calculate cold water flowrate
m_CW = fzero(energy_balance,[1,1E8]); % kg/day

% Cold water energy balance
Q_CW = m_CW*Cp_CW*(T_CW_out-T_CW_in); % kJ/day

% LMTD
DT1 = T_H2_in-T_CW_out;
DT2 = T_H2_out-T_CW_in;
LMTD = (DT1-DT2)/log(DT1/DT2);

% Heat exchanger area
U0 = 150; % W/m2-K
Q = abs(Q_H2)*1000/86400; % W
A = Q/(U0*LMTD);

% Display results
fprintf('\n============================================\n');
fprintf('       COLD WATER HEAT EXCHANGER\n');
fprintf('============================================\n');

fprintf('\nH2 STREAM\n');
fprintf('Flowrate       : %.4f kmol/day\n',n_H2);
fprintf('Inlet Temp.    : %.2f deg C\n',T_H2_in-273.15);
fprintf('Outlet Temp.   : %.2f deg C\n',T_H2_out-273.15);
fprintf('Heat Duty      : %.2f kJ/day\n',abs(Q_H2));

fprintf('\nCOLD WATER STREAM\n');
fprintf('Flowrate       : %.2f kg/day\n',m_CW);
fprintf('Flowrate       : %.4f kg/s\n',m_CW/86400);
fprintf('Inlet Temp.    : %.2f deg C\n',T_CW_in-273.15);
fprintf('Outlet Temp.   : %.2f deg C\n',T_CW_out-273.15);
fprintf('Heat Gain      : %.2f kJ/day\n',Q_CW);

fprintf('\nENERGY BALANCE\n');
fprintf('H2 Duty        : %.2f kJ/day\n',Q_H2);
fprintf('CW Duty        : %.2f kJ/day\n',Q_CW);
fprintf('Balance        : %.2f kJ/day\n',Q_H2+Q_CW);

fprintf('\nHEAT EXCHANGER\n');
fprintf('Delta T1       : %.2f K\n',DT1);
fprintf('Delta T2       : %.2f K\n',DT2);
fprintf('LMTD           : %.2f K\n',LMTD);
fprintf('U              : %.2f W/m2-K\n',U0);
fprintf('Heat Duty      : %.2f W\n',Q);
fprintf('Area           : %.2f m2\n',A);

fprintf('\n============================================\n');

function dH = H_change(T1,T2,A,B,C,D,R_val)
    Cp = @(T) R_val*(A+B*T+C*T.^2+D./T.^2);
    dH = integral(Cp,T1,T2);
end