clear; clc;

R_val=8.314; % J/mol-K

% Cp/R = A + B*T + C*T^2 + D/T^2
coeffs_H2 = {3.249, 0.422E-3, 0, 0.083E+5};

% H2 stream
n_H2 = 4411.7646; % kmol/day
T_H2_in = 193+273.15; % K
T_H2_out = 100+273.15; % K

% BFW stream
T_BFW_in = 80+273.15; % K
T_BFW_out = 120+273.15; % K
Cp_BFW = 4.18; % kJ/kg-K

% H2 energy balance
dH_H2 = H_change(T_H2_in,T_H2_out,coeffs_H2{:},R_val);
Q_H2 = n_H2*1000*dH_H2/1000; % kJ/day

% Overall energy balance
energy_balance = @(m_BFW) ...
    Q_H2 + m_BFW*Cp_BFW*(T_BFW_out-T_BFW_in);

% Calculate BFW flowrate
m_BFW = fzero(energy_balance,[1,1E8]); % kg/day

% BFW energy balance
Q_BFW = m_BFW*Cp_BFW*(T_BFW_out-T_BFW_in); % kJ/day

% LMTD
DT1 = T_H2_in-T_BFW_out;
DT2 = T_H2_out-T_BFW_in;
LMTD = (DT1-DT2)/log(DT1/DT2);

% Heat exchanger area
U0 = 150; % W/m2-K
Q = abs(Q_H2)*1000/86400; % W
A = Q/(U0*LMTD);

% Display results
fprintf('\n============================================\n');
fprintf('          BFW HEAT EXCHANGER\n');
fprintf('============================================\n');

fprintf('\nH2 STREAM\n');
fprintf('Flowrate       : %.4f kmol/day\n',n_H2);
fprintf('Inlet Temp.    : %.2f deg C\n',T_H2_in-273.15);
fprintf('Outlet Temp.   : %.2f deg C\n',T_H2_out-273.15);
fprintf('Heat Duty      : %.2f kJ/day\n',abs(Q_H2));

fprintf('\nBFW STREAM\n');
fprintf('Flowrate       : %.2f kg/day\n',m_BFW);
fprintf('Flowrate       : %.4f kg/s\n',m_BFW/86400);
fprintf('Inlet Temp.    : %.2f deg C\n',T_BFW_in-273.15);
fprintf('Outlet Temp.   : %.2f deg C\n',T_BFW_out-273.15);
fprintf('Heat Gain      : %.2f kJ/day\n',Q_BFW);

fprintf('\nENERGY BALANCE\n');
fprintf('H2 Duty        : %.2f kJ/day\n',Q_H2);
fprintf('BFW Duty       : %.2f kJ/day\n',Q_BFW);
fprintf('Balance        : %.2f kJ/day\n',Q_H2+Q_BFW);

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