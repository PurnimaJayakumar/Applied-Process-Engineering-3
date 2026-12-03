clc; clear all;

%% -------------------- Cp COEFFICIENTS --------------------
% Cp/R = A + B*T + C*T^2 + D/T^2  (Smith/Van Ness/Abbott table)

coeffs_H2   = {3.249,     0.422E-3,  0,        0.083E+5};
coeffs_CO   = {3.376,     0.557E-3,  0,       -0.031E+5};
coeffs_H2O  = {3.470,     1.450E-3,  0,        0.121E+5};

R_val = 8.314;   % J/mol-K


%% -------------------- HOT STREAM: SYNGAS (H_H02) --------------------
% 30 bar, 563 degC -> 350 degC

n_H2_hot  = 3308.823;    % kmol/day
n_CO_hot  = 1102.9412;   % kmol/day
n_H2O_hot = 1102.9412;   % kmol/day

T_hot_in  = 563 + 273.15;   % K
T_hot_out = 350 + 273.15;   % K


%% -------------------- COLD STREAM: BFW --------------------
% This BFW is the SAME water leaving the H_H03 exchanger (cascade),
% already preheated there, NOT fresh 80 degC BFW. See note below.

T_BFW_in = 120 + 273.15;   % K  -- carried over from H_H03 outlet

% <<< FILL IN: BFW mass flow rate, fixed by the H_H03 stage upstream >>>
% (the same water mass flow must pass through both exchangers in the
%
m_BFW = 70872.04;   % kg/day  

Cp_liq = 4.3;    % kJ/kg-K, compressed liquid BFW (slightly higher than
                 % 4.18 at elevated pressure/temperature -- adjust as needed)

% <<< FILL IN: assumed BFW pressure, high enough to keep it liquid >>>
% Keeping BFW as a compressed (subcooled) liquid through this exchanger
% avoids two-phase flow -- vaporization is deferred to the actual boiler/
% steam drum downstream, which is standard economizer practice.
P_steam = 40;                 % bar    (must be high enough)
T_sat   = 250 + 273.15;        % K     (sat. temp at P_steam)


%% -------------------- HOT-SIDE HEAT DUTY --------------------

Q_H2_hot  = n_H2_hot  * H_change(T_hot_in,T_hot_out,coeffs_H2{:}, R_val);
Q_CO_hot  = n_CO_hot  * H_change(T_hot_in,T_hot_out,coeffs_CO{:}, R_val);
Q_H2O_hot = n_H2O_hot * H_change(T_hot_in,T_hot_out,coeffs_H2O{:},R_val);

Q_hot = Q_H2_hot + Q_CO_hot + Q_H2O_hot;   % kJ/day (negative: heat lost)


%% -------------------- COLD-SIDE ENERGY BALANCE --------------------
% m_BFW is FIXED (from H_H03 stage). Assuming BFW stays a compressed
% (subcooled) liquid at P_steam throughout, solve for the outlet
% temperature via simple sensible heating.

energy_balance = @(T_BFW_out) Q_hot + m_BFW*Cp_liq*(T_BFW_out - T_BFW_in);

T_bracket_lo = T_BFW_in + 0.1;
T_bracket_hi = T_hot_in;   % cannot exceed the hot stream's own inlet

T_BFW_out = fzero(energy_balance, [T_bracket_lo, T_bracket_hi]);

Q_BFW = m_BFW*Cp_liq*(T_BFW_out - T_BFW_in);   % kJ/day

% Check that the liquid-only assumption is actually valid: if the
% solved outlet temperature exceeds T_sat at the assumed pressure, the
% water would actually be boiling and this simple Cp-only calc
% understates the true duty/area -- flag it rather than silently
% giving a wrong answer.
if T_BFW_out >= T_sat
    stays_liquid = false;
else
    stays_liquid = true;
end


%% -------------------- LMTD & AREA --------------------

DT1 = T_hot_in  - T_BFW_out;   % hot in vs cold out (counter-current)
DT2 = T_hot_out - T_BFW_in;    % hot out vs cold in

LMTD = (DT1 - DT2)/log(DT1/DT2);

U0 = 150;   % W/m2-K, high-temp gas mixture / compressed liquid BFW --
            % confirm vs vendor data or correlation for this service

Q_W = abs(Q_hot)*1000/86400;   % W
A_required = Q_W/(U0*LMTD);


%% -------------------- DISPLAY RESULTS --------------------

fprintf('=================================================\n');
fprintf('HEAT EXCHANGER: H_H02 (syngas cooled by cascaded BFW)\n');
fprintf('=================================================\n');

fprintf('\nSYNGAS STREAM (H2 + CO + H2O)\n');
fprintf('Inlet Temp.   : %.2f degC\n', T_hot_in - 273.15);
fprintf('Outlet Temp.  : %.2f degC\n', T_hot_out - 273.15);
fprintf('Heat lost by H2:  %.2f kJ/day\n', Q_H2_hot);
fprintf('Heat lost by CO:  %.2f kJ/day\n', Q_CO_hot);
fprintf('Heat lost by H2O: %.2f kJ/day\n', Q_H2O_hot);
fprintf('TOTAL DUTY (hot side): %.2f kJ/day\n', Q_hot);

fprintf('\nBFW STREAM (cascaded from H_H03, assumed compressed liquid)\n');
fprintf('Pressure      : %.1f bar\n', P_steam);
fprintf('Sat. Temp.    : %.2f degC (at assumed pressure)\n', T_sat - 273.15);
fprintf('Inlet Temp.   : %.2f degC\n', T_BFW_in - 273.15);
fprintf('Outlet Temp.  : %.2f degC  <-- SOLVED\n', T_BFW_out - 273.15);
fprintf('Flowrate      : %.2f kg/day (fixed from H_H03)\n', m_BFW);
fprintf('Heat gained   : %.2f kJ/day\n', Q_BFW);
if stays_liquid
    fprintf('Liquid check  : OK -- outlet stays below T_sat, no boiling\n');
else
    fprintf('Liquid check  : *** FAILED *** outlet exceeds T_sat --\n');
    fprintf('                pressure assumption too low; water would\n');
    fprintf('                actually boil. Raise P_steam / T_sat, or\n');
    fprintf('                use the phase-change version of this script.\n');
end

fprintf('\nENERGY BALANCE\n');
fprintf('Hot duty  : %.2f kJ/day\n', Q_hot);
fprintf('Cold duty : %.2f kJ/day\n', Q_BFW);
fprintf('Imbalance : %.2E kJ/day (should be ~0)\n', Q_hot + Q_BFW);

fprintf('\nHEAT EXCHANGER SIZING\n');
fprintf('Delta T1  : %.2f K\n', DT1);
fprintf('Delta T2  : %.2f K\n', DT2);
fprintf('LMTD      : %.2f K\n', LMTD);
fprintf('U0        : %.0f W/m2-K\n', U0);
fprintf('Heat Duty : %.2f kW\n', Q_W/1000);
fprintf('Area      : %.2f m2\n', A_required);



%% ----------- FUNCTION: ENTHALPY CHANGE BY Cp INTEGRAL -----------

function dH = H_change(T1,T2,A,B,C,D,R_val)
    Cp = @(T) R_val*(A + B*T + C*T.^2 + D./T.^2);
    dH = integral(Cp,T1,T2);   % J/mol
end