
%% HABER-BOSCH AMMONIA SYNTHESIS
% Dyson-Simon modified Temkin-Pyzhev kinetic model
% Peng-Robinson EOS for real-gas fugacities
% Isothermal, isobaric plug-flow reactor
%
% Reaction: N2 + 3H2 <-> 2NH3
%
% Rate basis:
% kmol NH3/(m3 catalyst volume*h)
%
% Catalyst mass calculated using:
% W = F_N2,0 * integral(dX/(-r_N2'))
%
% where r_N2' is in kmol N2/(kg catalyst*h)

clear;
clc;
close all;

%% 1. OPERATING CONDITIONS

R = 8.314;                  % J/(mol K)
R_cal = 1.987;              % cal/(mol K)

T = 450 + 273.15;           % K
P_bar = 200;
P_pa = P_bar*1e5;
P_atm = P_bar/1.01325;

P0_atm = 1;                 % Standard pressure, atm

%% 2. FEED CONDITIONS

% Feed flow rates, kmol/day
n_N2_0  = 7352.941;
n_H2_0  = 22058.823;
n_NH3_0 = 2.9441;

% Total nitrogen feed, kmol/h
F_N2_0 = n_N2_0/24;

% Maximum possible reaction extent, kmol/day
epsilon_max = min(n_N2_0,n_H2_0/3);

%% 3. PENG-ROBINSON EOS PARAMETERS

% Species order: N2, H2, NH3

Tc = [126.2; 33.19; 405.7];        % K
Pc = [34.0; 13.13; 112.8]*1e5;     % Pa
omega = [0.038; -0.216; 0.253];

% Binary interaction parameters
kij = zeros(3,3);

%% 4. DYSON-SIMON EQUILIBRIUM CONSTANT

% Gillespie-Beattie equilibrium correlation
logKa = -2.691122*log10(T) ...
        -5.519265e-5*T ...
        +1.848863e-7*T^2 ...
        +2001.6/T + 2.6899;

Ka = 10^logKa;

% The Dyson-Simon kinetic expression uses Ka^2
K_DS = Ka^2;

fprintf('\n--- EQUILIBRIUM CONSTANT ---\n');
fprintf('Ka = %.8e\n',Ka);
fprintf('Ka^2 = %.8e\n',K_DS);

%% 5. EQUILIBRIUM CALCULATION USING PR FUGACITIES

% Solve equilibrium using:
%
% Ka^2 = a_NH3^2/(a_N2*a_H2^3)
%
% where ai = fi/P0

eqfun = @(epsilon) DS_equilibrium_residual( ...
    epsilon,n_N2_0,n_H2_0,n_NH3_0, ...
    T,P_pa,P_atm,P0_atm,R,Tc,Pc,omega,kij,Ka);

eps_lower = 0;
eps_upper = epsilon_max*(1-1e-8);

res_lower = eqfun(eps_lower);
res_upper = eqfun(eps_upper);

if res_lower*res_upper > 0
    error('Equilibrium root not bracketed. Check feed and EOS data.');
end

epsilon_eq = fzero(eqfun,[eps_lower,eps_upper]);

% Equilibrium component flow rates
n_N2_eq = n_N2_0-epsilon_eq;
n_H2_eq = n_H2_0-3*epsilon_eq;
n_NH3_eq = n_NH3_0+2*epsilon_eq;

n_eq = [n_N2_eq,n_H2_eq,n_NH3_eq];
y_eq = n_eq/sum(n_eq);

% PR fugacity coefficients and fugacities
[phi_eq,f_eq,Z_eq] = PR_fugacity( ...
    y_eq,T,P_pa,P_atm,R,Tc,Pc,omega,kij);

a_eq = f_eq/P0_atm;

conversion_eq = epsilon_eq/n_N2_0;

fprintf('\n--- EQUILIBRIUM RESULTS ---\n');
fprintf('Compressibility factor Z = %.6f\n',Z_eq);
fprintf('Equilibrium extent = %.6f kmol/day\n',epsilon_eq);
fprintf('Equilibrium N2 conversion = %.6f\n',conversion_eq);

fprintf('\nEquilibrium mole fractions:\n');
fprintf('y_N2  = %.6f\n',y_eq(1));
fprintf('y_H2  = %.6f\n',y_eq(2));
fprintf('y_NH3 = %.6f\n',y_eq(3));

fprintf('\nEquilibrium fugacity coefficients:\n');
fprintf('phi_N2  = %.6f\n',phi_eq(1));
fprintf('phi_H2  = %.6f\n',phi_eq(2));
fprintf('phi_NH3 = %.6f\n',phi_eq(3));

fprintf('\nEquilibrium activities:\n');
fprintf('a_N2  = %.6f\n',a_eq(1));
fprintf('a_H2  = %.6f\n',a_eq(2));
fprintf('a_NH3 = %.6f\n',a_eq(3));

%% 6. DYSON-SIMON KINETIC PARAMETERS

% Transfer coefficient
alpha = 0.5;

% Arrhenius equation:
%
% k2 = 1.7698e15*exp(-40765/(1.987*T))
%
% Rate basis: kmol NH3/(m3 catalyst volume*h)

k2 = 1.7698e15*exp(-40765/(R_cal*T));

fprintf('\n--- KINETIC PARAMETERS ---\n');
fprintf('alpha = %.4f\n',alpha);
fprintf('k2 = %.8e kmol/(m3 catalyst*h)\n',k2);

%% 7. TARGET CONVERSION FOR 50 TPD AMMONIA

NH3_target_tpd = 50;
MW_NH3 = 17.031;             % kg/kmol

% Required net ammonia formation, kmol/day
NH3_target_kmol_day = NH3_target_tpd*1000/MW_NH3;

% 2 mol NH3 produced per mol N2 consumed
X_target = NH3_target_kmol_day/(2*n_N2_0);

fprintf('\n--- DESIGN TARGET ---\n');
fprintf('Required NH3 production = %.4f kmol/day\n', ...
    NH3_target_kmol_day);
fprintf('Required N2 conversion = %.6f\n',X_target);
fprintf('Equilibrium N2 conversion = %.6f\n',conversion_eq);

if X_target >= conversion_eq
    error('Target conversion is greater than or equal to equilibrium.');
end

%% 8. RATE CALCULATION OVER CONVERSION RANGE

X = linspace(0,X_target,300);

r_NH3_vol = zeros(size(X));
r_N2_vol = zeros(size(X));
r_NH3_mass = zeros(size(X));
r_N2_mass = zeros(size(X));

% Catalyst apparent density, kg/m3 catalyst volume
% Preliminary value used in the cited Dyson-Simon implementation.
% Verify this against the actual catalyst pellet density.
rho_cat = 2200;

for i = 1:length(X)

    [r_NH3_vol(i),r_N2_vol(i)] = DS_rate( ...
        X(i),n_N2_0,n_H2_0,n_NH3_0, ...
        T,P_pa,P_atm,P0_atm,R,Tc,Pc,omega,kij, ...
        Ka,k2,alpha);

    % Convert volume-based rate to mass-based rate
    r_NH3_mass(i) = r_NH3_vol(i)/rho_cat;
    r_N2_mass(i) = r_N2_vol(i)/rho_cat;

end

%% 9. RATE AT EQUILIBRIUM CHECK

[rNH3_eq,rN2_eq] = DS_rate( ...
    conversion_eq,n_N2_0,n_H2_0,n_NH3_0, ...
    T,P_pa,P_atm,P0_atm,R,Tc,Pc,omega,kij, ...
    Ka,k2,alpha);

fprintf('\n--- EQUILIBRIUM RATE CHECK ---\n');
fprintf('Net NH3 rate at equilibrium = %.8e kmol/(m3 h)\n',rNH3_eq);

%% 10. PLOT REACTION RATE AGAINST CONVERSION

figure;

plot(X,r_NH3_vol,'b','LineWidth',1.8);

xlabel('N_2 conversion');
ylabel('NH_3 formation rate (kmol/m^3 catalyst h)');
title('Dyson-Simon Rate vs Conversion');

grid on;

%% 11. PLOT RECIPROCAL RATE AGAINST CONVERSION

figure;

plot(X,1./r_N2_mass,'r','LineWidth',1.8);

xlabel('N_2 conversion');
ylabel('1/(-r''_{N2}) (kg catalyst h/kmol N_2)');
title('Reciprocal Nitrogen Consumption Rate');

grid on;

%% 12. CATALYST WEIGHT CALCULATION

% PBR design equation:
%
% W = F_N2,0 * integral(dX/(-r_N2'))
%
% r_N2' is in kmol N2/(kg catalyst*h)
% F_N2,0 is in kmol N2/h
% W is in kg catalyst

if any(r_N2_mass <= 0)
    error('Non-positive rate encountered before target conversion.');
end

integrand = @(x) 1./arrayfun(@(xx) DS_mass_rate( ...
    xx,n_N2_0,n_H2_0,n_NH3_0, ...
    T,P_pa,P_atm,P0_atm,R,Tc,Pc,omega,kij, ...
    Ka,k2,alpha,rho_cat),x);

I = integral(integrand,0,X_target, ...
    'RelTol',1e-7,'AbsTol',1e-10);

W_cat = F_N2_0*I;

fprintf('\n--- CATALYST WEIGHT RESULTS ---\n');
fprintf('Integral = %.8e kg h/kmol\n',I);
fprintf('Catalyst density = %.2f kg/m3\n',rho_cat);
fprintf('Required catalyst weight = %.4f kg\n',W_cat);
fprintf('Required catalyst weight = %.4f tonnes\n',W_cat/1000);

%% 13. CATALYST VOLUME

V_cat = W_cat/rho_cat;

fprintf('\n--- CATALYST VOLUME ---\n');
fprintf('Catalyst volume = %.6f m3\n',V_cat);

%% 14. REACTOR DIMENSIONS
epsilon_bed = 0.40;     % Assumed packed-bed void fraction

%% 14. REACTOR DIMENSIONS

D = 1.0;                         % Reactor diameter, m
A_reactor = pi*D^2/4;

V_bed = V_cat/(1-epsilon_bed);

L_cat = V_bed/A_reactor;

fprintf('\n--- PRELIMINARY REACTOR DIMENSIONS ---\n');
fprintf('Reactor diameter = %.3f m\n',D);
fprintf('Catalyst solid volume = %.6f m3\n',V_cat);
fprintf('Packed-bed volume = %.6f m3\n',V_bed);
fprintf('Packed-bed length = %.4f m\n',L_cat);

%% 15. PRODUCTION CHECK

NH3_actual_kmol_day = 2*n_N2_0*X_target;

NH3_actual_tpd = NH3_actual_kmol_day*MW_NH3/1000;

fprintf('\n--- PRODUCTION CHECK ---\n');
fprintf('NH3 production = %.4f kmol/day\n',NH3_actual_kmol_day);
fprintf('NH3 production = %.4f tonnes/day\n',NH3_actual_tpd);

%% 16. LOCAL FUNCTIONS

function residual = DS_equilibrium_residual( ...
    epsilon,nN20,nH20,nNH30,T,P_pa,P_atm,P0,R, ...
    Tc,Pc,omega,kij,Ka)

    n = [nN20-epsilon, ...
         nH20-3*epsilon, ...
         nNH30+2*epsilon];

    y = n/sum(n);

    [~,f,~] = PR_fugacity( ...
        y,T,P_pa,P_atm,R,Tc,Pc,omega,kij);

    a = f/P0;

    Q = a(3)^2/(a(1)*a(2)^3);

    residual = log(Q/(Ka^2));

end

function [phi,f,Z] = PR_fugacity( ...
    y,T,P_pa,P_atm,R,Tc,Pc,omega,kij)

    y = y(:);
    Tc = Tc(:);
    Pc = Pc(:);
    omega = omega(:);

    m = 0.37464 + 1.54226*omega - 0.26992*omega.^2;

    Tr = T./Tc;

    alphaPR = (1+m.*(1-sqrt(Tr))).^2;

    ai = 0.45724*(R^2.*Tc.^2./Pc).*alphaPR;
    bi = 0.07780*(R.*Tc./Pc);

    aij = sqrt(ai*ai').*(1-kij);

    amix = y'*aij*y;
    bmix = sum(y.*bi);

    A = amix*P_pa/(R^2*T^2);
    B = bmix*P_pa/(R*T);

    coeff = [1, ...
        -(1-B), ...
        A-3*B^2-2*B, ...
        -(A*B-B^2-B^3)];

    Zroots = roots(coeff);

    Zreal = real(Zroots(abs(imag(Zroots))<1e-8));

    if isempty(Zreal)
        error('No real PR compressibility root found.');
    end

    % Select vapour root
    Z = max(Zreal);

    sum_aij = aij*y;

    lnphi = (bi/bmix)*(Z-1) ...
        - log(Z-B) ...
        - A/(2*sqrt(2)*B) .* ...
        (2*sum_aij/amix-bi/bmix) .* ...
        log((Z+(1+sqrt(2))*B)/(Z+(1-sqrt(2))*B));

    phi = exp(lnphi);

    % Fugacities in atm
    f = phi.*y*P_atm;

end

function [rNH3,rN2] = DS_rate( ...
    X,nN20,nH20,nNH30,T,P_pa,P_atm,P0,R, ...
    Tc,Pc,omega,kij,Ka,k2,alpha)

    nN2 = nN20*(1-X);
    nH2 = nH20-3*nN20*X;
    nNH3 = nNH30+2*nN20*X;

    n = [nN2,nH2,nNH3];

    if any(n<=0)
        error('Non-positive component flow rate.');
    end

    y = n/sum(n);

    [~,f,~] = PR_fugacity( ...
        y,T,P_pa,P_atm,R,Tc,Pc,omega,kij);

    % Dimensionless activities
    a = f/P0;

    aN2 = a(1);
    aH2 = a(2);
    aNH3 = a(3);

    % Dyson-Simon modified Temkin-Pyzhev equation
    forward = (Ka^2)*aN2* ...
        (aH2^3/aNH3^2)^alpha;

    reverse = (aNH3^2/aH2^3)^(1-alpha);

    % Net ammonia formation rate
    rNH3 = k2*(forward-reverse);

    % Nitrogen consumption rate
    rN2 = rNH3/2;

end

function rN2_mass = DS_mass_rate( ...
    X,nN20,nH20,nNH30,T,P_pa,P_atm,P0,R, ...
    Tc,Pc,omega,kij,Ka,k2,alpha,rho_cat)

    [~,rN2_vol] = DS_rate( ...
        X,nN20,nH20,nNH30,T,P_pa,P_atm,P0,R, ...
        Tc,Pc,omega,kij,Ka,k2,alpha);

    rN2_mass = rN2_vol/rho_cat;

end
