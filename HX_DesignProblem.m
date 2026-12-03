
clc
clear all
close all

%% PARAMETERS

R = 8.314462;   % J/mol/K

% Columns: name, Tin(C), Tout(C), P(bar), D(m), phase,
% mdot(kg/s; NaN = calculate from kmol/day), hFix, component flows (kmol/day)
% Species order: H2 CO H2O CH4 N2 O2 NH3

S = {
 'H_ST06'    900    778    30   0.095 'v' NaN    NaN  [3308.823 1102.9412 1102.9412 0 0 0 0]
 'Z_ST03'    563    350    30   0.095 'v' NaN    NaN  [3308.823 1102.9412 1102.9412 0 0 0 0]
 'HZ1_ST09'  193.65 100    30   0.057 'v' NaN    NaN  [4411.7646 0 0 0 0 0 0]
 'HZ2_ST09'  100    27     30   0.057 'v' NaN    NaN  [4411.7646 0 0 0 0 0 0]
 'H_ST09'    260    193.65 30   0.057 'v' NaN    NaN  [4411.7646 0 0 0 0 0 0]
 'Z_ST02'    584    563    30   0.057 'v' NaN    NaN  [3308.823 1102.9412 1102.9412 0 0 0 0]
 'Z_ST01'    778    584    30   0.067 'v' NaN    NaN  [3308.823 1102.9412 1102.9412 0 0 0 0]
 'H_ST04'    400    550    30   0.067 'v' NaN    NaN  [0 0 2205.8823 1102.9412 0 0 0]
 'Z_ST08'    120    245.57 30   0.057 'l' 0.8203 5000 [0 0 1 0 0 0 0]
 'Z_ST10'    80     120    30   0.057 'l' 0.8203 NaN  [0 0 1 0 0 0 0]
 'Z_ST12'    20     30     30   0.057 'l' 2.5691 NaN  [0 0 1 0 0 0 0]
 'N_ST08'   -170    27     10   0.030 'v' NaN    2000 [0 0 0 0 1470.5882 0.39099 0]
 'A_ST01'    430    450    200  0.043 'v' NaN    NaN  [4411.765 0 0 0 1470.588 0 0]
 'A_ST09(3)' 400    450    210  0.057 'v' NaN    NaN  [17647.058 0 0 0 5882.353 0 2.944]
};

% Heat exchangers: name, hot stream, cold stream, LMTD (K)

HX = {
 'H_H01'     'H_ST06'   'H_ST04'    363.820442
 'H_H02_BFW' 'Z_ST03'   'Z_ST08'    271.3717155
 'H_H03_BFW' 'HZ1_ST09' 'Z_ST10'    41.15551904
 'H_H03_CW'  'HZ2_ST09' 'Z_ST12'    27.36055236
 'N_H02'     'H_ST09'   'N_ST08'    293.4943239
 'A_H01'     'Z_ST02'   'A_ST01'    133.4993758
 'A_H04'     'Z_ST01'   'A_ST09(3)' 249.1013966
};

%% FOULING RESISTANCES

Rf_hot = 0.0002;
Rf_cold = 0.0002;

nS = size(S,1);
nHX = size(HX,1);

prop = zeros(nS,8);
Qstream = zeros(nS,1);

%% STREAM PROPERTY AND DUTY CALCULATIONS

for i = 1:nS

    Tin = S{i,2};
    Tout = S{i,3};
    Tmean = (Tin + Tout)/2 + 273.15;
    P = S{i,4};
    D = S{i,5};
    phase = S{i,6};
    mdot = S{i,7};
    hFix = S{i,8};
    flow = S{i,9};

    MW = [2.016 28.01 18.015 16.043 28.014 31.999 17.031];

    % Mass flow rate

    if isnan(mdot)
        mdot = sum(flow.*MW)/86400;
    end

    % Fluid properties

    if phase == 'v'

        [rho,mu,k,cp] = gasProperties(Tmean,P,flow);

        % Molar flow rate (mol/s)

        ndot = sum(flow)*1000/86400;

        % Integrated ideal-gas heat capacity (J/mol)

        deltaH = cpIGmixIntegral(Tin+273.15,Tout+273.15,flow);

        % Heat duty (W)

        Qstream(i) = ndot*abs(deltaH);

    else

        [rho,mu,k,cp] = waterProperties(Tmean);

        % Liquid heat duty (W), no vaporization correction

        Qstream(i) = mdot*cp*abs(Tout-Tin);

    end

    % Reynolds and Prandtl numbers

    Re = 4*mdot/(pi*D*mu);
    Pr = cp*mu/k;

    % Film heat-transfer coefficient

    if isnan(hFix)

        if Re < 2300
            Nu = 3.66;
        else
            Nu = 0.026*Re^0.8*Pr^(1/3);
        end

        h = Nu*k/D;

    else
        h = hFix;
    end

    prop(i,:) = [mdot rho mu k cp Re Pr h];

end

%% HEAT EXCHANGER DESIGN

Result = zeros(nHX,8);

for j = 1:nHX

    hot = find(strcmp(S(:,1),HX{j,2}));
    cold = find(strcmp(S(:,1),HX{j,3}));

    Qhot = Qstream(hot)/1000;
    Qcold = Qstream(cold)/1000;

    Qavg = (Qhot+Qcold)/2;

    hhot = prop(hot,8);
    hcold = prop(cold,8);

    % Clean overall heat-transfer coefficient

    Uclean = 1/(1/hhot+1/hcold);

    % Fouled overall heat-transfer coefficient

    Udirty = 1/(1/Uclean+Rf_hot+Rf_cold);

    LMTD = HX{j,4};

    % Heat-transfer area

    A = Qavg*1000/(Udirty*LMTD);

    Result(j,:) = [Qhot Qcold Qavg hhot hcold Udirty LMTD A];

end

%% DISPLAY STREAM PROPERTIES

StreamProperties = array2table(prop,...
    'VariableNames',{'mdot','rho','mu','k','Cp','Re','Pr','h'});

StreamProperties.Properties.RowNames = S(:,1);

disp('STREAM PROPERTIES')
disp(StreamProperties)

%% DISPLAY HEAT EXCHANGER RESULTS

ExchangerResults = array2table(Result,...
    'VariableNames',{'Qhot_kW','Qcold_kW','Qavg_kW',...
    'hhot','hcold','U','LMTD_K','Area_m2'});

ExchangerResults.Properties.RowNames = HX(:,1);

disp('HEAT EXCHANGER DESIGN RESULTS')
disp(ExchangerResults)

%% LOCAL FUNCTIONS

function [rho,mu,k,cp] = gasProperties(T,P,flow)

    R = 8.314462;

    MW = [2.016 28.01 18.015 16.043 28.014 31.999 17.031];

    Tc = [33.19 132.86 647.1 190.56 126.2 154.58 405.4];

    Pc = [12.98 34.99 220.64 45.99 33.98 50.43 113.5]*1e5;

    omega = [-0.216 0.049 0.344 0.011 0.037 0.022 0.256];

    y = flow/sum(flow);

    Mmix = sum(y.*MW);

    % Smith-Van Ness ideal-gas mixture Cp at mean temperature

    Cp = cpIGspecies(T);

    cpMol = sum(y.*Cp);

    cp = cpMol/(Mmix/1000);

    % Peng-Robinson EOS

    kappa = 0.37464 + 1.54226*omega - 0.26992*omega.^2;

    Tr = T./Tc;

    alpha = (1+kappa.*(1-sqrt(Tr))).^2;

    ai = 0.45724*R^2.*Tc.^2./Pc.*alpha;

    bi = 0.07780*R.*Tc./Pc;

    amix = 0;

    for a = 1:length(y)
        for b = 1:length(y)
            amix = amix+y(a)*y(b)*sqrt(ai(a)*ai(b));
        end
    end

    bmix = sum(y.*bi);

    A = amix*P*1e5/(R^2*T^2);

    B = bmix*P*1e5/(R*T);

    coeff = [1 -(1-B) (A-3*B^2-2*B) ...
             -(A*B-B^2-B^3)];

    zroots = roots(coeff);

    realRoots = real(zroots(abs(imag(zroots))<1e-8));

    Z = max(realRoots);

    rho = P*1e5*(Mmix/1000)/(Z*R*T);

    % Chapman-Enskog pure component viscosities

    sigma = [2.827 3.69 2.641 3.758 3.798 3.467 2.9];

    eps = [59.7 91.7 809.1 148.6 71.4 106.7 558.3];

    Tstar = T./eps;

    Omega = 1.16145*Tstar.^(-0.14874) ...
          + 0.52487*exp(-0.7732*Tstar) ...
          + 2.16178*exp(-2.43787*Tstar);

    mui = 2.6693e-6*sqrt(MW*T)./(sigma.^2.*Omega);

    % Wilke mixture viscosity

    mu = 0;

    for a = 1:length(y)

        denominator = 0;

        for b = 1:length(y)

            phi = (1+sqrt(mui(a)/mui(b))*(MW(b)/MW(a))^0.25)^2 ...
                  /sqrt(8*(1+MW(a)/MW(b)));

            denominator = denominator+y(b)*phi;

        end

        mu = mu+y(a)*mui(a)/denominator;

    end

    % Eucken thermal conductivity

    k = mu*(cpMol+1.25*R)/(Mmix/1000);

end


function Cp = cpIGspecies(T)

    % Species order: H2 CO H2O CH4 N2 O2 NH3
    % Smith-Van Ness Table C.1
    % Cp/R = A + B*T + C*T^2 + D/T^2

    R = 8.314462;

    A = [3.249 3.376 3.470 1.702 3.280 3.639 3.578];

    B = [0.422 0.557 1.450 9.081 0.593 0.506 3.020]*1e-3;

    C = [0 0 0 -2.164 0 0 0]*1e-6;

    D = [0.083 -0.031 0.121 0 0.040 -0.227 -0.186]*1e5;

    Cp = R*(A+B*T+C*T^2+D/T^2);

end


function deltaH = cpIGmixIntegral(T1,T2,flow)

    % Integrated mixture ideal-gas heat capacity
    % Output: J/mol
    % T1 and T2 in K

    R = 8.314462;

    y = flow/sum(flow);

    A = [3.249 3.376 3.470 1.702 3.280 3.639 3.578];

    B = [0.422 0.557 1.450 9.081 0.593 0.506 3.020]*1e-3;

    C = [0 0 0 -2.164 0 0 0]*1e-6;

    D = [0.083 -0.031 0.121 0 0.040 -0.227 -0.186]*1e5;

    deltaH_species = A*(T2-T1) ...
        + B/2*(T2^2-T1^2) ...
        + C/3*(T2^3-T1^3) ...
        + D*(1/T1-1/T2);

    deltaH = R*sum(y.*deltaH_species);

end


function [rho,mu,k,cp] = waterProperties(T)

    % Approximate liquid water properties

    Tc = T-273.15;

    rho = 997-0.70*(Tc-25);

    rho = max(rho,850);

    mu = 2.414e-5*10^(247.8/(T-140));

    k = -0.432 + 0.0057255*T - 8.078e-6*T^2 + 1.861e-9*T^3;

    cp = 4180;

end
