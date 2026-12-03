% Film coefficients (Bird, Stewart, Lightfoot Eq. 14.3-16) for each stream
%% PARAMETERS =================
R = 8.314462;   % J/mol/K
% Columns: name, Tin(C), Tout(C), P(bar), D(m), phase('v'/'l'), mdot(kg/s; NaN = from kmol/day),
% hFix(W/m2K; NaN = use correlation, number = phase-change stream), flows [H2 CO H2O CH4 N2 O2 NH3] kmol/day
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
% Heat exchangers: name, hot stream, cold stream, LMTD from your table (K)  (not used below)
HX = {
 'H_H01'     'H_ST06'   'H_ST04'    363.820442
 'H_H02_BFW' 'Z_ST03'   'Z_ST08'    271.3717155
 'H_H03_BFW' 'HZ1_ST09' 'Z_ST10'    41.15551904
 'H_H03_CW'  'HZ2_ST09' 'Z_ST12'    27.36055236
 'N_H02'     'H_ST09'   'N_ST08'    293.4943239
 'A_H01'     'Z_ST02'   'A_ST01'    133.4993758
 'A_H04'     'Z_ST01'   'A_ST09(3)' 249.1013966
};
%% MAIN =================
F = fluidProps();
n = size(S,1);
[rho, mdot, u, Re, Pr, h, cpStream] = deal(zeros(n,1));
for i = 1:n
    Tm = (S{i,2} + S{i,3})/2 + 273.15;   % mean temperature, K
    f = S{i,9}(:);
    x = f/sum(f);                        % mole fractions
    rho(i) = prDensity(x, Tm, S{i,4}*1e5, S{i,6}, F, R);
    if isnan(S{i,7})
        mdot(i) = sum(f)*1000/86400*(x'*F.M(:));   % kmol/day -> kg/s
    else
        mdot(i) = S{i,7};
    end
    u(i) = mdot(i)/(rho(i)*pi/4*S{i,5}^2);
    if S{i,6} == 'l'
        [mu,k,cp] = waterLiq(Tm);
    else
        [mu,k,cp] = gasProps(x, Tm, F, R);
    end
    Re(i) = 4*mdot(i)/(pi*S{i,5}*mu);
    Pr(i) = cp*mu/k;
    cpStream(i) = cp;
    h(i) = S{i,8};
    if isnan(h(i))   % no fixed value given -> use correlation
        h(i) = htc(Re(i), Pr(i), k, S{i,5});
    end
end
results = table(S(:,1), rho, mdot, u, Re, Pr, h, 'VariableNames', ...
    {'Stream','rho_kg_m3','mdot_kg_s','u_m_s','Re','Pr','h_W_m2K'});
disp(results)
%% HEAT EXCHANGER AREAS =================
% Duty Q = average of hot-side and cold-side sensible duties (mdot*cp*dT)
% U from the two film coefficients only (wall and fouling neglected)
% Area = Q/(U*LMTD), using the LMTD from the HX table
m = size(HX,1);
[Qh, Qc, Q, U, Area] = deal(zeros(m,1));
for j = 1:m
    ih = find(strcmp(S(:,1), HX{j,2}));   % hot stream row
    ic = find(strcmp(S(:,1), HX{j,3}));   % cold stream row
    Qh(j) = mdot(ih)*cpStream(ih)*(S{ih,2} - S{ih,3});   % W
    Qc(j) = mdot(ic)*cpStream(ic)*(S{ic,3} - S{ic,2});   % W
    Q(j) = (Qh(j) + Qc(j))/2;
    U(j) = 1/(1/h(ih) + 1/h(ic));                        % W/m2K
    Area(j) = Q(j)/(U(j)*HX{j,4});                       % m2
end
hxResults = table(HX(:,1), Qh/1e3, Qc/1e3, Q/1e3, U, [HX{:,4}]', Area, 'VariableNames', ...
    {'Exchanger','Qhot_kW','Qcold_kW','Qavg_kW','U_W_m2K','LMTD_K','Area_m2'});
disp(hxResults)
%% FUNCTIONS =================
function F = fluidProps()
% Order of all property vectors: H2 CO H2O CH4 N2 O2 NH3
F.Tc = [33.19 132.85 647.10 190.56 126.20 154.58 405.40];
F.Pc = [13.13 34.94 220.64 45.99 33.98 50.43 113.53]*1e5;
F.w  = [-0.216 0.045 0.344 0.011 0.037 0.022 0.253];
F.M  = [2.016 28.010 18.015 16.043 28.014 31.999 17.031]/1000;   % kg/mol
F.sg = [2.827 3.690 2.641 3.758 3.798 3.467 2.900];   % Lennard-Jones sigma
F.ek = [59.7 91.7 809.1 148.6 71.4 106.7 558.3];      % Lennard-Jones eps/k
% Smith-Van Ness Table C.1: Cp/R = A + B*T + C*T^2 + D/T^2
F.cp = [
    3.249  0.422e-3   0        0.083e5
    3.357  1.057e-3   0       -0.031e5
    3.470  1.450e-3   0        0.121e5
    1.702  9.081e-3  -2.164e-6 0
    3.280  0.593e-3   0        0.040e5
    3.639  0.506e-3   0       -0.227e5
    3.578  3.020e-3   0       -0.186e5
];
end
function rho = prDensity(x,T,P,phase,F,R)
% Peng-Robinson density of a mixture (no binary interaction parameters)
x = x(:)';
Tc = F.Tc;  Pc = F.Pc;  w = F.w;  M = F.M;
kap = 0.37464 + 1.54226*w - 0.26992*w.^2;
ai = 0.45724*(R*Tc).^2./Pc .* (1 + kap.*(1-sqrt(T./Tc))).^2;
bi = 0.07780*R*Tc./Pc;
a = x*sqrt(ai'*ai)*x';
b = x*bi';
A = a*P/(R*T)^2;
B = b*P/(R*T);
r = roots([1, -(1-B), A-3*B^2-2*B, -(A*B-B^2-B^3)]);
r = real(r(abs(imag(r))<1e-9 & real(r)>B));
if strcmp(phase,'l'), Z = min(r); else, Z = max(r); end
rho = (x*M')/(Z*R*T/P);
end
function [mu,k,cp] = gasProps(x,T,F,R)
x = x(:);  M = F.M(:);  sg = F.sg(:);  ek = F.ek(:);
A = F.cp(:,1);  B = F.cp(:,2);  C = F.cp(:,3);  D = F.cp(:,4);
% Pure-component ideal-gas heat capacities, J/mol/K
cpi = R*(A + B*T + C*T^2 + D/T^2);
% Chapman-Enskog viscosity
Ts = T./ek;
Om = 1.16145*Ts.^-0.14874 + 0.52487*exp(-0.77320*Ts) + 2.16178*exp(-2.43787*Ts);
mui = 2.6693e-6*sqrt(M*1000*T)./(sg.^2.*Om);
% Modified Eucken thermal conductivity
ki = mui./M.*(1.32*(cpi-R) + 1.77*R);
% Wilke mixing rule
phi = (1 + sqrt(mui./mui').*(M'./M).^0.25).^2 ./ sqrt(8*(1 + M./M'));
d = phi*x;
mu = sum(x.*mui./d);
k  = sum(x.*ki./d);
% Mixture mass-specific heat capacity, J/kg/K
cp = sum(x.*cpi)/sum(x.*M);
end
function [mu,k,cp] = waterLiq(T)
mu = 2.414e-5*10^(247.8/(T-140));
k = -0.5752 + 6.397e-3*T - 8.151e-6*T^2;
% Smith-Van Ness Table C.3
cp = 8.314462*(8.712 + 1.25e-3*T - 0.18e-6*T^2)/0.018015;
end
function h = htc(Re, Pr, k, D)
% BSL Eq. 14.3-16 (Sieder-Tate, turbulent): Nu = 0.026 Re^0.8 Pr^(1/3) (mu_b/mu_wall)^0.14
% Wall temperature is unknown, so the viscosity ratio is taken as 1
% Below Re = 2100 (BSL onset of turbulence): fully developed laminar Nu = 3.66
if Re < 2100
    Nu = 3.66;
else
    Nu = 0.026*Re^0.8*Pr^(1/3);
end
h = Nu*k/D;
end
function L = lmtdCounter(Thi, Tho, Tci, Tco)
d1 = Thi - Tco;  d2 = Tho - Tci;
if abs(d1 - d2) < 1e-9, L = d1; else, L = (d1 - d2)/log(d1/d2); end
end