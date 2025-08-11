%  PRÉCHAUFFE DU TORON DE CARBONE 1K – CONVECTION + RAYONNEMENT
%  Hypothèse:  Bi < 0,1 => T_centre_fibre ≈ T_surface_fibre
%  Tube cuivre Ø int. 3 mm – Vitesse 5 m/min – T_tube 250 °C – T_cible fibre 200 °C

clc; clear; close all;

%% PARAMÈTRES PROCÉDÉ
v        = 5/60;      % [m·s-1] vitesse (5 m/min)
T0       = 20;        % [°C]    température d’entrée fibre
Tcible   = 200;       % [°C]    température cible fibre sortie
Ttube    = 250;       % [°C]    température intérieure du tube chauffé
d_tube   = 3e-3;      % [m]     diamètre interne du tube
FS       = 1.75;       % [-]     facteur de sécurité sur la longueur
tex_g_per_km = 67;    % [g/km]  masse linéique toron 1K
g        = 9.81;      % [m/s^2]
p_atm    = 101325;    % [Pa]    pression atmosphérique 

%% PROPRIÉTÉS FIBRE
rho = 1750;           % [kg·m-3]
cp  = 709;            % [J·kg-1·K-1]
k   = 10;             % [W·m-1·K-1] conduction transverse effective (ordre de grd)
d   = 0.22e-3;        % [m]     diamètre équivalent toron
R   = d/2;
A   = pi*R^2;
alpha = k/(rho*cp);   % [m^2/s] diffusivité
mdot = rho*A*v;       % [kg·s-1] débit massique toron

%% COEFFICIENTS D'ÉCHANGE INTERNE (h_tot)
% Air confiné (quasi immobile) ~ conduction à travers l’entrefer annulaire
% Formule cylindrique -> ramenée au modèle "film" via corrFac (~0.2)
delta  = 0.5*(d_tube - d);         % [m] épaisseur radiale de l’entrefer
k_air  = 0.050;                    % [W/m·K] (≈ 200–300 °C)
h_air  = k_air / delta;            % film d’air stagnant

eps_f  = 0.90;                     % émissivité fibre
sigma  = 5.670374419e-8;           % [W·m-2·K-4]
TtubeK = Ttube + 273.15;
TmeanK = ((Ttube + Tcible)/2) + 273.15;
h_rad  = eps_f * sigma * (TtubeK^2 + TmeanK^2) * (TtubeK + TmeanK);

h_tot  = h_air + h_rad;            % [W·m-2·K-1] Convection + rayonnement

%% LONGUEUR NÉCESSAIRE
beta     = h_tot * pi * d / (mdot * cp);                 % [m-1]
L_base   = log( (Ttube - T0)/(Ttube - Tcible) ) / beta;  % sans F.S.
L_req    = FS * L_base;                                  % avec F.S.

%% INDICATEURS DE VALIDITÉ
Bi  = h_tot * R / k;                 % [-] Biot (uniformité radiale)
tau = rho*cp*R / h_tot;              % [s]  constante de temps radiale
Fo  = alpha * L_req / (v * R^2);     % [-]  Fourier basé sur la distance L_req

%% AFFICHAGE
fprintf('DIMENSIONNEMENT PRÉCHAUFFE (diametre tube 3 mm)\n');
fprintf('v = %.2f m/min | Ø tube = %.1f mm | FS = %.1f\n', v*60, d_tube*1e3, FS);
fprintf('h_conv : %6.1f W/m²K | h_rad : %6.1f W/m²K | h_total : %6.1f W/m²K\n', ...
        h_air, h_rad, h_tot);
fprintf('L_base : %6.2f cm | L_req (FS) : %6.2f cm\n',  L_base*100, L_req*100);
fprintf('Biot = %.3f (<< 0,1) | tau = %.3f s | Fo = %.2f\n', Bi, tau, Fo);

%% GRAPH MONTÉE EN TEMPÉRATURE
L_plot = linspace(0, L_req*1.1, 300);
Tsurf  = Ttube - (Ttube - T0) .* exp(-beta * L_plot);

figure('Color','w');
plot(L_plot*1000, Tsurf, 'LineWidth', 1.8); hold on; grid on;
yline(Tcible, 'r--', 'Tcible', 'LabelHorizontalAlignment','left');
yl = ylim;  yTxt = yl(1) + 0.02*(yl(2)-yl(1));
xline(L_base*1000, 'k-.');
text(L_base*1000, yTxt, sprintf('L_{base}=%.1f mm', L_base*1000), ...
     'HorizontalAlignment','center','VerticalAlignment','bottom');
xline(L_req*1000, 'k--');
text(L_req*1000, yTxt, sprintf('L_{req}=%.1f mm', L_req*1000), ...
     'HorizontalAlignment','center','VerticalAlignment','bottom');
xlabel('Longueur [mm]');  ylabel('Température [°C]');
title('Montée en température du toron 1K (tube Ø 3 mm, paroi 250 °C)');
legend('T fibre','T cible','Location','east');

%% TENSION MINIMALE & COUPLE DE RÉTENTION
% Poids linéique du toron
m_per_m = tex_g_per_km / 1e6;    % [kg/m]
w_lin    = m_per_m * g;          % [N/m]

% Jeu radial admissible dans le tube de Ø 3 mm
delta_max = 0.5 * (d_tube - d);  % [m]

% Tension minimale anti-flèche
T_min = w_lin*(L_req*2)^2/(8*delta_max);   % [N]
FS_tension   = 3.0;
T_reglage    = FS_tension * T_min;     % [N]

% Cœur de bobine vide (pire cas de transmission) : carton sur axe ABS
Di_core = 76e-3;          % [m] Ø intérieur
Do_core = 82e-3;          % [m] Ø extérieur
L_core  = 132e-3;         % [m] longueur utile
rho_core= 700;            % [kg/m^3]
mu_core = 0.15;           % [-] coefficient de frottement carton/axe
Ri = Di_core/2;  Ro = Do_core/2;

% Poids du cœur vide et capacité friction
V_core = pi * L_core * (Ro^2 - Ri^2);   % [m^3]
m_core = rho_core * V_core;             % [kg]
W_core = m_core * g;                    % [N]
tau_max    = mu_core * W_core * Ri;     % [N·m]
T_max_vide = tau_max / Ro;              % [N]
tau_dem    = T_reglage * Ro;            % [N·m] couple demandé

% Affichages – Validation
fprintf('\nVALIDATION TENSION & COUPLE (cœur de carton vide)\n');
fprintf('Portée L = %.0f cm — delta_max = %.2f mm — w = %.3e N/m\n', ...
        L_req*100, delta_max*1e3, w_lin);
fprintf('T_min (anti-flèche) = %.3f mN | T_reglage = %.3f mN\n', 1e3*T_min, 1e3*T_reglage);
fprintf('Cœur: Di=%.0f mm, Do=%.0f mm, L=%.0f mm, rho=%.0f kg/m^3, mu=%.2f\n', ...
        Di_core*1e3, Do_core*1e3, L_core*1e3, rho_core, mu_core);
fprintf('Poids cœur W = %.3f N | tau_max = %.4f N·m | T_max (vide) = %.3f N\n', ...
        W_core, tau_max, T_max_vide);
if T_reglage <= T_max_vide
    fprintf('OK : la tension de réglage est inférieurre à la tension générée par la friction du cœur vide.\n');
else
    fprintf('!!!PAS OK!!! : la tension de réglage dépasse la tension générée par la friction du cœur vide.\n');
end

% Comparatif visuel
figure('Color','w'); hold on; grid on;
bar(1, T_max_vide, 0.4, 'FaceAlpha', 0.3);
bar(2, T_reglage,  0.4, 'FaceAlpha', 0.3);
set(gca,'XTick', [1 2], 'XTickLabel', {'T_{max} (vide)', 'T_{réglage}'} );
ylabel('Tension [N]');
title('Capacité de friction au cœur vide vs tension de réglage');
yline(T_min, 'r--', 'T_{min} anti-flèche', 'LabelHorizontalAlignment','left');
text(1.5, T_min*1.02, sprintf('%.3f N', T_min), 'Color','r');

%% CALCUL TEMPÉRATURE MAX EXTERNE (TUBE SEUL vs HÉLICE)
% Tube chauffé + isolant + acier + convection naturelle cylindre horizontal + rayonnement.
% Ailettes : hélice inox (bande hélicoïdale).

% Données géométriques et matériaux
r_hot = 3.5e-3;       % [m] rayon élément chauffant (Ø 7 mm)
r_in  = 11.45e-3;     % [m] rayon intérieur tube d'acier (ID 22.9 mm)
r_out = 12.70e-3;     % [m] rayon extérieur tube d'acier (OD 25.4 mm)
Lth   = .25;        % [m]  longueur active (même que section chaude)
k_iso   = 0.045;      % [W/m/K]  laine
k_steel = 45.0;       % [W/m/K]  acier
T_hot = 250 + 273.15; % [K]     hypothèse conservatrice (élément à 250 °C)
T_inf =  25+ 273.15; % [K]     ambiance
eps_s = 0.70;         % [-]     émissivité acier brut

% Hélice inox
Lf_mm     = 15;       % [mm] hauteur radiale de l'ailette
t_fin_mm  = 0.5;      % [mm] épaisseur
pitch_mm  = 5.0;      % [mm] pas
k_fin     = 15.0;     % [W/m/K] inox

% Résistances de conduction radiale
R_iso   = log(r_in/r_hot)/(2*pi*Lth*k_iso);
R_steel = log(r_out/r_in )/(2*pi*Lth*k_steel);
R_cond  = R_iso + R_steel;
A_base  = 2*pi*r_out*Lth;

% Corrélation convection naturelle extérieure + rayonnement : itération sur Ts
Ts = (T_inf + T_hot)/2;
for it=1:80
    Tf=0.5*(Ts+T_inf); P=props_air(Tf,p_atm);
    nu=P.mu/P.rho; alpha_ext=P.k/(P.rho*P.cp); Pr=nu/alpha_ext;
    D=2*r_out; beta_ext=1/Tf;
    Ra=g*beta_ext*(Ts-T_inf)*D^3/(nu*alpha_ext);
    h_conv_ext = Nu_CC(Ra,Pr)*P.k/D;
    h_rad_ext  = eps_s*sigma*(Ts^2+T_inf^2)*(Ts+T_inf);
    h_tot_ext  = h_conv_ext + h_rad_ext;
    Ts_new = (T_hot + R_cond*h_tot_ext*A_base*T_inf)/(1 + R_cond*h_tot_ext*A_base);
    if abs(Ts_new-Ts)<1e-4, Ts=Ts_new; break; end, Ts=Ts_new;
end
q_no = (T_hot - Ts)/R_cond;
fprintf('\nTUBE NU  Ts = %.2f °C | q = %.2f W | h_conv = %.2f | h_rad = %.2f | A = %.4f m^2\n', ...
        Ts-273.15, q_no, h_conv_ext, h_rad_ext, A_base);

% Avec hélice inox (augmentation d’aire + rendement d’ailette)
Lf   = Lf_mm/1000;  t_fin = t_fin_mm/1000;  pitch = pitch_mm/1000;
Ts = (T_inf + T_hot)/2;
for it=1:120
    Tf=0.5*(Ts+T_inf); P=props_air(Tf,p_atm);
    nu=P.mu/P.rho; alpha_ext=P.k/(P.rho*P.cp); Pr=nu/alpha_ext;
    D=2*r_out; beta_ext=1/Tf;
    Ra=g*beta_ext*(Ts-T_inf)*D^3/(nu*alpha_ext);
    h_conv_ext = Nu_CC(Ra,Pr)*P.k/D;
    h_rad_ext  = eps_s*sigma*(Ts^2+T_inf^2)*(Ts+T_inf);
    h_surf     = h_conv_ext + h_rad_ext;

    % Géométrie hélice : surfaces & rendement (approx.)
    r_b=r_out; r_t=r_b+Lf; r_m=0.5*(r_b+r_t);
    nturns = Lth/pitch;
    l_mid  = hypot(2*pi*r_m, pitch);
    l_out  = hypot(2*pi*r_t, pitch);
    A_sides = 2 * (l_mid * Lf * nturns);   % deux faces de la lame
    A_edge  = l_out * t_fin * nturns;      % bord externe
    frac_base = max(0, 1 - t_fin/pitch);   % base encore exposée
    A_base_expo = 2*pi*r_b*Lth * frac_base;

    % Rendement d’ailette type plaque (ordre de grandeur)
    m  = sqrt( max(2*h_surf,1e-12)/max(k_fin*t_fin,1e-12) );
    eta = tanh(m*Lf)/max(m*Lf,1e-12); eta = max(0,min(1,eta));

    A_eff = A_base_expo + eta*(A_sides + A_edge);

    Ts_new = (T_hot + R_cond*h_surf*A_eff*T_inf)/(1 + R_cond*h_surf*A_eff);
    if abs(Ts_new-Ts)<1e-4, Ts=Ts_new; break; end, Ts=Ts_new;
end
q_fin = (T_hot - Ts)/R_cond;
fprintf('HELICE INOX  Ts = %.2f °C | q = %.2f W | h_conv = %.2f | h_rad = %.2f | A_eff = %.3f m^2 | eta = %.3f\n', ...
        Ts-273.15, q_fin, h_conv_ext, h_rad_ext, A_eff, eta);

%% VALIDATION (Ra/Re)
% Entrefer : delta = (d_tube - d)/2 ; on vérifie Ra_delta << 1708 et Re << 1
DeltaT  = (Ttube - Tcible);                  % [K]
TfK     = ((Ttube + Tcible)/2) + 273.15;     % [K]
Pfilm   = props_air(TfK,p_atm);

beta1  = 1/TfK;                               % [1/K]
nu    = Pfilm.mu / Pfilm.rho;                % [m^2/s]
alpha = Pfilm.k  / (Pfilm.rho*Pfilm.cp);     % [m^2/s]
Ra_delta = g * beta1 * DeltaT * delta^3 / (nu * alpha);

Re_toron = (Pfilm.rho * v * d) / Pfilm.mu;   % basé sur le diamètre du toron
h_film   = Pfilm.k / delta;                  % [W/m^2/K] modèle film conducteur

fprintf('\nVALIDATION \n');
fprintf('delta = %.3f mm | DeltaT = %.1f K | Tf = %.1f °C\n', 1e3*delta, DeltaT, TfK-273.15);
fprintf('mu=%.2e Pa·s | rho=%.3f kg/m^3 | k=%.3f W/m·K | cp=%.0f J/kg·K\n', ...
        Pfilm.mu, Pfilm.rho, Pfilm.k, Pfilm.cp);
fprintf('nu = %.2e m^2/s | alpha = %.2e m^2/s | beta1 = %.4f 1/K\n', nu, alpha, beta1);
fprintf('Ra_delta = %.3f  (seuil ~ 1708) -> ', Ra_delta);
if Ra_delta < 100
    fprintf('Conduction dominante (Nu ~ 1)\n');
elseif Ra_delta < 1708
    fprintf('Conduction majoritaire (transition possible)\n');
else
    fprintf('Convection naturelle possible \n');
end
fprintf('Re_toron = %.3f  (<< 1 => convection forcée négligeable)\n', Re_toron);

%% FONCTIONS LOCALES 
function P = props_air(T, p_atm)
% PROPRIÉTÉS AIR à T [K] — modèle simple (Sutherland + cp/k lois de puissance)
    Rair = 287.058;       % [J/kg/K]
    S    = 111;           % [K] Sutherland
    mu0  = 1.716e-5;      % [Pa·s] viscosité à 273.15 K
    P.mu  = mu0 * (T/273.15)^(3/2) * (273.15+S) / (T+S);
    P.rho = p_atm / (Rair*T);
    P.k   = 0.024 * (T/273.15)^0.90;
    P.cp  = 1007;         % [J/kg/K]
end

function Nu = Nu_CC(Ra,Pr)
% Churchill–Chu (cylindre horizontal, convection naturelle) — Nu moyen
    Nu = (0.60 + (0.387*Ra^(1/6))/((1+(0.559/Pr)^(9/16))^(8/27)))^2;
end
