% TEMPÉRATURE DE SURFACE DU GUIDAGE SACRIFICIEL
% Modèle 1D stationnaire :
%  Cuivre (T_tube) -> [conduction] -> face froide isolant (T1) -> [rayonnement + convection dans la fente] -> face guide (T2)
% Hypothèse : fente ventilée haut/bas.

clc; 
clear; 
close all;

%% PARAMÈTRES GÉNÉRAUX
T_amb  = 25;               % [°C] air ambiant
T_tube = 250;              % [°C] tube de cuivre (ou T_fus si plus bas)

% --- Isolant (ceramic fiber board)
t_iso   = 6e-3;            % [m] épaisseur 6 mm
k_iso   = 0.12;            % [W/m/K] 0,10–0,15 W/mK (200–300 °C)
eps_iso = 0.10;            % [-] RUBAN ALU (conservateur) sur la face côté fente

% --- Fente (entre isolant et guide) — convection ouverte verticale
gap   = 5e-3;              % [m] gap de 5 mm
h_con = 10;                % [W/m²K] ventilation naturelle

% --- Guidage sacrificiel (polymère vierge/pâle)
eps_gui = 0.80;            % [-] émissivité typique surface claire (polumere vierge)
T_HDT   = 55;             % [°C] HDT du polymère (PA6 de ALBIS)
T_fus   = 250;             % [°C] fusion si thermofusible 

% --- Constantes
sigma = 5.670374419e-8;    % Stefan-Boltzmann
toK   = @(Tc) Tc + 273.15; % °C -> K
toC   = @(Tk) Tk - 273.15; % K -> °C

%% FONCTIONS
% Facteur d'échange radiatif effectif entre deux grandes surfaces parallèles
eps_eff = 1 / ( 1/eps_iso + 1/eps_gui - 1 );   % [-]
qrad    = @(T1K,T2K) eps_eff * sigma * ( T1K.^4 - T2K.^4 ); % [W/m²], + de iso -> guide

% Énergie au travers de l'isolant (conduction plane)
qiso    = @(T1C) k_iso * (T_tube - T1C) / t_iso;           % [W/m²] (°C cohérents)

% Bilan convectif avec l'air de la fente (supposé ~ ambiant)
qconv1  = @(T1C) h_con * (T1C - T_amb);                    % [W/m²] de T1 vers air
qconv2  = @(T2C) h_con * (T2C - T_amb);                    % [W/m²] de T2 vers air

%% RÉSOLUTION
% Inconnues : T1 (°C) = face isolant côté fente ; T2 (°C) = face guide côté fente
% Équations (par unité d'aire) :
%   1) qiso(T1)  =  qconv1(T1)  +  qrad(T1K, T2K)
%   2) qconv2(T2) =  qrad(T1K, T2K)

F = @(X) [
    qiso(X(1)) - ( qconv1(X(1)) + qrad(toK(X(1)), toK(X(2))) );
    qconv2(X(2)) -   qrad(toK(X(1)), toK(X(2)))
];

% Point de départ (°C)
x0 = [ (T_tube+T_amb)/2 ,  (T_tube+T_amb)/3 ];

% Résolution par fsolve (Optimization Toolbox)
opts = optimoptions('fsolve','Display','off','FunctionTolerance',1e-9,'StepTolerance',1e-9);
[x,~,exitflag] = fsolve(F, x0, opts);
T1 = x(1);  T2 = x(2);   % [°C]

% Flux à la solution
q_rad  = qrad(toK(T1), toK(T2));
q_iso_ = qiso(T1);
q_c1   = qconv1(T1);
q_c2   = qconv2(T2);

%% AFFICHAGE DES RÉSULTATS 
fprintf('RÉSULTATS\n');
fprintf('T_tube = %.0f °C | T_amb = %.0f °C | k_iso = %.3f W/mK | t_iso = %.1f mm\n', ...
        T_tube, T_amb, k_iso, t_iso*1e3);
fprintf('gap = %.1f mm | h_con = %.1f W/m²K | eps_iso = %.2f | eps_gui = %.2f\n\n', ...
        gap*1e3, h_con, eps_iso, eps_gui);

fprintf('Face isolant (côté fente)   T1 = %.1f °C\n', T1);
fprintf('Face guidage (côté fente)   T2 = %.1f °C\n', T2);
fprintf('Flux conduction isolant   q_iso = %.1f W/m²\n', q_iso_);
fprintf('Flux convection fente     q_c1  = %.1f W/m² (côté isolant)\n', q_c1);
fprintf('Flux convection fente     q_c2  = %.1f W/m² (côté guide)\n', q_c2);
fprintf('Flux radiation            q_rad = %.1f W/m² (iso -> guide)\n\n', q_rad);

