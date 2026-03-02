% Function for spherical impedance coefficient.
% Comments: developpe a partir du modele phenomenologique Hamet et Berengier
% pour une reaction Ã©tendue avec effet de l epaisseur
%
%     Arthur Guibard  juillet 2020
%
function [Betae] = coef_beta_Li_PE(f,T0,P0,Rs,Om,q2,e,cost)
    
    % Calcul the reflection coefficient Rp
    % e : thickness
    % theta : incidence angle
    % Rs : Flow resistivity
    % f : frequency
    % c0 : sound speed
    % T0 : Tdeges+273.15
    % rhoc : densitÃ© d'un fluide Ã©quivalent reprÃ©sentant le comportement acoustique du poreux
    
    %Constantes
    gamma = 1.4; %rapport des chaleurs spÃ©cifiques
    rGP = 287; %cst gaz parfaits
    Np = 0.7; %nombre de Prandtl
    
    c0 = sqrt(gamma*rGP*T0); %modifier le c0 dans la neige avec un T0 neige?
    rho0 = P0/(rGP*T0); %masse volumique de l'air
    k0 = 2*pi*f/c0; %nombre d'onde dans l'air
    
    %%% Modele Hamet & Berengier
    
    fu = Om*Rs/(2*pi*rho0*q2); %effet de la viscosite
    ft = Rs/(2*pi*rho0*Np); %effet thermique
    pg = rho0*q2*(1 + 1i*fu./f); %densite dynamique complexe
    kg = (gamma*P0)./(1+(gamma-1)./(1-1i.*f./ft)); %module de compressibilitÃ©
    
    Zc = sqrt(pg.*kg)/Om; %impedance caracteristique
    %Znorm = Zc/(rho0*c0); 
    %B = 1./Znorm;
    omega = 2*pi*f;
    kc = omega.*sqrt(pg./kg); %nombre d'onde dans la couche
    
    %%% RÃ©action Ã©tendue

    %Reflexion etendue avec effet d epaisseur
    rhoc = kc.*Zc./omega; %densitÃ© du fluide Ã©quivalent
    n1 = kc./k0; %indice des nombres d'onde
    m1 = rho0./rhoc; %indice des densitÃ©s
    
    %Admittance
    Betae = -1i*m1.*sqrt(n1.^2-1+cost^2).*tan(k0*e.*sqrt(n1.^2-1+cost^2)); %with hard-backed layer
    
    % Bnorm = Betae;
    
    %Coef reflexion onde plane
    % Rp1_et = (cost-Bnorm)./(cost+Bnorm);
    
    %Distance numerique
%     w1 = sqrt(1i*k0*R2/2).*(cost+Betae);

    %F(w), with Faddeeva function : w(x)=exp(-xÂ²)*erfc(-ix)
%     F1 = 1+1i*sqrt(pi)*w1.*fadf(w1);

    %Coef reflexion onde spherique
%     Q1_et = Rp1_et+(1-Rp1_et).*F1;
    
end