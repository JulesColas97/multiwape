%% Propagation sur un sol impedant avec equation parabolique WAPE avec
% variation de l'indice de refraction 
% Starter de Salomons
% 27/02/2020 - Didier Dragna _ 26/03/2021 Arthur Guibard

%% VERSION
%maj 28/07/2021 : calcul statistiques kurtosis et skewness espaces actifs
%calcul parallel
%maj 01/09/2021 : modification calcul des tailles de domaines Zlim_dom etc
%maj 19/10/2021 : modification calcul profil température selon Zabs
%maj 02/03/2022 : modif pour tests 1000Hz à 800m
%maj 04/03/2022 : modif pour Calcul Sujet these 2, partie 1
%(variabilité de l'espace actif selon les périodes d'activité vocale)
%(d_r=2, fit meteo, SNR fixe, point source fixe, zS=30m)
% V12 correction : zS_dom1 = zS*cos(theta(1))
% V13 correctons :
% r_min = max([round(zS/tand(45)/d_r)*d_r 10]);
% TopoCalcul_FlaineTot_V3 (1er domaine fonction de zS)

% Modif 28/10/2022 pour detection:
% Correction horizontale de source (Rd)
% Inversion du vent avec -Ustar
% z_0 = 0.1

% V14 : modif initialisation starter (demande RAM diminuee)
% V15: Limite du calcul fixee selon Ageo, Aatm, et Seuil decroissance

% V17: calcul pour nouveau tableau complet article 3
% V18: calcul pour Tableau Sensibilite article 3

%% DATA
% Donnees meteo fitees saison 2021 Flaine (anémo 11m, et 3 temperatures)
% zS %hauteur source [m]
% r_max %distance r limit [m]
% d_Theta %pas angulaire en degres
% ProvVent_mes % Provenance du vent (0deg=nord) + sens horaire (non utile)
% DirVent_trigo %direction du vent (0deg=est) + sens trigo (utile)
% Ustar % Vitesse de friction (m/s)
% Tstar % Thetastar echelle de temperature
% Qh %Flux de chaleur sensible

% POUR UNE FREQUENCE UNIQUEMENT
% Calcul sur 1 coeur
% Sauvegarde a chaque angle et Recuperation ancien resultat


function []=func_ED_V18_sens(tt,r_max,d_Theta,freq) %,topocalc

%% Set mesure
%     numpos=3;
%     freq=1100;
%     r_max=1000;
%     d_Theta=90;
%     tt=2;

tStart = tic;

    i_plottopo = 0;
    rep_sauv = '0results/sens'; %'0results'
    
    load('data/DATA_sens_noLeq.mat','DATA_sens');
    %load('data/TabSens_noLeq.mat','TabSens');
    %load('data/Positions_Mat&Balises.mat','Positions'); %Positions
    load('data/topoflaine_total_filtre.mat','topo');

    %Verification resultats deja calcules sur theta
    foldername = [rep_sauv '/tt' num2str(tt)];
    filename = ['/ED_tt' num2str(tt) '_f' num2str(freq) '.mat'];
    [~,~,~] = mkdir(foldername); %create if no folder, no warning
        
    if exist([foldername filename],'file')
        load([foldername filename],'p_rec_tot','Delta_p_tot','z_rec_tot','T_calcul')
        i_recup = 1;
        T_calcul_old = T_calcul; clear T_calcul
    else
        i_recup = 0;
        T_calcul_old = 0;
    end
    
    % Parametres fixes
    P0 = 100*DATA_sens.P0_med; %Atmospheric pressure (Pa)
    
    %>> LMO et Thetastar definis avec Ustar et Qh
    
    % Parametres variables
    T0 = DATA_sens.TabSens.T0(tt); %(degC)    
    T0K = DATA_sens.TabSens.T0(tt)+273.15; % Temperature au sol (K)
    Qh = DATA_sens.TabSens.Qh(tt);
    Ustar = DATA_sens.TabSens.Ustar(tt);
    DirVent_trigo = DATA_sens.TabSens.WD(tt);
    Humr = DATA_sens.TabSens.RH(tt); % Humidite relative [%]
    
    freq_vect = freq; %pour sauvegarde
    
    alt_rec = 15; % altitude recepteurs (sources oiseaux)
    z0 = 0.1; %rugosite
    zS = 1.5; % hauteur source (balise)
    resol = 5; %resolution spatiale sur R_profils
    
    % Balises variable
    %coordXY = [Positions.X.B(numpos)-topo.cornerx Positions.Y.B(numpos)-topo.cornery];
    coordXY = [DATA_sens.TabSens.Xbalise(tt) DATA_sens.TabSens.Ybalise(tt)];
    
%% Meteo
    gamma = 1.4; %rapport des chaleurs specifiques
    rGP = 287; %cst gaz parfaits 
    
    % Profils meteo
    c0 = sqrt(gamma*rGP*T0K); %celerite de reference @ 0m
    %DirPropa : fixee par Theta_vect
    
    % Coefficient d'abs atmos
    alpha = atm_absorption_V2(T0K,P0,Humr,freq);
    
    
%% Data topo Flaine
    %calcul des profils 2D
    %Theta_vect,topo,alt_ref,R_profils,Z_profils,coordXYZ_coin,htopo
    [Theta_vect,~,~,R_profils,Z_profils,~,~] = TopoCalcul_FlaineTot_V4(coordXY,r_max,resol,d_Theta,zS,i_plottopo); % sort la matrice profils 2D   
    
    n_Theta = length(Theta_vect);
    
    d_r = 1; % pas spatial recepteur
    r_min = max([round(zS/tand(45)/d_r)*d_r 10]); %distance min source-recepteur
    r_rec = (r_min:d_r:(r_max-d_r)); %positions recepteurs
    
%% Frequence de resolution

    nf = 1; %length(freq_vect);
    
%% Limite r du calcul (fixee sans BN)
    
%     BN = DATA_sens.TabSens.Leq(tt);
%     LS = 85; %Ls = Lw-11
%     SNR = DATA_sens.SNR; % performance 95% a 0.9dB
%     DeltaLmax = 6; % marge pour tenir compte du renforcement (topo+meteo)
%     Seuil_limite = -LS+BN+SNR-DeltaLmax; % Seuil decroissance limite calcul (Seuil-DeltaL max)
%     
%     R = (1:1:1000).';
%     
%     Dec_atm = -20.*log10(exp(repmat(alpha,length(R),1).*R));  %decroissance champ libre + Att atmos
%     Dec_geo = -10*log10(R.^2);
%     PL = Dec_geo + Dec_atm;
% 
%     [~,I] = min(abs(PL-Seuil_limite));
    R_limit = r_max; %R(I);
    
    % Dernier domaine a calculer
    Idom_limit = find(R_profils(1,:)>R_limit,1,'first')-1;
    
    
%% Impedance parametres

    e = 0.15; % epaisseur (m) pour reaction locale
    Rs = 20e3; % resistivite au passage de l'air (Pa.s.m^-2)
    Om = 0.6; % porosite (0->1)
    q2 = 1/Om; % tortuosite 1.3 (>1) 1/Om
    costheta = 0; %1; %angle incidence PE

    %Beta = Beta_vect(ii);
    Beta = coef_beta_Li_PE(freq,T0K,P0,Rs,Om,q2,e,costheta); %calcul Beta_e
    
%% BOUCLE THETA

if i_recup == 1 % Si le fichier resultat existe
    n_start = find(isnan(p_rec_tot(:,1,1)),1); %find the first NaN
else
    n_start = 1;
    p_rec_tot = NaN(n_Theta,length(r_rec),nf); %niveau de pression
    z_rec_tot = NaN(n_Theta,length(r_rec)); 
    Delta_p_tot = NaN(n_Theta,length(r_rec),nf); %niveau relatif au champ libre
end

    %%% Calcul sur 1 coeur
for jj=n_start:n_Theta %calul en sens trigo (90deg = nord)

    Ztopo_base = Z_profils(jj,:); %profil altitude relative 
    Rtopo = R_profils(jj,:);
    
    % Calcul des domaines (Rlim_dom et theta :l'angle ./horizontal) 
    theta_base = NaN(1,length(Rtopo)-1);
    Rlim_dom_base = NaN(1,length(Rtopo)-1);
    
    for i=1:length(Rtopo)-1
        dist = sqrt((Rtopo(i+1)-Rtopo(i))^2+(Ztopo_base(i+1)-Ztopo_base(i))^2);
        Rlim_dom_base(i) = dist; %longueur du domaine
        theta_base(i) = asin((Ztopo_base(i+1)-Ztopo_base(i))/dist); %angle en radians
    end
    
    Ndom = length(theta_base);
    
    % Hauteur de chaque domaine
    %Premier domaine (condition sur la ligne de mire)
    [~,locs] = findpeaks(Ztopo_base);
    if isempty(locs)   
        [~,Ipeak] = max(Ztopo_base);
        locs = [locs Ipeak length(Ztopo_base)];
    end
    
    Zstart = NaN(1,length(locs));
    for kk=1:length(locs)
        %los = zS +((Ztopo(locs(kk))-zS)/Rtopo(locs(kk))).*Rtopo; %ligne of sight
        if Ztopo_base(locs(kk)) < zS 
            Zstart(kk) = NaN;
        else
            Zstart(kk) = max(zS +((Ztopo_base(locs(kk))+10-zS)/Rtopo(locs(kk))).*Rtopo(1:locs(kk)) - Ztopo_base(1:locs(kk)));
        end
    end

    Zlim_base = max([Zstart, 40, zS+20, R_limit/10]); %r_max/10
    
    % domaines suivants    
    [Rlim_dom,Zlim_dom,Ztopo,theta,~] = DomainesCalculV3(Rtopo,Rlim_dom_base,Ztopo_base,Zlim_base,Ndom,theta_base);
     
    % hauteur du domaine
     for idom = 1:Ndom
        if Zlim_dom(idom) >= r_max/2 && r_max >= 100 %limitation de la hauteur
            Zlim_dom(idom) = r_max/2; %250
        end
     end
     
    Rcoin = zeros(1,Ndom);
    Zcoin = zeros(1,Ndom); 
    for idom = 1:Ndom-1
        %Calcul du nouveau coin avec Rlim_dom base définit par Ztopo, Rtopo
        Rcoin(idom+1) = Rlim_dom(idom)*cos(theta(idom)) + Rcoin(idom);
        Zcoin(idom+1) = Rlim_dom(idom)*sin(theta(idom)) + Zcoin(idom);
    end
    
    %hauteur source corrigee
    zS_dom1 = zS*cos(theta(1));
    
    % Positions recepteurs
    z_rec = interp1(Rtopo,Ztopo,r_rec,'spline','extrap')+alt_rec; % Methode directe pour zR
    z_rec_tot(jj,:) = z_rec;
    
%% BOUCLE FREQ

p_rec_theta = NaN(length(r_rec),nf);
Delta_p_theta = NaN(length(r_rec),nf);

%for ii=1:nf
ii = 1;

    % Frequence de resolution
    %freq = freq_vect(ii); 
    %disp(['Freq = ' num2str(freq)]) 
    omega = 2*pi*freq;

    %phi_vect = [];
    p_rec_temp = NaN(length(r_rec),1); % niveau de pression
    Delta_p_temp = NaN(length(r_rec),1); % niveau relatif au champ libre
    
    % Celerite du son (reference)
    lambda = c0/freq;
    k0 = 2*pi/lambda;

    % Resolution spatiale
    dr_v = min([lambda/10 0.1]); %initial. Nb points minimum
    %dz = lambda/10;
    dz = dr_v;
    
%% Boucle rotation domaines

    % Parametres PML
    d_PML = 100; % nombre de points
    param = 250/dz;
    n = 2.5;

    nbz_dom = ceil(Zlim_dom/dz);
    
    phi_starter = cell(1,Ndom);
    R_starter = cell(1,Ndom);
    Z_starter = cell(1,Ndom);
    
    i_interp_starter = nbz_dom;
    
    for idom = 1:Ndom
        phi_starter{idom} = zeros(1,nbz_dom(idom));
        R_starter{idom} = -(0:dz:Zlim_dom(idom))'*sin(theta(idom)) + Rcoin(idom);
        Z_starter{idom} = (0:dz:Zlim_dom(idom))'*cos(theta(idom)) + Zcoin(idom);
    end
    z_dom1 = (0:dz:Zlim_dom(1));
    phi_starter{1} = sqrt(k0).*((1.3717-0.3701*(k0*(z_dom1-zS_dom1)).^2).*(exp(-1/3*(k0*(z_dom1-zS_dom1)).^2)) + ...
            (1-Beta)/(1+Beta)*(1.3717-0.3701*(k0*(z_dom1+zS_dom1)).^2).*(exp(-1/3*(k0*(z_dom1+zS_dom1)).^2)));
    
    % Si courbure vers le bas de idom+1, on allonge le domaine suivant
    Rlim_corr_dom = NaN(1,Ndom);
    for idom = 1:Ndom
        if (idom ~= Ndom)&&(theta(idom+1)-theta(idom)<0)
            Rlim_corr_dom(idom) = dr_v + Rlim_dom(idom) + Zlim_dom(idom)*tan(abs(theta(idom+1)-theta(idom)));
        else
            Rlim_corr_dom(idom) = dr_v + Rlim_dom(idom); % longueur du domaine
        end 
    end
    
for idom = 1:Idom_limit %Ndom

    % Parametres de la resolution
    Rlim = Rlim_corr_dom(idom);
    Zlim = Zlim_dom(idom);
    
    % Definition des vecteurs r et z
    nbr = ceil(Rlim/dr_v);
    dr = Rlim/(nbr-1);
    z = 0:dz:Zlim;                              
    r = 0:dr:Rlim;

    [Rloc,Zloc] = meshgrid(r,z); %coord. locales du domaine

    % Precision d'affichage en metres
    % nboutr = ceil(0.05/dr);
    % nboutz = ceil(0.05/dz);
    
    dimr = length(r);
    dimz = length(z);

    % Coefficient de la PML
    sigma = zeros(1,dimz);
    sigma_de = zeros(1,dimz);

    z_PML = dimz-d_PML; % hauteur de début de la PML

    sigma(z_PML:dimz) = param*((z(z_PML:dimz)-z(z_PML))./(d_PML*dz)).^n;
    sigma_de(z_PML:dimz) = param*n*((z(z_PML:dimz)-z(z_PML))).^(n-1)/(d_PML*dz)^n; %derivee en z

    % Definition des vecteurs pour la resolution
    nu = (1-1i*k0*dr)/4;
    mu = (1+1i*k0*dr)/4;

    c_vect = nu./((k0+1i*sigma/c0).^2).*(1/dz^2-1i*sigma_de./((omega+1i*sigma)*2*dz));
    f_vect = mu./((k0+1i*sigma/c0).^2).*(1/dz^2-1i*sigma_de./((omega+1i*sigma)*2*dz));
    b_vect = nu./((k0+1i*sigma/c0).^2).*(1/dz^2+1i*sigma_de./((omega+1i*sigma)*2*dz));
    e_vect = mu./((k0+1i*sigma/c0).^2).*(1/dz^2+1i*sigma_de./((omega+1i*sigma)*2*dz));

    c_vect(1) = c_vect(1) + b_vect(1);
    f_vect(1) = f_vect(1) + e_vect(1);

%% Propa

    % Starter
    phi = phi_starter{idom};
    phi(isnan(phi)) = 0;

    % Calcul de la pression
    phi_vect = NaN(dimz,dimr);
    phi_vect(:,1) = phi;

    % Pour carto 2D (figure(32))
    % Coord. X et Z absolues du domaine idom
    % Rd_abs = Rloc*cos(theta(idom)) - Zloc*sin(theta(idom)) + Rcoin(idom);
    Zd_abs = Rloc*sin(theta(idom)) + Zloc*cos(theta(idom)) + Zcoin(idom);   
    % R_source = sqrt(Rd_abs.^2 + (Zd_abs-zS).^2);

    % Profil de celerite du son dans le domaine Zloc(:,1)
    [c_z,~,~] = Ceff_MO_V5(Zloc.',Zd_abs.',z0,P0,T0K,Qh,-Ustar,DirVent_trigo,Theta_vect(jj));

    % Calcul phi_vect
    for kk = 2:dimr  
        n_z = c0./c_z(1,:);
        epsilon = n_z.^2-1;

        a_vect = 1+nu*epsilon-2*nu./((k0+1i*sigma/c0).^2*dz^2);
        d_vect = 1+mu*epsilon-2*mu./((k0+1i*sigma/c0).^2*dz^2);

        a_vect(1) = a_vect(1) + 2i*k0*Beta*dz*b_vect(1);
        d_vect(1) = d_vect(1) + 2i*k0*Beta*dz*e_vect(1);

        % multiplication    
        phi = mul_trid(e_vect(2:dimz),d_vect,f_vect(1:dimz-1),phi,dimz);
        % inversion 
        phi = res_trid(b_vect(2:dimz),a_vect,c_vect(1:dimz-1),phi,dimz);
        phi(dimz) = 0;                            

        phi_vect(:,kk) = phi;
    end 
                        
% Calcul module pression 3D et plot 2D pour verification
%     p_3D_dom = phi_vect(1:nboutz:end,1:nboutr:end)./sqrt(R_source(1:nboutz:end,1:nboutr:end)).*exp(-alpha*R_source(1:nboutz:end,1:nboutr:end));
%     %Lp_3D_dom = 20*log10(abs(p_3D_dom)/2e-5); %module de la pression avec atténuation atmosphérique 
%     PL_3D_dom = 20*log10(abs(p_3D_dom)/1);
% 
%     h32=figure(32);
%     pcolor(Rd_abs(1:nboutz:end,1:nboutr:end),Zd_abs(1:nboutz:end,1:nboutr:end),PL_3D_dom)
%     shading flat
%     hold on
%     axis equal
%     colorbar
%     %colormap(col_map)
%     caxis([-70 -20])

    % Calcul aux recepteurs
    for dd = 1:length(r_rec)
        % Coord. recepteurs dans le domaine
        rRm_dom = +(r_rec(dd) - Rcoin(idom))*cos(theta(idom)) + (z_rec(dd) - Zcoin(idom))*sin(theta(idom));
        zRm_dom = -(r_rec(dd) - Rcoin(idom))*sin(theta(idom)) + (z_rec(dd) - Zcoin(idom))*cos(theta(idom));
        
        if (rRm_dom >= Rloc(round(alt_rec/dz),1)) && (rRm_dom <= Rloc(round(alt_rec/dz),end))
            
        r_source = sqrt(r_rec(dd).^2 + (z_rec(dd)-zS).^2);
        
        Delta_p_temp(dd,1) = interp2(Rloc,Zloc,phi_vect,rRm_dom,zRm_dom,'linear',NaN)...
            .*sqrt(r_source);
        
        % Calcul de p_rec_temp(dd,1) par interpolation 
        ptemp = interp2(Rloc,Zloc,phi_vect,rRm_dom,zRm_dom,'linear',NaN)...
                ./sqrt(r_source).*exp(-alpha(ii)*r_source);
            
            if(isfinite(ptemp)) %on écrase pas la valeur idom-1 si NaN
                     p_rec_temp(dd,1) = ptemp;
            end
        end
    end

    % Pression dans le domaine idom
    phi_vect = phi_vect.*exp(1i*k0*Rloc);        
    
    
    % Interpolation aux straters suivants (anticipée)
    for ii_start = idom+1:Idom_limit %Ndom
    
            % Positions des starter dans le repere idom
            r_interp = +(R_starter{ii_start}-Rcoin(idom))*cos(theta(idom)) + ...
                (Z_starter{ii_start}-Zcoin(idom))*sin(theta(idom));
            z_interp = -(R_starter{ii_start}-Rcoin(idom))*sin(theta(idom)) + ...
                (Z_starter{ii_start}-Zcoin(idom))*cos(theta(idom));
       
            ir = find(r_interp >= 0 & r_interp <= Rlim_corr_dom(idom));
            iz = find(z_interp(ir) >= 0 & z_interp(ir) <= Zlim_dom(idom));
          
            if (min(ir(iz))<i_interp_starter(ii_start))
                if(i_interp_starter(ii_start) == nbz_dom(ii_start))
                   phi_starter{ii_start}(ir(iz)) = interp2(Rloc,Zloc,phi_vect,r_interp(ir(iz)),z_interp(ir(iz)),'spline',0)*exp(-1i*k0*Rlim_dom(idom));
                else
                   temp = phi_starter{ii_start};
                   phase_temp = angle(phi_starter{ii_start}(max(ir(iz))));
                   phi_starter{ii_start}(ir(iz)) = interp2(Rloc,Zloc,phi_vect,r_interp(ir(iz)),z_interp(ir(iz)),'spline',0)*exp(-1i*k0*Rlim_dom(idom));
                   phase_rac = angle(phi_starter{ii_start}(max(ir(iz))));
                   phi_starter{ii_start}(max(ir(iz))+1:end) = ...
                       abs(temp(max(ir(iz))+1:end)).*exp(1i*(angle(temp(max(ir(iz))+1:end)) + phase_rac - phase_temp)); 
                 end
                   i_interp_starter(ii_start) = min(ir(iz));
            end
    end
    
end %(end domaines)

    p_rec_theta(:,ii) = p_rec_temp; %pression par freq sur tous les domaines
    Delta_p_theta(:,ii) = Delta_p_temp; %pression relative au champ libre
        
% end %(end freq)

    % VALEURS EXPORTEES
    p_rec_tot(jj,:,:) = p_rec_theta;
    Delta_p_tot(jj,:,:) = Delta_p_theta;
    

    % Sauvegarde a chaque angle
    %foldername = [rep_sauv '/b' num2str(numpos) '/tt' num2str(tt)];
    %filename = ['/ED_b' num2str(numpos) '_tt' num2str(tt) '_f' num2str(freq) '.mat'];
    
    T_calcul = toc(tStart) + T_calcul_old;
    
    save([foldername filename],...
        'P0','T0','z0','Humr','c0','Ustar','Qh','DirVent_trigo','freq_vect',...
        'coordXY','Theta_vect','d_Theta','alt_rec','d_r','r_min','r_max','r_rec',...
        'z_rec_tot','zS','R_profils','Z_profils','p_rec_tot','Delta_p_tot','T_calcul',...
        'resol','e','Rs','Om','q2','R_limit')
    % ,'Thetastar', 
    
end %(end Theta_topo)

    % disp(['T_calcul = ' num2str(round(T_calcul/3600,1)) ' hours']) 
    
    % PL_rec_tot = 20*log10(abs(p_rec_tot));

end

