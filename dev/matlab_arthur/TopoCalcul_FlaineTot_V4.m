function [Theta_vect,topo,alt_ref,R_profils,Z_profils,coordXYZ_coin,htopo]=TopoCalcul_FlaineTot_V4(coordXY,r_max,resol,d_Theta,zS,i_plot_topo)

% modif 29/06/2022: V3 ajout premier domaine fonction de zS
% modif 05/11/2022: V4 ajout correction position source suivant la pente
% locale

Theta_vect = 0:d_Theta:360-d_Theta; % 0deg à l'Est (1er calcul)

n_Theta = length(Theta_vect);

% chargement des 2 matrices IGN 1000x1000 (5m x 5m)
% load('topo/topoflaine_total.mat','topo'); 
load('data/topoflaine_total_filtre.mat','topo'); 

% resol = 10; %pas spatial en x et y [m]
%marge_r = resol; %marge pour le calcul aux derniers recepteurs
r_max = r_max+resol;
    
% Topographie totale (4 dalles)
topo.grid(isnan(topo.grid)) = 1750; %correction trou de la topo IGN

Xtopo = topo.x;
Ytopo = topo.y;

% Hauteur de la topo au point A (coordonnees x, y)
alt_ref = interp2(Xtopo,Ytopo,topo.grid,coordXY(1),coordXY(2));
    

%% Definition profils R,Z

% Longueur premier domaine selon zS (fonction V3)
R1 = max([10 round(zS/2/tand(45)/5)*5]); %arrondi a 5, minimum 10    
R_profils_base = repmat([0 R1:resol:r_max],n_Theta,1);

% Interpolation profils 2D
Xq1 = R_profils_base.*cosd(Theta_vect).';
Yq1 = R_profils_base.*sind(Theta_vect).';
Ztemp = interp2(Xtopo-coordXY(1),Ytopo-coordXY(2),topo.grid-alt_ref,Xq1,Yq1,'spline');
Z_profils_base = Ztemp - Ztemp(:,1);

%Premier angle en radians
theta1 = atan((Z_profils_base(:,2)-Z_profils_base(:,1))./(R_profils_base(:,2)-R_profils_base(:,1)));

zAdom = zS.*cos(theta1); %Hauteur A corrigee
RdA = zAdom.*sin(theta1); %Decalage negatif ou positif en R (Rcoin 1)
ZdA = RdA.*tan(theta1); %Decalage positif en Z (Zcoin 1)

R_profils = R_profils_base;
Z_profils = Z_profils_base;

% Correction position source
R_profils(:,1) = RdA;
Z_profils(:,1) = ZdA;

coordXYZ_coin = [coordXY(1)+RdA.*cos(Theta_vect).' coordXY(2)+RdA.*sin(Theta_vect).' alt_ref+ZdA]; 

% Origine en (0,0)
R_profils = R_profils - R_profils(1); 
Z_profils = Z_profils - Z_profils(1); 

%% 

%     marge_r = 5; %marge pour le calcul aux derniers recepteurs
%     r_max = r_max+marge_r;
%     
%     %longueur premier domaine selon zS (fonction V3)
%     %Rtopo = 0:resol:r_max;
%     R1 = max([10 round(zS/2/tand(45)/5)*5]); %arrondi a 5, minimum 10
%     Rtopo = [0 R1:resol:r_max]; 
%     
%     Xrelatif = Xtopo-coordXY_ref(1); %coord. relative au point source
%     Yrelatif = Ytopo-coordXY_ref(2);
%     
% Figure topo 3D
%col_topo = flipud(brewermap(129,'RdYlGn')); %'Greys'
        
    if i_plot_topo==1
        htopo=figure();
        
        topo.ax = axes;
        %mesh(Xtopo,Ytopo,topo.grid,'linewidth',0.3)
        %axis equal
       % view(2)
        mesh(topo.ax,Xtopo-coordXY(1),Ytopo-coordXY(2),topo.grid-alt_ref,'linewidth',0.3)
        
        %ax=gca; % get handle to axes of figure
        %colormap(col_topo)
        %view(0,90)
        axis equal
        xlim([-r_max-10 r_max+10])
        ylim([-r_max-10 r_max+10])
        
        % colorbar
        hold on
        %title('Topographie Flaine (5m x 5m)')
        %legend('topo')
        xlabel('$X$ [m]')
        ylabel('$Y$ [m]')
        zlabel('z [m]') %'Altitude [m]'
        
        Font = 12; %Fontsize 12
        set(gca,'fontsize',Font,'Layer','top','Box','on','TickLabelInterpreter','latex','LineWidth',1)
    
        for ii = 1:n_Theta %pour chaque angle theta
            plot3(Xq1(ii,:),Yq1(ii,:),Ztemp(ii,:),'-k','linewidth',2)
            drawnow
        end
        
        zlim([round(min(min(Z_profils)-15),-1) round(max(max(Z_profils)+15),-1)])
        
    else
        htopo = 'off';
    end
    

end
