% Ceff selon les profils Monin-Obukhov

%Uangle = direction de propa - direction du vent
%Hauteur verticale ./sol pour la temperature

%maj 17/03/2022 : DirVent et DirPropa en sens trigo + 0deg à l'Est


function [Ceff,Uplot,Tplot]=Ceff_MO_V4(zdom,zabs,z0,LMO,T0K,Thetastar,Ustar,DirVent,DirPropa)
                          
%Constantes
    alpha0 = -0.01;
    kappa = 0.41; % constante de von Kármán
    rGP = 287; %cst gaz parfaits
    %rhocp = 1230; % masse volumique x capacite calorifique (air)
    %g = 9.81; % acceleration de la gravite
    %Cp = 1004; %chaleur specifique air à pression constante [J.K-1.kg-1]
    %rho0 = P0/(rGP*T0);

%Calcul profils

    zabs_sol = zabs-zabs(:,1); %Hauteur verticale ./sol pour la temperature
    
    if LMO > 0
        % disp('Stable')

        % equations (N21) et (N23) de Salomons
        a1 = Ustar/kappa.*log((zdom+z0)/z0);
        % a2 = Ustar/kappa*5.*zplot/LMO;
        % Uplot = ( a1 + a2 );
        Uplot = ( a1 ); %Forcage logarithmique vent
        
        b1 = T0K + Thetastar/kappa.*( log((zabs_sol+z0)/z0) );
        b2 = T0K + Thetastar/kappa.*5.*zabs_sol/LMO; 
        Thetaplot = ( b1 + b2 ) - T0K; 
        % Thetaplot = b1; %Forcage log
        Tplot = Thetaplot + alpha0.*zabs_sol;

    else % L < 0
        % disp('Instable')

        % trace des differentes composantes de U et Theta
        x = (1 - 16.*zdom/LMO).^(1/4); % variable intermediaire
        a1 = Ustar/kappa.*log((zdom+z0)/z0);
        a2 = Ustar/kappa.*-2.*log(0.5+0.5.*x);
        a3 = Ustar/kappa.*-log(0.5+0.5.*x.^2);
        a4 = Ustar/kappa.*( 2.*atan(x) - pi/2 );
        Uplot = ( a1 + a2 + a3 + a4 );

        b1 = T0K + Thetastar/kappa.*( log((zabs_sol+z0)/z0) );
        b2 = T0K + Thetastar/kappa.*( -2.*log(0.5+0.5.*x.^2) );
        Thetaplot = ( b1 + b2 ) - T0K;
        Tplot = Thetaplot + alpha0.*zabs_sol;
    end

    %Determination C effectif: vent et dir. propa meme sens trigo et meme ref 0deg
    
    Ceff = sqrt(1.4*rGP.*Tplot) + Uplot.*cosd(DirVent-DirPropa);

end

%% Application simple
% %zdom = [0:0.01:20];
% Ustar = 0;
% Qh = -100;
% Theta_profil = 90;
% [c_z,Uplot,Tplot] = CeffMoninObukhovQh_V2(zdom,z0,P0,T0,Qh,Ustar,DirVent,Theta_profil);
% figure()
% subplot(1,2,1)
% plot(Tplot,zdom)
% subplot(1,2,2)
% plot(Uplot,zdom)


        