function alpha = atm_absorption_V2(T,Ps,hrin,f)
% A function to return the atmospheric attenuation of sound due to the vibrational relaxation times of oxygen and nitrogen.
% NOTE:  This function does not account for spherical spreading
%
% Usage: [a] = atm_absorption(T,P,RH,d,f)
%               a - attenuation of sound for input parameters in dB
%               T - temperature in deg K
%               P - static pressure in Pascal, equivalent of p_t in the norm ISO9613-1
%               RH - relative humidity in %
%               d - distance of sound propagation
%               f - frequency of sound (may be a vector)
%
%
% References:   Bass, et al., "Journal of Acoustical Society of America", (97) pg 680, January 1995.
%               Bass, et al., "Journal of Acoustical Society of America", (99) pg 1259, February 1996.
%               Kinsler, et al., "Fundamentals of Acoustics", 4th ed., pg 214, John Wiley & Sons, 2000.
%

Pso = 1.01325e+05; % reference static pressure (en Pa), equivalent of p_r in the norm ISO9613-1

%T = Tin + 273.15; % temp input in K
To1 = 273.15; % triple point in K
To = 293.15; % ref temp in K

%F = f.*Pso/Ps; % modified frequency 

% calculate saturation pressure
Psat = Pso*10^(10.79586*(1-(To1/T))-5.02808*log10(T/To1)+1.50474e-4*(1-10^(-8.29692*((T/To1)-1)))-4.2873e-4*(1-10^(-4.76955*((To1/T)-1)))-2.2195983);

h = hrin*Psat/Ps; % calculate the absolute humidity 

% Scaled relaxation frequency for Nitrogen
FrN = (To/T)^(1/2)*(9+280*h*exp(-4.17*((To/T)^(1/3)-1)))*(Ps/Pso);

% scaled relaxation frequency for Oxygen
FrO = (24+4.04e4*h*(.02+h)/(.391+h))*(Ps/Pso);

% attenuation coefficient in nepers/m
%alpha1 = (Ps/Pso).*F.^2.*(1.84e-11*(T/To)^(1/2) + (T/To)^(-5/2)*(1.275e-2*exp(-2239.1/T)./(FrO+F.^2/FrO) + 1.068e-1*exp(-3352/T)./(FrN+F.^2/FrN)));
%alpha2 = 8.686.*f.^2.*(1.84e-11*(T/To)^(1/2)/(Ps/Pso) + (T/To)^(-5/2)*(1.275e-2*exp(-2239.1/T)./(FrO+f.^2/FrO) + 1.068e-1*exp(-3352/T)./(FrN+f.^2/FrN)));
alpha = f.^2.*(1.84e-11*(T/To)^(1/2)/(Ps/Pso) + (T/To)^(-5/2)*(1.275e-2*exp(-2239.1/T)./(FrO+f.^2/FrO) + 1.068e-1*exp(-3352/T)./(FrN+f.^2/FrN)));

% calcul de l'angle max d'ouverture

% teta_max = 0.5*asin(X1_max*a/T0)*180/pi()
% en degres, avec T0 au sol, X1_max distance derinier recepteur
% a : gradient de celerite lineaire
% ajouter +2Â° de marge ?

end

% Note : we don't need to factorise alpha by 8.686 if we don't put the
% coefficient 0.115 in the exponentiel in the attenuation factor
% 8.686 * 0.115 = 1 

