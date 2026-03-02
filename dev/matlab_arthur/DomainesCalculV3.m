%%%Calcul des domaines sur un profil 2D
%Version 3
%calcul sans lissage; le lissage est réalisé préalablement sur la topo 2D

function [Rlim_dom,Zlim_dom,Ztopo,theta,n_dom_interp]=DomainesCalculV3(Rtopo,Rlim_dom,Ztopo,Zlim_base,Ndom,theta)%,plot_domaines

%%% Calcul de la hauteur de chaque domaine

    Zlim_dom = NaN(1,Ndom);
    Zlim_dom(1,1) = Zlim_base/cos(theta(1)); %Premier domaine
    Rlim_dom2 = Rlim_dom; %initialiser
    
    if theta(2)-theta(1)<0 %si descente, allonger le 1er domaine
        Rlim_dom2(1) = Rlim_dom2(1) + Zlim_dom(1)*tan(abs(theta(2)-theta(1)));
    end
    
    n_dom_interp = []; %plus grand nombre de domaines pour interpolation

    for idom = 2:Ndom
        
        if theta(idom)-theta(idom-1)<=0 %Descente
            
            Zlim_dom(1,idom) = Zlim_dom(idom-1)./cos(abs(theta(idom)-theta(idom-1)));
        
        else %Remontee
            
            Idomx=[]; % vecteur idomx potentiels
            idx=0;
            while idx<idom
                idx=idx+1;
                Lx = Rtopo(idom)-(Rtopo(idx)+(Zlim_dom(idx)*sin(-theta(idx))));
                Hx = (Ztopo(idx)+Zlim_dom(idx)*cos(theta(idx)))-Ztopo(idom);
                Hx2 = (Ztopo(idx)+Zlim_dom(idx)*cos(theta(idx))+Rlim_dom2(idx)*sin(theta(idx)))-Ztopo(idom);
                
                ax = atan(Hx/Lx); %angle entre le coin gauche bas de idom et le coin gauche haut de idx
                adom = (pi()/2)+theta(idom); %angle 
                Ltemp = mean([Hx Hx2])*tan(theta(idom));
                Lx2 = Rtopo(idom)-(Rtopo(idx)+Rlim_dom2(idx)*cos(theta(idx)))-(Zlim_dom(idx)*sin(-theta(idx)));
                
                if adom > ax && Lx > Ltemp && Lx2 < Ltemp %abs(Lx) > abs(Ltemp) && Lx2 < Ltemp %&& Ltemp>0
                    Idomx = [Idomx idx];
                    % disp(['idom = ' num2str(idom) ' & idom_search = ' num2str(idx)])
                    %break
                end  
            end
            
            if ~isempty(Idomx)
                %disp(['angle idom = ' num2str(idom)])
                Ztemp = NaN(1,length(Idomx));
                Idomx = [Idomx idom-1];
                n_dom_interp = [n_dom_interp idom-min(Idomx)];
                
                for ee=1:length(Idomx)
                    id = Idomx(ee);
                    Hx = (Ztopo(id)+Zlim_dom(id)*cos(theta(id)))-Ztopo(idom);
                    Hx2 = (Ztopo(id)+Zlim_dom(id)*cos(theta(id))+Rlim_dom2(id)*sin(theta(id)))-Ztopo(idom);
                    Ltemp = max([Hx Hx2])*tan(theta(idom));
                    Ztemp(ee) = sqrt(max([Hx Hx2])^2 + Ltemp^2);
                    %Ztemp(ee) = (Zlim_dom(Idomx)+( max(Ztopo(Idomx), Ztopo(Idomx)+Rlim_dom(Idomx).*sin(theta(Idomx)))-Ztopo(idom)))./cos(abs(theta(idom)-theta(Idomx)));
                end
                % [~,I] = max(Ztemp); %le + grand Zlim_dom induit
                %[~,I] = max(max([Hx(Idomx); Hx2(Idomx)])); 
                % idomx = Idomx(I);
                % idomx = Idomx(end); %le dernier domaine trouvé
                
                [Zlim_dom(1,idom),imax] = max(Ztemp); %le + grand Zlim_dom induit
                
                %n_dom_interp = [n_dom_interp idom-Idomx(imax)]
                %Zlim_dom(1,idom) = max(Ztemp); %le + grand Zlim_dom induit
                %Zlim_dom(1,idom) = max([Hx(idomx) Hx2(idomx)])/cos(abs(theta(idom)-theta(idomx)));
            else
                idomx = idom-1;
                % disp(['idom = ' num2str(idom) ' & idom_search = idom-1'])
                
                Zlim_dom(1,idom) = (Zlim_dom(idomx)+( max(Ztopo(idomx), Ztopo(idomx)+Rlim_dom2(idomx)*sin(theta(idomx)))-Ztopo(idom)))/cos(abs(theta(idom)-theta(idomx)));            
            end
            
        end
        
        %si courbure vers le bas, on allonge le domaine precedent
        if (idom ~= Ndom) && (theta(idom+1)-theta(idom)<0)
            Rlim_dom2(idom) = Rlim_dom2(idom) + Zlim_dom(idom)*tan(abs(theta(idom+1)-theta(idom)));
        end
    end
    
    n_dom_interp = max(n_dom_interp)+3;
    
%     if plot_domaines==1
%         figure(23)
%         hold on  
%         for idom = 1:Ndom
%             draw_rectangle(Rtopo,Ztopo,Rlim_dom2,Zlim_dom,theta,idom,'r')
%             axis equal
%         end
%     end

end