function [eta,etaEd]=apostRes3(vh,Elem,Coord,n2ed,ed2el,area4e)

%%jump of uh on the edges%%

nrElem=size(Elem,1);
nrEdges=size(ed2el,1);
etaEd=zeros(nrEdges,1);
RR=zeros(nrElem,3);
eta=zeros(nrElem,1);

for i=1:nrEdges,
    Elem1=ed2el(i,3);
    Elem2=ed2el(i,4);
    curNode1=ed2el(i,1);
        curNode2=ed2el(i,2);
        curCoord1 = Coord(curNode1,:);
        curCoord2 = Coord(curNode2,:);
        lg=norm(curCoord1-curCoord2);
        cU=(Elem1-1)*6; 
        curNodes = Elem(Elem1,:);
        curCoords = Coord(curNodes,:);
        
        P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
        cg=(1/3)*(P1+P2+P3); % center of gravity           
        mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
        mk1=area4e(Elem1);
        hk1=sqrt(mk1);
        
        [N1,N2,N3]=Normal4ed(curCoords);
        N=[N1;N2;N3];
        curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
        for cj=1:3
            c=P1;
                    P1=P2;
                    P2=P3;
                    P3=c;
            if curEdges(cj)==i
                Normal_ed=N(cj,:);
                j1=cj;
                [gp,w,xg,yg]=gauss_ed(P1(1),P1(2),P2(1),P2(2));
            end
        end
        % if j1==1
        %     uxh_E1=vh(cU+1)+vh(cU+2)*(mp23(1)-cg(1))+vh(cU+3)*(mp23(2)-cg(2))+vh(cU+4)*(mp23(1)-cg(1))^2+vh(cU+5)*(mp23(2)-cg(2))^2+vh(cU+6)*(mp23(1)-cg(1))*(mp23(2)-cg(2))+vh(cU+7)*(mp23(1)-cg(1))^3+vh(cU+8)*(mp23(1)-cg(1))^2*(mp23(2)-cg(2))+vh(cU+9)*(mp23(1)-cg(1))*(mp23(2)-cg(2))^2+vh(cU+10)*(mp23(2)-cg(2))^3; 
        %     uxh_E1a=vh(cU+1)+vh(cU+2)*(P2(1)-cg(1))+vh(cU+3)*(P2(2)-cg(2))+vh(cU+4)*(P2(1)-cg(1))^2+vh(cU+5)*(P2(2)-cg(2))^2+vh(cU+6)*(P2(1)-cg(1))*(P2(2)-cg(2))+vh(cU+7)*(P2(1)-cg(1))^3+vh(cU+8)*(P2(1)-cg(1))^2*(P2(2)-cg(2))+vh(cU+9)*(P2(1)-cg(1))*(P2(2)-cg(2))^2+vh(cU+10)*(P2(2)-cg(2))^3;  
        %     uxh_E1b=vh(cU+1)+vh(cU+2)*(P3(1)-cg(1))+vh(cU+3)*(P3(2)-cg(2))+vh(cU+4)*(P3(1)-cg(1))^2+vh(cU+5)*(P3(2)-cg(2))^2+vh(cU+6)*(P3(1)-cg(1))*(P3(2)-cg(2))+vh(cU+7)*(P3(1)-cg(1))^3+vh(cU+8)*(P3(1)-cg(1))^2*(P3(2)-cg(2))+vh(cU+9)*(P3(1)-cg(1))*(P3(2)-cg(2))^2+vh(cU+10)*(P3(2)-cg(2))^3;   
        %      ue1=ue((Coord(curNodes(2),:)+Coord(curNodes(3),:))/2); ue2=ue(Coord(curNodes(2),:));  ue3=ue(Coord(curNodes(3),:));
        %   elseif j1==2
        %     uxh_E1=vh(cU+1)+vh(cU+2)*(mp13(1)-cg(1))+vh(cU+3)*(mp13(2)-cg(2))+vh(cU+4)*(mp13(1)-cg(1))^2+vh(cU+5)*(mp13(2)-cg(2))^2+vh(cU+6)*(mp13(1)-cg(1))*(mp13(2)-cg(2))+vh(cU+7)*(mp13(1)-cg(1))^3+vh(cU+8)*(mp13(1)-cg(1))^2*(mp13(2)-cg(2))+vh(cU+9)*(mp13(1)-cg(1))*(mp13(2)-cg(2))^2+vh(cU+10)*(mp13(2)-cg(2))^3;  
        %     uxh_E1a=vh(cU+1)+vh(cU+2)*(P3(1)-cg(1))+vh(cU+3)*(P3(2)-cg(2))+vh(cU+4)*(P3(1)-cg(1))^2+vh(cU+5)*(P3(2)-cg(2))^2+vh(cU+6)*(P3(1)-cg(1))*(P3(2)-cg(2))+vh(cU+7)*(P3(1)-cg(1))^3+vh(cU+8)*(P3(1)-cg(1))^2*(P3(2)-cg(2))+vh(cU+9)*(P3(1)-cg(1))*(P3(2)-cg(2))^2+vh(cU+10)*(P3(2)-cg(2))^3;   
        %     uxh_E1b=vh(cU+1)+vh(cU+2)*(P1(1)-cg(1))+vh(cU+3)*(P1(2)-cg(2))+vh(cU+4)*(P1(1)-cg(1))^2+vh(cU+5)*(P1(2)-cg(2))^2+vh(cU+6)*(P1(1)-cg(1))*(P1(2)-cg(2))+vh(cU+7)*(P1(1)-cg(1))^3+vh(cU+8)*(P1(1)-cg(1))^2*(P1(2)-cg(2))+vh(cU+9)*(P1(1)-cg(1))*(P1(2)-cg(2))^2+vh(cU+10)*(P1(2)-cg(2))^3;   
        %   ue1=ue((Coord(curNodes(3),:)+Coord(curNodes(1),:))/2); ue2=ue(Coord(curNodes(3),:));  ue3=ue(Coord(curNodes(1),:));
        % 
        %   else
        %     uxh_E1=vh(cU+1)+vh(cU+2)*(mp12(1)-cg(1))+vh(cU+3)*(mp12(2)-cg(2))+vh(cU+4)*(mp12(1)-cg(1))^2+vh(cU+5)*(mp12(2)-cg(2))^2+vh(cU+6)*(mp12(1)-cg(1))*(mp12(2)-cg(2))+vh(cU+7)*(mp12(1)-cg(1))^3+vh(cU+8)*(mp12(1)-cg(1))^2*(mp12(2)-cg(2))+vh(cU+9)*(mp12(1)-cg(1))*(mp12(2)-cg(2))^2+vh(cU+10)*(mp12(2)-cg(2))^3;   
        %     uxh_E1a=vh(cU+1)+vh(cU+2)*(P1(1)-cg(1))+vh(cU+3)*(P1(2)-cg(2))+vh(cU+4)*(P1(1)-cg(1))^2+vh(cU+5)*(P1(2)-cg(2))^2+vh(cU+6)*(P1(1)-cg(1))*(P1(2)-cg(2))+vh(cU+7)*(P1(1)-cg(1))^3+vh(cU+8)*(P1(1)-cg(1))^2*(P1(2)-cg(2))+vh(cU+9)*(P1(1)-cg(1))*(P1(2)-cg(2))^2+vh(cU+10)*(P1(2)-cg(2))^3;    
        %     uxh_E1b=vh(cU+1)+vh(cU+2)*(P2(1)-cg(1))+vh(cU+3)*(P2(2)-cg(2))+vh(cU+4)*(P2(1)-cg(1))^2+vh(cU+5)*(P2(2)-cg(2))^2+vh(cU+6)*(P2(1)-cg(1))*(P2(2)-cg(2))+vh(cU+7)*(P2(1)-cg(1))^3+vh(cU+8)*(P2(1)-cg(1))^2*(P2(2)-cg(2))+vh(cU+9)*(P2(1)-cg(1))*(P2(2)-cg(2))^2+vh(cU+10)*(P2(2)-cg(2))^3;    
        %    ue1=ue((Coord(curNodes(2),:)+Coord(curNodes(1),:))/2); ue2=ue(Coord(curNodes(1),:));  ue3=ue(Coord(curNodes(2),:));
        %  end
    if Elem2~=0
        
        aU=(Elem2-1)*6;
        adjNodes = Elem(Elem2,:);
        adjCoords = Coord(adjNodes,:);        
        R1=adjCoords(1,:); R2=adjCoords(2,:); R3=adjCoords(3,:);
        dg=(1/3)*(R1+R2+R3); % center of gravity           
        np23=1/2*(R2+R3);  np13=1/2*(R1+R3);   np12=1/2*(R1+R2); % midpoints of edges
        mk2=area4e(Elem2);
        hk2=sqrt(mk2);        
        adjEdges = diag(n2ed(adjNodes([2 3 1 ]),adjNodes([3 1 2])));
        for aj=1:3
            % c=R1;
            %         R1=R2;
            %         R2=R3;
            %         R3=c;
            if adjEdges(aj)==i
                j2=aj;
                % [gp1,w1,xg1,yg1]=gauss_ed(R1(1),R1(2),R2(1),R2(2));
            end
        end
        
                 
          % if j2==1
          %    uxh_E2=vh(aU+1)+vh(aU+2)*(np23(1)-dg(1))+vh(aU+3)*(np23(2)-dg(2))+vh(aU+4)*(np23(1)-dg(1))^2+vh(aU+5)*(np23(2)-dg(2))^2+vh(aU+6)*(np23(1)-dg(1))*(np23(2)-dg(2))+vh(aU+7)*(np23(1)-dg(1))^3+vh(aU+8)*(np23(1)-dg(1))^2*(np23(2)-dg(2))+vh(aU+9)*(np23(1)-dg(1))*(np23(2)-dg(2))^2+vh(aU+10)*(np23(2)-dg(2))^3; 
          %    uxh_E2a=vh(aU+1)+vh(aU+2)*(R3(1)-dg(1))+vh(aU+3)*(R3(2)-dg(2))+vh(aU+4)*(R3(1)-dg(1))^2+vh(aU+5)*(R3(2)-dg(2))^2+vh(aU+6)*(R3(1)-dg(1))*(R3(2)-dg(2))+vh(aU+7)*(R3(1)-dg(1))^3+vh(aU+8)*(R3(1)-dg(1))^2*(R3(2)-dg(2))+vh(aU+9)*(R3(1)-dg(1))*(R3(2)-dg(2))^2+vh(aU+10)*(R3(2)-dg(2))^3; 
          %    uxh_E2b=vh(aU+1)+vh(aU+2)*(R2(1)-dg(1))+vh(aU+3)*(R2(2)-dg(2))+vh(aU+4)*(R2(1)-dg(1))^2+vh(aU+5)*(R2(2)-dg(2))^2+vh(aU+6)*(R2(1)-dg(1))*(R2(2)-dg(2))+vh(aU+7)*(R2(1)-dg(1))^3+vh(aU+8)*(R2(1)-dg(1))^2*(R2(2)-dg(2))+vh(aU+9)*(R2(1)-dg(1))*(R2(2)-dg(2))^2+vh(aU+10)*(R2(2)-dg(2))^3; 
          % 
          % elseif j2==2
          %    uxh_E2=vh(aU+1)+vh(aU+2)*(np13(1)-dg(1))+vh(aU+3)*(np13(2)-dg(2))+vh(aU+4)*(np13(1)-dg(1))^2+vh(aU+5)*(np13(2)-dg(2))^2+vh(aU+6)*(np13(1)-dg(1))*(np13(2)-dg(2))+vh(aU+7)*(np13(1)-dg(1))^3+vh(aU+8)*(np13(1)-dg(1))^2*(np13(2)-dg(2))+vh(aU+9)*(np13(1)-dg(1))*(np13(2)-dg(2))^2+vh(aU+10)*(np13(2)-dg(2))^3;  
          %    uxh_E2a=vh(aU+1)+vh(aU+2)*(R1(1)-dg(1))+vh(aU+3)*(R1(2)-dg(2))+vh(aU+4)*(R1(1)-dg(1))^2+vh(aU+5)*(R1(2)-dg(2))^2+vh(aU+6)*(R1(1)-dg(1))*(R1(2)-dg(2))+vh(aU+7)*(R1(1)-dg(1))^3+vh(aU+8)*(R1(1)-dg(1))^2*(R1(2)-dg(2))+vh(aU+9)*(R1(1)-dg(1))*(R1(2)-dg(2))^2+vh(aU+10)*(R1(2)-dg(2))^3; 
          %    uxh_E2b=vh(aU+1)+vh(aU+2)*(R3(1)-dg(1))+vh(aU+3)*(R3(2)-dg(2))+vh(aU+4)*(R3(1)-dg(1))^2+vh(aU+5)*(R3(2)-dg(2))^2+vh(aU+6)*(R3(1)-dg(1))*(R3(2)-dg(2))+vh(aU+7)*(R3(1)-dg(1))^3+vh(aU+8)*(R3(1)-dg(1))^2*(R3(2)-dg(2))+vh(aU+9)*(R3(1)-dg(1))*(R3(2)-dg(2))^2+vh(aU+10)*(R3(2)-dg(2))^3; 
          % 
          % else
          %    uxh_E2=vh(aU+1)+vh(aU+2)*(np12(1)-dg(1))+vh(aU+3)*(np12(2)-dg(2))+vh(aU+4)*(np12(1)-dg(1))^2+vh(aU+5)*(np12(2)-dg(2))^2+vh(aU+6)*(np12(1)-dg(1))*(np12(2)-dg(2))+vh(aU+7)*(np12(1)-dg(1))^3+vh(aU+8)*(np12(1)-dg(1))^2*(np12(2)-dg(2))+vh(aU+9)*(np12(1)-dg(1))*(np12(2)-dg(2))^2+vh(aU+10)*(np12(2)-dg(2))^3;  
          %    uxh_E2a=vh(aU+1)+vh(aU+2)*(R2(1)-dg(1))+vh(aU+3)*(R2(2)-dg(2))+vh(aU+4)*(R2(1)-dg(1))^2+vh(aU+5)*(R2(2)-dg(2))^2+vh(aU+6)*(R2(1)-dg(1))*(R2(2)-dg(2))+vh(aU+7)*(R2(1)-dg(1))^3+vh(aU+8)*(R2(1)-dg(1))^2*(R2(2)-dg(2))+vh(aU+9)*(R2(1)-dg(1))*(R2(2)-dg(2))^2+vh(aU+10)*(R2(2)-dg(2))^3; 
          %    uxh_E2b=vh(aU+1)+vh(aU+2)*(R1(1)-dg(1))+vh(aU+3)*(R1(2)-dg(2))+vh(aU+4)*(R1(1)-dg(1))^2+vh(aU+5)*(R1(2)-dg(2))^2+vh(aU+6)*(R1(1)-dg(1))*(R1(2)-dg(2))+vh(aU+7)*(R1(1)-dg(1))^3+vh(aU+8)*(R1(1)-dg(1))^2*(R1(2)-dg(2))+vh(aU+9)*(R1(1)-dg(1))*(R1(2)-dg(2))^2+vh(aU+10)*(R1(2)-dg(2))^3; 
          % 
          % end
        Jum=0;
        for l=1:8
            uh1=vh(cU+1)+vh(cU+2)*(xg(l)-cg(1))+vh(cU+3)*(yg(l)-cg(2))+vh(cU+4)*(xg(l)-cg(1))^2+vh(cU+5)*(yg(l)-cg(2))^2+vh(cU+6)*(xg(l)-cg(1))*(yg(l)-cg(2));%+vh(cU+7)*(xg(l)-cg(1))^3+vh(cU+8)*(xg(l)-cg(1))^2*(yg(l)-cg(2))+vh(cU+9)*(xg(l)-cg(1))*(yg(l)-cg(2))^2+vh(cU+10)*(yg(l)-cg(2))^3; 
            uh2=vh(aU+1)+vh(aU+2)*(xg(l)-dg(1))+vh(aU+3)*(yg(l)-dg(2))+vh(aU+4)*(xg(l)-dg(1))^2+vh(aU+5)*(yg(l)-dg(2))^2+vh(aU+6)*(xg(l)-dg(1))*(yg(l)-dg(2));%+vh(aU+7)*(xg(l)-dg(1))^3+vh(aU+8)*(xg(l)-dg(1))^2*(yg(l)-dg(2))+vh(aU+9)*(xg(l)-dg(1))*(yg(l)-dg(2))^2+vh(aU+10)*(yg(l)-dg(2))^3; 
            Jum=Jum+(1/2)*w(l)*(uh1-uh2)^2;
        end
          
        % Jum=(1/lg)*(lg/6*(uxh_E1a-uxh_E2a)^2+lg/6*(uxh_E1b-uxh_E2b)^2+...
        %    lg* 4/6*(uxh_E1-uxh_E2)^2);
        
        
        Jum=sqrt(Jum);
        
        RR(Elem1,j1)=Jum;
        RR(Elem2,j2)=Jum;
        etaEd(i)=(Jum);
        
    else
        
       % Jum=(1/lg)*(lg/6*(uxh_E1a-ue2)^2+lg/6*(uxh_E1b-ue3)^2+lg*4/6*(uxh_E1-ue1)^2); 
       Jum=0;
        for l=1:8
            uh1=vh(cU+1)+vh(cU+2)*(xg(l)-cg(1))+vh(cU+3)*(yg(l)-cg(2))+vh(cU+4)*(xg(l)-cg(1))^2+vh(cU+5)*(yg(l)-cg(2))^2+vh(cU+6)*(xg(l)-cg(1))*(yg(l)-cg(2));%+vh(cU+7)*(xg(l)-cg(1))^3+vh(cU+8)*(xg(l)-cg(1))^2*(yg(l)-cg(2))+vh(cU+9)*(xg(l)-cg(1))*(yg(l)-cg(2))^2+vh(cU+10)*(yg(l)-cg(2))^3; 
            % uh2=vh(aU+1)+vh(aU+2)*(xg1(l)-dg(1))+vh(aU+3)*(yg1(l)-dg(2))+vh(aU+4)*(xg1(l)-dg(1))^2+vh(aU+5)*(yg1(l)-dg(2))^2+vh(aU+6)*(xg1(l)-dg(1))*(yg1(l)-dg(2))+vh(aU+7)*(xg1(l)-dg(1))^3+vh(aU+8)*(xg1(l)-dg(1))^2*(yg1(l)-dg(2))+vh(aU+9)*(xg1(l)-dg(1))*(yg1(l)-dg(2))^2+vh(aU+10)*(yg1(l)-dg(2))^3; 
            uh2=ue([xg(l),yg(l)]);
            Jum=Jum+(1/2)*w(l)*(uh1-uh2)^2;
        end
       Jum=sqrt(Jum);
        RR(Elem1,j1)=Jum;
        etaEd(i)=(Jum);
    end
end
for j=1:nrElem
    eta(j)=sum(RR(j,:));
end
