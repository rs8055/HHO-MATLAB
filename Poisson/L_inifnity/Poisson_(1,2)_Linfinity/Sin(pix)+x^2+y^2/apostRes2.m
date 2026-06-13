function [eta,etaEd]=apostRes2(uh,Elem,Coord,n2ed,ed2el,vh,C0,X1,Y1)
%%L2 norm of uf-ut%%
nrElem=size(Elem,1);
nrEdges=size(ed2el,1);
etaEd=zeros(nrEdges,1);
eta=zeros(nrElem,1);
RR=zeros(nrElem,3);
% bded=find(~ed2el(:,4)); % Boundary Edges
% ined=find(ed2el(:,4)); % Interior Edges

for i=1:nrEdges
    Elem1=ed2el(i,3);
    Elem2=ed2el(i,4);   
    curNode1=ed2el(i,1);
    curNode2=ed2el(i,2);
    curCoord1 = Coord(curNode1,:);
    curCoord2 = Coord(curNode2,:);
    lg=norm(curCoord1-curCoord2);
%     mk1=area4e(Elem1);
    cU(1)=uh(3*(Elem1-1)+1);
    cU(2)=uh(3*(Elem1-1)+2);
    cU(3)=uh(3*(Elem1-1)+3);
    cU(4)=uh(3*nrElem+3*(i-1)+1,1);
    cU(5)=uh(3*nrElem+3*(i-1)+2,1);
    cU(6)=uh(3*nrElem+3*(i-1)+3,1);
    
    dU(1)=vh(10*(Elem1-1)+1);
    dU(2)=vh(10*(Elem1-1)+2);
    dU(3)=vh(10*(Elem1-1)+3);
    dU(4)=vh(10*(Elem1-1)+4);
    dU(5)=vh(10*(Elem1-1)+5);
    dU(6)=vh(10*(Elem1-1)+6);
    dU(7)=vh(10*(Elem1-1)+7);
    dU(8)=vh(10*(Elem1-1)+8);
    dU(9)=vh(10*(Elem1-1)+9);
    dU(10)=vh(10*(Elem1-1)+10);

    M1=X1(:,:,Elem1);
    N1=Y1(:,:,Elem1);
    A1=M1*N1*[dU(1);dU(2);dU(3);dU(4);dU(5);dU(6);dU(7);dU(8);dU(9);dU(10)];
    
    
                curNodes = Elem(Elem1,:);
                curCoords = Coord(curNodes,:);
                curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
                P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
                cg=1/3*(P1+P2+P3); % center of gravity           
                mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2);
                
                
                for cj=1:3
                    c=P1;
                    P1=P2;
                    P2=P3;
                    P3=c;
                   if curEdges(cj)==i
                       j1=cj;
                       
                       [gp,w,xg,yg]=gauss_ed(P1(1),P1(2),P2(1),P2(2));
        
        mp112=(2*P1+P2)/3;
        mp122=(P1+2*P2)/3;
        cg=(P1+P2+P3)/3;
        Z=zeros(6,1);
        F=zeros(3,10); %interpolation onto faces
        F1=zeros(3,3); %interpolation onto face of P1 triangle dof
        for l=1:8
            Z(1)=Z(1)+(lg/2)*w(l)*gp(l,1)^2*(2*gp(l,1)-1)^2;
            Z(2)=Z(2)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*4*gp(l,1)*gp(l,2);
            Z(3)=Z(3)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*gp(l,2)*(2*gp(l,2)-1);
            Z(4)=Z(4)+(lg/2)*w(l)*16*gp(l,1)^2*gp(l,2)^2;
            Z(5)=Z(5)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*4*gp(l,1)*gp(l,2);
            Z(6)=Z(6)+(lg/2)*w(l)*gp(l,2)^2*(2*gp(l,2)-1)^2;

            F(1,1)=F(1,1)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1);
            F(1,2)=F(1,2)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1));
            F(1,3)=F(1,3)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(yg(l)-cg(2));
            F(1,4)=F(1,4)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1))^2;
            F(1,5)=F(1,5)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(yg(l)-cg(2))^2;
            F(1,6)=F(1,6)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1))*(yg(l)-cg(2));
            F(1,7)=F(1,7)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1))^3;
            F(1,8)=F(1,8)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1))^2*(yg(l)-cg(2));
            F(1,9)=F(1,9)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1))*(yg(l)-cg(2))^2;
            F(1,10)=F(1,10)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(yg(l)-cg(2))^3;
            F(2,1)=F(2,1)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2);
            F(2,2)=F(2,2)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1));
            F(2,3)=F(2,3)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(yg(l)-cg(2));
            F(2,4)=F(2,4)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1))^2;
            F(2,5)=F(2,5)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(yg(l)-cg(2))^2;
            F(2,6)=F(2,6)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1))*(yg(l)-cg(2));
            F(2,7)=F(2,7)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1))^3;
            F(2,8)=F(2,8)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1))^2*(yg(l)-cg(2));
            F(2,9)=F(2,9)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1))*(yg(l)-cg(2))^2;
            F(2,10)=F(2,10)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(yg(l)-cg(2))^3;
            F(3,1)=F(3,1)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1);
            F(3,2)=F(3,2)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1));
            F(3,3)=F(3,3)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(yg(l)-cg(2));
            F(3,4)=F(3,4)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1))^2;
            F(3,5)=F(3,5)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(yg(l)-cg(2))^2;
            F(3,6)=F(3,6)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1))*(yg(l)-cg(2));
            F(3,7)=F(3,7)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1))^3;
            F(3,8)=F(3,8)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1))^2*(yg(l)-cg(2));
            F(3,9)=F(3,9)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1))*(yg(l)-cg(2))^2;
            F(3,10)=F(3,10)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(yg(l)-cg(2))^3;
        end

        F1=F(:,1:3);

        E1=[Z(1) Z(2) Z(3);Z(2) Z(4) Z(5);Z(3) Z(5) Z(6)];
        I3=eye(3);
        E=E1\I3;
                
                       K=E*F*[dU(1);dU(2);dU(3);dU(4);dU(5);dU(6);dU(7);dU(8);dU(9);dU(10)]+E*F1*[cU(1)-A1(1);cU(2)-A1(2);cU(3)-A1(3)];
                       x1=K(1);
                       x2=K(2);
                       x3=K(3);
                       
                       
                   end
                   
                end


    if Elem2~=0
       
        cU(8)=uh(3*(Elem2-1)+1);
        cU(9)=uh(3*(Elem2-1)+2);
        cU(10)=uh(3*(Elem2-1)+3);
        eU(1)=vh(10*(Elem2-1)+1);
        eU(2)=vh(10*(Elem2-1)+2);
        eU(3)=vh(10*(Elem2-1)+3);
        eU(4)=vh(10*(Elem2-1)+4);
        eU(5)=vh(10*(Elem2-1)+5);
        eU(6)=vh(10*(Elem2-1)+6);
        eU(7)=vh(10*(Elem2-1)+7);
        eU(8)=vh(10*(Elem2-1)+8);
        eU(9)=vh(10*(Elem2-1)+9);
        eU(10)=vh(10*(Elem2-1)+10);
        M2=X1(:,:,Elem2);
        N2=Y1(:,:,Elem2);
        A2=M2*N2*[eU(1);eU(2);eU(3);eU(4);eU(5);eU(6);eU(7);eU(8);eU(9);eU(10)];

                adjNodes = Elem(Elem2,:);
                adjCoords = Coord(adjNodes,:);
                adjEdges = diag(n2ed(adjNodes([2 3 1 ]),adjNodes([3 1 2])));
                R1=adjCoords(1,:); R2=adjCoords(2,:); R3=adjCoords(3,:);
                dg=1/3*(R1+R2+R3); % center of gravity           
                np23=1/2*(R2+R3);  np13=1/2*(R1+R3);   np12=1/2*(R1+R2); % midpoints of edges
                
                
                
                for aj=1:3
                    c=R1;
                    R1=R2;
                    R2=R3;
                    R3=c;
                    if adjEdges(aj)==i
                        j2=aj;
                        
                       [gp,w,xg,yg]=gauss_ed(R1(1),R1(2),R2(1),R2(2));
        
        mp112=(2*P1+P2)/3;
        mp122=(P1+2*P2)/3;
        cg=(R1+R2+R3)/3;
        Z=zeros(6,1);
        F=zeros(3,10); %interpolation onto faces
        F1=zeros(3,3); %interpolation onto face of P1 triangle dof
        for l=1:8
            Z(1)=Z(1)+(lg/2)*w(l)*gp(l,1)^2*(2*gp(l,1)-1)^2;
            Z(2)=Z(2)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*4*gp(l,1)*gp(l,2);
            Z(3)=Z(3)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*gp(l,2)*(2*gp(l,2)-1);
            Z(4)=Z(4)+(lg/2)*w(l)*16*gp(l,1)^2*gp(l,2)^2;
            Z(5)=Z(5)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*4*gp(l,1)*gp(l,2);
            Z(6)=Z(6)+(lg/2)*w(l)*gp(l,2)^2*(2*gp(l,2)-1)^2;

            F(1,1)=F(1,1)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1);
            F(1,2)=F(1,2)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1));
            F(1,3)=F(1,3)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(yg(l)-cg(2));
            F(1,4)=F(1,4)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1))^2;
            F(1,5)=F(1,5)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(yg(l)-cg(2))^2;
            F(1,6)=F(1,6)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1))*(yg(l)-cg(2));
            F(1,7)=F(1,7)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1))^3;
            F(1,8)=F(1,8)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1))^2*(yg(l)-cg(2));
            F(1,9)=F(1,9)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(xg(l)-cg(1))*(yg(l)-cg(2))^2;
            F(1,10)=F(1,10)+(lg/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*(yg(l)-cg(2))^3;
            F(2,1)=F(2,1)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2);
            F(2,2)=F(2,2)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1));
            F(2,3)=F(2,3)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(yg(l)-cg(2));
            F(2,4)=F(2,4)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1))^2;
            F(2,5)=F(2,5)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(yg(l)-cg(2))^2;
            F(2,6)=F(2,6)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1))*(yg(l)-cg(2));
            F(2,7)=F(2,7)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1))^3;
            F(2,8)=F(2,8)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1))^2*(yg(l)-cg(2));
            F(2,9)=F(2,9)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(xg(l)-cg(1))*(yg(l)-cg(2))^2;
            F(2,10)=F(2,10)+(lg/2)*w(l)*gp(l,1)*4*gp(l,2)*(yg(l)-cg(2))^3;
            F(3,1)=F(3,1)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1);
            F(3,2)=F(3,2)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1));
            F(3,3)=F(3,3)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(yg(l)-cg(2));
            F(3,4)=F(3,4)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1))^2;
            F(3,5)=F(3,5)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(yg(l)-cg(2))^2;
            F(3,6)=F(3,6)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1))*(yg(l)-cg(2));
            F(3,7)=F(3,7)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1))^3;
            F(3,8)=F(3,8)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1))^2*(yg(l)-cg(2));
            F(3,9)=F(3,9)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(xg(l)-cg(1))*(yg(l)-cg(2))^2;
            F(3,10)=F(3,10)+(lg/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*(yg(l)-cg(2))^3;
        end

        F1=F(:,1:3);
        E1=[Z(1) Z(2) Z(3);Z(2) Z(4) Z(5);Z(3) Z(5) Z(6)];
        I3=eye(3);
        E=E1\I3;
                
                       L=E*F*[eU(1);eU(2);eU(3);eU(4);eU(5);eU(6);eU(7);eU(8);eU(9);eU(10)]+E*F1*[cU(8)-A2(1);cU(9)-A2(2);cU(10)-A2(3)];
                       y1=L(3);
                       y2=L(2);
                       y3=L(1);
                       
                    end
                end

%                 RR(Elem1,j1)=(1/6)*((cU(4)-cU(1))^2+4*(cU(6)-cU(1))^2+(cU(5)-cU(1))^2);
%                 RR(Elem2,j2)=(1/6)*((cU(4)-cU(2))^2+4*(cU(6)-cU(2))^2+(cU(5)-cU(2))^2);
                % RR(Elem1,j1)=(1/6)*((cU(4)-x1)^2+4*(cU(6)-x3)^2+(cU(5)-x2)^2);
                % RR(Elem2,j2)=(1/6)*((cU(4)-y1)^2+4*(cU(6)-y3)^2+(cU(5)-y2)^2);
                for l=1:8
                    p(l)=gp(l,1)*(2*gp(l,1)-1)*(cU(4)-x1)+4*gp(l,1)*gp(l,2)*(cU(5)-x2)+gp(l,2)*(2*gp(l,2)-1)*(cU(6)-x3);
                    q(l)=gp(l,1)*(2*gp(l,1)-1)*(cU(4)-y1)+4*gp(l,1)*gp(l,2)*(cU(5)-y2)+gp(l,2)*(2*gp(l,2)-1)*(cU(6)-y3);
                    % p(l)=gp(l,1)*(2*gp(l,1)-1)*(cU(4))+4*gp(l,1)*gp(l,2)*(cU(5))+gp(l,2)*(2*gp(l,2)-1)*(cU(6));
                    % q(l)=cU(1)+cU(2)*(gp(l,1)*P1(1)+gp(l,2)*P2(1)-(0.5)*(P1(1)+P2(1)))+cU(3)*(gp(l,1)*P1(2)+gp(l,2)*P2(2)-(0.5)*(P1(2)+P2(2)));
                    % r(l)=cU(8)+cU(9)*(gp(l,1)*P1(1)+gp(l,2)*P2(1)-(0.5)*(P1(1)+P2(1)))+cU(10)*(gp(l,1)*P1(2)+gp(l,2)*P2(2)-(0.5)*(P1(2)+P2(2)));
                end
                RR(Elem1,j1)=C0*norm(p,inf);
                RR(Elem2,j2)=C0*norm(q,inf);

                etaEd(i)=max(RR(Elem1,j1),RR(Elem2,j2));
                
    else
%               RR(Elem1,j1)=(1/6)*((cU(4)-cU(1))^2+4*(cU(6)-cU(1))^2+(cU(5)-cU(1))^2);   
              for l=1:8
                   p(l)=gp(l,1)*(2*gp(l,1)-1)*(cU(4)-x1)+4*gp(l,1)*gp(l,2)*(cU(5)-x2)+gp(l,2)*(2*gp(l,2)-1)*(cU(6)-x3);
                   % p(l)=gp(l,1)*(2*gp(l,1)-1)*(cU(4))+4*gp(l,1)*gp(l,2)*(cU(5))+gp(l,2)*(2*gp(l,2)-1)*(cU(6));
                   %  q(l)=cU(1)+cU(2)*(gp(l,1)*P1(1)+gp(l,2)*P2(1)-(0.5)*(P1(1)+P2(1)))+cU(3)*(gp(l,1)*P1(2)+gp(l,2)*P2(2)-(0.5)*(P1(2)+P2(2)));
              end
              RR(Elem1,j1)=C0*norm(p,inf);
              etaEd(i)=(RR(Elem1,j1));
    end
end
