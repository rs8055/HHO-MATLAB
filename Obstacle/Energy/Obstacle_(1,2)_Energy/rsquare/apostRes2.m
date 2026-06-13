function [eta,etaEd]=apostRes2(uh,Elem,Coord,n2ed,ed2el,vh,area4e)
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

        E1=[Z(1) Z(2) Z(3);Z(2) Z(4) Z(5);Z(3) Z(5) Z(6)];
        I3=eye(3);
        E=E1\I3;
                
                       K=E*F*[dU(1);dU(2);dU(3);dU(4);dU(5);dU(6);dU(7);dU(8);dU(9);dU(10)];
                       x1=K(1);
                       x2=K(2);
                       x3=K(3);
                       
                       
                   end
                   
                end


    if Elem2~=0
       
        cU(2)=uh(Elem2,1);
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
%         mk2=area4e(Elem2);
        
                
                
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

        E1=[Z(1) Z(2) Z(3);Z(2) Z(4) Z(5);Z(3) Z(5) Z(6)];
        I3=eye(3);
        E=E1\I3;
                
                       L=E*F*[eU(1);eU(2);eU(3);eU(4);eU(5);eU(6);eU(7);eU(8);eU(9);eU(10)];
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
                    RR(Elem1,j1)=RR(Elem1,j1)+(1/2)*w(l)*(gp(l,1)*(2*gp(l,1)-1)*(cU(4)-x1)+4*gp(l,1)*gp(l,2)*(cU(5)-x2)+gp(l,2)*(2*gp(l,2)-1)*(cU(6)-x3))^2;
                    RR(Elem2,j2)=RR(Elem2,j2)+(1/2)*w(l)*(gp(l,1)*(2*gp(l,1)-1)*(cU(4)-y1)+4*gp(l,1)*gp(l,2)*(cU(5)-y2)+gp(l,2)*(2*gp(l,2)-1)*(cU(6)-y3))^2;
                end
                etaEd(i)=sqrt(RR(Elem1,j1)+RR(Elem2,j2));
                
    else
%               RR(Elem1,j1)=(1/6)*((cU(4)-cU(1))^2+4*(cU(6)-cU(1))^2+(cU(5)-cU(1))^2);   
              for l=1:8
                    RR(Elem1,j1)=RR(Elem1,j1)+(1/2)*w(l)*(gp(l,1)*(2*gp(l,1)-1)*(cU(4)-x1)+4*gp(l,1)*gp(l,2)*(cU(5)-x2)+gp(l,2)*(2*gp(l,2)-1)*(cU(6)-x3))^2;
                    % RR(Elem2,j2)=RR(Elem2,j2)+(1/2)*w(l)*(gp(l,1)*(2*gp(l,1)-1)*(cU(4)-y1)+4*gp(l,1)*gp(l,2)*(cU(5)-y2)+gp(l,2)*(2*gp(l,2)-1)*(cU(6)-y3))^2;
                end
              etaEd(i)=sqrt(RR(Elem1,j1));
    end
end

RS1=zeros(nrElem,1);

for j=1:nrElem
    curNodes = Elem(j,:);
    curCoords=Coord(curNodes,:);
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    cg=1/3*(P1+P2+P3); % center of gravity           
    mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
    % mk=area4e(j); % area of current element 
    mk=1;
    d13=(mk/3)*((mp12(1)-cg(1))^2+(mp23(1)-cg(1))^2+(mp13(1)-cg(1))^2);
    d14=(mk/3)*((mp12(2)-cg(2))^2+(mp23(2)-cg(2))^2+(mp13(2)-cg(2))^2);
    d15=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2)));
    d16=0;
    d17=0;
    d18=0;
    d19=0;
    d21=d13;
    d22=d15;
    d23=(mk/60)*(8*((mp12(1)-cg(1))^3+(mp23(1)-cg(1))^3+(mp13(1)-cg(1))^3)+3*((P1(1)-cg(1))^3+(P2(1)-cg(1))^3+(P3(1)-cg(1))^3)+27*(0));
    d24=(mk/60)*(8*((mp12(1)-cg(1))*(mp12(2)-cg(2))^2+(mp23(1)-cg(1))*(mp23(2)-cg(2))^2+(mp13(1)-cg(1))*(mp13(2)-cg(2))^2)+3*((P1(1)-cg(1))*(P1(2)-cg(2))^2+(P2(1)-cg(1))*(P2(2)-cg(2))^2+(P3(1)-cg(1))*(P3(2)-cg(2))^2)+27*(0));
    d25=(mk/60)*(8*((mp12(1)-cg(1))^2*(mp12(2)-cg(2))+(mp23(1)-cg(1))^2*(mp23(2)-cg(2))+(mp13(1)-cg(1))^2*(mp13(2)-cg(2)))+3*((P1(1)-cg(1))^2*(P1(2)-cg(2))+(P2(1)-cg(1))^2*(P2(2)-cg(2))+(P3(1)-cg(1))^2*(P3(2)-cg(2)))+27*(0));
    d26=0;
    d27=0;
    d28=0;
    d29=0;
    d31=d15;
    d32=d14;
    d33=d25;
    d34=(mk/60)*(8*((mp12(2)-cg(2))^3+(mp23(2)-cg(2))^3+(mp13(2)-cg(2))^3)+3*((P1(2)-cg(2))^3+(P2(2)-cg(2))^3+(P3(2)-cg(2))^3)+27*(0));
    d35=d24;
    d36=0;
    d37=0;
    d38=0;
    d39=0;

    [p,q,xv] = TriGaussPoints(6,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
    for l=1:length(xv(:,1))
        d16=d16+mk*xv(l,3)*(p(l)-cg(1))^3;
        d17=d17+mk*xv(l,3)*(p(l)-cg(1))^2*(q(l)-cg(2));
        d18=d18+mk*xv(l,3)*(p(l)-cg(1))*(q(l)-cg(2))^2;
        d19=d19+mk*xv(l,3)*(q(l)-cg(2))^3;
        d26=d26+mk*xv(l,3)*(p(l)-cg(1))^4;
        d27=d27+mk*xv(l,3)*(p(l)-cg(1))^3*(q(l)-cg(2));
        d28=d28+mk*xv(l,3)*(p(l)-cg(1))^2*(q(l)-cg(2))^2;
        d29=d29+mk*xv(l,3)*(p(l)-cg(1))*(q(l)-cg(2))^3;
        d36=d36+mk*xv(l,3)*(p(l)-cg(1))^3*(q(l)-cg(2));
        d37=d37+mk*xv(l,3)*(p(l)-cg(1))^2*(q(l)-cg(2))^2;
        d38=d38+mk*xv(l,3)*(p(l)-cg(1))*(q(l)-cg(2))^3;
        d39=d39+mk*xv(l,3)*(q(l)-cg(2))^4;
    end
    b=zeros(3,1);
    D=[mk 0 0 d13 d14 d15 d16 d17 d18 d19
        0 d21 d22 d23 d24 d25 d26 d27 d28 d29
        0 d31 d32 d33 d34 d35 d36 d37 d38 d39];
    dU(1)=vh(10*(j-1)+1);
    dU(2)=vh(10*(j-1)+2);
    dU(3)=vh(10*(j-1)+3);
    dU(4)=vh(10*(j-1)+4);
    dU(5)=vh(10*(j-1)+5);
    dU(6)=vh(10*(j-1)+6);
    dU(7)=vh(10*(j-1)+7);
    dU(8)=vh(10*(j-1)+8);
    dU(9)=vh(10*(j-1)+9);
    dU(10)=vh(10*(j-1)+10);

    R1=[mk 0 0
           0 d13 d15
           0 d15 d14 ];
       R=R1\eye(3);
    b=b+R*D*[dU(1);dU(2);dU(3);dU(4);dU(5);dU(6);dU(7);dU(8);dU(9);dU(10)];
    cU(1)=uh(3*(j-1)+1)-b(1);
    cU(2)=uh(3*(j-1)+2)-b(2);
    cU(3)=uh(3*(j-1)+3)-b(3);
    [p,q,xw] = TriGaussPoints(6,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
    for k=1:length(xw(:,1))
        RS1(j)=RS1(j)+xw(k,3)*(cU(1)+cU(2)*(p(k)-cg(1))+cU(3)*(q(k)-cg(2)))^2;
    end

end

for j=1:nrElem
    eta(j)=sqrt(sum(RR(j,:))+RS1(j));
end
