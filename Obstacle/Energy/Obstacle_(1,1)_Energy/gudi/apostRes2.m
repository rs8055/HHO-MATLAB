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
    cU(4)=uh(3*nrElem+2*(i-1)+1,1);
    cU(5)=uh(3*nrElem+2*(i-1)+2,1);
    cU(6)=(1/2)*(cU(4)+cU(5));
    
    dU(1)=vh(6*(Elem1-1)+1);
    dU(2)=vh(6*(Elem1-1)+2);
    dU(3)=vh(6*(Elem1-1)+3);
    dU(4)=vh(6*(Elem1-1)+4);
    dU(5)=vh(6*(Elem1-1)+5);
    dU(6)=vh(6*(Elem1-1)+6);
    
    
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
                       
                       mp12=(P1+P2)/2;
                       mp112=(2*P1+P2)/3;
                       mp122=(P1+2*P2)/3;
                       cg=(P1+P2+P3)/3;
                       
                       a0=1/2;
                       a1=(1)*(1/6)*((P1(1)-cg(1))+2*(mp12(1)-cg(1)));
                       a2=(1)*(1/6)*((P1(2)-cg(2))+2*(mp12(2)-cg(2)));
                       a3=(1/8)*((P1(1)-cg(1))^2+2*(mp112(1)-cg(1))^2+(mp122(1)-cg(1))^2);
                       a4=(1/8)*((P1(2)-cg(2))^2+2*(mp112(2)-cg(2))^2+(mp122(2)-cg(2))^2);
                       a5=(1/8)*((P1(1)-cg(1))*(P1(2)-cg(2))+2*(mp112(1)-cg(1))*(mp112(2)-cg(2))+(mp122(1)-cg(1))*(mp122(2)-cg(2)));

                       b0=1/2;
                       b1=(1)*(1/6)*((P2(1)-cg(1))+2*(mp12(1)-cg(1)));
                       b2=(1)*(1/6)*((P2(2)-cg(2))+2*(mp12(2)-cg(2)));
                       b3=(1/8)*((P2(1)-cg(1))^2+(mp112(1)-cg(1))^2+2*(mp122(1)-cg(1))^2);
                       b4=(1/8)*((P2(2)-cg(2))^2+(mp112(2)-cg(2))^2+2*(mp122(2)-cg(2))^2);
                       b5=(1/8)*((P2(1)-cg(1))*(P2(2)-cg(2))+(mp112(1)-cg(1))*(mp112(2)-cg(2))+2*(mp122(1)-cg(1))*(mp122(2)-cg(2)));
  

                       F=[a0 a1 a2 a3 a4 a5;b0 b1 b2 b3 b4 b5];
                       A=[4 -2;-2 4];
                
                       K=A*F*[dU(1);dU(2);dU(3);dU(4);dU(5);dU(6)];
                       x1=K(1);
                       x2=K(2);
                       x3=(1/2)*(x1+x2);
                       
                       
                   end
                   
                end


    if Elem2~=0
       
        cU(2)=uh(Elem2,1);
        eU(1)=vh(6*(Elem2-1)+1);
        eU(2)=vh(6*(Elem2-1)+2);
        eU(3)=vh(6*(Elem2-1)+3);
        eU(4)=vh(6*(Elem2-1)+4);
        eU(5)=vh(6*(Elem2-1)+5);
        eU(6)=vh(6*(Elem2-1)+6);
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
                        
                       np12=(R1+R2)/2;
                       np112=(2*R1+R2)/3;
                       np122=(R1+2*R2)/3;
                       dg=(R1+R2+R3)/3;
                       
                       c0=1/2;
                       c1=(1)*(1/6)*((R1(1)-dg(1))+2*(np12(1)-dg(1)));
                       c2=(1)*(1/6)*((R1(2)-dg(2))+2*(np12(2)-dg(2)));
                       c3=(1/8)*((R1(1)-dg(1))^2+2*(np112(1)-cg(1))^2+(np122(1)-dg(1))^2);
                       c4=(1/8)*((R1(2)-dg(2))^2+2*(np112(2)-cg(2))^2+(np122(2)-dg(2))^2);
                       c5=(1/8)*((R1(1)-dg(1))*(R1(2)-dg(2))+2*(np112(1)-dg(1))*(np112(2)-dg(2))+(np122(1)-dg(1))*(np122(2)-dg(2)));

                       d0=1/2;
                       d1=(1)*(1/6)*((R2(1)-dg(1))+2*(np12(1)-dg(1)));
                       d2=(1)*(1/6)*((R2(2)-dg(2))+2*(np12(2)-dg(2)));
                       d3=(1/8)*((R2(1)-dg(1))^2+(np112(1)-dg(1))^2+2*(np122(1)-dg(1))^2);
                       d4=(1/8)*((R2(2)-dg(2))^2+(np112(2)-dg(2))^2+2*(np122(2)-dg(2))^2);
                       d5=(1/8)*((R2(1)-dg(1))*(R2(2)-dg(2))+(np112(1)-dg(1))*(np112(2)-dg(2))+2*(np122(1)-dg(1))*(np122(2)-dg(2)));
  

                       G=[c0 c1 c2 c3 c4 c5;d0 d1 d2 d3 d4 d5];
                
                       L=A*G*[eU(1);eU(2);eU(3);eU(4);eU(5);eU(6)];
                       y1=L(2);
                       y2=L(1);
                       y3=(1/2)*(y1+y2);
                       
                    end
                end

%                 RR(Elem1,j1)=(1/6)*((cU(4)-cU(1))^2+4*(cU(6)-cU(1))^2+(cU(5)-cU(1))^2);
%                 RR(Elem2,j2)=(1/6)*((cU(4)-cU(2))^2+4*(cU(6)-cU(2))^2+(cU(5)-cU(2))^2);
                RR(Elem1,j1)=(1/6)*((cU(4)-x1)^2+4*(cU(6)-x3)^2+(cU(5)-x2)^2);
                RR(Elem2,j2)=(1/6)*((cU(4)-y1)^2+4*(cU(6)-y3)^2+(cU(5)-y2)^2);
                etaEd(i)=sqrt(RR(Elem1,j1)+RR(Elem2,j2));
                
    else
%               RR(Elem1,j1)=(1/6)*((cU(4)-cU(1))^2+4*(cU(6)-cU(1))^2+(cU(5)-cU(1))^2);   
              RR(Elem1,j1)=(1/6)*((cU(4)-x1)^2+4*(cU(6)-x3)^2+(cU(5)-x2)^2);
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
    d21=d13;
    d22=d15;
    d23=(mk/60)*(8*((mp12(1)-cg(1))^3+(mp23(1)-cg(1))^3+(mp13(1)-cg(1))^3)+3*((P1(1)-cg(1))^3+(P2(1)-cg(1))^3+(P3(1)-cg(1))^3)+27*(0));
    d24=(mk/60)*(8*((mp12(1)-cg(1))*(mp12(2)-cg(2))^2+(mp23(1)-cg(1))*(mp23(2)-cg(2))^2+(mp13(1)-cg(1))*(mp13(2)-cg(2))^2)+3*((P1(1)-cg(1))*(P1(2)-cg(2))^2+(P2(1)-cg(1))*(P2(2)-cg(2))^2+(P3(1)-cg(1))*(P3(2)-cg(2))^2)+27*(0));
    d25=(mk/60)*(8*((mp12(1)-cg(1))^2*(mp12(2)-cg(2))+(mp23(1)-cg(1))^2*(mp23(2)-cg(2))+(mp13(1)-cg(1))^2*(mp13(2)-cg(2)))+3*((P1(1)-cg(1))^2*(P1(2)-cg(2))+(P2(1)-cg(1))^2*(P2(2)-cg(2))+(P3(1)-cg(1))^2*(P3(2)-cg(2)))+27*(0));
    d31=d15;
    d32=d14;
    d33=d25;
    d34=(mk/60)*(8*((mp12(2)-cg(2))^3+(mp23(2)-cg(2))^3+(mp13(2)-cg(2))^3)+3*((P1(2)-cg(2))^3+(P2(2)-cg(2))^3+(P3(2)-cg(2))^3)+27*(0));
    d35=d24;
    dU(1)=vh(6*(j-1)+1);
    dU(2)=vh(6*(j-1)+2);
    dU(3)=vh(6*(j-1)+3);
    dU(4)=vh(6*(j-1)+4);
    dU(5)=vh(6*(j-1)+5);
    dU(6)=vh(6*(j-1)+6);
    b=zeros(3,1);
    D=[mk 0 0 d13 d14 d15
        0 d21 d22 d23 d24 d25
        0 d31 d32 d33 d34 d35];
    R1=[mk 0 0
           0 d13 d15
           0 d15 d14 ];
       R=R1\eye(3);
    b=b+R*D*[dU(1);dU(2);dU(3);dU(4);dU(5);dU(6)];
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
