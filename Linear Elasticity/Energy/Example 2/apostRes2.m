function [eta,etaEd]=apostRes2(uh,Elem,Coord,n2ed,ed2el,vh,X1,Y1)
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
%     cU(1)=uh(Elem1,1);
    cU(3)=uh(6*nrElem+4*(i-1)+1,1); %1st component coefficient of 1st vertex of edge
    cU(4)=uh(6*nrElem+4*(i-1)+2,1); %1st component coefficient of 2nd vertex of edge
    
    cU(17)=uh(6*nrElem+4*(i-1)+3,1); %2nd component coefficient of 1st vertex of edge
    cU(18)=uh(6*nrElem+4*(i-1)+4,1); %2nd component coefficient of 2nd vertex of edge
    
    cU(5)=uh(6*(Elem1-1)+1);
    cU(6)=uh(6*(Elem1-1)+2);
    cU(7)=uh(6*(Elem1-1)+3);
    cU(11)=uh(6*(Elem1-1)+4);
    cU(12)=uh(6*(Elem1-1)+5);
    cU(13)=uh(6*(Elem1-1)+6);
    
    dU(1)=vh(12*(Elem1-1)+1);
    dU(2)=vh(12*(Elem1-1)+2);
    dU(3)=vh(12*(Elem1-1)+3);
    dU(4)=vh(12*(Elem1-1)+4);
    dU(5)=vh(12*(Elem1-1)+5);
    dU(6)=vh(12*(Elem1-1)+6);
    dU(7)=vh(12*(Elem1-1)+7);
    dU(8)=vh(12*(Elem1-1)+8);
    dU(9)=vh(12*(Elem1-1)+9);
    dU(10)=vh(12*(Elem1-1)+10);
    dU(11)=vh(12*(Elem1-1)+11);
    dU(12)=vh(12*(Elem1-1)+12);
    
    M1=X1(:,:,Elem1);
    N1=Y1(:,:,Elem1);
    A1=M1*N1*[dU(1);dU(3);dU(5);dU(7);dU(9);dU(11)];
    A3=M1*N1*[dU(2);dU(4);dU(6);dU(8);dU(10);dU(12)];
    
    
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
                       F1=[a0 a1 a2;b0 b1 b2];
                       A=[4 -2;-2 4];
                
                       K=A*F*[dU(1);dU(3);dU(5);dU(7);dU(9);dU(11)]+A*F1*[cU(5)-A1(1);cU(6)-A1(2);cU(7)-A1(3)];
                       K1=A*F*[dU(2);dU(4);dU(6);dU(8);dU(10);dU(12)]+A*F1*[cU(11)-A3(1);cU(12)-A3(2);cU(13)-A3(3)];
                       x1=K(1);
                       x2=K(2);
                       x3=(1/2)*(x1+x2);
                       
                       x4=K1(1);
                       x5=K1(2);
                       x6=(1/2)*(x4+x5);
                       
                       
                   end
                   
                end
                
                [gp,w]=gauss_ed;
                for k=1:8
                    p(k)=cU(3)*gp(k,1)+cU(4)*gp(k,2);
                    q(k)=x1*gp(k,1)+x2*gp(k,2);
                    p1(k)=cU(17)*gp(k,1)+cU(18)*gp(k,2);
                    q1(k)=x4*gp(k,1)+x5*gp(k,2);
                end


    if Elem2~=0
       
        M2=X1(:,:,Elem2);
        N2=Y1(:,:,Elem2);
        cU(8)=uh(6*(Elem2-1)+1);
        cU(9)=uh(6*(Elem2-1)+2);
        cU(10)=uh(6*(Elem2-1)+3);
        cU(14)=uh(6*(Elem2-1)+4);
        cU(15)=uh(6*(Elem2-1)+5);
        cU(16)=uh(6*(Elem2-1)+6);
        
        eU(1)=vh(12*(Elem2-1)+1);
        eU(2)=vh(12*(Elem2-1)+2);
        eU(3)=vh(12*(Elem2-1)+3);
        eU(4)=vh(12*(Elem2-1)+4);
        eU(5)=vh(12*(Elem2-1)+5);
        eU(6)=vh(12*(Elem2-1)+6);
        eU(7)=vh(12*(Elem2-1)+7);
        eU(8)=vh(12*(Elem2-1)+8);
        eU(9)=vh(12*(Elem2-1)+9);
        eU(10)=vh(12*(Elem2-1)+10);
        eU(11)=vh(12*(Elem2-1)+11);
        eU(12)=vh(12*(Elem2-1)+12);
        
        A2=M2*N2*[eU(1);eU(3);eU(5);eU(7);eU(9);eU(11)];
        A4=M2*N2*[eU(2);eU(4);eU(6);eU(8);eU(10);eU(12)];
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
                       c3=(1/8)*((R1(1)-dg(1))^2+2*(np112(1)-dg(1))^2+(np122(1)-dg(1))^2);
                       c4=(1/8)*((R1(2)-dg(2))^2+2*(np112(2)-dg(2))^2+(np122(2)-dg(2))^2);
                       c5=(1/8)*((R1(1)-dg(1))*(R1(2)-dg(2))+2*(np112(1)-dg(1))*(np112(2)-dg(2))+(np122(1)-dg(1))*(np122(2)-dg(2)));

                       d0=1/2;
                       d1=(1)*(1/6)*((R2(1)-dg(1))+2*(np12(1)-dg(1)));
                       d2=(1)*(1/6)*((R2(2)-dg(2))+2*(np12(2)-dg(2)));
                       d3=(1/8)*((R2(1)-dg(1))^2+(np112(1)-dg(1))^2+2*(np122(1)-dg(1))^2);
                       d4=(1/8)*((R2(2)-dg(2))^2+(np112(2)-dg(2))^2+2*(np122(2)-dg(2))^2);
                       d5=(1/8)*((R2(1)-dg(1))*(R2(2)-dg(2))+(np112(1)-dg(1))*(np112(2)-dg(2))+2*(np122(1)-dg(1))*(np122(2)-dg(2)));
  

                       G=[c0 c1 c2 c3 c4 c5;d0 d1 d2 d3 d4 d5];
                       G1=[c0 c1 c2;d0 d1 d2];
                
                       L=A*G*[eU(1);eU(3);eU(5);eU(7);eU(9);eU(11)]+A*G1*[cU(8)-A2(1);cU(9)-A2(2);cU(10)-A2(3)];
                       L1=A*G*[eU(2);eU(4);eU(6);eU(8);eU(10);eU(12)]+A*G1*[cU(14)-A4(1);cU(15)-A4(2);cU(16)-A4(3)];
                       y1=L(2);
                       y2=L(1);
                       y3=(1/2)*(y1+y2);
                       
                       y4=L1(2);
                       y5=L1(1);
                       y6=(1/2)*(y4+y5);
                       
                    end
                end
                
                [gp,w]=gauss_ed;
                for k=1:8
                    r(k)=y1*gp(k,1)+y2*gp(k,2);
                    r1(k)=y4*gp(k,1)+y5*gp(k,2);
                end

%                 RR(Elem1,j1)=(1/6)*((cU(3)-cU(1))^2+4*(cU(5)-cU(1))^2+(cU(4)-cU(1))^2);
%                 RR(Elem2,j2)=(1/6)*((cU(3)-cU(2))^2+4*(cU(5)-cU(2))^2+(cU(4)-cU(2))^2);
%                 RR(Elem1,j1)=(1/6)*((cU(3)-x1)^2+4*(cU(5)-x3)^2+(cU(4)-x2)^2);
%                 RR(Elem2,j2)=(1/6)*((cU(3)-y1)^2+4*(cU(5)-y3)^2+(cU(4)-y2)^2);
                for k=1:8
                    RR(Elem1,j1)=RR(Elem1,j1)+(w(k)*(p(k)-q(k))^2);
                    RR(Elem1,j1)=RR(Elem1,j1)+(w(k)*(p1(k)-q1(k))^2);
                    RR(Elem2,j2)=RR(Elem2,j2)+(w(k)*(p(k)-r(k))^2);
                    RR(Elem2,j2)=RR(Elem2,j2)+(w(k)*(p1(k)-r1(k))^2);
                end
                etaEd(i)=sqrt(RR(Elem1,j1)+RR(Elem2,j2));
                
    else
%               RR(Elem1,j1)=(1/6)*((cU(3)-cU(1))^2+4*(cU(5)-cU(1))^2+(cU(4)-cU(1))^2);   
%               RR(Elem1,j1)=(1/6)*((cU(3)-x1)^2+4*(cU(5)-x3)^2+(cU(4)-x2)^2);
              for k=1:8
                    RR(Elem1,j1)=RR(Elem1,j1)+(w(k)*(p(k)-q(k))^2);
                    RR(Elem1,j1)=RR(Elem1,j1)+(w(k)*(p1(k)-q1(k))^2);
                end
              etaEd(i)=sqrt(RR(Elem1,j1));
    end
end
for j=1:nrElem
    eta(j)=sqrt(sum(RR(j,:)));
end
