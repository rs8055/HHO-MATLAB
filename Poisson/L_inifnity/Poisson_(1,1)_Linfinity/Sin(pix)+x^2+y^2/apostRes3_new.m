function [eta,etaEd]=apostRes3_new(vh,Elem,Coord,n2ed,ed2el,area4e,C0)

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
        mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
        
        
        for cj=1:3            
            c=P1;
            P1=P2;
            P2=P3;
            P3=c;
            if curEdges(cj)==i
                       j1=cj;
                       Q1=P1;
                       Q2=P2;
            end
        end
        
        [gp,w]=gauss_ed;
                for k=1:8
                    xg(k)=Q1(1)*gp(k,1)+Q2(1)*gp(k,2);
                    yg(k)=Q1(2)*gp(k,1)+Q2(2)*gp(k,2);
                    p(k)=ue([xg(k),yg(k)]);
                    q(k)=dU(1)+dU(2)*(xg(k)-cg(1))+dU(3)*(yg(k)-cg(2))+dU(4)*(xg(k)-cg(1))^2+dU(5)*(yg(k)-cg(2))^2+dU(6)*(xg(k)-cg(1))*(yg(k)-cg(2));
                end


    if Elem2~=0
        
        eU(1)=vh(6*(Elem2-1)+1);
        eU(2)=vh(6*(Elem2-1)+2);
        eU(3)=vh(6*(Elem2-1)+3);
        eU(4)=vh(6*(Elem2-1)+4);
        eU(5)=vh(6*(Elem2-1)+5);
        eU(6)=vh(6*(Elem2-1)+6);
        
        adjNodes = Elem(Elem2,:);
        adjCoords = Coord(adjNodes,:);        
        R1=adjCoords(1,:); R2=adjCoords(2,:); R3=adjCoords(3,:);
        dg=1/3*(R1+R2+R3); % center of gravity           
        np23=1/2*(R2+R3);  np13=1/2*(R1+R3);   np12=1/2*(R1+R2); % midpoints of edges
        
        adjEdges = diag(n2ed(adjNodes([2 3 1 ]),adjNodes([3 1 2])));
        for aj=1:3
            c=R1;
            R1=R2;
            R2=R3;
            R3=c;
            if adjEdges(aj)==i
                j2=aj;
                S1=R1;
                S2=R2;
            end
        end
        
        [gp,w]=gauss_ed;
                for k=1:8
                    xg(k)=S2(1)*gp(k,1)+S1(1)*gp(k,2);
                    yg(k)=S2(2)*gp(k,1)+S1(2)*gp(k,2);
                    r(k)=eU(1)+eU(2)*(xg(k)-dg(1))+eU(3)*(yg(k)-dg(2))+eU(4)*(xg(k)-dg(1))^2+eU(5)*(yg(k)-dg(2))^2+eU(6)*(xg(k)-dg(1))*(yg(k)-dg(2));
                end

       m=norm(q-r,inf);
       Jum=C0*max((m));
        
        RR(Elem1,j1)=Jum;
        RR(Elem2,j2)=Jum;
        etaEd(i)=(Jum);
        
    else
        
       Jum=C0*norm(p-q,inf);
       
        RR(Elem1,j1)=Jum;
        etaEd(i)=(Jum);
    end
end
for j=1:nrElem
    eta(j)=max(RR(j,:));
end
