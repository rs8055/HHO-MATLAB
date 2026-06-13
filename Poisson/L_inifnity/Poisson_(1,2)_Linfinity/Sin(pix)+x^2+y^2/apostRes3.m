function [eta,etaEd]=apostRes3(vh,Elem,Coord,n2ed,ed2el,area4e,C0)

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
        cU=(Elem1-1)*10; 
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
 
    if Elem2~=0
        
        aU=(Elem2-1)*10;
        adjNodes = Elem(Elem2,:);
        adjCoords = Coord(adjNodes,:);        
        R1=adjCoords(1,:); R2=adjCoords(2,:); R3=adjCoords(3,:);
        dg=(1/3)*(R1+R2+R3); % center of gravity           
        np23=1/2*(R2+R3);  np13=1/2*(R1+R3);   np12=1/2*(R1+R2); % midpoints of edges
        mk2=area4e(Elem2);
        hk2=sqrt(mk2);        
        adjEdges = diag(n2ed(adjNodes([2 3 1 ]),adjNodes([3 1 2])));
        for aj=1:3
            if adjEdges(aj)==i
                j2=aj;
                % [gp1,w1,xg1,yg1]=gauss_ed(R1(1),R1(2),R2(1),R2(2));
            end
        end

        % Jum=0;
        for l=1:8
            uh1=vh(cU+1)+vh(cU+2)*(xg(l)-cg(1))+vh(cU+3)*(yg(l)-cg(2))+vh(cU+4)*(xg(l)-cg(1))^2+vh(cU+5)*(yg(l)-cg(2))^2+vh(cU+6)*(xg(l)-cg(1))*(yg(l)-cg(2))+vh(cU+7)*(xg(l)-cg(1))^3+vh(cU+8)*(xg(l)-cg(1))^2*(yg(l)-cg(2))+vh(cU+9)*(xg(l)-cg(1))*(yg(l)-cg(2))^2+vh(cU+10)*(yg(l)-cg(2))^3; 
            uh2=vh(aU+1)+vh(aU+2)*(xg(l)-dg(1))+vh(aU+3)*(yg(l)-dg(2))+vh(aU+4)*(xg(l)-dg(1))^2+vh(aU+5)*(yg(l)-dg(2))^2+vh(aU+6)*(xg(l)-dg(1))*(yg(l)-dg(2))+vh(aU+7)*(xg(l)-dg(1))^3+vh(aU+8)*(xg(l)-dg(1))^2*(yg(l)-dg(2))+vh(aU+9)*(xg(l)-dg(1))*(yg(l)-dg(2))^2+vh(aU+10)*(yg(l)-dg(2))^3; 
            Jum(l)=uh1-uh2;
        end
          
        % Jum=(1/lg)*(lg/6*(uxh_E1a-uxh_E2a)^2+lg/6*(uxh_E1b-uxh_E2b)^2+...
        %    lg* 4/6*(uxh_E1-uxh_E2)^2);
        
        
        % Jum=sqrt(Jum);
        
        RR(Elem1,j1)=C0*norm(Jum,inf);
        RR(Elem2,j2)=C0*norm(Jum,inf);
        etaEd(i)=C0*norm(Jum,inf);
        
    else
        
       % Jum=(1/lg)*(lg/6*(uxh_E1a-ue2)^2+lg/6*(uxh_E1b-ue3)^2+lg*4/6*(uxh_E1-ue1)^2); 
       % Jum=0;
        for l=1:8
            uh1=vh(cU+1)+vh(cU+2)*(xg(l)-cg(1))+vh(cU+3)*(yg(l)-cg(2))+vh(cU+4)*(xg(l)-cg(1))^2+vh(cU+5)*(yg(l)-cg(2))^2+vh(cU+6)*(xg(l)-cg(1))*(yg(l)-cg(2))+vh(cU+7)*(xg(l)-cg(1))^3+vh(cU+8)*(xg(l)-cg(1))^2*(yg(l)-cg(2))+vh(cU+9)*(xg(l)-cg(1))*(yg(l)-cg(2))^2+vh(cU+10)*(yg(l)-cg(2))^3; 
            uh2=ue([xg(l),yg(l)]);
            Jum(l)=uh1-uh2;
        end
       Jum=C0*norm(Jum,inf);
        RR(Elem1,j1)=C0*norm(Jum,inf);
        etaEd(i)=C0*norm(Jum,inf);
    end
end
for j=1:nrElem
    eta(j)=max(RR(j,:));
end
