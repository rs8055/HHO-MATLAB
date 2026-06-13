function [A]=loadvector(elements,coordinates,grad4e,area4e,n2ed,ed2el,Q)

nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
h=1/sqrt(Nd);
bded=find(~ed2el(:,4)); % Boundary Edges
ined=find(ed2el(:,4)); % Interior Edges
% Nd=size(elements,1);
dof=3*nrElem+2*size(ed2el,1);

A=sparse(dof,1);
B=sparse(dof,1);

for j=1:size(elements,1),
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    [N1,N2,N3]=Normal4ed(curCoords);
    N=[N1;N2;N3];
	curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
    curgrads=grad4e(:,:,j);
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    cg=1/3*(P1+P2+P3); % center of gravity           
    mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
    mk=area4e(j); % area of current element 
    hk=sqrt(mk);
    cU=3*(j-1);
    
    d13=(mk/3)*((mp12(1)-cg(1))^2+(mp23(1)-cg(1))^2+(mp13(1)-cg(1))^2);
    d14=(mk/3)*((mp12(2)-cg(2))^2+(mp23(2)-cg(2))^2+(mp13(2)-cg(2))^2);
    d15=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2)));
    d21=(mk/3)*(ue(P1)+ue(P2)+ue(P3));
    d22=(mk/3)*(ue(P1)*(P1(1)-cg(1))+ue(P2)*(P2(1)-cg(1))+ue(P3)*(P3(1)-cg(1)));
    d23=(mk/3)*(ue(P1)*(P1(2)-cg(2))+ue(P2)*(P2(2)-cg(2))+ue(P3)*(P3(2)-cg(2)));
    C1=[mk 0 0;0 d13 d15;0 d15 d14];
    C=C1\eye(3);
    B(cU+[1 2 3])=C*[d21;d22;d23];
    
    for k=1:3
        lg=norm(coordinates(ed2el(curEdges(k),1),:)-coordinates(ed2el(curEdges(k),2),:));
        c=P1;
        P1=P2;
        P2=P3;
        P3=c;
        
        mp12=(P1+P2)/2;
        cg=(P1+P2+P3)/3;
        E1=(lg/6)*[2 1;1 2];
        I2=eye(2);
        E=E1\I2;
        
        G=sparse(2,1);
        G(1,1)=(lg/6)*(ue(P1)+2*ue(mp12));
        G(2,1)=(lg/6)*(ue(P2)+2*ue(mp12));
        
        F=sparse(2,1);
        F=E*G;
        
        i=curEdges(k);
        if elements(j,mod(k,3)+1)==ed2el(i,1)
           B(3*nrElem+2*(i-1)+1)=B(3*nrElem+2*(i-1)+1)+F(1,1);
           B(3*nrElem+2*(i-1)+2)=B(3*nrElem+2*(i-1)+2)+F(2,1);
        else
           B(3*nrElem+2*(i-1)+2)=B(3*nrElem+2*(i-1)+2)+F(1,1);
           B(3*nrElem+2*(i-1)+1)=B(3*nrElem+2*(i-1)+1)+F(2,1);         
        end
        
    end
    
    
end

A=Q*B;
% A(1:3*nrElem)=zeros(3*nrElem,1);

end