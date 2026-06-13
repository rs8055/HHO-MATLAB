function [A,b]=stima2(elements,coordinates,ed2el)


nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
h=1/sqrt(Nd);
bded=find(~ed2el(:,4)); % Boundary Edges
ined=find(ed2el(:,4)); % Interior Edges
% Nd=size(elements,1);
dof=3*nrElem+2*size(ed2el,1);

A=sparse(dof,dof);

b=sparse(dof,1);

for j=1:nrEdge
    
    a1=ed2el(j,1);
    a2=ed2el(j,2);
    
    P1=coordinates(a1,:);
    P2=coordinates(a2,:);
    mp12=(P1+P2)/2;
    
    if ed2el(j,4)==0
        lg=norm(coordinates(ed2el(j,1),:)-coordinates(ed2el(j,2),:));
        A(3*nrElem+2*(j-1)+1,3*nrElem+2*(j-1)+1)=1/3;
        A(3*nrElem+2*(j-1)+1,3*nrElem+2*(j-1)+2)=1/6;
        A(3*nrElem+2*(j-1)+2,3*nrElem+2*(j-1)+1)=1/6;
        A(3*nrElem+2*(j-1)+2,3*nrElem+2*(j-1)+2)=1/3;
        
        b(3*nrElem+2*(j-1)+1)=(1/6)*(ue(P1)+2*ue(mp12));
        b(3*nrElem+2*(j-1)+2)=(1/6)*(ue(P2)+2*ue(mp12));
        
    end
    
end
