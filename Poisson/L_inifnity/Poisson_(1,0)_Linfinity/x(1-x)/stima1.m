function [A]=stima1(elements,coordinates,area4e,n2ed,ed2el,uh,V1,K1)


nrElem=size(elements,1);
Nd=size(coordinates,1); % Number of nodes
% Nd=size(elements,1);
dof=nrElem*6;

A=zeros(dof,1);

for j=1:size(elements,1)
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
	curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    cg=1/3*(P1+P2+P3); % center of gravity           
    mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
    mk=area4e(j); % area of current element 

    %% Generating matrix P    
    P=eye(6);
    Q=sparse(6,1);
    P(1,1)=1;
    Q(1,1)=uh(3*(j-1)+1);
    Q(2,1)=uh(3*(j-1)+2);
    Q(3,1)=uh(3*(j-1)+3);
    for k=1:3
        i=curEdges(k); 
        Q(k+3,1)=uh(3*nrElem+i,1);      
    end
    
    %% Generating matrix K
    K=K1(:,:,j);
    
    %% Generating matrix V
    V=V1(:,:,j);
    
    %% Assembly of first term
    A(3*(j-1)+[2:3])=A(3*(j-1)+[2:3])+K*V*P*Q;
    C=mk*uh(3*(j-1)+1);
    A(3*(j-1)+1)=A(3*(j-1)+1)+(1/mk)*C;
    
end