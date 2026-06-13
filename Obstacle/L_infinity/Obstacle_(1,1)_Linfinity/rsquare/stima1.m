function [A]=stima1(elements,coordinates,grad4e,area4e,n2ed,ed2el,uh,V1,K1)


nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
h=1/sqrt(Nd);
bded=find(~ed2el(:,4)); % Boundary Edges
ined=find(ed2el(:,4)); % Interior Edges
% Nd=size(elements,1);
dof=nrElem*6;

A=zeros(dof,1);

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

    %% Generating matrix P    
    P=sparse(9,9);
    Q=sparse(9,1);
    P(1,1)=1;
    P(2,2)=1;
    P(3,3)=1;
    Q(1,1)=uh(3*(j-1)+1);
    Q(2,1)=uh(3*(j-1)+2);
    Q(3,1)=uh(3*(j-1)+3);
    for k=1:3
        i=curEdges(k);
        if elements(j,mod(k,3)+1)==ed2el(i,1)
           P(2+2*k,2+2*k)=1;
           P(2+2*k+1,2+2*k+1)=1;
        else
           P(2+2*k,2+2*k+1)=1;
           P(2+2*k+1,2+2*k)=1;         
        end   
        Q(2+2*k,1)=uh(3*nrElem+2*(i-1)+1,1);
        Q(2+2*k+1,1)=uh(3*nrElem+2*(i-1)+2,1);        
    end
    
    %% Generating matrix K
    K=K1(:,:,j);
    
    %% Generating matrix V
    V=V1(:,:,j);
    
    %% Assembly of first term
    A(6*(j-1)+[2:6],1)=A(6*(j-1)+[2:6],1)+K*V*P*Q; 
    d1=(mk/3)*((mp12(1)-cg(1))^2+(mp23(1)-cg(1))^2+(mp13(1)-cg(1))^2);
    d2=(mk/3)*((mp12(2)-cg(2))^2+(mp23(2)-cg(2))^2+(mp13(2)-cg(2))^2);
    d3=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2)));  
    D=[0 0 d1 d2 d3];
    C=mk*uh(3*(j-1)+1)-D*A(6*(j-1)+[2:6]);
    A(6*(j-1)+1)=A(6*(j-1)+1)+(1/mk)*C;
    
end