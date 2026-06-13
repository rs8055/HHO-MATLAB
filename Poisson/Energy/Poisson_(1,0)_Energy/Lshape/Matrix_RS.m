function [K1,L1]= Matrix_RS(coordinates,elements,n2ed,ed2el,area4e)
nrElem=size(elements,1);
% V1=sparse(nrElem,5,7);
nrEdge=size(ed2el,1); %Number of Edges

for j=1:nrElem,
    
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    [N1,N2,N3]=Normal4ed(curCoords);
    N=[N1;N2;N3];
	curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    mp12=1/2*(P1+P2); mp13=1/2*(P1+P3); mp23=1/2*(P3+P2);  cg=(P1+P2+P3)/3;    
    mk=area4e(j); % area of current element 
    hk=sqrt(mk);    
    
    K2=sparse(3,3);
    L2=zeros(3,6);
    I3=eye(3);
    K2(1,1)=1*mk;
    K2(2,2)=(mk/3)*((mp12(1)-cg(1))^2+(mp13(1)-cg(1))^2+(mp23(1)-cg(1))^2);
    K2(2,3)=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2)));
    K2(3,2)=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2)));
    K2(3,3)=(mk/3)*((mp12(2)-cg(2))^2+(mp13(2)-cg(2))^2+(mp23(2)-cg(2))^2);
    K=K2\I3;
    
    L2(1,4)=(mk/3)*((mp12(1)-cg(1))^2+(mp13(1)-cg(1))^2+(mp23(1)-cg(1))^2);
    L2(1,5)=(mk/3)*((mp12(2)-cg(2))^2+(mp13(2)-cg(2))^2+(mp23(2)-cg(2))^2);
    L2(1,6)=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2)));
    L2(2,4)=(mk/60)*(3*((P1(1)-cg(1))^3+(P2(1)-cg(1))^3+(P3(1)-cg(1))^3)+8*((mp12(1)-cg(1))^3+(mp23(1)-cg(1))^3+(mp13(1)-cg(1))^3));
    L2(2,5)=(mk/60)*(3*((P1(1)-cg(1))*(P1(2)-cg(2))^2+(P2(1)-cg(1))*(P2(2)-cg(2))^2+(P3(1)-cg(1))*(P3(2)-cg(2))^2)+8*((mp12(1)-cg(1))*(mp12(2)-cg(2))^2+(mp23(1)-cg(1))*(mp23(2)-cg(2))^2+(mp13(1)-cg(1))*(mp13(2)-cg(2))^2));
    L2(2,6)=(mk/60)*(3*((P1(1)-cg(1))^2*(P1(2)-cg(2))+(P2(1)-cg(1))^2*(P2(2)-cg(2))+(P3(1)-cg(1))^2*(P3(2)-cg(2)))+8*((mp12(1)-cg(1))^2*(mp12(2)-cg(2))+(mp23(1)-cg(1))^2*(mp23(2)-cg(2))+(mp13(1)-cg(1))^2*(mp13(2)-cg(2))));
    L2(3,4)=L2(2,6);
    L2(3,5)=(mk/60)*(3*((P1(2)-cg(2))^3+(P2(2)-cg(2))^3+(P3(2)-cg(2))^3)+8*((mp12(2)-cg(2))^3+(mp23(2)-cg(2))^3+(mp13(2)-cg(2))^3));
    L2(3,6)=L2(2,5);
    
    for i=1:3
        L2(1,i)=K2(1,i);
        L2(2,i)=K2(2,i);
        L2(3,i)=K2(3,i);
    end
    
    K1(1,:,j)=K(1,[1:3]);
    K1(2,:,j)=K(2,[1:3]);
    K1(3,:,j)=K(3,[1:3]);
    
    L1(1,:,j)=L2(1,[1:6]);
    L1(2,:,j)=L2(2,[1:6]);
    L1(3,:,j)=L2(3,[1:6]);    


    
end