function K1= Matrix_K1(coordinates,elements,n2ed,ed2el,area4e)
% matrix of symmetric gradients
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
    
    K2=sparse(9,9);
    I9=eye(9);
    K2(1,1)=1*mk;
    
    K2(2,2)=(1/2)*mk;
    
    K2(3,3)=(4*mk/3)*((mp12(1)-cg(1))^2+(mp13(1)-cg(1))^2+(mp23(1)-cg(1))^2);
    K2(3,5)=(2/3)*mk*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2)));
    
    K2(4,4)=(2*mk/3)*((mp12(2)-cg(2))^2+(mp13(2)-cg(2))^2+(mp23(2)-cg(2))^2);
    K2(4,5)=K2(3,5)*(1/2);
    K2(4,7)=K2(3,5);
    K2(4,9)=(1/2)*K2(4,4);
    
    K2(5,3)=K2(3,5);
    K2(5,4)=K2(4,5);
    K2(5,5)=(1/2)*K2(4,4)+(1/8)*K2(3,3);
    K2(5,7)=(1/4)*K2(3,3);
    K2(5,9)=(1/4)*K2(3,5);
    
    K2(6,6)=mk;
    
    K2(7,4)=K2(4,7);
    K2(7,5)=K2(5,7);
    K2(7,7)=(1/2)*K2(3,3);
    K2(7,9)=K2(4,5);
    
    K2(8,8)=2*K2(4,4);
    K2(8,9)=K2(3,5);
    
    K2(9,4)=K2(4,9);
    K2(9,5)=K2(5,9);
    K2(9,7)=K2(7,9);
    K2(9,8)=K2(8,9);
    K2(9,9)=(1/4)*K2(3,3)+(1/8)*K2(8,8);

    K=K2\I9;
    
    K1(1,:,j)=K(1,[1:9]);
    K1(2,:,j)=K(2,[1:9]);
    K1(3,:,j)=K(3,[1:9]);
    K1(4,:,j)=K(4,[1:9]);
    K1(5,:,j)=K(5,[1:9]);
    K1(6,:,j)=K(6,[1:9]);
    K1(7,:,j)=K(7,[1:9]);
    K1(8,:,j)=K(8,[1:9]);
    K1(9,:,j)=K(9,[1:9]);
    
    
end