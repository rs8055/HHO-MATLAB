function K1= Matrix_K(coordinates,elements,n2ed,area4e)
nrElem=size(elements,1);

for j=1:nrElem
    
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    [N1,N2,N3]=Normal4ed(curCoords);
    N=[N1;N2;N3];
	curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    mp12=1/2*(P1+P2); mp13=1/2*(P1+P3); mp23=1/2*(P3+P2);  cg=(P1+P2+P3)/3;    
    mk=area4e(j); % area of current element 
    hk=sqrt(mk);    
    
    K2=sparse(2,2);
    I2=eye(2);
    K2(1,1)=1*mk;
    K2(2,2)=1*mk;
    K=K2\I2;
    
    K1(1,:,j)=K(1,[1:2]);
    K1(2,:,j)=K(2,[1:2]);
    
end