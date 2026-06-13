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
    
    K2=sparse(5,5);
    K3=zeros(13,1);
    I5=eye(5);
    % K2(1,1)=1*mk;
    % K2(2,2)=1*mk;
    % K2(3,3)=(4*mk/3)*((mp12(1)-cg(1))^2+(mp13(1)-cg(1))^2+(mp23(1)-cg(1))^2);
    % K2(3,5)=(2/3)*mk*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2)));
    % K2(4,4)=(4*mk/3)*((mp12(2)-cg(2))^2+(mp13(2)-cg(2))^2+(mp23(2)-cg(2))^2);
    % K2(4,5)=K2(3,5);
    % K2(5,3)=K2(3,5);
    % K2(5,4)=K2(4,5);
    % K2(5,5)=(1/4)*(K2(3,3)+K2(4,4));

    [p,q,xw] = TriGaussPoints(6,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
            for k=1:length(xw(:,1))
                K3(1)=K3(1)+mk*xw(k,3);
                K3(2)=K3(2)+mk*xw(k,3)*(p(k)-cg(1))^2;
                K3(3)=K3(3)+mk*xw(k,3)*(p(k)-cg(1))*(q(k)-cg(2));
                K3(4)=K3(4)+mk*xw(k,3)*(q(k)-cg(2))^2;
                K3(5)=K3(5)+mk*xw(k,3)*(p(k)-cg(1))^3;
                K3(6)=K3(6)+mk*xw(k,3)*(p(k)-cg(1))^2*(q(k)-cg(2));
                K3(7)=K3(7)+mk*xw(k,3)*(p(k)-cg(1))*(q(k)-cg(2))^2;
                K3(8)=K3(8)+mk*xw(k,3)*(q(k)-cg(2))^3;
                K3(9)=K3(9)+mk*xw(k,3)*(p(k)-cg(1))^4;
                K3(10)=K3(10)+mk*xw(k,3)*(p(k)-cg(1))^3*(q(k)-cg(2));
                K3(11)=K3(11)+mk*xw(k,3)*(p(k)-cg(1))^2*(q(k)-cg(2))^2;
                K3(12)=K3(12)+mk*xw(k,3)*(p(k)-cg(1))*(q(k)-cg(2))^3;
                K3(13)=K3(13)+mk*xw(k,3)*(q(k)-cg(2))^4;
            end

            K2=[K3(1) 0 0 0 0 3*K3(2) 2*K3(3) K3(4) 0
                    0 K3(1) 0 0 0 0 K3(2) 2*K3(3) 3*K3(4)
                    0 0 4*K3(2) 0 2*K3(3) 6*K3(5) 4*K3(6) 2*K3(7) 0
                    0 0 0 4*K3(4) 2*K3(3) 0 2*K3(6) 4*K3(7) 6*K3(8)
                    0 0 2*K3(3) 2*K3(3) K3(2)+K3(4) 3*K3(6) 2*K3(7)+K3(5) K3(8)+2*K3(6) 3*K3(7)
                    3*K3(2) 0 6*K3(5) 0 3*K3(6) 9*K3(9) 6*K3(10) 3*K3(11) 0
                    2*K3(3) K3(2) 4*K3(6) 2*K3(6) 2*K3(7)+K3(5) 6*K3(10) 4*K3(11)+K3(9) 2*K3(12)+2*K3(10) +3*K3(11)
                    K3(4) 2*K3(3) 2*K3(7) 4*K3(7) K3(8)+2*K3(6) 3*K3(11) 2*K3(12)+2*K3(10) K3(13)+4*K3(11) 6*K3(12)
                    0 3*K3(4) 0 6*K3(8) 3*K3(7) 0 3*K3(11) 6*K3(12) 9*K3(13)];

            K2=K2(1:5,1:5);

    K=K2\I5;
    
    K1(1,:,j)=K(1,[1:5]);
    K1(2,:,j)=K(2,[1:5]);
    K1(3,:,j)=K(3,[1:5]);
    K1(4,:,j)=K(4,[1:5]);
    K1(5,:,j)=K(5,[1:5]);
    
    
end