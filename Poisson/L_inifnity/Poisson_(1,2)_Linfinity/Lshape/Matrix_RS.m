function [K1,L1]= Matrix_RS(coordinates,elements,n2ed,ed2el,area4e)
nrElem=size(elements,1);
% V1=sparse(nrElem,5,7);
nrEdge=size(ed2el,1); %Number of Edges

for j=1:nrElem,
    
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    cg=1/3*(P1+P2+P3); % center of gravity           
    mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
    % mk=area4e(j); % area of current element 
    mk=1;
    d13=(mk/3)*((mp12(1)-cg(1))^2+(mp23(1)-cg(1))^2+(mp13(1)-cg(1))^2);
    d14=(mk/3)*((mp12(2)-cg(2))^2+(mp23(2)-cg(2))^2+(mp13(2)-cg(2))^2);
    d15=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2)));
    d16=0;
    d17=0;
    d18=0;
    d19=0;
    d21=d13;
    d22=d15;
    d23=(mk/60)*(8*((mp12(1)-cg(1))^3+(mp23(1)-cg(1))^3+(mp13(1)-cg(1))^3)+3*((P1(1)-cg(1))^3+(P2(1)-cg(1))^3+(P3(1)-cg(1))^3)+27*(0));
    d24=(mk/60)*(8*((mp12(1)-cg(1))*(mp12(2)-cg(2))^2+(mp23(1)-cg(1))*(mp23(2)-cg(2))^2+(mp13(1)-cg(1))*(mp13(2)-cg(2))^2)+3*((P1(1)-cg(1))*(P1(2)-cg(2))^2+(P2(1)-cg(1))*(P2(2)-cg(2))^2+(P3(1)-cg(1))*(P3(2)-cg(2))^2)+27*(0));
    d25=(mk/60)*(8*((mp12(1)-cg(1))^2*(mp12(2)-cg(2))+(mp23(1)-cg(1))^2*(mp23(2)-cg(2))+(mp13(1)-cg(1))^2*(mp13(2)-cg(2)))+3*((P1(1)-cg(1))^2*(P1(2)-cg(2))+(P2(1)-cg(1))^2*(P2(2)-cg(2))+(P3(1)-cg(1))^2*(P3(2)-cg(2)))+27*(0));
    d26=0;
    d27=0;
    d28=0;
    d29=0;
    d31=d15;
    d32=d14;
    d33=d25;
    d34=(mk/60)*(8*((mp12(2)-cg(2))^3+(mp23(2)-cg(2))^3+(mp13(2)-cg(2))^3)+3*((P1(2)-cg(2))^3+(P2(2)-cg(2))^3+(P3(2)-cg(2))^3)+27*(0));
    d35=d24;
    d36=0;
    d37=0;
    d38=0;
    d39=0;

    [p,q,xv] = TriGaussPoints(6,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
    for l=1:length(xv(:,1))
        d16=d16+mk*xv(l,3)*(p(l)-cg(1))^3;
        d17=d17+mk*xv(l,3)*(p(l)-cg(1))^2*(q(l)-cg(2));
        d18=d18+mk*xv(l,3)*(p(l)-cg(1))*(q(l)-cg(2))^2;
        d19=d19+mk*xv(l,3)*(q(l)-cg(2))^3;
        d26=d26+mk*xv(l,3)*(p(l)-cg(1))^4;
        d27=d27+mk*xv(l,3)*(p(l)-cg(1))^3*(q(l)-cg(2));
        d28=d28+mk*xv(l,3)*(p(l)-cg(1))^2*(q(l)-cg(2))^2;
        d29=d29+mk*xv(l,3)*(p(l)-cg(1))*(q(l)-cg(2))^3;
        d36=d36+mk*xv(l,3)*(p(l)-cg(1))^3*(q(l)-cg(2));
        d37=d37+mk*xv(l,3)*(p(l)-cg(1))^2*(q(l)-cg(2))^2;
        d38=d38+mk*xv(l,3)*(p(l)-cg(1))*(q(l)-cg(2))^3;
        d39=d39+mk*xv(l,3)*(q(l)-cg(2))^4;
    end
    b=zeros(3,1);
    D=[mk 0 0 d13 d14 d15 d16 d17 d18 d19
        0 d21 d22 d23 d24 d25 d26 d27 d28 d29
        0 d31 d32 d33 d34 d35 d36 d37 d38 d39];

    R1=[mk 0 0
           0 d13 d15
           0 d15 d14 ];
       R=R1\eye(3);
    
    K1(1,:,j)=R(1,[1:3]);
    K1(2,:,j)=R(2,[1:3]);
    K1(3,:,j)=R(3,[1:3]);
    
    L1(1,:,j)=D(1,[1:10]);
    L1(2,:,j)=D(2,[1:10]);
    L1(3,:,j)=D(3,[1:10]);    


    
end