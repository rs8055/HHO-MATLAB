function [A,b]=stima(elements,coordinates,grad4e,area4e,n2ed,ed2el,V1,K1)
global py m lambda

nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
h=1/sqrt(Nd);
bded=find(~ed2el(:,4)); % Boundary Edges
ined=find(ed2el(:,4)); % Interior Edges
% Nd=size(elements,1);
dof=6*nrElem+4*size(ed2el,1);


A=sparse(dof,dof);

b=sparse(dof,1);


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
    
    a(1)=6*(j-1)+1;
    a(2)=6*(j-1)+2;
    a(3)=6*(j-1)+3;
    a(4)=6*(j-1)+4;
    a(5)=6*(j-1)+5;
    a(6)=6*(j-1)+6;
    for k=1:3
        i=curEdges(k);
        if elements(j,mod(k,3)+1)==ed2el(i,1)
           a(4*k+3)=6*nrElem+4*(i-1)+1;
           a(4*k+4)=6*nrElem+4*(i-1)+2;
           a(4*k+5)=6*nrElem+4*(i-1)+3;
           a(4*k+6)=6*nrElem+4*(i-1)+4;
        else
           a(4*k+3)=6*nrElem+4*(i-1)+2;
           a(4*k+4)=6*nrElem+4*(i-1)+1;
           a(4*k+5)=6*nrElem+4*(i-1)+4;
           a(4*k+6)=6*nrElem+4*(i-1)+3;         
        end        
    end
    
    Elem=[a(1) a(2) a(3) a(4) a(5) a(6) a(7) a(8) a(9) a(10) a(11) a(12) a(13) a(14) a(15) a(16) a(17) a(18)];
    
    %% Generating matrix K
    K=sparse(9,9);
    K=K1(:,:,j);
    
    %% Generating matrix V
    V=sparse(9,18);
    V=V1(:,:,j);
    
    
    %% Assembly of first term
    A1=[V]'*K*[V];
    
    %% Assembly of second term
    a1(1)=mk;
    a1(2)=(mk/3)*((mp12(1)-cg(1))^2+(mp23(1)-cg(1))^2+(mp13(1)-cg(1))^2);
    a1(3)=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2)));
    a1(4)=(mk/3)*((mp12(2)-cg(2))^2+(mp23(2)-cg(2))^2+(mp13(2)-cg(2))^2);
    
    H=[a1(1) 0 0;0 a1(2) a1(3);0 a1(3) a1(4)];
    J=[1 0 1 0 0 0 0 0 0;0 0 0 2 0 0 0 0 1;0 0 0 0 0 0 2 1 0];
    A2=[V]'*K*[J]'*H*J*K*V;
    
    
    %% Assembly of third term
    A3=sparse(18,18);
    
    d13=(mk/3)*((mp12(1)-cg(1))^2+(mp23(1)-cg(1))^2+(mp13(1)-cg(1))^2);
    d14=(mk/3)*((mp12(2)-cg(2))^2+(mp23(2)-cg(2))^2+(mp13(2)-cg(2))^2);
    d15=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2)));
    d21=d13;
    d22=d15;
    d23=(mk/60)*(8*((mp12(1)-cg(1))^3+(mp23(1)-cg(1))^3+(mp13(1)-cg(1))^3)+3*((P1(1)-cg(1))^3+(P2(1)-cg(1))^3+(P3(1)-cg(1))^3)+27*(0));
    d24=(mk/60)*(8*((mp12(1)-cg(1))*(mp12(2)-cg(2))^2+(mp23(1)-cg(1))*(mp23(2)-cg(2))^2+(mp13(1)-cg(1))*(mp13(2)-cg(2))^2)+3*((P1(1)-cg(1))*(P1(2)-cg(2))^2+(P2(1)-cg(1))*(P2(2)-cg(2))^2+(P3(1)-cg(1))*(P3(2)-cg(2))^2)+27*(0));
    d25=(mk/60)*(8*((mp12(1)-cg(1))^2*(mp12(2)-cg(2))+(mp23(1)-cg(1))^2*(mp23(2)-cg(2))+(mp13(1)-cg(1))^2*(mp13(2)-cg(2)))+3*((P1(1)-cg(1))^2*(P1(2)-cg(2))+(P2(1)-cg(1))^2*(P2(2)-cg(2))+(P3(1)-cg(1))^2*(P3(2)-cg(2)))+27*(0));
    d31=d15;
    d32=d14;
    d33=d25;
    d34=(mk/60)*(8*((mp12(2)-cg(2))^3+(mp23(2)-cg(2))^3+(mp13(2)-cg(2))^3)+3*((P1(2)-cg(2))^3+(P2(2)-cg(2))^3+(P3(2)-cg(2))^3)+27*(0));
    d35=d24;
%     D=[0 0 d13 d14 d15
%         d21 d22 d23 d24 d25
%         d31 d32 d33 d34 d35];
    D=[0 0 0 d13 0 d14 0 d15 0
       0 0 0 d23 0 d24 0 d25 0
       0 0 0 d25 0 d34 0 d24 0
       0 0 0 0 d13 0 d14 0 d15
       0 0 0 0 d23 0 d24 0 d25
       0 0 0 0 d25 0 d34 0 d24];
    

    for k=1:3
        lg=norm(coordinates(ed2el(curEdges(k),1),:)-coordinates(ed2el(curEdges(k),2),:));
        c=P1;
        P1=P2;
        P2=P3;
        P3=c;
        
        mp112=(2*P1+P2)/3;
        mp122=(P1+2*P2)/3;
        cg=(P1+P2+P3)/3;
        E1=(lg/6)*[2 1 0 0;1 2 0 0;0 0 2 1;0 0 1 2];
        I4=eye(4);
        E=E1\I4;
        
        F=sparse(4,9);
        F(1,4)=(lg/8)*((P1(1)-cg(1))^2+2*(mp112(1)-cg(1))^2+(mp122(1)-cg(1))^2);
        F(1,6)=(lg/8)*((P1(2)-cg(2))^2+2*(mp112(2)-cg(2))^2+(mp122(2)-cg(2))^2);
        F(1,8)=(lg/8)*((P1(1)-cg(1))*(P1(2)-cg(2))+2*(mp112(1)-cg(1))*(mp112(2)-cg(2))+(mp122(1)-cg(1))*(mp122(2)-cg(2)));
        F(2,4)=(lg/8)*((P2(1)-cg(1))^2+(mp112(1)-cg(1))^2+2*(mp122(1)-cg(1))^2);
        F(2,6)=(lg/8)*((P2(2)-cg(2))^2+(mp112(2)-cg(2))^2+2*(mp122(2)-cg(2))^2);
        F(2,8)=(lg/8)*((P2(1)-cg(1))*(P2(2)-cg(2))+(mp112(1)-cg(1))*(mp112(2)-cg(2))+2*(mp122(1)-cg(1))*(mp122(2)-cg(2))); 
        F(3,5)=(lg/8)*((P1(1)-cg(1))^2+2*(mp112(1)-cg(1))^2+(mp122(1)-cg(1))^2);
        F(3,7)=(lg/8)*((P1(2)-cg(2))^2+2*(mp112(2)-cg(2))^2+(mp122(2)-cg(2))^2);
        F(3,9)=(lg/8)*((P1(1)-cg(1))*(P1(2)-cg(2))+2*(mp112(1)-cg(1))*(mp112(2)-cg(2))+(mp122(1)-cg(1))*(mp122(2)-cg(2)));
        F(4,5)=(lg/8)*((P2(1)-cg(1))^2+(mp112(1)-cg(1))^2+2*(mp122(1)-cg(1))^2);
        F(4,7)=(lg/8)*((P2(2)-cg(2))^2+(mp112(2)-cg(2))^2+2*(mp122(2)-cg(2))^2);
        F(4,9)=(lg/8)*((P2(1)-cg(1))*(P2(2)-cg(2))+(mp112(1)-cg(1))*(mp112(2)-cg(2))+2*(mp122(1)-cg(1))*(mp122(2)-cg(2)));
        
        F1=sparse(4,6);
        F1(1,1)=lg*(1/2);
        F1(2,1)=lg*(1/2);
        F1(1,2)=(lg/6)*(P1(1)-P3(1));
        F1(2,2)=(lg/6)*(P2(1)-P3(1));
        F1(1,3)=(lg/6)*(P1(2)-P3(2));
        F1(2,3)=(lg/6)*(P2(2)-P3(2));
        F1(3,4)=lg*(1/2);
        F1(4,4)=lg*(1/2);
        F1(3,5)=(lg/6)*(P1(1)-P3(1));
        F1(4,5)=(lg/6)*(P2(1)-P3(1));
        F1(3,6)=(lg/6)*(P1(2)-P3(2));
        F1(4,6)=(lg/6)*(P2(2)-P3(2));

        G=sparse(4,18);
        G(1,3+4*k)=1;
        G(2,3+4*k+1)=1;
        G(3,3+4*k+2)=1;
        G(4,3+4*k+3)=1;
        C=[1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
           0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
           0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
           0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0
           0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0
           0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0];
       
       R1=[mk 0 0 0 0 0
           0 d13 d15 0 0 0
           0 d15 d14 0 0 0
           0 0 0 mk 0 0
           0 0 0 0 d13 d15
           0 0 0 0 d15 d14];
       R=R1\eye(6);
        
        
%         S=E1*G-F*K*V-F1*(C-(1/mk)*D*K*V);
%         S=E1*G-F*K*V-F1*(C-R*D*K*V);
        S=E1*G-F1*C-F*K*V+F1*R*D*K*V;
        A3=A3+(1/lg)*S'*E*S;
        
    end

    
    %% Our main matrix A
    
%      A=A+P'*(A1+A2)*P;
A(Elem,Elem)=A(Elem,Elem)+(2*m*A1+lambda*A2+2*m*A3);
% A(Elem,Elem)=A(Elem,Elem)+(A1+A2+A3);
    
%      F=[f(mp23); f(mp13); f(mp12)];
% F=[f(mp23); f(mp13); f(mp12);f(P1); f(P2); f(P3)];
 fv1=f(P1);
 fv2=f(P2);
 fv3=f(P3);
 fv4=f(mp23);
 fv5=f(mp13);
 fv6=f(mp12);
 fv7=f(cg);

%      FN(j,[1:3])=F;
     
     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    b(6*(j-1)+1)=(mk/3)*(fv4(1)+fv5(1)+fv6(1));      
    b(6*(j-1)+2)=(mk/60)*(8*(fv4(1)*(mp23(1)-cg(1))+fv5(1)*(mp13(1)-cg(1))+fv6(1)*(mp12(1)-cg(1)))+3*(fv1(1)*(P1(1)-cg(1))+fv2(1)*(P2(1)-cg(1))+fv3(1)*(P3(1)-cg(1))));
    b(6*(j-1)+3)=(mk/60)*(8*(fv4(1)*(mp23(2)-cg(2))+fv5(1)*(mp13(2)-cg(2))+fv6(1)*(mp12(2)-cg(2)))+3*(fv1(1)*(P1(2)-cg(2))+fv2(1)*(P2(2)-cg(2))+fv3(1)*(P3(2)-cg(2))));
    b(6*(j-1)+4)=(mk/3)*(fv4(2)+fv5(2)+fv6(2));      
    b(6*(j-1)+5)=(mk/60)*(8*(fv4(2)*(mp23(1)-cg(1))+fv5(2)*(mp13(1)-cg(1))+fv6(2)*(mp12(1)-cg(1)))+3*(fv1(2)*(P1(1)-cg(1))+fv2(2)*(P2(1)-cg(1))+fv3(2)*(P3(1)-cg(1))));
    b(6*(j-1)+6)=(mk/60)*(8*(fv4(2)*(mp23(2)-cg(2))+fv5(2)*(mp13(2)-cg(2))+fv6(2)*(mp12(2)-cg(2)))+3*(fv1(2)*(P1(2)-cg(2))+fv2(2)*(P2(2)-cg(2))+fv3(2)*(P3(2)-cg(2))));
end 

