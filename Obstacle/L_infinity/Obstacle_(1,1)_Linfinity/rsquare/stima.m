function [A,b]=stima(elements,coordinates,grad4e,area4e,n2ed,ed2el,V1,K1)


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
%     P=sparse(9,dof);
%     P(1,3*(j-1)+1)=1;
%     P(2,3*(j-1)+2)=1;
%     P(3,3*(j-1)+3)=1;
%     for k=1:3
%         i=curEdges(k);
%         if elements(j,mod(k,3)+1)==ed2el(i,1)
%            P(2+2*k,3*nrElem+2*(i-1)+1)=1;
%            P(2+2*k+1,3*nrElem+2*(i-1)+2)=1;
%         else
%            P(2+2*k,3*nrElem+2*(i-1)+2)=1;
%            P(2+2*k+1,3*nrElem+2*(i-1)+1)=1;         
%         end        
%     end
    
    a(1)=3*(j-1)+1;
    a(2)=3*(j-1)+2;
    a(3)=3*(j-1)+3;
    for k=1:3
        i=curEdges(k);
        if elements(j,mod(k,3)+1)==ed2el(i,1)
           a(2*k+2)=3*nrElem+2*(i-1)+1;
           a(2*k+3)=3*nrElem+2*(i-1)+2;
        else
           a(2+2*k)=3*nrElem+2*(i-1)+2;
           a(3+2*k)=3*nrElem+2*(i-1)+1;         
        end        
    end
    
    Elem=[a(1) a(2) a(3) a(4) a(5) a(6) a(7) a(8) a(9)];
    
    %% Generating matrix K
    K=sparse(5,5);
    K=K1(:,:,j);
    
    %% Generating matrix V
    V=sparse(5,9);
    V=V1(:,:,j);
    
    
    %% Assembly of first term
    A1=[V]'*K*[V];
    
    %% Assembly of second term
    A2=sparse(9,9);
    A3=sparse(9,9);
    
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
    D=[0 0 d13 d14 d15
        d21 d22 d23 d24 d25
        d31 d32 d33 d34 d35];
    
    for k=1:3
        lg=norm(coordinates(ed2el(curEdges(k),1),:)-coordinates(ed2el(curEdges(k),2),:));
        c=P1;
        P1=P2;
        P2=P3;
        P3=c;
        
        mp112=(2*P1+P2)/3;
        mp122=(P1+2*P2)/3;
        cg=(P1+P2+P3)/3;
        E1=(lg/6)*[2 1;1 2];
        I2=eye(2);
        E=E1\I2;
        
        F=sparse(2,5);
        F(1,1)=(1)*(lg/6)*(P1(1)-P3(1));
        F(1,2)=(1)*(lg/6)*(P1(2)-P3(2));
        F(1,3)=(lg/8)*((P1(1)-cg(1))^2+2*(mp112(1)-cg(1))^2+(mp122(1)-cg(1))^2);
        F(1,4)=(lg/8)*((P1(2)-cg(2))^2+2*(mp112(2)-cg(2))^2+(mp122(2)-cg(2))^2);
        F(1,5)=(lg/8)*((P1(1)-cg(1))*(P1(2)-cg(2))+2*(mp112(1)-cg(1))*(mp112(2)-cg(2))+(mp122(1)-cg(1))*(mp122(2)-cg(2)));
        F(2,1)=(1)*(lg/6)*(P2(1)-P3(1));
        F(2,2)=(1)*(lg/6)*(P2(2)-P3(2));
        F(2,3)=(lg/8)*((P2(1)-cg(1))^2+(mp112(1)-cg(1))^2+2*(mp122(1)-cg(1))^2);
        F(2,4)=(lg/8)*((P2(2)-cg(2))^2+(mp112(2)-cg(2))^2+2*(mp122(2)-cg(2))^2);
        F(2,5)=(lg/8)*((P2(1)-cg(1))*(P2(2)-cg(2))+(mp112(1)-cg(1))*(mp112(2)-cg(2))+2*(mp122(1)-cg(1))*(mp122(2)-cg(2))); 
        
        F1=sparse(2,3);
        F1(1,1)=lg*(1/2);
        F1(2,1)=lg*(1/2);
        F1(1,2)=(lg/6)*(P1(1)-P3(1));
        F1(2,2)=(lg/6)*(P2(1)-P3(1));
        F1(1,3)=(lg/6)*(P1(2)-P3(2));
        F1(2,3)=(lg/6)*(P2(2)-P3(2));

        F2=(lg/2)*(1/mk)*[0 0 d13 d14 d15
                          0 0 d13 d14 d15];

        G=sparse(2,9);
        G(1,2+2*k)=1;
        G(2,2+2*k+1)=1;
        C=[0 0 0 0 0 0 0 0 0
           0 1 0 0 0 0 0 0 0
           0 0 1 0 0 0 0 0 0];
       
       R1=[mk 0 0
           0 d13 d15
           0 d15 d14 ];
       R=R1\eye(3);

       E2=(lg/2)*[1 0 0 0 0 0 0 0 0
                 1 0 0 0 0 0 0 0 0];

       D2=(1/mk)*[0 0 mk*d13 mk*d14 mk*d15
                  0 0 0 0 0
                  0 0 0 0 0];
        
        
%         S=E1*G-F*K*V-F1*(C-(1/mk)*D*K*V);
        S=E1*G-(F-F2)*K*V-E2-F1*(C-R*(D-D2)*K*V);
        A2=A2+(1/lg)*S'*E*S;
        
    end

    % C1=C-R*(D-D2)*K*V;
    % A3=(1/mk)*C1'*R1*C1;
    
    %% Our main matrix A
    
%      A=A+P'*(A1+A2)*P;
A(Elem,Elem)=A(Elem,Elem)+(A1+A2+A3);
    
%      F=[f(mp23); f(mp13); f(mp12)];
F=[f(mp23); f(mp13); f(mp12);f(P1); f(P2); f(P3)];

%      FN(j,[1:3])=F;
     
     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     b(3*(j-1)+1)=(mk/3)*(F(1)+F(2)+F(3));      
%      b(3*(j-1)+2)=(mk/3)*(F(1)*(mp23(1)-cg(1))+F(2)*(mp13(1)-cg(1))+F(3)*(mp12(1)-cg(1)));
%      b(3*(j-1)+3)=(mk/3)*(F(1)*(mp23(2)-cg(2))+F(2)*(mp13(2)-cg(2))+F(3)*(mp12(2)-cg(2)));

    b(3*(j-1)+2)=(mk/60)*(8*(F(1)*(mp23(1)-cg(1))+F(2)*(mp13(1)-cg(1))+F(3)*(mp12(1)-cg(1)))+3*(F(4)*(P1(1)-cg(1))+F(5)*(P2(1)-cg(1))+F(6)*(P3(1)-cg(1))));
    b(3*(j-1)+3)=(mk/60)*(8*(F(1)*(mp23(2)-cg(2))+F(2)*(mp13(2)-cg(2))+F(3)*(mp12(2)-cg(2)))+3*(F(4)*(P1(2)-cg(2))+F(5)*(P2(2)-cg(2))+F(6)*(P3(2)-cg(2))));
end 

