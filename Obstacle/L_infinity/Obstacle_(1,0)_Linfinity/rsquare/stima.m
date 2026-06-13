function [A,L]=stima(elements,coordinates,area4e,n2ed,ed2el,V1,K1)


nrElem=size(elements,1);
% Nd=size(elements,1);
dof=3*nrElem+size(ed2el,1);

A=sparse(dof,dof);

L=zeros(dof,1);


for j=1:size(elements,1)
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
	curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    cg=1/3*(P1+P2+P3); % center of gravity           
    mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
    mk=area4e(j); % area of current element 

    % Generating matrix P
%     P=sparse(7,dof);
%     P(1,j)=1;
%     for k=1:3
%         i=curEdges(k);
%         if elements(j,mod(k,3)+1)==ed2el(i,1)
%            P(2*k,nrElem+2*(i-1)+1)=1;
%            P(2*k+1,nrElem+2*(i-1)+2)=1;
%         else
%            P(2*k,nrElem+2*(i-1)+2)=1;
%            P(2*k+1,nrElem+2*(i-1)+1)=1;         
%         end        
%     end
    
    a(1)=3*(j-1)+1;
    a(2)=3*(j-1)+2;
    a(3)=3*(j-1)+3;
    for k=1:3
        i=curEdges(k);   
        a(k+3)=3*nrElem+i;   
    end
    
    Elem=[a(1) a(2) a(3) a(4) a(5) a(6)];
    
    %% Generating matrix K
    K=K1(:,:,j);
    
    %% Generating matrix V
    V=V1(:,:,j);
    
    
    %% Assembly of first term
    A1=V'*K*V;
    
    %% Assembly of second term
    A2=sparse(6,6);
    A3=sparse(6,6);
    d1=(mk/3)*((mp12(1)-cg(1))^2+(mp23(1)-cg(1))^2+(mp13(1)-cg(1))^2);
    d2=(mk/3)*((mp12(2)-cg(2))^2+(mp23(2)-cg(2))^2+(mp13(2)-cg(2))^2);
    d3=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2)));
    D=[0 0
       d1 d3
       d3 d2];
    
    for k=1:3
        lg=norm(coordinates(ed2el(curEdges(k),1),:)-coordinates(ed2el(curEdges(k),2),:));
        c=P1;
        P1=P2;
        P2=P3;
        P3=c;
        
        mp12=(P1+P2)/2;
        mp112=(2*P1+P2)/3;
        mp122=(P1+2*P2)/3;
        cg=(P1+P2+P3)/3;
        E1=lg;
        I2=eye(2);
        E=1/lg;
        
%         F=sparse(2,5);
        a1=(1)*(lg/6)*((P1(1)-cg(1))+4*(mp12(1)-cg(1))+(P2(1)-cg(1)));
        a2=(1)*(lg/6)*((P1(2)-cg(2))+4*(mp12(2)-cg(2))+(P2(2)-cg(2)));

        a3=lg*(mp12(1)-cg(1));
        a4=lg*(mp12(2)-cg(2));

        F=[a1 a2];
        
%         F1=sparse(2,1);
%         F1(1,1)=lg*(1/2);
%         F1(2,1)=lg*(1/2);
          F1=[lg a3 a4];

        G=zeros(1,6);
        G(1,k+3)=1;
        C=[1 0 0 0 0 0
           0 1 0 0 0 0
           0 0 1 0 0 0];

        E2=[lg 0 0 0 0 0];

        R1=[mk 0 0
           0 d1 d3
           0 d3 d2 ];
       R=R1\eye(3);
        
        
        % S=E1*G-F*K*V-F1*(C);
        % S=E1*G-F*K*V-E2;
        S=E1*G-F1*C;
        A2=A2+(1/lg)*S'*E*S;
        
    end
    % C1=C-R*D*K*V;
    % A3=(1/mk)*C1'*R1*C1;
    
    %% Our main matrix A
    
%      A=A+P'*(A1+A2)*P;
     
     A(Elem,Elem)=A(Elem,Elem)+(A1+A2+A3);
    
     F=[f(mp23); f(mp13); f(mp12);f(P1); f(P2); f(P3)];

%      FN(j,[1:3])=F;
     
     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% L(j)=(mk/3)*(F(1)+F(2)+F(3));      
     L(3*(j-1)+1)=(mk/3)*(F(1)+F(2)+F(3));      
    L(3*(j-1)+2)=(mk/60)*(8*(F(1)*(mp23(1)-cg(1))+F(2)*(mp13(1)-cg(1))+F(3)*(mp12(1)-cg(1)))+3*(F(4)*(P1(1)-cg(1))+F(5)*(P2(1)-cg(1))+F(6)*(P3(1)-cg(1))));
    L(3*(j-1)+3)=(mk/60)*(8*(F(1)*(mp23(2)-cg(2))+F(2)*(mp13(2)-cg(2))+F(3)*(mp12(2)-cg(2)))+3*(F(4)*(P1(2)-cg(2))+F(5)*(P2(2)-cg(2))+F(6)*(P3(2)-cg(2))));
end 

