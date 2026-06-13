function [A]=stima11(elements,coordinates,grad4e,area4e,n2ed,ed2el,uh,V1,K1)


nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
h=1/sqrt(Nd);
bded=find(~ed2el(:,4)); % Boundary Edges
ined=find(ed2el(:,4)); % Interior Edges
% Nd=size(elements,1);
dof=nrElem*12;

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
    P=sparse(18,18);
    Q=sparse(18,1);
    P(1,1)=1;
    P(2,2)=1;
    P(3,3)=1;
    P(4,4)=1;
    P(5,5)=1;
    P(6,6)=1;
    Q(1,1)=uh(6*(j-1)+1);
    Q(2,1)=uh(6*(j-1)+2);
    Q(3,1)=uh(6*(j-1)+3);
    Q(4,1)=uh(6*(j-1)+4);
    Q(5,1)=uh(6*(j-1)+5);
    Q(6,1)=uh(6*(j-1)+6);
    for k=1:3
        i=curEdges(k);
        if elements(j,mod(k,3)+1)==ed2el(i,1)
           P(4*k+3,4*k+3)=1;
           P(4*k+4,4*k+4)=1;
           P(4*k+5,4*k+5)=1;
           P(4*k+6,4*k+6)=1;
        else
           P(4*k+3,4*k+4)=1;
           P(4*k+4,4*k+3)=1;
           P(4*k+5,4*k+6)=1;
           P(4*k+6,4*k+5)=1;        
        end   
        Q(4*k+3,1)=uh(6*nrElem+4*(i-1)+1,1);
        Q(4*k+4,1)=uh(6*nrElem+4*(i-1)+2,1);  
        Q(4*k+5,1)=uh(6*nrElem+4*(i-1)+3,1);
        Q(4*k+6,1)=uh(6*nrElem+4*(i-1)+4,1); 
    end
    
    %% Generating matrix K
    K=K1(:,:,j);
    
    %% Generating matrix V
    V=V1(:,:,j);
    
    R=K*V*P*Q;
    A(12*(j-1)+2,1)=R(1);
    A(12*(j-1)+4,1)=R(3);
    A(12*(j-1)+5,1)=R(4);
    A(12*(j-1)+6,1)=R(5);
    A(12*(j-1)+9,1)=R(6);
    A(12*(j-1)+10,1)=R(7);
    A(12*(j-1)+11,1)=R(8);
    A(12*(j-1)+12,1)=R(9);

%     A(6*(j-1)+[2:6],1)=A(6*(j-1)+[2:6],1)+K*V*P*Q; 
    d1=(mk/3)*((mp12(1)-cg(1))^2+(mp23(1)-cg(1))^2+(mp13(1)-cg(1))^2);
    d2=(mk/3)*((mp12(2)-cg(2))^2+(mp23(2)-cg(2))^2+(mp13(2)-cg(2))^2);
    d3=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2)));  
    D=[d1 d2 d3];
    E1=[A(12*(j-1)+4);A(12*(j-1)+5);A(12*(j-1)+6)];
    E2=[A(12*(j-1)+10);A(12*(j-1)+11);A(12*(j-1)+12)];
    C1=mk*uh(6*(j-1)+1)-D*E1;
    C2=mk*uh(6*(j-1)+4)-D*E2;
    A(12*(j-1)+1)=A(12*(j-1)+1)+(1/mk)*C1;
    A(12*(j-1)+7)=A(12*(j-1)+7)+(1/mk)*C2;
    
    A2=0;
    
    for k=1:3
        lg=norm(coordinates(ed2el(curEdges(k),1),:)-coordinates(ed2el(curEdges(k),2),:));
        A2=A2+(lg/2)*[N(k,2) N(k,2) -N(k,1) -N(k,1)]*[A(6*(j-1)+4*(k-1)+1);A(6*(j-1)+4*(k-1)+2);A(6*(j-1)+4*(k-1)+3);A(6*(j-1)+4*(k-1)+4)];
    end
    
    E1=R(2);
    E2=(1/mk)*A2;
    A(12*(j-1)+5)=(1/2)*(E1-E2);
    A(12*(j-1)+4)=(1/2)*(E1+E2);
    
end