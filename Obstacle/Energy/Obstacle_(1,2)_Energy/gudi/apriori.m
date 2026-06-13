clear all;
clc

N=1;
[coordinates,elements,dirichlet,neumann]=Initial_Mesh(1);
  [n2el,n2ed,ed2el]=edge(elements,coordinates);
for p=1:5,
[coordinates,elements,dirichlet,neumann]=redrefine(coordinates,elements,n2ed,ed2el,dirichlet,neumann);
[n2el,n2ed,ed2el]=edge(elements,coordinates);
  
area4e = getArea4e(coordinates,elements);
grad4e = getGrad4e(coordinates,elements,area4e);
nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
%   h(p)=1/N;
  h(p)=1/sqrt(Nd); 
bded=find(~ed2el(:,4)); % Boundary Edges
ined=find(ed2el(:,4)); % Interior Edges
dbnd=sparse(3*size(bded,1),1); %boundary nodes numbering with respect to vector u

for i=1:size(bded,1)
    dbnd(3*(i-1)+1)=3*nrElem+(3*(bded(i,1)-1))+1;
    dbnd(3*(i-1)+2)=3*nrElem+(3*(bded(i,1)-1))+2;
    dbnd(3*(i-1)+3)=3*nrElem+(3*(bded(i,1)-1))+3;
end

dof=3*nrElem+3*size(ed2el,1);

A=sparse(dof,dof);
b=zeros(dof,1);
V1=Matrix_V(coordinates,elements,n2ed,ed2el,area4e);
K=Matrix_K(coordinates,elements,n2ed,area4e);

[A,b]=stima(elements,coordinates,grad4e,area4e,n2ed,ed2el,V1,K);  
% [A1,b1]=stima2(elements,coordinates,ed2el);
% [A2,b2]=stima3(elements,coordinates,grad4e,n2ed,ed2el,V,K);

J=speye(dof);
freenodes=setdiff([1:dof],dbnd)';  
freenodes2=zeros(nrElem,1);
for i=1:size(elements,1)
    freenodes2(i)=3*(i-1)+1;
end
freenodes1=setdiff(freenodes,freenodes2); 
uh=zeros(dof,1);

for j=1:size(bded,1)
    a1=ed2el(bded(j),1);
    a2=ed2el(bded(j),2);
    
    P1=coordinates(a1,:);
    P2=coordinates(a2,:);
    mp12=(P1+P2)/2;
    [gp,w,xg,yg]=gauss_ed(P1(1),P1(2),P2(1),P2(2));
    Z=zeros(9,1);
    for l=1:8
            Z(1)=Z(1)+(1/2)*w(l)*gp(l,1)^2*(2*gp(l,1)-1)^2;
            Z(2)=Z(2)+(1/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*4*gp(l,1)*gp(l,2);
            Z(3)=Z(3)+(1/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*gp(l,2)*(2*gp(l,2)-1);
            Z(4)=Z(4)+(1/2)*w(l)*16*gp(l,1)^2*gp(l,2)^2;
            Z(5)=Z(5)+(1/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*4*gp(l,1)*gp(l,2);
            Z(6)=Z(6)+(1/2)*w(l)*gp(l,2)^2*(2*gp(l,2)-1)^2;
            Z(7)=Z(7)+(1/2)*w(l)*gp(l,1)*(2*gp(l,1)-1)*ue([xg(l) yg(l)]);
            Z(8)=Z(8)+(1/2)*w(l)*gp(l,1)*4*gp(l,2)*ue([xg(l) yg(l)]);
            Z(9)=Z(9)+(1/2)*w(l)*gp(l,2)*(2*gp(l,2)-1)*ue([xg(l) yg(l)]);
    end

    E1=[Z(1) Z(2) Z(3);Z(2) Z(4) Z(5);Z(3) Z(5) Z(6)];
    I3=eye(3);
    E=E1\I3;
    
    % A1=[4 -2;-2 4];
    % B1=A1*[(1/6)*(ue(P1)+2*ue(mp12));(1/6)*(ue(P2)+2*ue(mp12))];
    B1=E*[Z(7);Z(8);Z(9)];
    uh(3*nrElem+3*bded(j)-2,1)=B1(1);
    uh(3*nrElem+3*bded(j)-1,1)=B1(2);
    uh(3*nrElem+3*bded(j),1)=B1(3);
%     uh(3*nrElem+2*bded(j)-1,1)=ue(coordinates(ed2el(bded(j),1),:));
%     uh(3*nrElem+2*bded(j),1)=ue(coordinates(ed2el(bded(j),2),:));
end


b=b-A*uh;
J=speye(3*size(elements,1));
lamda=(-1)*ones(nrElem,1);

g1=zeros(size(elements,1),1);
for j=1:size(elements,1)
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    m1=(P2+P3)/2; m2=(P3+P1)/2; m3=(P1+P2)/2; ck=(P1+P2+P3)/3;
    g1(j)=(1/3)*(Obst(m1)+Obst(m2)+Obst(m3));
end
% uh(freenodes,1)=A(freenodes,freenodes)\b(freenodes,1);
[M1]=Lambda_M1(elements,nrEdge);

ni=1; mi=500;  tol=10^(-6);  er=1;  c=1; Ak=[1:size(elements,1)]; Ik=[];

while and(ni<=mi,er>tol)
    pu=uh; Ao=Ak; 
    v=lamda+c*(g1-M1*uh);
    Ak1=find(v>0); Ik1=find(v<=0);
    Ak=3*(Ak1-1)+1;
    Ik=3*(Ik1-1)+1;

    V=freenodes1;

%     if (~isempty(Ak))

M=[     A(V,V)        A(V,Ik)       sparse(size(V,1),size(Ak,1))
           A(Ik,V)      A(Ik,Ik)                  J(Ik,Ak)
           A(Ak,V)     A(Ak,Ik)                 -J(Ak,Ak)          ];


    N=[ A(V,Ak)               zeros(size(V,1),size(Ik,1))
        A(Ik,Ak)            -J(Ik,Ik)
        A(Ak,Ak)           J(Ak,Ik) ];  %


    uh(Ak,1)= g1(Ak1);    lamda(Ik1)=zeros(size(Ik1,1),1);
    w=M\([b(V);b(Ik);b(Ak)]-N*[g1(Ak1);lamda(Ik1)]);
    uh(V,1)=w(1:size(V));
    uh(Ik,1)= w(size(V)+1:size(V)+size(Ik));
    lamda(Ak1)=w(size(V)+size(Ik)+1:size(w,1));   %size(I,1)+size(Ac,1)+size(V,2)
    ni=ni+1; 
    er=norm(pu-uh,inf); 
%     er=and(norm(pu-uh),Ak==Ao );

end
[u]=estuh(elements,coordinates);
% [u1]=solveuh(elements,coordinates,ed2el,A,b);
% uh(freenodes,1)=u1;

[vh]=stima1(elements,coordinates,grad4e,area4e,n2ed,ed2el,uh,V1,K);
[L2e(p),H1e(p),Linff(p)]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,vh);
p
end
if(p~=1)
for j=1:p-1
    oc(j)=log(H1e(j)/H1e(j+1))/log(h(j)/h(j+1));
   oc1(j)=log(L2e(j)/L2e(j+1))/log(h(j)/h(j+1));
   oc2(j)=log(Linff(j)/Linff(j+1))/log(h(j)/h(j+1));
%    oc2(j)=log(H1es(j)/H1es(j+1))/log(h(j)/h(j+1));
%    oc3(j)=log(L2es(j)/L2es(j+1))/log(h(j)/h(j+1));
end
H1e
L2e
Linff
oc
oc1
oc2

% save('apriori')
% oc2
% oc3
% L2es
end
% 
% axis equal
% showU1(vh,u,nrElem,elements,coordinates)
