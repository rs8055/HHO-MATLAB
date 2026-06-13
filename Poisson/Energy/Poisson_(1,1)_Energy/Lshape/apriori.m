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
dbnd=sparse(2*size(bded,1),1); %boundary nodes numbering with respect to vector u

for i=1:size(bded,1)
    dbnd(2*(i-1)+1)=3*nrElem+(2*(bded(i,1)-1))+1;
    dbnd(2*(i-1)+2)=3*nrElem+(2*(bded(i,1)-1))+2;
end

dof=3*nrElem+2*size(ed2el,1);

A=sparse(dof,dof);
b=zeros(dof,1);
V=Matrix_V(coordinates,elements,n2ed,ed2el,area4e);
K=Matrix_K(coordinates,elements,n2ed,ed2el,area4e);

[A,b]=stima(elements,coordinates,grad4e,area4e,n2ed,ed2el,V,K);  
% [A1,b1]=stima2(elements,coordinates,ed2el);
% [A2,b2]=stima3(elements,coordinates,grad4e,n2ed,ed2el,V,K);

J=speye(dof);
freenodes=setdiff([1:dof],dbnd)';  
uh=zeros(dof,1);

for j=1:size(bded,1)
    a1=ed2el(bded(j),1);
    a2=ed2el(bded(j),2);
    
    P1=coordinates(a1,:);
    P2=coordinates(a2,:);
    mp12=(P1+P2)/2;
    
    A1=[4 -2;-2 4];
    B1=A1*[(1/6)*(ue(P1)+2*ue(mp12));(1/6)*(ue(P2)+2*ue(mp12))];
    uh(3*nrElem+2*bded(j)-1,1)=B1(1);
    uh(3*nrElem+2*bded(j),1)=B1(2);
%     uh(3*nrElem+2*bded(j)-1,1)=ue(coordinates(ed2el(bded(j),1),:));
%     uh(3*nrElem+2*bded(j),1)=ue(coordinates(ed2el(bded(j),2),:));
end


b=b-A(1:dof,dbnd)*uh(dbnd,1);

% A=A+3000*A1-A2;
% b=b+3000*b1-b2;

uh(freenodes,1)=A(freenodes,freenodes)\b(freenodes,1);
% uh=A\b;
[u]=estuh(elements,coordinates);
% [u1]=solveuh(elements,coordinates,ed2el,A,b);
% uh(freenodes,1)=u1;

[vh]=stima1(elements,coordinates,grad4e,area4e,n2ed,ed2el,uh,V,K);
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

% axis equal
% showU1(vh,u,nrElem,elements,coordinates)
