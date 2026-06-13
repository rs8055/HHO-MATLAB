clear all;
clc

N=1;
[coordinates,elements,dirichlet,neumann]=Initial_Mesh(N);
[~,n2ed,ed2el]=edge(elements,coordinates);
for p=1:5,
%     di(p)=10*p;
%     N=di(p);% N=10;  % N=input('no of mesh points in x-axis = ');
% % %%%%%%%%%%%%%%%%%%%%%%%%%
%  N=N-1;
%  di(p)=N;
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
% ined=find(ed2el(:,4)); % Interior Edges

            dbnd=sparse(2*size(bded,1),1); %boundary nodes numbering with respect to vector u

            for i=1:size(bded,1)
                dbnd(2*(i-1)+1)=nrElem+(2*(bded(i,1)-1))+1;
                dbnd(2*(i-1)+2)=nrElem+(2*(bded(i,1)-1))+2;
            end


dof=nrElem+2*nrEdge;
V1=Matrix_V(coordinates,elements,n2ed,ed2el,area4e);
K=Matrix_K(coordinates,elements,n2ed,area4e);

[A,b]=stima(elements,coordinates,area4e,n2ed,ed2el,V1,K);  

freenodes=setdiff([1:dof],dbnd)';  
freenodes1=setdiff(freenodes,1:nrElem); 

uh=zeros(dof,1);
 
for j=1:size(bded,1)
    a1=ed2el(bded(j),1);
    a2=ed2el(bded(j),2);
    
    P1=coordinates(a1,:);
    P2=coordinates(a2,:);
    mp12=(P1+P2)/2;
    
    A1=[4 -2;-2 4];
    B1=A1*[(1/6)*(ue(P1)+2*ue(mp12));(1/6)*(ue(P2)+2*ue(mp12))];
    uh(nrElem+2*bded(j)-1,1)=B1(1);
    uh(nrElem+2*bded(j),1)=B1(2);
%     uh(nrElem+2*bded(j)-1,1)=ue(coordinates(ed2el(bded(j),1),:));    
%     uh(nrElem+2*bded(j),1)=ue(coordinates(ed2el(bded(j),2),:));
end

% b=b-A(1:dof,dbnd)*uh(dbnd,1);
b=b-A*uh;
lamda=(-1)*ones(size(elements,1),1);
J=speye(size(elements,1));

g1=zeros(size(elements,1),1);
for j=1:size(elements,1)
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    m1=(P2+P3)/2; m2=(P3+P1)/2; m3=(P1+P2)/2; ck=(P1+P2+P3)/3;
    g1(j)=(1/3)*(Obst(m1)+Obst(m2)+Obst(m3));
end   

[M1]=Lambda_M1(elements,nrEdge);

ni=1; mi=500;  tol=10^(-6);  er=1;  c=1; Ak=[1:size(elements,1)]; Ik=[];

while and(ni<=mi,er>tol)
    
    pu=uh; Ao=Ak; 
    v=lamda+c*(g1-M1*uh);
    Ak=find(v>0); Ik=find(v<=0);
    V=freenodes1;
    
%     if (~isempty(Ak))

M=[     A(V,V)        A(V,Ik)       sparse(size(V,1),size(Ak,1))
           A(Ik,V)      A(Ik,Ik)                  J(Ik,Ak)
           A(Ak,V)     A(Ak,Ik)                 -J(Ak,Ak)          ];
       
            
    N=[ A(V,Ak)               zeros(size(V,1),size(Ik,1))
        A(Ik,Ak)            -J(Ik,Ik)
        A(Ak,Ak)           J(Ak,Ik) ];  %
       
  
    uh(Ak,1)= g1(Ak);    lamda(Ik)=zeros(size(Ik,1),1);
    w=M\([b(V);b(Ik);b(Ak)]-N*[g1(Ak);lamda(Ik)]);
    uh(V,1)=w(1:size(V));
    uh(Ik,1)= w(size(V)+1:size(V)+size(Ik));
    lamda(Ak)=w(size(V)+size(Ik)+1:size(w,1));   %size(I,1)+size(Ac,1)+size(V,2)
    ni=ni+1; 
    er=norm(pu-uh,inf); 
%     er=and(norm(pu-uh),Ak==Ao );

end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% wh=zeros(1,3*nrElem);
% for k=1:size(elements,1)
%      wh(1,(k-1)*3+[1 2 3])= uh((k-1)*6+[1 2 3],1)';
% end
[sh]=Sigma(elements,area4e,A,b,uh);
[u]=estuh(elements,coordinates);
[vh]=stima1(elements,coordinates,area4e,n2ed,ed2el,uh,V1,K);
[L2e(p),H1e(p),Linff(p)]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,vh);
% [H1es(p),L2es(p)]=Er_Sigma(sh,grad4e,area4e,elements,coordinates);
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

 save('apriori')
% oc2
% oc3
% L2es
end

% axis equal
% showU1(vh,u,nrElem,elements,coordinates)
