clear all;
clc
 format short
%N=input('Choose the domain= '); 
%  py=20;  t=-1;  % SIPG
%  py=10;  t=0;  % IIPG
 py=20; t=1; %NIPG
% py=5; %LDG
for p=1:6,
    di(p)=10*p;
    N=di(p);% N=10;  % N=input('no of mesh points in x-axis = ');
% %%%%%%%%%%%%%%%%%%%%%%%%%
 N=N-1;
 di(p)=N;
[coordinates,elements]=TriMesh(N);
[n2el,n2ed,ed2el]=edge(elements,coordinates);
area4e = getArea4e(coordinates,elements);
grad4e = getGrad4e(coordinates,elements,area4e);
nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
%   h(p)=1/N;
  h(p)=1/sqrt(Nd);
bded=find(~ed2el(:,4)); % Boundary Edges
% dbnd=sparse(size(bded,1),1); %boundary nodes numbering with respect to vector u
  
%  for i=1:size(bded,1)
%      dbnd(i)=bded(i);
%  end

dof=nrEdge;
[A,b]=NC(coordinates,elements,n2ed,ed2el,area4e,grad4e);
freenodes=setdiff([1:dof],bded)';
% freenodes=[1:dof]';
 
J=speye(dof);
 
uh=zeros(dof,1);
for j=1:size(bded,1)
    cur=[ed2el(bded(j),1) ed2el(bded(j),2)];
    curCoords = coordinates(cur,:);
    P1=curCoords(1,:); P2=curCoords(2,:);
    mp12=(1/2)*(P1+P2);
    uh(bded(j))=ue(mp12);
end

b_old=b;
b=b-A*uh;

lamda=(0/2)*ones(size(freenodes,1),1);%%it is according to the constraints and since we are having integral constraint on each triangle
g2=zeros(size(freenodes,1),1);   %%it will store our given obstacle "chi"
for j=1:size(freenodes,1)
    cur=[ed2el(freenodes(j),1) ed2el(freenodes(j),2)];
    curCoords = coordinates(cur,:);
    P1=curCoords(1,:); P2=curCoords(2,:);
    mp12=(1/2)*(P1+P2);
    g2(j)=Obst(mp12);

end   

%  [M2]=Lambda_M2(elements);
ni=1; mi=500;  tol=10^(-8);  er=1;  c=1;

while and(ni<=mi,er>tol)
 pu=uh;
    v=lamda+c*(g2-uh(freenodes));
    Ak=find(v>0); 
    Ik=find(v<=0);
    Ak1=freenodes(Ak);
    Ik1=freenodes(Ik);
    
M=[A(Ik1,Ik1) -J(Ik1,Ak1)
   A(Ak1,Ik1) -J(Ak1,Ak1)];    

N=[A(Ik1,Ak1) -J(Ik1,Ik1)
   A(Ak1,Ak1) -J(Ak1,Ik1)];              
  
    uh(Ak1,1)= g2(Ak);    lamda(Ik)=zeros(size(Ik,1),1);
    w=M\([b(Ik1);b(Ak1)]-N*[g2(Ak);lamda(Ik)]);
    uh(Ik1,1)= w(1:size(Ik));
    lamda(Ak)=w(size(Ik)+1:size(w,1));   %size(I,1)+size(Ac,1)+size(V,2)
    ni=ni+1 
    er=norm(pu-uh,inf) 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% wh=zeros(1,3*nrElem);
% for k=1:size(elements,1)
%      wh(1,(k-1)*3+[1 2 3])= uh((k-1)*6+[1 2 3],1)';
%      %%wh is storing value of u_h at the vertices of the element
% end
[u,obst]=estuh(elements,coordinates);
%[sh,setT]=Sigma(elements,ed2el,area4e,A,b_old,uh,coordinates,n2ed,obst,u);

[u1,uv1]=u_nodesCR(uh,coordinates, elements, n2ed);
[inff,infff(p)]=Linfinty(uh,grad4e,area4e,elements,coordinates,n2ed);
infff(p)
p
end
if(p~=1)
for j=1:p-1
    oc(j)=log(infff(j)/infff(j+1))/log(h(j)/h(j+1));
end
infff
oc

end


figure(1)
trisurf(elements,coordinates(:,1),coordinates(:,2),uv1)
figure(2)
trisurf(elements,coordinates(:,1),coordinates(:,2),u1)

%  axis equal
% show(coordinates,elements,wh,u)
