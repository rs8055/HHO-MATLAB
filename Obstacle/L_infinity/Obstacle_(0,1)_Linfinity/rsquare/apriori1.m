clear all;
clc
 format short
%N=input('Choose the domain= '); 
%  py=20;  t=-1;  % SIPG
%  py=10;  t=0;  % IIPG
 py=20; t=1; %NIPG
% py=5; %LDG
for p=1:3,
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
ined=find(ed2el(:,4)); % Interior Edges
dof=nrElem+2*size(ined,1);

A=sparse(dof,dof);
b=zeros(dof,1);

[A,b]=stima(elements,coordinates,grad4e,area4e,n2ed,ed2el);  

J=speye(dof);
freenodes=(nrElem+1:dof)';  
uh=zeros(dof,1);
uh=A\b;
% [uh]=solveuh(elements,coordinates,ed2el,A,b);
% lamda=(0/2)*ones(dof,1);
% for k=1:nrElem
%     lamda(k)=-1;
% end
% 
% g1=zeros(size(elements,1),1);
% for j=1:size(elements,1)
%     curNodes = elements(j,:);
%     curCoords=coordinates(curNodes,:);
%     P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
%     m1=(P2+P3)/2; m2=(P3+P1)/2; m3=(P1+P2)/2; ck=(P1+P2+P3)/3;
%     g1(j)=(1/3)*(Obst(m1)+Obst(m2)+Obst(m3));
% end   
% 
% [M1]=Lambda_M1(elements,ed2el);
% 
% ni=1; mi=500;  tol=10^(-8);  er=1;  c=1;
% 
% while and(ni<=mi,er>tol)
%     
%     pu=uh;
%     v=M1*lamda-c*(g1-M1*uh);
%     Ak=find(v<0); Ik=find(v>=0);
%     V=freenodes;
%     
% %     if (~isempty(Ak))
% 
% M=[     A(V,V)        A(V,Ik)       sparse(size(V,1),size(Ak,1))
%            A(Ik,V)      A(Ik,Ik)                  -J(Ik,Ak)
%            A(Ak,V)     A(Ak,Ik)                 -J(Ak,Ak)          ];
%        
%             
%     N=[ A(V,Ak)               -J(V,Ik)
%         A(Ik,Ak)            -J(Ik,Ik)
%         A(Ak,Ak)           -J(Ak,Ik) ];  %
%        
%   
%     uh(Ak,1)= g1(Ak);    lamda(Ik)=zeros(size(Ik,1),1);
%     w=M\([b(V);b(Ik);b(Ak)]-N*[g1(Ak);lamda(Ik)]);
%     uh(V,1)=w(1:size(V));
%     uh(Ik,1)= w(size(V)+1:size(V)+size(Ik));
%     lamda(Ak)=w(size(V)+size(Ik)+1:size(w,1));   %size(I,1)+size(Ac,1)+size(V,2)
%     ni=ni+1; 
% %     er=norm(pu-uh,inf); 
%     er=norm(pu-uh);
% 
% end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% wh=zeros(1,3*nrElem);
% for k=1:size(elements,1)
%      wh(1,(k-1)*3+[1 2 3])= uh((k-1)*6+[1 2 3],1)';
% end
[sh]=Sigma(elements,area4e,A,b,uh);
[u]=estuh(elements,coordinates);
[vh]=stima1(elements,coordinates,grad4e,area4e,n2ed,ed2el,uh);
[L2e(p),H1e(p)]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,vh);
% [H1es(p),L2es(p)]=Er_Sigma(sh,grad4e,area4e,elements,coordinates);
p
end
if(p~=1)
for j=1:p-1
    oc(j)=log(H1e(j)/H1e(j+1))/log(h(j)/h(j+1));
   oc1(j)=log(L2e(j)/L2e(j+1))/log(h(j)/h(j+1));
%    oc2(j)=log(H1es(j)/H1es(j+1))/log(h(j)/h(j+1));
%    oc3(j)=log(L2es(j)/L2es(j+1))/log(h(j)/h(j+1));
end
H1e
L2e
oc
oc1
% oc2
% oc3
% L2es
end

% axis equal
% showU(wh,u,nrElem,elements,coordinates)
