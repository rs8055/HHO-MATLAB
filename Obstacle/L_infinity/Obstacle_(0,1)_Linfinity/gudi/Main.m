clear all;
clc
 format long 
%N=input('Choose the domain= '); 
[coordinates,elements,Db,Nb]=Initial_Mesh(1);
[n2el,n2ed,ed2el]=edge(elements,coordinates);
nrEdges=size(ed2el,1);
for ii=1:4,
    [coordinates,elements,Nb,Db]=bisection(coordinates,elements,Db,Nb,1:size(elements,1));
% [coordinates,elements,Nb,Db]=bisection9(coordinates,elements,n2el,n2ed,Nb,Db,nrEdges,[1:size(elements,1)],1);
[n2el,n2ed,ed2el]=edge(elements,coordinates);
nrEdges=size(ed2el,1);
end
area4e = getArea4e(coordinates,elements);
grad4e = getGrad4e(coordinates,elements,area4e);
nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
h=1/sqrt(Nd);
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
b_old=b;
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
           A(Ik,V)      A(Ik,Ik)                  -J(Ik,Ak)
           A(Ak,V)     A(Ak,Ik)                 -J(Ak,Ak)          ];
       
            
    N=[ A(V,Ak)               zeros(size(V,1),size(Ik,1))
        A(Ik,Ak)            -J(Ik,Ik)
        A(Ak,Ak)           -J(Ak,Ik) ];  %
       
  
    uh(Ak,1)= g1(Ak);    lamda(Ik)=zeros(size(Ik,1),1);
    w=M\([b(V);b(Ik);b(Ak)]-N*[g1(Ak);lamda(Ik)]);
    uh(V,1)=w(1:size(V));
    uh(Ik,1)= w(size(V)+1:size(V)+size(Ik));
    lamda(Ak)=w(size(V)+size(Ik)+1:size(w,1));   %size(I,1)+size(Ac,1)+size(V,2)
    ni=ni+1; 
    er=norm(pu-uh); 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% wh=zeros(1,3*nrElem);
% for k=1:size(elements,1)
%      wh(1,(k-1)*3+[1 2 3])= uh((k-1)*6+[1 2 3],1)';
% end
C0=0.30;
% C0=log(1/h);
[u]=estuh(elements,coordinates);
[vh]=stima1(elements,coordinates,area4e,n2ed,ed2el,uh,V1,K);
[~,~,Linf]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,vh);
% [uxh,uyh]=estuxh(uh,elements,grad4e,coordinates,n2ed);
 [sh]=Sigma(elements,area4e,A,b_old,uh);
[etaf,etaOf]=apostRes1(vh,sh,elements,coordinates,area4e,C0);
  [eta1,etaEd]=apostRes2(uh,elements,coordinates,n2ed,ed2el,vh,C0);
[eta2,etaEJ]=apostRes3(vh,elements,coordinates,n2ed,ed2el,area4e,C0);
[etash1,etash2]=apostResSh(uh,vh,sh,elements,coordinates,n2ed,area4e,grad4e);
%    Err=sqrt(sum(H1e.^2)+sum(etaEJ.^2));
%  Err=sqrt(sum(H1e.^2));
Err=Linf;
%   Est=sqrt(sum(etaf.^2)+sum(etaP.^2)+sum(etaJ.^2)); %sqrt(sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash.^2)-sum(etash1));
%         Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash1.^2)-sum(etash2));

Est=(max(etaf)+max(etaOf))+(max(etaEd)+max(etaEJ))+(max(etash1)+max(etash2));

%        Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)
       E1=max(etaf);
     E2=max(eta1);
     E3=max(eta2);
     E4=max(etash1);
     E5=max(etash2);        
 nt=1; mI=150; MNDF=100001;
NDF=dof;  data=[NDF,Err,Est,1/(NDF)^(3/2),Est/Err]; data1=[E1,E2,E3,E4,E5];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
while and(NDF<=MNDF, nt<=mI)
%       eta=etaOf.^2+etaf.^2+eta1.^2+eta2.^2+etash1.^2-etash2;

eta=etaf+etaOf+eta1+eta2+etash1+etash2;
%       eta=etaOf.^2+etaf.^2+eta2.^2+etash1.^2-etash2;

theta=0.35;
VE=find(eta>theta*(max(eta)));
 [coordinates,elements,Nb,Db]=bisection(coordinates,elements,Db,Nb,VE);
% [coordinates,elements,Nb,Db]=bisection9(coordinates,elements,n2el,n2ed,Nb,Db,nrEdge,eta,theta);
[n2el,n2ed,ed2el]=edge(elements,coordinates);
nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
H2el=sparse(nrElem,3);

figure(1)
triplot(elements,coordinates(:,1),coordinates(:,2)); drawnow;
area4e = getArea4e(coordinates,elements);
grad4e = getGrad4e(coordinates,elements,area4e);
nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
h=1/sqrt(Nd);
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
b_old=b;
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
        A(Ak,Ak)           -J(Ak,Ik) ];  %
       
  
    uh(Ak,1)= g1(Ak);    lamda(Ik)=zeros(size(Ik,1),1);
    w=M\([b(V);b(Ik);b(Ak)]-N*[g1(Ak);lamda(Ik)]);
    uh(V,1)=w(1:size(V));
    uh(Ik,1)= w(size(V)+1:size(V)+size(Ik));
    lamda(Ak)=w(size(V)+size(Ik)+1:size(w,1));   %size(I,1)+size(Ac,1)+size(V,2)
    ni=ni+1; 
    er=norm(pu-uh); 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% wh=zeros(1,3*nrElem);
% for k=1:size(elements,1)
%      wh(1,(k-1)*3+[1 2 3])= uh((k-1)*6+[1 2 3],1)';
% end
C0=0.30;
% C0=log(1/h);
[u]=estuh(elements,coordinates);
[vh]=stima1(elements,coordinates,area4e,n2ed,ed2el,uh,V1,K);
[L2e,H1e,Linf]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,vh);
% [uxh,uyh]=estuxh(uh,elements,grad4e,coordinates,n2ed);
[sh]=Sigma(elements,area4e,A,b_old,uh);

[etaf,etaOf]=apostRes1(vh,sh,elements,coordinates,area4e,C0);
  [eta1,etaEd]=apostRes2(uh,elements,coordinates,n2ed,ed2el,vh,C0);
[eta2,etaEJ]=apostRes3(vh,elements,coordinates,n2ed,ed2el,area4e,C0);
[etash1,etash2]=apostResSh(uh,vh,sh,elements,coordinates,n2ed,area4e,grad4e);

%  Err=sqrt(sum(H1e.^2));
Err=Linf;
%       Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash1.^2)-sum(etash2)); 

Est=(max(etaf)+max(etaOf))+(max(etaEd)+max(etaEJ))+(max(etash1)+max(etash2));

%      Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash1.^2)-sum(etash2)); 
     E1=max(etaf);
     E2=max(eta1);
     E3=max(eta2);
     E4=max(etash1);
     E5=max(etash2);       
  
   NDF=dof;
   nt=nt+1;
%    data=[data;NDF,Err,Est,1/(NDF),1/(NDF)^(3/2),Est/Err];
       data=[data;NDF,Err,Est,1/(NDF)^(3/2),Est/Err];
       data1=[data1;E1,E2,E3,E4,E5];
   %data=[data;NDF,Est,1/(NDF)];
    figure(4)
    loglog(data(:,1),data(:,2),'b-o',data(:,1),data(:,3),'r-*',data(:,1), data(:,4),'k-+')
       hold on
   xlabel('Degrees of Freedom')
    ylabel('Error and Estimator')
    legend('Error','Estimator','Optimal rate')
    figure(5)
loglog(data(:,1),data1(:,1),'b-o',data(:,1),data1(:,2),'r-*',data(:,1), data1(:,3),'k-+',data(:,1),data1(:,4),'g-*',data(:,1),data1(:,5),'y-*',data(:,1),data(:,4),'m-o')
hold on
   xlabel('Degrees of Freedom')
    ylabel('Estimator')
    legend('eta1','eta2','eta3','eta4','eta5','Optimal rate')
% %    loglog(data(:,1),data(:,3),'r-*',data(:,1), data(:,4),'k-+')

   [nt,NDF]
%        if NDF>10000
% % %        data
% % %        coordinates
% % %        elements
% % %        Nb
% % %        Db
%        save('data_0.5_30')
%    end
%  xlim([100,1000000])
%   figure(5)
% semilogx(data(:,1),data(:,5),'*-k')
%  hold on
%  xlabel('Degrees of Freedom')
%     ylabel('Efficiency Index')
end

% axis equal
% showU(wh,u,nrElem,elements,coordinates)

%%%semilogx(Sdata(:,1),Sdata(:,5),'*-k',Ndata(:,1),Ndata(:,5),'d-r')

%%%loglog(Sdata(:,1),Sdata(:,2),'b-o',Sdata(:,1),Sdata(:,3),'r-*',Sdata(:,1), Sdata(:,4),'k-+',Ndata(:,1),Ndata(:,2),'g-d',Ndata(:,1),Ndata(:,3),'m-<')
