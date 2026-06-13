clear all;
clc
 format long
 
 KnownSolution=true;
global m lambda py
%  E=2.5; nu=0.49999; m=E/(2*(1+nu)); lambda= E*nu/((1+nu)*(1-2*nu));  
 m=1; lambda=1; 
 py=10;
 
%N=input('Choose the domain= '); 
[coordinates,elements,Db,Nb]=Initial_Mesh(1);
[n2el,n2ed,ed2el]=edge(elements,coordinates);
nrEdges=size(ed2el,1);
for ii=1:4,
[coordinates,elements,Nb,Db]=bisection9(coordinates,elements,n2el,n2ed,Nb,Db,nrEdges,[1:size(elements,1)],1);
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
ined=find(ed2el(:,4)); % Interior Edges 
dbnd=sparse(4*size(bded,1),1); %boundary nodes numbering with respect to vector u

for i=1:size(bded,1)
    dbnd(4*(i-1)+1)=6*nrElem+(4*(bded(i,1)-1))+1;
    dbnd(4*(i-1)+2)=6*nrElem+(4*(bded(i,1)-1))+2;
    dbnd(4*(i-1)+3)=6*nrElem+(4*(bded(i,1)-1))+3;
    dbnd(4*(i-1)+4)=6*nrElem+(4*(bded(i,1)-1))+4;
end

dof=6*nrElem+4*size(ed2el,1);

A=sparse(dof,dof);
b=zeros(dof,1);
V=Matrix_V(coordinates,elements,n2ed,ed2el,area4e);
K=Matrix_K(coordinates,elements,n2ed,ed2el,area4e);
[R,S]=Matrix_RS(coordinates,elements,n2ed,ed2el,area4e);

[A,b]=stima(elements,coordinates,grad4e,area4e,n2ed,ed2el,V,K);   

J=speye(dof);
freenodes=setdiff([1:dof],dbnd)';  
uh=zeros(dof,1);

for j=1:size(bded,1)
    a1=ed2el(bded(j),1);
    a2=ed2el(bded(j),2);
    
    P1=coordinates(a1,:);
    P2=coordinates(a2,:);
    mp12=(P1+P2)/2;
    ue1=ue(P1);
    ue2=ue(P2);
    ue3=ue(mp12);
    
    A1=[4 -2;-2 4];
    B1=A1*[(1/6)*(ue1(1)+2*ue3(1));(1/6)*(ue2(1)+2*ue3(1))];
    B2=A1*[(1/6)*(ue1(2)+2*ue3(2));(1/6)*(ue2(2)+2*ue3(2))];
    uh(6*nrElem+4*bded(j)-3,1)=B1(1);
    uh(6*nrElem+4*bded(j)-2,1)=B1(2);
    uh(6*nrElem+4*bded(j)-1,1)=B2(1);
    uh(6*nrElem+4*bded(j),1)=B2(2);
%     uh(3*nrElem+2*bded(j)-1,1)=ue(coordinates(ed2el(bded(j),1),:));
%     uh(3*nrElem+2*bded(j),1)=ue(coordinates(ed2el(bded(j),2),:));
end


b=b-A(1:dof,dbnd)*uh(dbnd,1);

uh(freenodes,1)=A(freenodes,freenodes)\b(freenodes,1);


[u]=estuh(elements,coordinates);
[vh]=stima1(elements,coordinates,grad4e,area4e,n2ed,ed2el,uh,V,K);
[~,H1e,~]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,vh);
% [uxh,uyh]=estuxh(uh,elements,grad4e,coordinates,n2ed);
%  [sh]=Sigma(elements,area4e,A,b,uh);
[etaf,etaOf]=apostRes1(vh,elements,coordinates,grad4e,area4e,n2ed);
 [eta1,etaEd]=apostRes2(uh,elements,coordinates,n2ed,ed2el,vh,R,S);
[eta2,etaEJ]=apostRes3(vh,elements,coordinates,n2ed,ed2el,area4e);
% [etash1,etash2]=apostResSh(uh,sh,elements,coordinates,n2ed,area4e,grad4e);
%    Err=sqrt(sum(H1e.^2)+sum(etaEJ.^2));
 Err=sqrt(sum(H1e.^2));
%   Est=sqrt(sum(etaf.^2)+sum(etaP.^2)+sum(etaJ.^2)); %sqrt(sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash.^2)-sum(etash1));
%         Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash1.^2)-sum(etash2));
        Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2));
% Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEJ.^2));
        E1=sqrt(sum(etaf.^2));
     E2=sqrt(sum(etaEd.^2));
% E2=0;
     E3=sqrt(sum(etaEJ.^2));
%        Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2));
 nt=1; mI=150; MNDF=100001;
NDF=dof;  data=[NDF,Err,Est,1/(NDF),Est/Err]; data1=[E1,E2,E3];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
while and(NDF<=MNDF, nt<=mI)
%  eta=etaf.^2+eta1.^2+eta2.^2+etash.^2-etash1; 
%       eta=etaOf.^2+etaf.^2+eta1.^2+eta2.^2+etash1.^2-etash2;
      eta=etaOf.^2+etaf.^2+eta1.^2+eta2.^2;
% eta=etaOf.^2+etaf.^2+eta2.^2;
%      eta=etaOf.^2+etaf.^2+eta1.^2;

theta=0.3;
[coordinates,elements,Nb,Db]=bisection9(coordinates,elements,n2el,n2ed,Nb,Db,nrEdge,eta,theta);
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
ined=find(ed2el(:,4)); % Interior Edges 
dbnd=sparse(4*size(bded,1),1); %boundary nodes numbering with respect to vector u

for i=1:size(bded,1)
    dbnd(4*(i-1)+1)=6*nrElem+(4*(bded(i,1)-1))+1;
    dbnd(4*(i-1)+2)=6*nrElem+(4*(bded(i,1)-1))+2;
    dbnd(4*(i-1)+3)=6*nrElem+(4*(bded(i,1)-1))+3;
    dbnd(4*(i-1)+4)=6*nrElem+(4*(bded(i,1)-1))+4;
end

dof=6*nrElem+4*size(ed2el,1);

A=sparse(dof,dof);
b=zeros(dof,1);
V=Matrix_V(coordinates,elements,n2ed,ed2el,area4e);
K=Matrix_K(coordinates,elements,n2ed,ed2el,area4e);
[R,S]=Matrix_RS(coordinates,elements,n2ed,ed2el,area4e);

[A,b]=stima(elements,coordinates,grad4e,area4e,n2ed,ed2el,V,K);   

J=speye(dof);
freenodes=setdiff([1:dof],dbnd)';  
uh=zeros(dof,1);

for j=1:size(bded,1)
    a1=ed2el(bded(j),1);
    a2=ed2el(bded(j),2);
    
    P1=coordinates(a1,:);
    P2=coordinates(a2,:);
    mp12=(P1+P2)/2;
    ue1=ue(P1);
    ue2=ue(P2);
    ue3=ue(mp12);
    
    A1=[4 -2;-2 4];
    B1=A1*[(1/6)*(ue1(1)+2*ue3(1));(1/6)*(ue2(1)+2*ue3(1))];
    B2=A1*[(1/6)*(ue1(2)+2*ue3(2));(1/6)*(ue2(2)+2*ue3(2))];
    uh(6*nrElem+4*bded(j)-3,1)=B1(1);
    uh(6*nrElem+4*bded(j)-2,1)=B1(2);
    uh(6*nrElem+4*bded(j)-1,1)=B2(1);
    uh(6*nrElem+4*bded(j),1)=B2(2);
%     uh(3*nrElem+2*bded(j)-1,1)=ue(coordinates(ed2el(bded(j),1),:));
%     uh(3*nrElem+2*bded(j),1)=ue(coordinates(ed2el(bded(j),2),:));
end


b=b-A(1:dof,dbnd)*uh(dbnd,1);

uh(freenodes,1)=A(freenodes,freenodes)\b(freenodes,1);


[u]=estuh(elements,coordinates);
[vh]=stima1(elements,coordinates,grad4e,area4e,n2ed,ed2el,uh,V,K);
[~,H1e,~]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,vh);
% [uxh,uyh]=estuxh(uh,elements,grad4e,coordinates,n2ed);
% [sh]=Sigma(elements,area4e,A,b,uh);

[etaf,etaOf]=apostRes1(vh,elements,coordinates,grad4e,area4e,n2ed);
 [eta1,etaEd]=apostRes2(uh,elements,coordinates,n2ed,ed2el,vh,R,S);
[eta2,etaEJ]=apostRes3(vh,elements,coordinates,n2ed,ed2el,area4e);
% [etash1,etash2]=apostResSh(uh,sh,elements,coordinates,n2ed,area4e,grad4e);
%   Est=sqrt(sum(etaf.^2)+sum(etaP.^2)+sum(etaJ.^2)); %sqrt(sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash.^2)-sum(etash1));
%  Err=sqrt(sum(H1e.^2)+sum(etaEJ.^2));
 Err=sqrt(sum(H1e.^2));
%       Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash1.^2)-sum(etash2));  
      Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2));
% Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEJ.^2));
      E1=sqrt(sum(etaf.^2));
     E2=sqrt(sum(etaEd.^2));
% E2=0;
     E3=sqrt(sum(etaEJ.^2));
%      Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)); 
   NDF=dof;
   nt=nt+1;
%    data=[data;NDF,Err,Est,1/(NDF),1/(NDF)^(3/2),Est/Err];
       data=[data;NDF,Err,Est,1/(NDF),Est/Err];
       data1=[data1;E1,E2,E3];
   %data=[data;NDF,Est,1/(NDF)];
   figure(4)
   loglog(data(:,1),data(:,2),'b-o',data(:,1),data(:,3),'r-*',data(:,1), data(:,4),'k-+')
%    loglog(data(:,1),data(:,3),'r-*',data(:,1), data(:,4),'k-+')
   hold on
   xlabel('Degrees of Freedom')
    ylabel('Error and Estimator')
    legend('Error','Estimator','Optimal rate')
    
    figure(5)
loglog(data(:,1),data1(:,1),'b-o',data(:,1),data1(:,2),'r-*',data(:,1), data1(:,3),'k-+',data(:,1),data(:,4),'m-o')
hold on
   xlabel('Degrees of Freedom')
    ylabel('Estimator')
    legend('eta1','eta2','eta3','Optimal rate')
    
   [nt,NDF]
 xlim([100,1000000])
  figure(6)
semilogx(data(:,1),data(:,5),'*-k')
 hold on
 xlabel('Degrees of Freedom')
    ylabel('Efficiency Index')
    
    if NDF>50000
        save('data')
    end
end

% axis equal
% showU(wh,u,nrElem,elements,coordinates)

%%%semilogx(Sdata(:,1),Sdata(:,5),'*-k',Ndata(:,1),Ndata(:,5),'d-r')

%%%loglog(Sdata(:,1),Sdata(:,2),'b-o',Sdata(:,1),Sdata(:,3),'r-*',Sdata(:,1), Sdata(:,4),'k-+',Ndata(:,1),Ndata(:,2),'g-d',Ndata(:,1),Ndata(:,3),'m-<')
