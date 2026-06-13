clear all;
clc
 format short
%N=input('Choose the domain= '); 
%     py=20;  t=-1;  % SIPG
    py=20;  t=-1;  % IIPG
%    py=1.1; t=1; %NIPG
% py=5; %LDG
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

  [A,b]=DG_Correct(coordinates,elements,n2ed,ed2el,area4e,grad4e,py,t);
%  [A,b]=DG_trial(coordinates,elements,n2ed,ed2el,area4e,grad4e,py,t);  

dof=6*nrElem;
 
uh=zeros(dof,1);
lamda=(0/2)*ones(size(elements,1),1);
g1=zeros(size(elements,1),1);
for j=1:size(elements,1)
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    m1=(P2+P3)/2; m2=(P3+P1)/2; m3=(P1+P2)/2; ck=(P1+P2+P3)/3;
    g1(j)=(1/3)*(Obst(m1)+Obst(m2)+Obst(m3));
%     g1(j)=(area4e(j)/3)*(Obst(m1)+Obst(m2)+Obst(m3));
end   

[M1]=Lambda_M1(elements);

ni=1; mi=500;  tol=10^(-8);  er=1;  c=1;

while and(ni<=mi,er>tol)
 pu=uh;
    v=lamda-c*(g1-M1*uh);
    Ak=find(v<0); Ik=find(v>=0);
    V=1:dof;
    
%     if (~isempty(Ak))
    
    M=[  A        M1(Ak,V)'
        M1(Ak,V)  sparse(length(Ak),length(Ak)) ];
    
    w= M\[b;g1(Ak)];
    
%     else
%         
%         M=A;
%         
%         w=A\b;
%     
%     end
     
    uh(V)=w(1:dof);
    lamda(Ik)=0;
    if(~isempty(Ak))
    lamda(Ak)=w((1+dof):length(w));
    end
 
 ni=ni+1 
er=(norm(pu-uh,inf))

end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

wh=zeros(1,3*nrElem);
for k=1:size(elements,1)
     wh(1,(k-1)*3+[1 2 3])= uh((k-1)*6+[1 2 3],1)';
end

[u]=estuh(elements,coordinates);
[~,H1e]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,uh);
[uxh,uyh]=estuxh(uh,elements,grad4e,coordinates,n2ed);
 [sh]=Sigma(elements,area4e,A,b,uh);
[etaf,etaOf]=apostRes1(uh,sh,elements,coordinates,grad4e,area4e,n2ed);
 [eta1,etaEd]=apostRes2(uxh,uyh,elements,coordinates,n2ed,ed2el);
[eta2,etaEJ]=apostRes3(uh,elements,coordinates,n2ed,ed2el);
[etash1,etash2]=apostResSh(uh,sh,elements,coordinates,n2ed,area4e,grad4e);
   Err=sqrt(sum(H1e.^2)+sum(etaEJ.^2));
%  Err=sqrt(sum(H1e.^2));
%   Est=sqrt(sum(etaf.^2)+sum(etaP.^2)+sum(etaJ.^2)); %sqrt(sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash.^2)-sum(etash1));
        Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash1.^2)-sum(etash2));
%        Est=sqrt(sum(etaOf.^2)+sum(etaf.^2));
 nt=1; mI=150; MNDF=150000;
NDF=nrElem*6;  data=[NDF,Err,Est,1/(NDF),Est/Err];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
while and(NDF<=MNDF, nt<=mI)
%  eta=etaf.^2+eta1.^2+eta2.^2+etash.^2-etash1; 
      eta=etaOf.^2+etaf.^2+eta1.^2+eta2.^2+etash1.^2-etash2;
%      eta=etaOf.^2+etaf.^2;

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
A=sparse(dof,dof);
b=zeros(dof,1);
%   [A,b]=DG_trial(coordinates,elements,n2ed,ed2el,area4e,grad4e,py,t);      
  [A,b]=DG_Correct(coordinates,elements,n2ed,ed2el,area4e,grad4e,py,t);
  
dof=6*nrElem;
 
uh=zeros(dof,1);
lamda=(0/2)*ones(size(elements,1),1);
g1=zeros(size(elements,1),1);
for j=1:size(elements,1)
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    m1=(P2+P3)/2; m2=(P3+P1)/2; m3=(P1+P2)/2; ck=(P1+P2+P3)/3;
    g1(j)=(1/3)*(Obst(m1)+Obst(m2)+Obst(m3));
%     g1(j)=(area4e(j)/3)*(Obst(m1)+Obst(m2)+Obst(m3));
end   

[M1]=Lambda_M1(elements);

ni=1; mi=500;  tol=10^(-8);  er=1;  c=1;

while and(ni<=mi,er>tol)
 pu=uh;
    v=lamda-c*(g1-M1*uh);
    Ak=find(v<0); Ik=find(v>=0);
    V=1:dof;
    
    M=[  A        M1(Ak,V)'
        M1(Ak,V)  sparse(length(Ak),length(Ak)) ];
     
    w= M\[b;g1(Ak)];
    
    uh(V)=w(1:dof);
    lamda(Ik)=0;
    if(~isempty(Ak))
    lamda(Ak)=w(1+dof:length(w));
    end
 
 ni=ni+1 ;
er=(norm(pu-uh,inf));

end
% [ni, er]
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

wh=zeros(1,3*nrElem);
for k=1:size(elements,1)
     wh(1,(k-1)*3+[1 2 3])= uh((k-1)*6+[1 2 3],1)';
end

[u]=estuh(elements,coordinates);

[L2e,H1e]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,uh);
[uxh,uyh]=estuxh(uh,elements,grad4e,coordinates,n2ed);
[sh]=Sigma(elements,area4e,A,b,uh);

[etaf,etaOf]=apostRes1(uh,sh,elements,coordinates,grad4e,area4e,n2ed);
 [eta1,etaEd]=apostRes2(uxh,uyh,elements,coordinates,n2ed,ed2el);
[eta2,etaEJ]=apostRes3(uh,elements,coordinates,n2ed,ed2el);
[etash1,etash2]=apostResSh(uh,sh,elements,coordinates,n2ed,area4e,grad4e);
%   Est=sqrt(sum(etaf.^2)+sum(etaP.^2)+sum(etaJ.^2)); %sqrt(sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash.^2)-sum(etash1));
 Err=sqrt(sum(H1e.^2)+sum(etaEJ.^2));
%  Err=sqrt(sum(H1e.^2));
      Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)+sum(etaEd.^2)+sum(etaEJ.^2)+sum(etash1.^2)-sum(etash2));   
%      Est=sqrt(sum(etaOf.^2)+sum(etaf.^2)); 
   NDF=dof;
   nt=nt+1;
   data=[data;NDF,Err,Est,1/(NDF),Est/Err];
   figure(4)
   loglog(data(:,1),data(:,2),'b-o',data(:,1),data(:,3),'r-*',data(:,1), data(:,4),'k-+')
   hold on
   xlabel('Degrees of Freedom')
    ylabel('Error and Estimator')
    legend('Error','Estimator','Optimal rate')
   [nt,NDF]
 
   figure(5)
semilogx(data(:,1),data(:,5),'*-k')
 hold on
 xlabel('Degrees of Freedom')
    ylabel('Efficiency Index')
end

axis equal
showU(wh,u,nrElem,elements,coordinates)

%%%semilogx(Sdata(:,1),Sdata(:,5),'*-k',Ndata(:,1),Ndata(:,5),'d-r')

%%%loglog(Sdata(:,1),Sdata(:,2),'b-o',Sdata(:,1),Sdata(:,3),'r-*',Sdata(:,1), Sdata(:,4),'k-+',Ndata(:,1),Ndata(:,2),'g-d',Ndata(:,1),Ndata(:,3),'m-<')
