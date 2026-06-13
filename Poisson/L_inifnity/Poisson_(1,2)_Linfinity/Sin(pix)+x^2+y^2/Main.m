clear all;
clc
 format long 
%N=input('Choose the domain= '); 
[coordinates,elements,Db,Nb]=Initial_Mesh(1);
[n2el,n2ed,ed2el]=edge(elements,coordinates);
nrEdges=size(ed2el,1);
for ii=1:4,
    [coordinates,elements,Db,Nb]=bisection(coordinates,elements,Db,Nb,1:size(elements,1));
% [coordinates,elements,Db,Nb]=redrefine(coordinates,elements,n2ed,ed2el,Db,Nb);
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
[R,S]= Matrix_RS(coordinates,elements,n2ed,ed2el,area4e);
[A,b]=stima(elements,coordinates,grad4e,area4e,n2ed,ed2el,V1,K);  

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

    B1=E*[Z(7);Z(8);Z(9)];
    uh(3*nrElem+3*bded(j)-2,1)=B1(1);
    uh(3*nrElem+3*bded(j)-1,1)=B1(2);
    uh(3*nrElem+3*bded(j),1)=B1(3);
end

b=b-A(1:dof,dbnd)*uh(dbnd,1);

uh(freenodes,1)=A(freenodes,freenodes)\b(freenodes,1);


[u]=estuh(elements,coordinates);
[vh]=stima1(elements,coordinates,grad4e,area4e,n2ed,ed2el,uh,V1,K);
C0=0.25;
[L2e,H1e,Linff]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,vh);
[etaf,etaOf]=apostRes1(vh,elements,coordinates,area4e,C0);
[eta1,etaEd]=apostRes2(uh,elements,coordinates,n2ed,ed2el,vh,C0,R,S);
[eta2,etaEJ]=apostRes3(vh,elements,coordinates,n2ed,ed2el,area4e,C0);

Err_H1 = H1e; 
Err_inf=Linff;

Est=(max(etaf))+(max(etaEd)+max(etaEJ));
       E1=max(etaf);
     E2=max(eta1);
     E3=max(eta2);     
 nt=1; mI=150; MNDF=100001;
NDF=dof;  data=[NDF,Err_H1,Err_inf,Est,1/(NDF)^(2),Est/Err_inf]; data1=[E1,E2,E3];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
while and(NDF<=MNDF, nt<=mI)
      eta=etaf+eta1+eta2;
%       eta=etaOf.^2+etaf.^2+eta2.^2+etash1.^2-etash2;

theta=0.30;
VE=find(eta>theta*(max(eta)));
 [coordinates,elements,Nb,Db]=bisection(coordinates,elements,Db,Nb,VE);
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
[R,S]= Matrix_RS(coordinates,elements,n2ed,ed2el,area4e);
[A,b]=stima(elements,coordinates,grad4e,area4e,n2ed,ed2el,V1,K);  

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
    B1=E*[Z(7);Z(8);Z(9)];
    uh(3*nrElem+3*bded(j)-2,1)=B1(1);
    uh(3*nrElem+3*bded(j)-1,1)=B1(2);
    uh(3*nrElem+3*bded(j),1)=B1(3);

end

b=b-A(1:dof,dbnd)*uh(dbnd,1);
uh(freenodes,1)=A(freenodes,freenodes)\b(freenodes,1);


[u]=estuh(elements,coordinates);
[vh]=stima1(elements,coordinates,grad4e,area4e,n2ed,ed2el,uh,V1,K);
C0=0.30;
[L2e,H1e,Linff]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,vh);

[etaf,etaOf]=apostRes1(vh,elements,coordinates,area4e,C0);
  [eta1,etaEd]=apostRes2(uh,elements,coordinates,n2ed,ed2el,vh,C0,R,S);
[eta2,etaEJ]=apostRes3(vh,elements,coordinates,n2ed,ed2el,area4e,C0);

Err_H1=H1e; 
Err_inf=Linff;

Est=(max(etaf)+0*max(etaOf))+(max(etaEd)+max(etaEJ));
       E1=max(etaf);
     E2=max(eta1);
     E3=max(eta2);        
  
   NDF=dof;
   nt=nt+1;
       data=[data;NDF,Err_H1, Err_inf,Est,1/(NDF)^(2),Est/Err_inf];
       data1=[data1;E1,E2,E3];
   %data=[data;NDF,Est,1/(NDF)];
    figure(4)
    loglog(data(:,1),data(:,3),'b-o',data(:,1),data(:,4),'r-*',data(:,1), data(:,5),'k-+')
       hold on
   xlabel('Degrees of Freedom')
    ylabel('Error and Estimator')
    legend('Error','Estimator','Optimal rate')
%     figure(5)
% loglog(data(:,1),data1(:,1),'b-o',data(:,1),data1(:,2),'r-*',data(:,1), data1(:,3),'k-+',data(:,1),data1(:,4),'g-*',data(:,1),data1(:,5),'y-*',data(:,1),data(:,4),'m-o')
% hold on
%    xlabel('Degrees of Freedom')
%     ylabel('Estimator')
%     legend('eta1','eta2','eta3','eta4','eta5','Optimal rate')
% %    loglog(data(:,1),data(:,3),'r-*',data(:,1), data(:,4),'k-+')

   [nt,NDF]
       if NDF>10000
% %        data
% %        coordinates
% %        elements
% %        Nb
% %        Db
       save('data')
   end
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
