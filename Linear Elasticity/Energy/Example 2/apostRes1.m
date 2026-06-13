function [etaf,eta1]=apostRes1(vh,elements,coordinates,grad4e,area4e,n2ed)
global py m lambda
%%etaf is a nrElem*1 vector which at each entry store the L2 error of f+\Delta uh-\sigma_h across that element%%
%%eta1 is the oscillation of f%%

etaf=zeros(size(elements,1),1);
 eta1=zeros(size(elements,1),1);
%  sh=zeros(3*size(elements,1),1);
%  eta2=ones(size(elements,1),1);
Nd=size(coordinates,1); 
for j=1:size(elements,1),
     
    curnodes = elements(j,:);
    curcoords=coordinates(curnodes,:);
	curEdges = diag(n2ed(curnodes([2 3 1 ]),curnodes([3 1 2])));
    curgrads=grad4e(:,:,j);  
    L1=curgrads(1,:); L2=curgrads(2,:); L3=curgrads(3,:);
    P1=curcoords(1,:); P2=curcoords(2,:); P3=curcoords(3,:);
    mk=area4e(j);
    cg=(1/3)*(P1+P2+P3);
    mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
    

    Elem=(j-1)*12+[7:12]; 
    Cuh=vh(Elem);
   
%      cS=(j-1)*3;
%      ash=(1/3)*(sh(cS+1)+sh(cS+2)+sh(cS+3));
%      sh1=-sh(cS+1)+sh(cS+2)+sh(cS+3);
%      sh2= sh(cS+1)-sh(cS+2)+sh(cS+3);
%      sh3= sh(cS+1)+sh(cS+2)-sh(cS+3);
     
%  Luh=Cuh(1)*4*(L1(1)^2+L1(2)^2)+Cuh(2)*4*(L2(1)^2+L2(2)^2)+Cuh(3)*4*(L3(1)^2+L3(2)^2)+Cuh(4)*8*(L2(1)*L3(1)+L2(2)+L3(2))+Cuh(5)*8*(L3(1)*L1(1)+L3(2)*L1(2))+...
%       +Cuh(6)*8*(L1(1)*L2(1)+L1(2)*L2(2));
Luh1=2*m*(2*Cuh(1)+Cuh(3)+(1/2)*Cuh(6))+lambda*(2*Cuh(1)+Cuh(6));
Luh2=2*m*(2*Cuh(4)+Cuh(2)+(1/2)*Cuh(5))+lambda*(2*Cuh(4)+Cuh(5));
L2f=0;

[p,q,xw] = TriGaussPoints(7,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
            for k=1:length(xw(:,1))
                a=f([p(k),q(k)]);
                v(k,1)=a(1);
                v(k,2)=a(2);
                L2f=L2f+mk*(xw(k,3)*(v(k,1)+Luh1)^2);
                L2f=L2f+mk*(xw(k,3)*(v(k,2)+Luh2)^2);
            end

%  L2f=mk/3*((f(mp23)+Luh-sh(cS+1))^2+(f(mp13)+Luh-sh(cS+2))^2+(f(mp12)+Luh-sh(cS+3))^2);

% L2f=(mk/60)*(27*(f(cg)+Luh-ash)^2+3*(f(P1)+Luh-sh1)^2 +3*(f(P2)+Luh-sh2)^2 +3*(f(P3)+Luh-sh3)^2 +8*(f(mp23)+Luh-sh(cS+1))^2+8*(f(mp13)+Luh-sh(cS+2))^2+8*(f(mp12)+Luh-sh(cS+3))^2 );
 
% L2f=(mk/60)*(27*(f(cg)+Luh-sh(j))^2+3*(f(P1)+Luh-sh(j))^2 +3*(f(P2)+Luh-sh(j))^2 +3*(f(P3)+Luh-sh(j))^2 +8*(f(mp23)+Luh-sh(j))^2+8*(f(mp13)+Luh-sh(j))^2+8*(f(mp12)+Luh-sh(j))^2 );

% L2f=(mk/60)*(27*(-sh(j))^2+3*(-sh(j))^2 +3*(-sh(j))^2 +3*(-sh(j))^2 +8*(-sh(j))^2+8*(-sh(j))^2+8*(-sh(j))^2 );

%     L2f=(mk/60)*(27*(f(cg)+Luh)^2+3*(f(P1)+Luh)^2 +3*(f(P2)+Luh)^2 +3*(f(P3)+Luh)^2 +8*(f(mp23)+Luh)^2+8*(f(mp13)+Luh)^2+8*(f(mp12)+Luh)^2 );

     ht=sqrt(mk); 
     etaf(j,1)=ht*sqrt(L2f);
     
      fv4=f(mp23);
 fv5=f(mp13);
 fv6=f(mp12);
 oscf=0;
     
     [p,q,xw] = TriGaussPoints(7,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
            for k=1:length(xw(:,1))
                a=f([p(k),q(k)]);
                v(k,1)=a(1);
                v(k,2)=a(2);
                cx1=(1/3)*(fv4(1)+fv5(1)+fv6(1));
                cx2=(1/3)*(fv4(2)+fv5(2)+fv6(2));
                oscf=oscf+mk*(xw(k,3)*(v(k,1)-cx1)^2);
                oscf=oscf+mk*(xw(k,3)*(v(k,2)-cx2)^2);
%                 cx(j)=(dx(1))*(1-xw(j,1)-xw(j,2))*(2*(1-xw(j,1)-xw(j,2))-1)+dx(2)*xw(j,1)*(2*xw(j,1)-1)+dx(3)*xw(j,2)*(2*xw(j,2)-1)+4*(dx(4)*xw(j,1)*xw(j,2)+dx(5)*(1-xw(j,1)-xw(j,2))*xw(j,2)+dx(6)*(1-xw(j,1)-xw(j,2))*xw(j,1));
            end
     
%    Lf=(1/3)*(f(mp23)+f(mp13)+f(mp12));
%    oscf=(mk/3)*((f(mp23)-Lf)^2 +(f(mp13)-Lf)^2+(f(mp12)-Lf)^2);
   eta1(j,1)=ht*sqrt(oscf);
%    eta2(j,1)=ht*sqrt(mk/3*( (sh(cS+1)-ash)^2+(sh(cS+2)-ash)^2+(sh(cS+3)-ash)^2));
end

