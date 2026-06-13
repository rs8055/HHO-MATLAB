    function [L2e,Linff]=ErrRS(coordinates,elements,grad4e,area4e,n2ed,X)

 L2e=0; 
    H1e=0; 
    Linff=0;
    Linf=zeros(size(elements,1),1);
%     H1e=zeros(size(elements,1),1);
Nd=size(coordinates,1);

for j=1:size(elements,1),
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
	curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
    curgrads=grad4e(:,:,j);
    mk=area4e(j); % area of current element 
    hk=sqrt(mk);
    Elem=12*(j-1)+[1:12];   
    cX=X(Elem);
    
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    mp12=1/2*(P1+P2); mp13=1/2*(P1+P3); mp23=1/2*(P3+P2);  cg=(P1+P2+P3)/3;
  
  uh11=cX(1)+cX(3)*(1)*(P1(1)-cg(1))+cX(5)*(1)*(P1(2)-cg(2))+cX(7)*(1)*(P1(1)-cg(1))^2+cX(9)*(1)*(P1(2)-cg(2))^2+cX(11)*(1)*(P1(1)-cg(1))*(P1(2)-cg(2));
  uh21=cX(1)+cX(3)*(1)*(P2(1)-cg(1))+cX(5)*(1)*(P2(2)-cg(2))+cX(7)*(1)*(P2(1)-cg(1))^2+cX(9)*(1)*(P2(2)-cg(2))^2+cX(11)*(1)*(P2(1)-cg(1))*(P2(2)-cg(2));
  uh31=cX(1)+cX(3)*(1)*(P3(1)-cg(1))+cX(5)*(1)*(P3(2)-cg(2))+cX(7)*(1)*(P3(1)-cg(1))^2+cX(9)*(1)*(P3(2)-cg(2))^2+cX(11)*(1)*(P3(1)-cg(1))*(P3(2)-cg(2));
  uh41=cX(1)+cX(3)*(1)*(mp23(1)-cg(1))+cX(5)*(1)*(mp23(2)-cg(2))+cX(7)*(1)*(mp23(1)-cg(1))^2+cX(9)*(1)*(mp23(2)-cg(2))^2+cX(11)*(1)*(mp23(1)-cg(1))*(mp23(2)-cg(2));
  uh51=cX(1)+cX(3)*(1)*(mp13(1)-cg(1))+cX(5)*(1)*(mp13(2)-cg(2))+cX(7)*(1)*(mp13(1)-cg(1))^2+cX(9)*(1)*(mp13(2)-cg(2))^2+cX(11)*(1)*(mp13(1)-cg(1))*(mp13(2)-cg(2));
  uh61=cX(1)+cX(3)*(1)*(mp12(1)-cg(1))+cX(5)*(1)*(mp12(2)-cg(2))+cX(7)*(1)*(mp12(1)-cg(1))^2+cX(9)*(1)*(mp12(2)-cg(2))^2+cX(11)*(1)*(mp12(1)-cg(1))*(mp12(2)-cg(2));
  uhcg1=cX(1);
  uh12=cX(2)+cX(4)*(1)*(P1(1)-cg(1))+cX(6)*(1)*(P1(2)-cg(2))+cX(8)*(1)*(P1(1)-cg(1))^2+cX(10)*(1)*(P1(2)-cg(2))^2+cX(12)*(1)*(P1(1)-cg(1))*(P1(2)-cg(2));
  uh22=cX(2)+cX(4)*(1)*(P2(1)-cg(1))+cX(6)*(1)*(P2(2)-cg(2))+cX(8)*(1)*(P2(1)-cg(1))^2+cX(10)*(1)*(P2(2)-cg(2))^2+cX(12)*(1)*(P2(1)-cg(1))*(P2(2)-cg(2));
  uh32=cX(2)+cX(4)*(1)*(P3(1)-cg(1))+cX(6)*(1)*(P3(2)-cg(2))+cX(8)*(1)*(P3(1)-cg(1))^2+cX(10)*(1)*(P3(2)-cg(2))^2+cX(12)*(1)*(P3(1)-cg(1))*(P3(2)-cg(2));
  uh42=cX(2)+cX(4)*(1)*(mp23(1)-cg(1))+cX(6)*(1)*(mp23(2)-cg(2))+cX(8)*(1)*(mp23(1)-cg(1))^2+cX(10)*(1)*(mp23(2)-cg(2))^2+cX(12)*(1)*(mp23(1)-cg(1))*(mp23(2)-cg(2));
  uh52=cX(2)+cX(4)*(1)*(mp13(1)-cg(1))+cX(6)*(1)*(mp13(2)-cg(2))+cX(8)*(1)*(mp13(1)-cg(1))^2+cX(10)*(1)*(mp13(2)-cg(2))^2+cX(12)*(1)*(mp13(1)-cg(1))*(mp13(2)-cg(2));
  uh62=cX(2)+cX(4)*(1)*(mp12(1)-cg(1))+cX(6)*(1)*(mp12(2)-cg(2))+cX(8)*(1)*(mp12(1)-cg(1))^2+cX(10)*(1)*(mp12(2)-cg(2))^2+cX(12)*(1)*(mp12(1)-cg(1))*(mp12(2)-cg(2));
  uhcg2=cX(2);
  
%      e1=(ue(P1)-uh1)^2+(ue(P2)-uh2)^2+(ue(P3)-uh3)^2;
     
%     L2e=L2e+mk/3*((ue(mp23)-uh1)^2+(ue(mp13)-uh2)^2+(ue(mp12)-uh3)^2);

%  L2e=L2e+(mk/60)*( 8*((ue(mp23)-uh4)^2+(ue(mp13)-uh5)^2+(ue(mp12)-uh6)^2)+ 3*((ue(P1)-uh1)^2+(ue(P2)-uh2)^2+(ue(P3)-uh3)^2)+27*(ue(cg)-uhcg)^2 );
%  Linf(j)=norm([ue(mp23)-uh4,ue(mp13)-uh5,ue(mp12)-uh6,ue(P1)-uh1,ue(P2)-uh2,ue(P3)-uh3,ue(cg)-uhcg],inf);

[p,q,xw] = TriGaussPoints(7,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
            for k=1:length(xw(:,1))
                a=ue([p(k),q(k)]);
                v(k,1)=a(1);
                v(k,2)=a(2);
                cx1(k)=cX(1)+cX(3)*(1)*(p(k)-cg(1))+cX(5)*(1)*(q(k)-cg(2))+cX(7)*(1)*(p(k)-cg(1))^2+cX(9)*(1)*(q(k)-cg(2))^2+cX(11)*(1)*(p(k)-cg(1))*(q(k)-cg(2));
                cx2(k)=cX(2)+cX(4)*(1)*(p(k)-cg(1))+cX(6)*(1)*(q(k)-cg(2))+cX(8)*(1)*(p(k)-cg(1))^2+cX(10)*(1)*(q(k)-cg(2))^2+cX(12)*(1)*(p(k)-cg(1))*(q(k)-cg(2));
                L2e=L2e+mk*(xw(k,3)*(v(k,1)-cx1(k))^2);
                L2e=L2e+mk*(xw(k,3)*(v(k,2)-cx2(k))^2);
%                 cx(j)=(dx(1))*(1-xw(j,1)-xw(j,2))*(2*(1-xw(j,1)-xw(j,2))-1)+dx(2)*xw(j,1)*(2*xw(j,1)-1)+dx(3)*xw(j,2)*(2*xw(j,2)-1)+4*(dx(4)*xw(j,1)*xw(j,2)+dx(5)*(1-xw(j,1)-xw(j,2))*xw(j,2)+dx(6)*(1-xw(j,1)-xw(j,2))*xw(j,1));
            end
            
            w1=v(:,1);
            w2=v(:,2);

inff(j)=norm(w1-cx1,inf);
infff(j)=norm(w2-cx2,inf);
Linf(j)=max(inff(j),infff(j));


end
   
   L2e=sqrt(L2e);
%      H1e=sqrt(H1e);
     Linff=norm(Linf,inf);
   
end


