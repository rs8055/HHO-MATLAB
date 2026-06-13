    function [L2e,H1e,Linff]=ErrH1(coordinates,elements,grad4e,area4e,n2ed,X)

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

            w1=v(:,1)';
            w2=v(:,2)';

inff(j)=norm(w1-cx1,inf);
infff(j)=norm(w2-cx2,inf);
Linf(j)=max(inff(j),infff(j));
% L2e=L2e+(mk/3)*e1;
% L2e=L2e+mk*(ue(cg)-uhcg)^2;
%  L2e=sqrt(L2e);
    
     
        
    L1=curgrads(1,:);
    L2=curgrads(2,:);
    L3=curgrads(3,:);
    
    uxh11=cX(3)*(1)+cX(7)*(2)*(mp23(1)-cg(1))+cX(11)*(1)*(mp23(2)-cg(2));
    uxh12=cX(3)*(1)+cX(7)*(2)*(mp13(1)-cg(1))+cX(11)*(1)*(mp13(2)-cg(2));
    uxh13=cX(3)*(1)+cX(7)*(2)*(mp12(1)-cg(1))+cX(11)*(1)*(mp12(2)-cg(2));
    uyh11=cX(5)*(1)+cX(9)*(2)*(mp23(2)-cg(2))+cX(11)*(1)*(mp23(1)-cg(1));
    uyh12=cX(5)*(1)+cX(9)*(2)*(mp13(2)-cg(2))+cX(11)*(1)*(mp13(1)-cg(1));
    uyh13=cX(5)*(1)+cX(9)*(2)*(mp12(2)-cg(2))+cX(11)*(1)*(mp12(1)-cg(1));     
    
    uxh1P1=cX(3)*(1)+cX(7)*(2)*(P1(1)-cg(1))+cX(11)*(1)*(P1(2)-cg(2));
    uxh1P2=cX(3)*(1)+cX(7)*(2)*(P2(1)-cg(1))+cX(11)*(1)*(P2(2)-cg(2));
    uxh1P3=cX(3)*(1)+cX(7)*(2)*(P3(1)-cg(1))+cX(11)*(1)*(P3(2)-cg(2));
    uxh1cg=cX(3)*(1);

    uyh1P1=cX(5)*(1)+cX(9)*(2)*(P1(2)-cg(2))+cX(11)*(1)*(P1(1)-cg(1));
    uyh1P2=cX(5)*(1)+cX(9)*(2)*(P2(2)-cg(2))+cX(11)*(1)*(P2(1)-cg(1));
    uyh1P3=cX(5)*(1)+cX(9)*(2)*(P3(2)-cg(2))+cX(11)*(1)*(P3(1)-cg(1));    
    uyh1cg=cX(5)*(1);
    
    uxh21=cX(4)*(1)+cX(8)*(2)*(mp23(1)-cg(1))+cX(12)*(1)*(mp23(2)-cg(2));
    uxh22=cX(4)*(1)+cX(8)*(2)*(mp13(1)-cg(1))+cX(12)*(1)*(mp13(2)-cg(2));
    uxh23=cX(4)*(1)+cX(8)*(2)*(mp12(1)-cg(1))+cX(12)*(1)*(mp12(2)-cg(2));
    uyh21=cX(6)*(1)+cX(10)*(2)*(mp23(2)-cg(2))+cX(12)*(1)*(mp23(1)-cg(1));
    uyh22=cX(6)*(1)+cX(10)*(2)*(mp13(2)-cg(2))+cX(12)*(1)*(mp13(1)-cg(1));
    uyh23=cX(6)*(1)+cX(10)*(2)*(mp12(2)-cg(2))+cX(12)*(1)*(mp12(1)-cg(1));     
    
    uxh2P1=cX(4)*(1)+cX(8)*(2)*(P1(1)-cg(1))+cX(12)*(1)*(P1(2)-cg(2));
    uxh2P2=cX(4)*(1)+cX(8)*(2)*(P2(1)-cg(1))+cX(12)*(1)*(P2(2)-cg(2));
    uxh2P3=cX(4)*(1)+cX(8)*(2)*(P3(1)-cg(1))+cX(12)*(1)*(P3(2)-cg(2));
    uxh2cg=cX(4)*(1);

    uyh2P1=cX(6)*(1)+cX(10)*(2)*(P1(2)-cg(2))+cX(12)*(1)*(P1(1)-cg(1));
    uyh2P2=cX(6)*(1)+cX(10)*(2)*(P2(2)-cg(2))+cX(12)*(1)*(P2(1)-cg(1));
    uyh2P3=cX(6)*(1)+cX(10)*(2)*(P3(2)-cg(2))+cX(12)*(1)*(P3(1)-cg(1));    
    uyh2cg=cX(6)*(1);

    
    [uxv1,uyv1]=uxe(mp23);
    [uxv2,uyv2]=uxe(mp13);
    [uxv3,uyv3]=uxe(mp12);
    [uxP1,uyP1]=uxe(P1);
    [uxP2,uyP2]=uxe(P2);
    [uxP3,uyP3]=uxe(P3);
    [uxcg,uycg]=uxe(cg);
    
%      H1e=H1e+(mk/3)*((uxv1-uxh1)^2+(uxv2-uxh2)^2+(uxv3-uxh3)^2);
%      H1e=H1e+(mk/3)*((uyv1-uyh1)^2+(uyv2-uyh2)^2+(uyv3-uyh3)^2);
    
    e1= 3*((uxP1(1)-uxh1P1)^2+(uxP2(1)-uxh1P2)^2+(uxP3(1)-uxh1P3)^2)+8*((uxv1(1)-uxh11)^2+(uxv2(1)-uxh12)^2+(uxv3(1)-uxh13)^2)+27*(uxcg(1)-uxh1cg)^2;
    e2= 3*((uyP1(1)-uyh1P1)^2+(uyP2(1)-uyh1P2)^2+(uyP3(1)-uyh1P3)^2)+8*((uyv1(1)-uyh11)^2+(uyv2(1)-uyh12)^2+(uyv3(1)-uyh13)^2)+27*(uycg(1)-uyh1cg)^2;
    
    e3= 3*((uxP1(2)-uxh2P1)^2+(uxP2(2)-uxh2P2)^2+(uxP3(2)-uxh2P3)^2)+8*((uxv1(2)-uxh21)^2+(uxv2(2)-uxh22)^2+(uxv3(2)-uxh23)^2)+27*(uxcg(2)-uxh2cg)^2;
    e4= 3*((uyP1(2)-uyh2P1)^2+(uyP2(2)-uyh2P2)^2+(uyP3(2)-uyh2P3)^2)+8*((uyv1(2)-uyh21)^2+(uyv2(2)-uyh22)^2+(uyv3(2)-uyh23)^2)+27*(uycg(2)-uyh2cg)^2;
    

%     e1= ((uxP1-uxhP1)^2+(uxP2-uxhP2)^2+(uxP3-uxhP3)^2);
%     e2= ((uyP1-uyhP1)^2+(uyP2-uyhP2)^2+(uyP3-uyhP3)^2);
    
    
%            H1e=H1e+(mk/3)*(e1+e2);
%            H1e=H1e+(mk/60)*(e1+e2);
    
%     H1e(j)=(mk/3*((uxv1-uxh1)^2+(uxv2-uxh2)^2+(uxv3-uxh3)^2)++mk/3*((uyv1-uyh1)^2+(uyv2-uyh2)^2+(uyv3-uyh3)^2));
    
   H1e=H1e+((mk/60)*(e1+e2+e3+e4)) ; %%% adaptive refinement

end
   
   L2e=sqrt(L2e);
     H1e=sqrt(H1e);
     Linff=norm(Linf,inf);
   
end


