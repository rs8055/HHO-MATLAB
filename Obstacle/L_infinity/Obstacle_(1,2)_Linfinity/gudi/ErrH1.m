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
    Elem=10*(j-1)+[1:10];   
    cX=X(Elem);
    
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    mp12=1/2*(P1+P2); mp13=1/2*(P1+P3); mp23=1/2*(P3+P2);  cg=(P1+P2+P3)/3;
  
  % uh1=cX(1)+cX(2)*(1)*(P1(1)-cg(1))+cX(3)*(1)*(P1(2)-cg(2))+cX(4)*(1)*(P1(1)-cg(1))^2+cX(5)*(1)*(P1(2)-cg(2))^2+cX(6)*(1)*(P1(1)-cg(1))*(P1(2)-cg(2));
  % uh2=cX(1)+cX(2)*(1)*(P2(1)-cg(1))+cX(3)*(1)*(P2(2)-cg(2))+cX(4)*(1)*(P2(1)-cg(1))^2+cX(5)*(1)*(P2(2)-cg(2))^2+cX(6)*(1)*(P2(1)-cg(1))*(P2(2)-cg(2));
  % uh3=cX(1)+cX(2)*(1)*(P3(1)-cg(1))+cX(3)*(1)*(P3(2)-cg(2))+cX(4)*(1)*(P3(1)-cg(1))^2+cX(5)*(1)*(P3(2)-cg(2))^2+cX(6)*(1)*(P3(1)-cg(1))*(P3(2)-cg(2));
  % uh4=cX(1)+cX(2)*(1)*(mp23(1)-cg(1))+cX(3)*(1)*(mp23(2)-cg(2))+cX(4)*(1)*(mp23(1)-cg(1))^2+cX(5)*(1)*(mp23(2)-cg(2))^2+cX(6)*(1)*(mp23(1)-cg(1))*(mp23(2)-cg(2));
  % uh5=cX(1)+cX(2)*(1)*(mp13(1)-cg(1))+cX(3)*(1)*(mp13(2)-cg(2))+cX(4)*(1)*(mp13(1)-cg(1))^2+cX(5)*(1)*(mp13(2)-cg(2))^2+cX(6)*(1)*(mp13(1)-cg(1))*(mp13(2)-cg(2));
  % uh6=cX(1)+cX(2)*(1)*(mp12(1)-cg(1))+cX(3)*(1)*(mp12(2)-cg(2))+cX(4)*(1)*(mp12(1)-cg(1))^2+cX(5)*(1)*(mp12(2)-cg(2))^2+cX(6)*(1)*(mp12(1)-cg(1))*(mp12(2)-cg(2));
  % uhcg=cX(1);
  
%      e1=(ue(P1)-uh1)^2+(ue(P2)-uh2)^2+(ue(P3)-uh3)^2;
     
%     L2e=L2e+mk/3*((ue(mp23)-uh1)^2+(ue(mp13)-uh2)^2+(ue(mp12)-uh3)^2);

%  L2e=L2e+(mk/60)*( 8*((ue(mp23)-uh4)^2+(ue(mp13)-uh5)^2+(ue(mp12)-uh6)^2)+ 3*((ue(P1)-uh1)^2+(ue(P2)-uh2)^2+(ue(P3)-uh3)^2)+27*(ue(cg)-uhcg)^2 );
%  Linf(j)=norm([ue(mp23)-uh4,ue(mp13)-uh5,ue(mp12)-uh6,ue(P1)-uh1,ue(P2)-uh2,ue(P3)-uh3,ue(cg)-uhcg],inf);

[p,q,xw] = TriGaussPoints(6,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
            for k=1:length(xw(:,1))
                v(k)=ue([p(k),q(k)]);
                cx(k)=cX(1)+cX(2)*(1)*(p(k)-cg(1))+cX(3)*(1)*(q(k)-cg(2))+cX(4)*(1)*(p(k)-cg(1))^2+cX(5)*(1)*(q(k)-cg(2))^2+cX(6)*(1)*(p(k)-cg(1))*(q(k)-cg(2))+cX(7)*(p(k)-cg(1))^3+cX(8)*(p(k)-cg(1))^2*(q(k)-cg(2))+cX(9)*(p(k)-cg(1))*(q(k)-cg(2))^2+cX(10)*(q(k)-cg(2))^3;
                L2e=L2e+mk*(xw(k,3)*(v(k)-cx(k))^2);

                [uxv1,uyv1]=uxe([p(k),q(k)]);
                uxh1=cX(2)+cX(4)*(2)*(p(k)-cg(1))+cX(6)*(1)*(q(k)-cg(2))+3*cX(7)*(p(k)-cg(1))^2+2*cX(8)*(p(k)-cg(1))*(q(k)-cg(2))+cX(9)*(q(k)-cg(2))^2;
                uyh1=cX(3)+cX(5)*(2)*(q(k)-cg(2))+cX(6)*(1)*(p(k)-cg(1))+3*cX(10)*(q(k)-cg(2))^2+2*cX(9)*(p(k)-cg(1))*(q(k)-cg(2))+cX(8)*(p(k)-cg(1))^2;
                H1e=H1e+mk*(xw(k,3)*((uxv1-uxh1)^2+(uyv1-uyh1)^2));
%                 cx(j)=(dx(1))*(1-xw(j,1)-xw(j,2))*(2*(1-xw(j,1)-xw(j,2))-1)+dx(2)*xw(j,1)*(2*xw(j,1)-1)+dx(3)*xw(j,2)*(2*xw(j,2)-1)+4*(dx(4)*xw(j,1)*xw(j,2)+dx(5)*(1-xw(j,1)-xw(j,2))*xw(j,2)+dx(6)*(1-xw(j,1)-xw(j,2))*xw(j,1));
            end

Linf(j)=norm(v-cx,inf);
% L2e=L2e+(mk/3)*e1;
% L2e=L2e+mk*(ue(cg)-uhcg)^2;
%  L2e=sqrt(L2e);
    
     
        
    L1=curgrads(1,:);
    L2=curgrads(2,:);
    L3=curgrads(3,:);
    
    uxh1=cX(2)*(1)+cX(4)*(2)*(mp23(1)-cg(1))+cX(6)*(1)*(mp23(2)-cg(2));
    uxh2=cX(2)*(1)+cX(4)*(2)*(mp13(1)-cg(1))+cX(6)*(1)*(mp13(2)-cg(2));
    uxh3=cX(2)*(1)+cX(4)*(2)*(mp12(1)-cg(1))+cX(6)*(1)*(mp12(2)-cg(2));
    uyh1=cX(3)*(1)+cX(5)*(2)*(mp23(2)-cg(2))+cX(6)*(1)*(mp23(1)-cg(1));
    uyh2=cX(3)*(1)+cX(5)*(2)*(mp13(2)-cg(2))+cX(6)*(1)*(mp13(1)-cg(1));
    uyh3=cX(3)*(1)+cX(5)*(2)*(mp12(2)-cg(2))+cX(6)*(1)*(mp12(1)-cg(1));     
    
    uxhP1=cX(2)*(1)+cX(4)*(2)*(P1(1)-cg(1))+cX(6)*(1)*(P1(2)-cg(2));
    uxhP2=cX(2)*(1)+cX(4)*(2)*(P2(1)-cg(1))+cX(6)*(1)*(P2(2)-cg(2));
    uxhP3=cX(2)*(1)+cX(4)*(2)*(P3(1)-cg(1))+cX(6)*(1)*(P3(2)-cg(2));
    uxhcg=cX(2)*(1);

    uyhP1=cX(3)*(1)+cX(5)*(2)*(P1(2)-cg(2))+cX(6)*(1)*(P1(1)-cg(1));
    uyhP2=cX(3)*(1)+cX(5)*(2)*(P2(2)-cg(2))+cX(6)*(1)*(P2(1)-cg(1));
    uyhP3=cX(3)*(1)+cX(5)*(2)*(P3(2)-cg(2))+cX(6)*(1)*(P3(1)-cg(1));    
    uyhcg=cX(3)*(1);
    
   
%     uxh1=cX(1)*L1(1)+cX(2)*L2(1)+cX(3)*L3(1)+cX(4)*4*(L2(1)/2+L3(1)/2)+cX(5)*4*L1(1)/2+cX(6)*4*L1(1)/2;
%     uxh2=cX(1)*L1(1)+cX(2)*L2(1)+cX(3)*L3(1)+cX(5)*4*(L1(1)/2+L3(1)/2)+cX(4)*4*L2(1)/2+cX(6)*4*L2(1)/2;
%     uxh3=cX(1)*L1(1)+cX(2)*L2(1)+cX(3)*L3(1)+cX(6)*4*(L2(1)/2+L1(1)/2)+cX(5)*4*L3(1)/2+cX(4)*4*L3(1)/2;
%     uyh1=cX(1)*L1(2)+cX(2)*L2(2)+cX(3)*L3(2)+cX(4)*4*(L2(2)/2+L3(2)/2)+cX(5)*4*L1(2)/2+cX(6)*4*L1(2)/2;
%     uyh2=cX(1)*L1(2)+cX(2)*L2(2)+cX(3)*L3(2)+cX(5)*4*(L1(2)/2+L3(2)/2)+cX(4)*4*L2(2)/2+cX(6)*4*L2(2)/2;
%     uyh3=cX(1)*L1(2)+cX(2)*L2(2)+cX(3)*L3(2)+cX(6)*4*(L2(2)/2+L1(2)/2)+cX(5)*4*L3(2)/2+cX(4)*4*L3(2)/2;
    
    [uxv1,uyv1]=uxe(mp23);
    [uxv2,uyv2]=uxe(mp13);
    [uxv3,uyv3]=uxe(mp12);
    [uxP1,uyP1]=uxe(P1);
    [uxP2,uyP2]=uxe(P2);
    [uxP3,uyP3]=uxe(P3);
    [uxcg,uycg]=uxe(cg);
    
%      H1e=H1e+(mk/3)*((uxv1-uxh1)^2+(uxv2-uxh2)^2+(uxv3-uxh3)^2);
%      H1e=H1e+(mk/3)*((uyv1-uyh1)^2+(uyv2-uyh2)^2+(uyv3-uyh3)^2);
    
    e1= 3*((uxP1-uxhP1)^2+(uxP2-uxhP2)^2+(uxP3-uxhP3)^2)+8*((uxv1-uxh1)^2+(uxv2-uxh2)^2+(uxv3-uxh3)^2)+27*(uxcg-uxhcg)^2;
    e2= 3*((uyP1-uyhP1)^2+(uyP2-uyhP2)^2+(uyP3-uyhP3)^2)+8*((uyv1-uyh1)^2+(uyv2-uyh2)^2+(uyv3-uyh3)^2)+27*(uycg-uyhcg)^2;

%     e1= ((uxP1-uxhP1)^2+(uxP2-uxhP2)^2+(uxP3-uxhP3)^2);
%     e2= ((uyP1-uyhP1)^2+(uyP2-uyhP2)^2+(uyP3-uyhP3)^2);
    
    
%            H1e=H1e+(mk/3)*(e1+e2);
%            H1e=H1e+(mk/60)*(e1+e2);
    
%     H1e(j)=(mk/3*((uxv1-uxh1)^2+(uxv2-uxh2)^2+(uxv3-uxh3)^2)++mk/3*((uyv1-uyh1)^2+(uyv2-uyh2)^2+(uyv3-uyh3)^2));
    
   % H1e=H1e+((mk/60)*(e1+e2)) ; %%% adaptive refinement

end
   
   L2e=sqrt(L2e);
     H1e=sqrt(H1e);
     Linff=norm(Linf,inf);
   
end


