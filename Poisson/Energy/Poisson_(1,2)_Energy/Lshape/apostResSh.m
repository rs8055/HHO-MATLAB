function [eta1,eta2]=apostResSh(uh,vh,sh,elements,coordinates,n2ed,area4e,grad4e)

eta1=zeros(size(elements,1),1);
eta2=zeros(size(elements,1),1);

Nd=size(coordinates,1);

for j=1:size(elements,1)
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
    curgrads=grad4e(:,:,j);
    Elem=(j-1)*10+[1:10];
    cX=vh(Elem);
    mk=area4e(j);
    hk=sqrt(mk);
%     Cuh=uh(Elem,1);
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    mp12=1/2*(P1+P2); mp13=1/2*(P1+P3); mp23=1/2*(P3+P2); cg=1/3*(P1+P2+P3);
    L1=curgrads(1,:);
    L2=curgrads(2,:);
    L3=curgrads(3,:);
    
%     uhcg=(-1/9)*(Cuh(1)+Cuh(2)+Cuh(3))+(4/9)*( Cuh(4)+Cuh(5)+Cuh(6));
    
    
    Cuh(1)=cX(1)+cX(2)*(P1(1)-cg(1))+cX(3)*(P1(2)-cg(2))+cX(4)*(P1(1)-cg(1))^2+cX(5)*(P1(2)-cg(2))^2+cX(6)*(P1(1)-cg(1))*(P1(2)-cg(2))+cX(7)*(P1(1)-cg(1))^3+cX(8)*(P1(1)-cg(1))^2*(P1(2)-cg(2))+cX(9)*(P1(1)-cg(1))*(P1(2)-cg(2))^2+cX(10)*(P1(2)-cg(2))^3;
    Cuh(2)=cX(1)+cX(2)*(P2(1)-cg(1))+cX(3)*(P2(2)-cg(2))+cX(4)*(P2(1)-cg(1))^2+cX(5)*(P2(2)-cg(2))^2+cX(6)*(P2(1)-cg(1))*(P2(2)-cg(2))+cX(7)*(P2(1)-cg(1))^3+cX(8)*(P2(1)-cg(1))^2*(P2(2)-cg(2))+cX(9)*(P2(1)-cg(1))*(P2(2)-cg(2))^2+cX(10)*(P2(2)-cg(2))^3;
    Cuh(3)=cX(1)+cX(2)*(P3(1)-cg(1))+cX(3)*(P3(2)-cg(2))+cX(4)*(P3(1)-cg(1))^2+cX(5)*(P3(2)-cg(2))^2+cX(6)*(P3(1)-cg(1))*(P3(2)-cg(2))+cX(7)*(P3(1)-cg(1))^3+cX(8)*(P3(1)-cg(1))^2*(P3(2)-cg(2))+cX(9)*(P3(1)-cg(1))*(P3(2)-cg(2))^2+cX(10)*(P3(2)-cg(2))^3;
    Cuh(4)=cX(1)+cX(2)*(mp23(1)-cg(1))+cX(3)*(mp23(2)-cg(2))+cX(4)*(mp23(1)-cg(1))^2+cX(5)*(mp23(2)-cg(2))^2+cX(6)*(mp23(1)-cg(1))*(mp23(2)-cg(2))+cX(7)*(mp23(1)-cg(1))^3+cX(8)*(mp23(1)-cg(1))^2*(mp23(2)-cg(2))+cX(9)*(mp23(1)-cg(1))*(mp23(2)-cg(2))^2+cX(10)*(mp23(2)-cg(2))^3;
    Cuh(5)=cX(1)+cX(2)*(mp13(1)-cg(1))+cX(3)*(mp13(2)-cg(2))+cX(4)*(mp13(1)-cg(1))^2+cX(5)*(mp13(2)-cg(2))^2+cX(6)*(mp13(1)-cg(1))*(mp13(2)-cg(2))+cX(7)*(mp13(1)-cg(1))^3+cX(8)*(mp13(1)-cg(1))^2*(mp13(2)-cg(2))+cX(9)*(mp13(1)-cg(1))*(mp13(2)-cg(2))^2+cX(10)*(mp13(2)-cg(2))^3;
    Cuh(6)=cX(1)+cX(2)*(mp12(1)-cg(1))+cX(3)*(mp12(2)-cg(2))+cX(4)*(mp12(1)-cg(1))^2+cX(5)*(mp12(2)-cg(2))^2+cX(6)*(mp12(1)-cg(1))*(mp12(2)-cg(2))+cX(7)*(mp12(1)-cg(1))^3+cX(8)*(mp12(1)-cg(1))^2*(mp12(2)-cg(2))+cX(9)*(mp12(1)-cg(1))*(mp12(2)-cg(2))^2+cX(10)*(mp12(2)-cg(2))^3;
    uhcg=cX(1);
    
    
    
    v=[Obst(P1)-Cuh(1), Obst(P2)-Cuh(2), Obst(P3)-Cuh(3), Obst(mp23)-Cuh(4), Obst(mp13)-Cuh(5), Obst(mp12)-Cuh(6), Obst(cg)-uhcg];
    
    Aobst=(1/3)*(Obst(mp12)+Obst(mp13)+Obst(mp23));
    Auh= (1/3)*(uh(j));
    
%      if (Aobst==Auh)   % (abs(Aobst-Auh)<=1e-8)
     if (abs(Aobst-Auh)<=1e-8)
      
         eta2(j,1)= (mk/60)*sh(j)*(3*(max(-v(1),0)+max(-v(2),0)+max(-v(3),0))+8*(max(-v(4),0)+max(-v(5),0)+max(-v(6),0))+27*max(-v(7),0) );
    
     end
     w= [ max(Obst(P1)-Cuh(1),0)  max(Obst(P2)-Cuh(2),0)  max(Obst(P3)-Cuh(3),0)   max(Obst(mp23)-Cuh(4),0)   max(Obst(mp13)-Cuh(5),0)  max(Obst(mp12)-Cuh(6),0)  max(Obst(cg)-uhcg,0) ];
     er=(mk/60)*( 3*(w(1)^2+w(2)^2+w(3)^2) +8*(w(4)^2+w(5)^2+w(6)^2) +27* (w(7)^2) );
     ht=sqrt(mk);
     eta1(j,1)=(1/ht)*sqrt(er);
    
end