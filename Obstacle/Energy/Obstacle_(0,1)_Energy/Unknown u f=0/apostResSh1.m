function [etash1,etash2]=apostResSh1(uh,sh,elements,coordinates,n2ed,area4e,grad4e,setT)
%%chi-uh
etash1=zeros(size(elements,1),1);
etash2=zeros(size(elements,1),1);

Nd=size(coordinates,1);

for j=1:size(elements,1)
    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
    curgrads=grad4e(:,:,j);
    mk=area4e(j);
    Cuh(4)=uh(curEdges(1));
    Cuh(5)=uh(curEdges(2));
    Cuh(6)=uh(curEdges(3));
    Csh(4)=sh(curEdges(1));
    Csh(5)=sh(curEdges(2));
    Csh(6)=sh(curEdges(3));    
    Cuh(1)=-Cuh(4)+Cuh(5)+Cuh(6);
    Cuh(2)=Cuh(4)-Cuh(5)+Cuh(6);
    Cuh(3)=Cuh(4)+Cuh(5)-Cuh(6);
    P1=curCoords(1,:);
    P2=curCoords(2,:); P3=curCoords(3,:);
    mp12=1/2*(P1+P2); mp13=1/2*(P1+P3); mp23=1/2*(P3+P2); cg=1/3*(P1+P2+P3);
    L1=curgrads(1,:);
    L2=curgrads(2,:);
    L3=curgrads(3,:);
    
    uhcg=(1/3)*(Cuh(1)+Cuh(2)+Cuh(3));%uh at center of gravity, since uh is P1 in each triangle
    
    
    
    vh=[Obst(P1)-Cuh(1), Obst(P2)-Cuh(2), Obst(P3)-Cuh(3), Obst(mp23)-Cuh(4), Obst(mp13)-Cuh(5), Obst(mp12)-Cuh(6), Obst(cg)-uhcg];
    uh_plus=zeros(7,1);
   for k=1:7
       if vh(k)>0
           uh_plus(k)=vh(k);
       else
        uh_plus(k)=0;  
       end
   end
    
   etash1(j,1)=max(abs(uh_plus));
   
   wh=[-Obst(P1)+Cuh(1), -Obst(P2)+Cuh(2), -Obst(P3)+Cuh(3), -Obst(mp23)+Cuh(4), -Obst(mp13)+Cuh(5), -Obst(mp12)+Cuh(6), -Obst(cg)+uhcg];
   uh_minus=zeros(length(wh),1);
    %%%%%%%%%%%
   for k=1:length(wh)
       if wh(k)>0
           uh_minus(k)=wh(k);
       else
        uh_minus(k)=0;  
       end
   end
   
   indexN=find(setT==j);
     if size(indexN,2)~=0
%          if sh(j)<-(1e-6)
%  Aobst=(1/3)*(Obst(mp12)+Obst(mp13)+Obst(mp23));
    Auh= (1/3)*( Csh(4)+Csh(5)+Csh(6));
    
         if (Auh<=-(1e-8))
%          if ((sh(curEdges(1))+sh(curEdges(2))+sh(curEdges(3)))<=-1e-5)
             etash2(j,1)=max(abs(uh_minus));
         else
             etash2(j,1)=0;
         end
     end
   
end