function [u]=estuh(Elem,Coord)
nrElem=size(Elem,1);

u=zeros(1,nrElem*3);

   for i = 1:nrElem
 	  
 	   curNodes=Elem(i,:);
       curCoords = Coord(curNodes,:);
       P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
       cU=(i-1)*3; 
                       u(1,cU+1)=ue(P1);
                       u(1,cU+2)=ue(P2);
                       u(1,cU+3)=ue(P3);
   end

