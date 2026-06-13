function [u]=estuh(Elem,Coord)
nrElem=size(Elem,1);

u=zeros(1,nrElem*6);

   for i = 1:nrElem
 	  
 	   curNodes=Elem(i,:);
       curCoords = Coord(curNodes,:);
       P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
       cU=(i-1)*6; 
                       a=ue(P1);
                       b=ue(P2);
                       c=ue(P3);
                       
                       u(cU+1)=a(1);
                       u(cU+2)=a(2);
                       u(cU+3)=b(1);
                       u(cU+4)=b(2);
                       u(cU+5)=c(1);
                       u(cU+6)=c(2);
   end

