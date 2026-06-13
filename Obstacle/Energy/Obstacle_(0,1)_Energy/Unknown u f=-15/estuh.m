%%12th
%%estimating the exact solution u at the vertices
function [u,obst]=estuh(ed2el,Coord)
nrEdge=size(ed2el,1);

u=zeros(1,nrEdge);
obst=zeros(nrEdge,1);
   for i = 1:nrEdge
       
       a=ed2el(i,1);
       b=ed2el(i,2);
       p=(1/2)*(Coord(a,:)+Coord(b,:));
                       u(1,i)=ue(p);
                       obst(i,1)=Obst(p);
   end

