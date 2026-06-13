function [inff,infff]=Linfinty(x,grad4e,area4e,Elem,Coord,n2ed)
%u-uh
nrElem=size(Elem,1);
   inff=zeros(nrElem,1); 
    for i=1:nrElem,
       curNodes=Elem(i,:);
       curCoords = Coord(curNodes,:);
       curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
       P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
       mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
       cg=(P1+P2+P3)/3; 
       curGrads=grad4e(:,:,i); mk=area4e(i);
       
       dx1=x(curEdges(1));
       dx2=x(curEdges(2));
       dx3=x(curEdges(3));
       
%        v(1)=ue(P1);
%        v(2)=ue(P2);
%        v(3)=ue(P3);
%        v(4)=ue(mp23);
%        v(5)=ue(mp13);
%        v(6)=ue(mp12);
%        v(7)=ue(cg);
%        cx(1)=-dx1+dx2+dx3;
%        cx(2)=dx1-dx2+dx3;
%        cx(3)=dx1+dx2-dx3;
%        cx(4)=dx1;
%        cx(5)=dx2;
%        cx(6)=dx3;
%        cx(7)=(1/3)*(dx1+dx2+dx3);
%         cx(1)=(-1/9)*(dx(1)+dx(2)+dx(3))+(4/9)*( dx(4)+dx(5)+dx(6));
%         cx(2)=(3/25)*(dx(1))+(-3/25)*(dx(2)+dx(3))+(4/25)*(dx(4)+3*dx(5)+3*dx(6));
%         cx(3)=(3/25)*(-dx(1)-dx(2)+dx(3))+(4/25)*(3*dx(4)+3*dx(5)+dx(6));
%         cx(4)=(3/25)*(-dx(1)+dx(2)-dx(3))+(4/25)*(3*dx(4)+dx(5)+3*dx(6));
        
%        cx=x((i-1)*6+[1:6]);
%       cx(7)=(-1/9)*(cx(1+cx(2)+cx(3))+(4/9)*(cx(4)+cx(5)+cx(6));

       
%       v=u(1,(i-1)*3+[1:3]);
%         v(4)=ue(m1); v(5)=ue(m2); v(6)=ue(m3); v(7)=ue(cg);

%quadrature points
        [p,q,xw] = TriGaussPoints(7,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
            for j=1:length(xw(:,1))
                v(j)=ue([p(j),q(j)]);
                cx(j)=(dx1)*(2*(xw(j,1)+xw(j,2))-1)+dx2*(-2*xw(j,1)+1)+dx3*(-2*xw(j,2)+1);%+4*(dx(4)*xw(j,1)*xw(j,2)+dx(5)*(1-xw(j,1)-xw(j,2))*xw(j,2)+dx(6)*(1-xw(j,1)-xw(j,2))*xw(j,1));
            end

        
        
       
     %  uxh(i)=cx(1)*L1(1)+cx(2)*L2(1)+cx(3)*L3(1); 
      % uyh(i)=cx(1)*L1(2)+cx(2)*L2(2)+cx(3)*L3(2);
       
      % m=u(1,(i-1)*3+[1:3])-cx;
      % maxer(i)=max(abs(m));
      
      inff(i)= norm(v-cx,inf);  %will give the max value of |v-cx|
      
      %  if size(ind,2)~= 0
        %maxer(i)= norm(v-cx,inf);  non(i)=0;
     % end % else
     % maxer(i)=0;  non(i)=norm(v-cx,inf);
    end
    infff=norm(inff,inf);
end


%   inff=norm(inff,inf);