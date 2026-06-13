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
    Elem=6*(j-1)+[1:6];   
    cX=X(Elem);
    
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    mp12=1/2*(P1+P2); mp13=1/2*(P1+P3); mp23=1/2*(P3+P2);  cg=(P1+P2+P3)/3;

[p,q,xw] = TriGaussPoints(7,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
            for k=1:length(xw(:,1))
                v(k)=ue([p(k),q(k)]);
                [vx(k),vy(k)] = uxe([p(k),q(k)]);
                cx(k)=cX(1)+cX(2)*(1)*(p(k)-cg(1))+cX(3)*(1)*(q(k)-cg(2))+cX(4)*(1)*(p(k)-cg(1))^2+cX(5)*(1)*(q(k)-cg(2))^2+cX(6)*(1)*(p(k)-cg(1))*(q(k)-cg(2));
                dx(k)=cX(2)+2*cX(4)*(p(k)-cg(1))+cX(6)*(q(k)-cg(2));
                dy(k)=cX(3)+2*cX(5)*(q(k)-cg(2))+cX(6)*(p(k)-cg(1));
                L2e=L2e+mk*(xw(k,3)*(v(k)-cx(k))^2);
                H1e=H1e+mk*(xw(k,3)*((vx(k)-dx(k))^2+(vy(k)-dy(k))^2));
            end

Linf(j)=norm(v-cx,inf);

end
   
   L2e=sqrt(L2e);
     H1e=sqrt(H1e);
     Linff=norm(Linf,inf);
   
end


