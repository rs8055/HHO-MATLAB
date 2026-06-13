function [etaf,eta1]=apostRes1(vh,elements,coordinates,grad4e,area4e,n2ed,C0)
global py m lambda
%%etaf is a nrElem*1 vector which at each entry store the L2 error of f+\Delta uh-\sigma_h across that element%%
%%eta1 is the oscillation of f%%

etaf=zeros(size(elements,1),1);
 eta1=zeros(size(elements,1),1);
Nd=size(coordinates,1); 
for j=1:size(elements,1),
     
    curnodes = elements(j,:);
    curcoords=coordinates(curnodes,:);
	curEdges = diag(n2ed(curnodes([2 3 1 ]),curnodes([3 1 2])));
    curgrads=grad4e(:,:,j);  
    L1=curgrads(1,:); L2=curgrads(2,:); L3=curgrads(3,:);
    P1=curcoords(1,:); P2=curcoords(2,:); P3=curcoords(3,:);
    mk=area4e(j);
    cg=(1/3)*(P1+P2+P3);
    mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
    

    Elem=(j-1)*12+[7:12]; 
    Cuh=vh(Elem);
   
Luh1=2*m*(2*Cuh(1)+Cuh(3)+(1/2)*Cuh(6))+lambda*(2*Cuh(1)+Cuh(6));
Luh2=2*m*(2*Cuh(4)+Cuh(2)+(1/2)*Cuh(5))+lambda*(2*Cuh(4)+Cuh(5));
L2f=0;

[p,q,xw] = TriGaussPoints(7,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
            for k=1:length(xw(:,1))
                a=f([p(k),q(k)]);
                v(k)=a(1);
                w(k)=a(2);
            end
            
            m1=v+Luh1;
            m2=w+Luh2;
            
            n1=C0*mk*(max(abs(m1)));
            n2=C0*mk*(max(abs(m2)));
 
            etaf(j,1)=max([n1 n2]);
     
      fv4=f(mp23);
 fv5=f(mp13);
 fv6=f(mp12);
 
 cx1=(1/3)*(fv4(1)+fv5(1)+fv6(1));
 cx2=(1/3)*(fv4(2)+fv5(2)+fv6(2));
     
     [p,q,xw] = TriGaussPoints(7,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
            for k=1:length(xw(:,1))
                a=f([p(k),q(k)]);
                v(k)=a(1);
                w(k)=a(2);
            end
            
            m3=v-cx1;
            m4=w-cx2;
            
            n3=C0*mk*(max(abs(m3)));
            n4=C0*mk*(max(abs(m4)));

   eta1(j,1)=max([n3 n4]);
end

