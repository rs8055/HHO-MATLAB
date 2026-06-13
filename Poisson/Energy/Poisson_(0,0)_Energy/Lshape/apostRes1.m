function [etaf,etaf1]=apostRes1(vh,elements,coordinates,area4e)
%%etaf is a nrElem*1 vector which at each entry store the L2 error of f+\Delta uh across that element%%
%%etaf1 is the oscillation of f%%

etaf=zeros(size(elements,1),1);
etaf1=zeros(size(elements,1),1);
for j=1:size(elements,1)
     
    curnodes = elements(j,:);
    curcoords=coordinates(curnodes,:);
    P1=curcoords(1,:); P2=curcoords(2,:); P3=curcoords(3,:);
    mk=area4e(j);
    cg=(1/3)*(P1+P2+P3);
    mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
    Elem=(j-1)*6+[4:5]; 
    Cuh=vh(Elem);
   
    Luh=(2)*(Cuh(1)+Cuh(2));

   Lf=(1/3)*(f(mp23)+f(mp13)+f(mp12));
   [x,y,xw] = TriGaussPoints(7,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
    for k = 1:7
        F(k)=f([x(k),y(k)]); 
        etaf(j,1) = etaf(j,1) + mk*(xw(k,3)*(F(k))^2);
        etaf1(j,1) = etaf1(j,1) + mk*(xw(k,3)*(F(k)-Lf)^2);
    end
    ht=sqrt(mk);
    etaf(j,1)=ht*sqrt(etaf(j,1));
    etaf1(j,1)=ht*sqrt(etaf1(j,1));
end

