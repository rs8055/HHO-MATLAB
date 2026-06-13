function [etaf,etaf1]=apostRes1(vh,elements,coordinates,area4e,C0)
%%etaf is a nrElem*1 vector which at each entry store the L2 error of f+\Delta uh-\sigma_h across that element%%
%%eta1 is the oscillation of f%%

etaf=zeros(size(elements,1),1);
 etaf1=zeros(size(elements,1),1);
sh=zeros(3*size(elements,1),1);
%  eta2=ones(size(elements,1),1);
% Nd=size(coordinates,1); 
for j=1:size(elements,1)
     
    curnodes = elements(j,:);
    curcoords=coordinates(curnodes,:);
% 	curEdges = diag(n2ed(curnodes([2 3 1 ]),curnodes([3 1 2])));
%     curgrads=grad4e(:,:,j);  
%     L1=curgrads(1,:); L2=curgrads(2,:); L3=curgrads(3,:);
    P1=curcoords(1,:); P2=curcoords(2,:); P3=curcoords(3,:);
    mk=area4e(j);
    cg=(1/3)*(P1+P2+P3);
    mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
    Elem=(j-1)*6+[4:5]; 
%     Cuh=vh(Elem);
% 
% Luh=(2)*(Cuh(1)+Cuh(2));

    % m1=[f(P1)+Luh-sh(3*(j-1)+1),f(P2)+Luh-sh(3*(j-1)+1),f(P3)+Luh-sh(3*(j-1)+1),f(mp23)+Luh-sh(3*(j-1)+1),f(mp13)+Luh-sh(3*(j-1)+1),f(mp12)+Luh-sh(3*(j-1)+1),f(cg)+Luh-sh(3*(j-1)+1)];  
    %m1=[f(cg)+Luh-ash, f(P1)+Luh-sh1, f(P2)+Luh-sh2, f(P3)+Luh-sh3, f(mp23)+Luh-sh(cS+1),f(mp13)+Luh-sh(cS+2), f(mp12)+Luh-sh(cS+3)];
    m1=[f(P1),f(P2),f(P3),f(mp23),f(mp13),f(mp12),f(cg)];  
    etaf(j,1)=C0*mk*norm(m1,inf);


     
   Lf=(1/3)*(f(mp23)+f(mp13)+f(mp12));
   [x,y,~] = TriGaussPoints(7,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
    for k = 1:7
        F(k)=f([x(k),y(k)]); 
    end
    m2=F-Lf;
    etaf1(j,1)= C0*mk*(max(abs(m2)));
end

