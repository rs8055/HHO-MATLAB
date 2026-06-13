function [etaf,eta1,etasig]=apostRes1(vh,sh,elements,coordinates,area4e)
%%etaf is a nrElem*1 vector which at each entry store the L2 error of f+\Delta uh-\sigma_h across that element%%
%%eta1 is the oscillation of f%%

etaf=zeros(size(elements,1),1);
 eta1=zeros(size(elements,1),1);
 etasig=zeros(size(elements,1),1);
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
    Elem=(j-1)*10+[4:10]; 
    cU=vh(Elem);
    L2f=0;
    oscf=0;
    oscsigma=0;

    Luh=(2)*(cU(1)+cU(2));
    Lf=(1/3)*(f(mp23)+f(mp13)+f(mp12));
    [p,q,xw] = TriGaussPoints(6,P1(1),P2(1),P3(1),P1(2),P2(2),P3(2));
    for k=1:length(xw(:,1))
        % L2f=L2f+mk*xw(k,3)*(f([p(k),q(k)])+Luh+cU(4)*6*(p(k)-cg(1))+cU(5)*2*(q(k)-cg(2))+cU(6)*2*(p(k)-cg(1))+cU(7)*6*(q(k)-cg(2))-sh(3*(j-1)+1)-sh(3*(j-1)+2)*(p(k)-cg(1))-sh(3*(j-1)+3)*(q(k)-cg(2)))^2;
        L2f=L2f+mk*xw(k,3)*(f([p(k),q(k)])+Luh+cU(4)*6*(p(k)-cg(1))+cU(5)*2*(q(k)-cg(2))+cU(6)*2*(p(k)-cg(1))+cU(7)*6*(q(k)-cg(2))-sh(j))^2;
        oscf=oscf+mk*xw(k,3)*(f([p(k),q(k)])-Lf)^2;
        % oscsigma=oscsigma+mk*xw(k,3)*(sh(3*(j-1)+2)*(p(k)-cg(1))+sh(3*(j-1)+3)*(q(k)-cg(2)))^2;
    end


     ht=sqrt(mk); 
     etaf(j,1)=ht*sqrt(L2f);
     
   
   % oscf=(mk/3)*((f(mp23)-Lf)^2 +(f(mp13)-Lf)^2+(f(mp12)-Lf)^2);
   eta1(j,1)=mk*sqrt(oscf);
   etasig(j,1)=ht*sqrt(oscsigma);
%    eta2(j,1)=ht*sqrt(mk/3*( (sh(cS+1)-ash)^2+(sh(cS+2)-ash)^2+(sh(cS+3)-ash)^2));
end

