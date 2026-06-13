function [sh]=Sigma(elements,area4e,A,b,uh)

nrElem=size(elements,1);
sh=zeros(nrElem,1);

for j=1:nrElem
    mk=area4e(j);
    sh(j)=(1/mk)*(b(j,1)-A(j,:)*uh);
end




% for j=1:nrElem
%     mk=area4e(j);
%     cU=(j-1)*6+[4:6];
%     cS=(j-1)*3+[1:3];
% sh(cS,1)=(3/mk)*(b(cU,1)-A(cU,:)*uh);
% end
