function [sh]=Sigma(elements,coordinates,area4e,A,b,uh)

nrElem=size(elements,1);
sh=zeros(nrElem,1);

for j=1:nrElem
    % curNodes = elements(j,:);
    % curCoords=coordinates(curNodes,:);
    mk=area4e(j);
    % P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    % cg=1/3*(P1+P2+P3); % center of gravity           
    % mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2);
    % cU1=(b(3*(j-1)+1,1)-A(3*(j-1)+1,:)*uh);
    % cU2=(b(3*(j-1)+2,1)-A(3*(j-1)+2,:)*uh);
    % cU3=(b(3*(j-1)+3,1)-A(3*(j-1)+3,:)*uh);
    % d13=(mk/3)*((mp12(1)-cg(1))^2+(mp23(1)-cg(1))^2+(mp13(1)-cg(1))^2);
    % d14=(mk/3)*((mp12(2)-cg(2))^2+(mp23(2)-cg(2))^2+(mp13(2)-cg(2))^2);
    % d15=(mk/3)*((mp12(1)-cg(1))*(mp12(2)-cg(2))+(mp23(1)-cg(1))*(mp23(2)-cg(2))+(mp13(1)-cg(1))*(mp13(2)-cg(2)));
    % R1=[mk 0 0
    %     0 d13 d15
    %     0 d15 d14 ];
    % R=R1\[cU1;cU2;cU3];
    % sh(3*(j-1)+1)=R(1);
    % sh(3*(j-1)+2)=R(2);
    % sh(3*(j-1)+3)=R(3);
    sh(j)=(1/mk)*(b(3*(j-1)+1,1)-A(3*(j-1)+1,:)*uh);
end




% for j=1:nrElem
%     mk=area4e(j);
%     cU=(j-1)*6+[4:6];
%     cS=(j-1)*3+[1:3];
% sh(cS,1)=(3/mk)*(b(cU,1)-A(cU,:)*uh);
% end
