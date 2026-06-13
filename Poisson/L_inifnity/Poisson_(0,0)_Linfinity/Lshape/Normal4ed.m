function [N1,N2,N3]=Normal4ed(curCoords)

P1=curCoords(1,:);    P2=curCoords(2,:);    P3=curCoords(3,:);

N1=[P3(2)-P2(2) P2(1)-P3(1)]/norm(P2-P3);  
N2=[P1(2)-P3(2) P3(1)-P1(1)]/norm(P3-P1);
N3=[P2(2)-P1(2) P1(1)-P2(1)]/norm(P1-P2);  
