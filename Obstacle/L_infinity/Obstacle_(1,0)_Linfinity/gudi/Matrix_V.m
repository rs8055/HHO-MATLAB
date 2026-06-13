function V1= Matrix_V(coordinates,elements,n2ed,ed2el,area4e)

nrElem=size(elements,1);
for j=1:nrElem

    curNodes = elements(j,:);
    curCoords=coordinates(curNodes,:);
    [N1,N2,N3]=Normal4ed(curCoords);
    N=[N1;N2;N3];
	curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));  
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    mp12=1/2*(P1+P2); mp13=1/2*(P1+P3); mp23=1/2*(P3+P2);  cg=(P1+P2+P3)/3;
    mk=area4e(j);

    lg1=norm(coordinates(ed2el(curEdges(1),1),:)-coordinates(ed2el(curEdges(1),2),:));
    lg2=norm(coordinates(ed2el(curEdges(2),1),:)-coordinates(ed2el(curEdges(2),2),:));
    lg3=norm(coordinates(ed2el(curEdges(3),1),:)-coordinates(ed2el(curEdges(3),2),:));
    
    V(1,1)=(-1)*(N1(1)*lg1+N2(1)*lg2+N3(1)*lg3);
    V(1,2)=mk-(N1(1)*lg1*(mp23(1)-cg(1))+N2(1)*lg2*(mp13(1)-cg(1))+N3(1)*lg3*(mp12(1)-cg(1)));
    V(1,3)=(-1)*(N1(1)*lg1*(mp23(2)-cg(2))+N2(1)*lg2*(mp13(2)-cg(2))+N3(1)*lg3*(mp12(2)-cg(2)));
    V(1,4)=N1(1)*lg1;
    V(1,5)=N2(1)*lg2;
    V(1,6)=N3(1)*lg3;
    
    V(2,1)=(-1)*(N1(2)*lg1+N2(2)*lg2+N3(2)*lg3);
    V(2,2)=(-1)*(N1(2)*lg1*(mp23(1)-cg(1))+N2(2)*lg2*(mp13(1)-cg(1))+N3(2)*lg3*(mp12(1)-cg(1)));
    V(2,3)=mk-(N1(2)*lg1*(mp23(2)-cg(2))+N2(2)*lg2*(mp13(2)-cg(2))+N3(2)*lg3*(mp12(2)-cg(2)));
    V(2,4)=N1(2)*lg1;
    V(2,5)=N2(2)*lg2;
    V(2,6)=N3(2)*lg3;
    
    V1(1,:,j)=V(1,[1:6]);
    V1(2,:,j)=V(2,[1:6]);
end
    