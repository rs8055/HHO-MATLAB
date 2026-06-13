function showU1(vh,u,nrElem,Elem,Coord)
subplot(1,2,1)
hold on
for curElem=1:nrElem,
    curNodes=Elem(curElem,:);
    curCoords=Coord(curNodes([1 2 3]),:);
%     Cuh(1,[1 2 3])=vh(1,6*(curElem-1)+[1:6]);
    Elem1=10*(curElem-1)+[1:10];   
    
    cX=vh(Elem1);
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:); cg=(P1+P2+P3)/3;
%     mp12=1/2*(P1+P2); mp13=1/2*(P1+P3); mp23=1/2*(P3+P2);  cg=(P1+P2+P3)/3;    
    
  uh1=cX(1)+cX(2)*(1)*(P1(1)-cg(1))+cX(3)*(1)*(P1(2)-cg(2))+cX(4)*(1)*(P1(1)-cg(1))^2+cX(5)*(1)*(P1(2)-cg(2))^2+cX(6)*(1)*(P1(1)-cg(1))*(P1(2)-cg(2))+cX(7)*(P1(1)-cg(1))^3+cX(8)*(P1(1)-cg(1))^2*(P1(2)-cg(2))+cX(9)*(P1(1)-cg(1))*(P1(2)-cg(2))^2+cX(10)*(P1(2)-cg(2))^3;
  uh2=cX(1)+cX(2)*(1)*(P2(1)-cg(1))+cX(3)*(1)*(P2(2)-cg(2))+cX(4)*(1)*(P2(1)-cg(1))^2+cX(5)*(1)*(P2(2)-cg(2))^2+cX(6)*(1)*(P2(1)-cg(1))*(P2(2)-cg(2))+cX(7)*(P2(1)-cg(1))^3+cX(8)*(P2(1)-cg(1))^2*(P2(2)-cg(2))+cX(9)*(P2(1)-cg(1))*(P2(2)-cg(2))^2+cX(10)*(P2(2)-cg(2))^3;
  uh3=cX(1)+cX(2)*(1)*(P3(1)-cg(1))+cX(3)*(1)*(P3(2)-cg(2))+cX(4)*(1)*(P3(1)-cg(1))^2+cX(5)*(1)*(P3(2)-cg(2))^2+cX(6)*(1)*(P3(1)-cg(1))*(P3(2)-cg(2))+cX(7)*(P3(1)-cg(1))^3+cX(8)*(P3(1)-cg(1))^2*(P3(2)-cg(2))+cX(9)*(P3(1)-cg(1))*(P3(2)-cg(2))^2+cX(10)*(P3(2)-cg(2))^3;
  
  
    trisurf([1 2 3],curCoords(:,1),curCoords(:,2),[uh1 uh2 uh3],'facecolor','interp');
    title('u_{h}');
    view(-60,50);
    hold on;
end
subplot(1,2,2)
hold on
for curElem=1:nrElem,
    curNodes=Elem(curElem,:);
    curCoords=Coord(curNodes([1 2 3]),:);
    trisurf([1 2 3],curCoords(:,1),curCoords(:,2),u(1,3*(curElem-1)+[1 2 3]),'facecolor','interp');
    title('u');
    view(-60,50);
    hold on;
end
