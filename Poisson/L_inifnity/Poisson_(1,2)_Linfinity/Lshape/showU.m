function showU(uh,u,nrElem,Elem,Coord)
subplot(1,2,1)
hold on
for curElem=1:nrElem,
    curNodes=Elem(curElem,:);
    curCoords=Coord(curNodes([1 2 3]),:);
    Cuh(1,[1 2 3])=uh(1,3*(curElem-1)+[1 2 3]);
    trisurf([1 2 3],curCoords(:,1),curCoords(:,2),uh(1,3*(curElem-1)+[1 2 3]),'facecolor','interp');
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
