%7th%
%derivate of the barrycentic coordinates store here%
function grad4e = getGrad4e(Coord,Elem,area4e)
nrElem=size(Elem,1);
for curElem = 1:nrElem,
	curNodes = Elem(curElem,:);
    curCoords = Coord(curNodes,:);
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    curarea=area4e(curElem);
    D=[1 P1(1) P1(2);1 P2(1) P2(2);1 P3(1) P3(2)];
    x=D\[1; 0; 0]; grad4e(1,:,curElem)=[x(2),x(3)];
    x=D\[0; 1; 0]; grad4e(2,:,curElem)=[x(2),x(3)];
    x=D\[0; 0; 1]; grad4e(3,:,curElem)=[x(2),x(3)];
end

% function grad4e = getGrad4e(c4n,n4e,area4e)
% 
% xCoord4e = reshape(c4n(n4e,1),[],3);
% yCoord4e = reshape(c4n(n4e,2),[],3);
% 
% grad4eY =  yCoord4e(:,[2,3,1]) - yCoord4e(:,[3,1,2]);
% grad4eX =  xCoord4e(:,[3,1,2]) - xCoord4e(:,[2,3,1]);
% 
% grad4e = zeros(2*size(grad4eY,1),size(grad4eY,2));
% grad4e(1:2:end,:) = grad4eY;
% grad4e(2:2:end,:) = grad4eX;
% 
% dummy = repmat(area4e',2,1);
% dummy = repmat(dummy(:),1,3);
% grad4e = grad4e./(2*dummy);
% 
% grad4e = reshape(grad4e',3,2,[]);
