%6th%
%%%%%Area of the triangle/Element%%%%%
%%%This file contains area of each element, element wise in a coloumn%%%
function area4e = getArea4e(c4n,n4e) %c4n are coordinates, n4e are elements

xCoord4e = reshape(c4n(n4e,1),[],3); %will create a matrix having 3 coloumns whose entries will be from 1st coloumn of c4n(n4e,1))
yCoord4e = reshape(c4n(n4e,2),[],3);

area4e = 1/2 * ( (xCoord4e(:,2)-xCoord4e(:,1)).*(yCoord4e(:,3)-yCoord4e(:,1))...
		- (yCoord4e(:,2)-yCoord4e(:,1)).*(xCoord4e(:,3)-xCoord4e(:,1))); 