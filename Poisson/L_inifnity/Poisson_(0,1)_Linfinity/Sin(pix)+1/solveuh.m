function [uh]=solveuh(elements,coordinates,ed2el,A,b)
area4e = getArea4e(coordinates,elements);
grad4e = getGrad4e(coordinates,elements,area4e);
nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
%   h(p)=1/N;
bded=find(~ed2el(:,4)); % Boundary Edges
ined=find(ed2el(:,4)); % Interior Edges
dof=nrElem+2*size(ined,1);
innd=sparse(2*size(ined,1),1); %interior nodes numbering with respect to vector u
for i=1:size(ined,1)
    innd(2*(i-1)+1)=nrElem+(2*(ined(i,1)-1))+1;
    innd(2*(i-1)+2)=nrElem+(2*(ined(i,1)-1))+2;
end

A1=A((1:nrElem),(1:nrElem));
I=eye(nrElem);
A2=A((1:nrElem),innd);
A3=A2';
A4=A(innd,innd);
b1=b(1:nrElem,1);

A5=A4-A3*(A1\I)*A2;
I1=eye(2*size(ined,1));
vh(innd,1)=-(A5\I1)*A3*(A1\I)*b1;
uh(1:nrElem,1)=(A1\I)*(b1);%-A2*uh(nrElem+[1:2*size(ined,1)]));
uh(nrElem+[1:2*size(ined,1)],1)=vh(innd,1);

end