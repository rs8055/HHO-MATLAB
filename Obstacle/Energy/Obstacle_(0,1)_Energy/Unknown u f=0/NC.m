function [A,L]=NC(Coord,Elem,n2ed,ed2el,area4e,grad4e)
nrElem=size(Elem,1);
nrEdge=size(ed2el,1);
A=sparse(nrEdge,nrEdge);
L=zeros(nrEdge,1);

for i=1:nrEdge
    Elem1=ed2el(i,3);
    Elem2=ed2el(i,4);   
    cG=grad4e(:,:,Elem1);  L1=cG(1,:); L2=cG(2,:); L3=cG(3,:);  
    curNodes = Elem(Elem1,:);
    curCoords = Coord(curNodes,:);
    curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
    P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
    mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
    mk1=area4e(Elem1); 
    
    b1=(L2+L3-L1);
    b2=(L1+L3-L2);
    b3=(L1+L2-L3);
    
    if i==curEdges(1)
        A(i,curEdges(1))=A(i,curEdges(1))+mk1*b1*b1';
        A(i,curEdges(2))=A(i,curEdges(2))+mk1*b2*b1';
        A(i,curEdges(3))=A(i,curEdges(3))+mk1*b3*b1';
        L(i,1)=L(i,1)+(mk1/3)*f(mp23);
    elseif i==curEdges(2)
        A(i,curEdges(1))=A(i,curEdges(1))+mk1*b1*b2';
        A(i,curEdges(2))=A(i,curEdges(2))+mk1*b2*b2';
        A(i,curEdges(3))=A(i,curEdges(3))+mk1*b3*b2'; 
        L(i,1)=L(i,1)+(mk1/3)*f(mp13);
    else
        A(i,curEdges(1))=A(i,curEdges(1))+mk1*b1*b3';
        A(i,curEdges(2))=A(i,curEdges(2))+mk1*b2*b3';
        A(i,curEdges(3))=A(i,curEdges(3))+mk1*b3*b3';
        L(i,1)=L(i,1)+(mk1/3)*f(mp12);
    end
    
    if Elem2~=0
        aG=grad4e(:,:,Elem2);  A1=aG(1,:); A2=aG(2,:); A3=aG(3,:);  
        adjNodes = Elem(Elem2,:);
        adjCoords = Coord(adjNodes,:);
        adjEdges = diag(n2ed(adjNodes([2 3 1 ]),adjNodes([3 1 2])));
        mk2=area4e(Elem2); 
        Q1=adjCoords(1,:); Q2=adjCoords(2,:); Q3=adjCoords(3,:);
        np23=1/2*(Q2+Q3);  np13=1/2*(Q1+Q3);   np12=1/2*(Q1+Q2); % midpoints of edges
        
        d1=A2+A3-A1;
        d2=A1+A3-A2;
        d3=A1+A2-A3;
        
        if i==adjEdges(1)
            A(i,adjEdges(1))=A(i,adjEdges(1))+mk2*d1*d1';
            A(i,adjEdges(2))=A(i,adjEdges(2))+mk2*d2*d1';
            A(i,adjEdges(3))=A(i,adjEdges(3))+mk2*d3*d1';
            L(i,1)=L(i,1)+(mk2/3)*f(np23);
        elseif i==adjEdges(2)
            A(i,adjEdges(1))=A(i,adjEdges(1))+mk2*d1*d2';
            A(i,adjEdges(2))=A(i,adjEdges(2))+mk2*d2*d2';
            A(i,adjEdges(3))=A(i,adjEdges(3))+mk2*d3*d2';
            L(i,1)=L(i,1)+(mk2/3)*f(np13);         
        else
            A(i,adjEdges(1))=A(i,adjEdges(1))+mk2*d1*d3';
            A(i,adjEdges(2))=A(i,adjEdges(2))+mk2*d2*d3';
            A(i,adjEdges(3))=A(i,adjEdges(3))+mk2*d3*d3';
            L(i,1)=L(i,1)+(mk2/3)*f(np12);           
        end        
    end

end

end