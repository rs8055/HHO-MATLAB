function [eta,etaEd]=apostRes2(uh,Elem,Coord,n2ed,ed2el)
%%L2 norm of uf-ut%%
nrElem=size(Elem,1);
nrEdges=size(ed2el,1);
etaEd=zeros(nrEdges,1);
eta=zeros(nrElem,1);
RR=zeros(nrElem,3);
% bded=find(~ed2el(:,4)); % Boundary Edges
% ined=find(ed2el(:,4)); % Interior Edges

for i=1:nrEdges
    Elem1=ed2el(i,3);
    Elem2=ed2el(i,4);   
    curNode1=ed2el(i,1);
    curNode2=ed2el(i,2);
    curCoord1 = Coord(curNode1,:);
    curCoord2 = Coord(curNode2,:);
    lg=norm(curCoord1-curCoord2);
%     mk1=area4e(Elem1);
    cU(1)=uh(Elem1,1);
    cU(3)=uh(nrElem+2*(i-1)+1,1);
    cU(4)=uh(nrElem+2*(i-1)+2,1);
    cU(5)=(1/2)*(cU(3)+cU(4));
    
    
                curNodes = Elem(Elem1,:);
                curCoords = Coord(curNodes,:);
                curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
                for cj=1:3
                   if curEdges(cj)==i
                       j1=cj;
                   end
                end


    if Elem2~=0
       
        cU(2)=uh(Elem2,1);
%         mk2=area4e(Elem2);
        
                
                
                adjNodes = Elem(Elem2,:);
                adjCoords = Coord(adjNodes,:);
                adjEdges = diag(n2ed(adjNodes([2 3 1 ]),adjNodes([3 1 2])));
                for aj=1:3
                    if adjEdges(aj)==i
                        j2=aj;
                    end
                end

                RR(Elem1,j1)=(1/6)*((cU(3)-cU(1))^2+4*(cU(5)-cU(1))^2+(cU(4)-cU(1))^2);
                RR(Elem2,j2)=(1/6)*((cU(3)-cU(2))^2+4*(cU(5)-cU(2))^2+(cU(4)-cU(2))^2);
                etaEd(i)=sqrt(RR(Elem1,j1)+RR(Elem2,j2));
                
    else
              RR(Elem1,j1)=(1/6)*((cU(3)-cU(1))^2+4*(cU(5)-cU(1))^2+(cU(4)-cU(1))^2);   
              etaEd(i)=sqrt(RR(Elem1,j1));
    end
end
for j=1:nrElem
    eta(j)=sqrt(sum(RR(j,:)));
end
