function [A,b]=stima3(elements,coordinates,grad4e,n2ed,ed2el,V1,K1)

nrElem=size(elements,1);
nrEdge=size(ed2el,1); %Number of Edges
Nd=size(coordinates,1); % Number of nodes
h=1/sqrt(Nd);
bded=find(~ed2el(:,4)); % Boundary Edges
ined=find(ed2el(:,4)); % Interior Edges
% Nd=size(elements,1);
dof=3*nrElem+2*size(ed2el,1);

A=sparse(dof,dof);

b=sparse(dof,1);

for j=1:nrEdge
    
    a1=ed2el(j,1);
    a2=ed2el(j,2);
    a3=ed2el(j,3);
    Q1=coordinates(a1,:);
    Q2=coordinates(a2,:);
    np12=(Q1+Q2)/2;
    lg=norm(coordinates(ed2el(j,1),:)-coordinates(ed2el(j,2),:));
    
    if ed2el(j,4)==0
        curNodes = elements(a3,:);
        curCoords=coordinates(curNodes,:);
        [N1,N2,N3]=Normal4ed(curCoords);
        N=[N1;N2;N3];
        curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
        curgrads=grad4e(:,:,a3);
        P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
        cg=1/3*(P1+P2+P3); % center of gravity           
        mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2);
        
        for k=1:3     
            if curEdges(k)==j
                a4=k;
            end
        end
        
        y=setdiff(curEdges,a4);
        
        for k=1:3
            if curEdges(k)==y(1)
                x(1)=k;
            end
            if curEdges(k)==y(2)
                x(2)=k;
            end
        end
        
        K=K1(:,:,a3);
        V=V1(:,:,a3);
        
        c1=[V(1,3+2*(a4-1)+1),V(2,3+2*(a4-1)+1),V(3,3+2*(a4-1)+1),V(4,3+2*(a4-1)+1),V(5,3+2*(a4-1)+1)]';
        c2=[V(1,3+2*(a4-1)+2),V(2,3+2*(a4-1)+2),V(3,3+2*(a4-1)+2),V(4,3+2*(a4-1)+2),V(5,3+2*(a4-1)+2)]';
        c3=[V(1,1),V(2,1),V(3,1),V(4,1),V(5,1)]';
        c4=[V(1,2),V(2,2),V(3,2),V(4,2),V(5,2)]';
        c5=[V(1,3),V(2,3),V(3,3),V(4,3),V(5,3)]';
        c6=[V(1,3+2*(x(1)-1)+1),V(2,3+2*(x(1)-1)+1),V(3,3+2*(x(1)-1)+1),V(4,3+2*(x(1)-1)+1),V(5,3+2*(x(1)-1)+1)]';
        c7=[V(1,3+2*(x(1)-1)+2),V(2,3+2*(x(1)-1)+2),V(3,3+2*(x(1)-1)+2),V(4,3+2*(x(1)-1)+2),V(5,3+2*(x(1)-1)+2)]';
        c8=[V(1,3+2*(x(2)-1)+1),V(2,3+2*(x(2)-1)+1),V(3,3+2*(x(2)-1)+1),V(4,3+2*(x(2)-1)+1),V(5,3+2*(x(2)-1)+1)]';
        c9=[V(1,3+2*(x(2)-1)+2),V(2,3+2*(x(2)-1)+2),V(3,3+2*(x(2)-1)+2),V(4,3+2*(x(2)-1)+2),V(5,3+2*(x(2)-1)+2)]';
        
        d1=lg*[N(a4,1)*(1/2) N(a4,2)*(1/2) N(a4,1)*(1/3)*((Q1(1)-cg(1))+2*(np12(1)-cg(1))) N(a4,2)*(1/3)*((Q1(2)-cg(2))+2*(np12(2)-cg(2))) N(a4,2)*(1/6)*((Q1(1)-cg(1))+2*(np12(1)-cg(1)))+N(a4,1)*(1/6)*((Q1(2)-cg(2))+2*(np12(2)-cg(2)))];
        d2=lg*[N(a4,1)*(1/2) N(a4,2)*(1/2) N(a4,1)*(1/3)*((Q2(1)-cg(1))+2*(np12(1)-cg(1))) N(a4,2)*(1/3)*((Q2(2)-cg(2))+2*(np12(2)-cg(2))) N(a4,2)*(1/6)*((Q2(1)-cg(1))+2*(np12(1)-cg(1)))+N(a4,1)*(1/6)*((Q2(2)-cg(2))+2*(np12(2)-cg(2)))];
        
        e1=lg*[N(a4,1)*ue(np12) N(a4,2)*ue(np12) N(a4,1)*(1/3)*((Q1(1)-cg(1))*ue(Q1)+4*ue(np12)*(np12(1)-cg(1))+(Q2(1)-cg(1))*ue(Q2)) N(a4,2)*(1/3)*((Q1(2)-cg(2))*ue(Q1)+4*ue(np12)*(np12(2)-cg(2))+(Q2(2)-cg(2))*ue(Q2)) N(a4,2)*(1/6)*((Q1(1)-cg(1))*ue(Q1)+4*ue(np12)*(np12(1)-cg(1))+(Q2(1)-cg(1))*ue(Q2))+N(a4,1)*(1/6)*((Q1(2)-cg(2))*ue(Q1)+4*ue(np12)*(np12(2)-cg(2))+(Q2(2)-cg(2))*ue(Q2))];
        
        
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        A(3*(a3-1)+1,3*nrElem+2*(j-1)+1)=A(3*(a3-1)+1,3*nrElem+2*(j-1)+1)+d1*K*c3;
        A(3*(a3-1)+1,3*nrElem+2*(j-1)+2)=A(3*(a3-1)+1,3*nrElem+2*(j-1)+2)+d2*K*c3;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        A(3*(a3-1)+2,3*nrElem+2*(j-1)+1)=A(3*(a3-1)+2,3*nrElem+2*(j-1)+1)+d1*K*c4;
        A(3*(a3-1)+2,3*nrElem+2*(j-1)+2)=A(3*(a3-1)+2,3*nrElem+2*(j-1)+2)+d2*K*c4;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%        
        A(3*(a3-1)+3,3*nrElem+2*(j-1)+1)=A(3*(a3-1)+3,3*nrElem+2*(j-1)+1)+d1*K*c5;
        A(3*(a3-1)+3,3*nrElem+2*(j-1)+2)=A(3*(a3-1)+3,3*nrElem+2*(j-1)+2)+d2*K*c5;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        A(3*nrElem+2*(y(1)-1)+1,3*nrElem+2*(j-1)+1)=A(3*nrElem+2*(y(1)-1)+1,3*nrElem+2*(j-1)+1)+d1*K*c6;
        A(3*nrElem+2*(y(1)-1)+1,3*nrElem+2*(j-1)+2)=A(3*nrElem+2*(y(1)-1)+1,3*nrElem+2*(j-1)+2)+d2*K*c6;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        A(3*nrElem+2*(y(1)-1)+2,3*nrElem+2*(j-1)+1)=A(3*nrElem+2*(y(1)-1)+2,3*nrElem+2*(j-1)+1)+d1*K*c7;
        A(3*nrElem+2*(y(1)-1)+2,3*nrElem+2*(j-1)+2)=A(3*nrElem+2*(y(1)-1)+2,3*nrElem+2*(j-1)+2)+d2*K*c7;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        A(3*nrElem+2*(y(2)-1)+1,3*nrElem+2*(j-1)+1)=A(3*nrElem+2*(y(2)-1)+1,3*nrElem+2*(j-1)+1)+d1*K*c8;
        A(3*nrElem+2*(y(2)-1)+1,3*nrElem+2*(j-1)+2)=A(3*nrElem+2*(y(2)-1)+1,3*nrElem+2*(j-1)+2)+d2*K*c8;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        A(3*nrElem+2*(y(2)-1)+2,3*nrElem+2*(j-1)+1)=A(3*nrElem+2*(y(2)-1)+2,3*nrElem+2*(j-1)+1)+d1*K*c9;
        A(3*nrElem+2*(y(2)-1)+2,3*nrElem+2*(j-1)+2)=A(3*nrElem+2*(y(2)-1)+2,3*nrElem+2*(j-1)+2)+d2*K*c9;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        A(3*nrElem+2*(j-1)+1,3*(a3-1)+1)=A(3*nrElem+2*(j-1)+1,3*(a3-1)+1)+d1*K*c3;
        A(3*nrElem+2*(j-1)+1,3*(a3-1)+2)=A(3*nrElem+2*(j-1)+1,3*(a3-1)+2)+d1*K*c4;
        A(3*nrElem+2*(j-1)+1,3*(a3-1)+3)=A(3*nrElem+2*(j-1)+1,3*(a3-1)+3)+d1*K*c5;
        A(3*nrElem+2*(j-1)+1,3*nrElem+2*(y(1)-1)+1)=A(3*nrElem+2*(j-1)+1,3*nrElem+2*(y(1)-1)+1)+d1*K*c6;
        A(3*nrElem+2*(j-1)+1,3*nrElem+2*(y(1)-1)+2)=A(3*nrElem+2*(j-1)+1,3*nrElem+2*(y(1)-1)+2)+d1*K*c7;
        A(3*nrElem+2*(j-1)+1,3*nrElem+2*(y(2)-1)+1)=A(3*nrElem+2*(j-1)+1,3*nrElem+2*(y(2)-1)+1)+d1*K*c8;
        A(3*nrElem+2*(j-1)+1,3*nrElem+2*(y(2)-1)+2)=A(3*nrElem+2*(j-1)+1,3*nrElem+2*(y(2)-1)+2)+d1*K*c9;
        A(3*nrElem+2*(j-1)+1,3*nrElem+2*(j-1)+1)=A(3*nrElem+2*(j-1)+1,3*nrElem+2*(j-1)+1)+d1*K*c1+d1*K*c1;
        A(3*nrElem+2*(j-1)+1,3*nrElem+2*(j-1)+2)=A(3*nrElem+2*(j-1)+1,3*nrElem+2*(j-1)+2)+d2*K*c1+d1*K*c2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        A(3*nrElem+2*(j-1)+2,3*(a3-1)+1)=A(3*nrElem+2*(j-1)+2,3*(a3-1)+1)+d2*K*c3;
        A(3*nrElem+2*(j-1)+2,3*(a3-1)+2)=A(3*nrElem+2*(j-1)+2,3*(a3-1)+2)+d2*K*c4;
        A(3*nrElem+2*(j-1)+2,3*(a3-1)+3)=A(3*nrElem+2*(j-1)+2,3*(a3-1)+3)+d2*K*c5;
        A(3*nrElem+2*(j-1)+2,3*nrElem+2*(y(1)-1)+1)=A(3*nrElem+2*(j-1)+2,3*nrElem+2*(y(1)-1)+1)+d2*K*c6;
        A(3*nrElem+2*(j-1)+2,3*nrElem+2*(y(1)-1)+2)=A(3*nrElem+2*(j-1)+2,3*nrElem+2*(y(1)-1)+2)+d2*K*c7;
        A(3*nrElem+2*(j-1)+2,3*nrElem+2*(y(2)-1)+1)=A(3*nrElem+2*(j-1)+2,3*nrElem+2*(y(2)-1)+1)+d2*K*c8;
        A(3*nrElem+2*(j-1)+2,3*nrElem+2*(y(2)-1)+2)=A(3*nrElem+2*(j-1)+2,3*nrElem+2*(y(2)-1)+2)+d2*K*c9;
        A(3*nrElem+2*(j-1)+2,3*nrElem+2*(j-1)+1)=A(3*nrElem+2*(j-1)+2,3*nrElem+2*(j-1)+1)+d2*K*c1+d1*K*c2;
        A(3*nrElem+2*(j-1)+2,3*nrElem+2*(j-1)+2)=A(3*nrElem+2*(j-1)+2,3*nrElem+2*(j-1)+2)+d2*K*c2+d2*K*c2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
        b(3*(a3-1)+1)=b(3*(a3-1)+1)+e1*K*c3;
        b(3*(a3-1)+2)=b(3*(a3-1)+2)+e1*K*c4;
        b(3*(a3-1)+3)=b(3*(a3-1)+3)+e1*K*c5;
        b(3*nrElem+2*(y(1)-1)+1)=b(3*nrElem+2*(y(1)-1)+1)+e1*K*c6;
        b(3*nrElem+2*(y(1)-1)+2)=b(3*nrElem+2*(y(1)-1)+2)+e1*K*c7;
        b(3*nrElem+2*(y(2)-1)+1)=b(3*nrElem+2*(y(2)-1)+1)+e1*K*c8;
        b(3*nrElem+2*(y(2)-1)+2)=b(3*nrElem+2*(y(2)-1)+2)+e1*K*c9;
        b(3*nrElem+2*(j-1)+1)=b(3*nrElem+2*(j-1)+1)+e1*K*c1;
        b(3*nrElem+2*(j-1)+2)=b(3*nrElem+2*(j-1)+2)+e1*K*c2;
        
%         if elements(a3,mod(a4,3)+1)==ed2el(j,1)
%         A(3*nrElem+2*(j-1)+1,3*nrElem+2*(j-1)+1)=d1*K*c1+d1*K*c1;
%         A(3*nrElem+2*(j-1)+2,3*nrElem+2*(j-1)+2)=d2*K*c2+d2*K*c2;
%         b(3*nrElem+2*(j-1)+1)=e1*K*c1;
%         b(3*nrElem+2*(j-1)+2)=e1*K*c2;
%         else
%         A(3*nrElem+2*(j-1)+1,3*nrElem+2*(j-1)+1)=d2*K*c2+d2*K*c2;
%         A(3*nrElem+2*(j-1)+2,3*nrElem+2*(j-1)+2)=d1*K*c1+d1*K*c1;
%         b(3*nrElem+2*(j-1)+1)=e1*K*c2;
%         b(3*nrElem+2*(j-1)+2)=e1*K*c1;
%         end
        

        
        
    end
    
end