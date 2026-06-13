function [u1,uv1]=u_nodesCR(uh,coordinates, elements, n2ed);
 Nd=size(coordinates,1); % Number of nodes
u1=zeros(Nd,1);
uv1=zeros(Nd,1);
% u2=zeros(Nd,1);
% uv2=zeros(Nd,1);
 for k=1:Nd
     uv=ue(coordinates(k,:));
     u1(k)=uv;
%      u2(k)=uv(2);
 end
 
 for j=1:size(elements,1)
     
    curNodes=elements(j,:);
    curEdges(1,[1 2 3]) = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
%     curEdges=2*curEdges-1;
    Cuh=uh([curEdges],1);
     uv1(elements(j,:),1)=[-Cuh(1)+Cuh(2)+Cuh(3); Cuh(1)-Cuh(2)+Cuh(3); Cuh(1)+Cuh(2)-Cuh(3) ];
     
 end
%   for j=1:size(elements,1)
%      
%     curNodes=elements(j,:);
%     curEdges(1,[1 2 3]) = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
%     curEdges=2*curEdges;
%     Cuh=uh([curEdges],1);
%      uv2(elements(j,:),1)=[-Cuh(1)+Cuh(2)+Cuh(3); Cuh(1)-Cuh(2)+Cuh(3); Cuh(1)+Cuh(2)-Cuh(3) ];
%      
%   end
 %%%%%%%% On the odd components of column vector uh ,we are taking first
 %%%%%%%% components of uh and on the even ones we are taking second
 %%%%%%%% components