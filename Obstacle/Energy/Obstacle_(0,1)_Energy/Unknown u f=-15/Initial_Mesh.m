function [coordinate,element,dirichlet,neumann]=Initial_Mesh(N) 

%element=[5 1 2;5 3 1;5 4 3;5 2 4];
%  element=[1 2 5;3 1 5;4 3 5;2 4 5];
%   coordinate=[-1.5 -1.5;1.5, -1.5;-1.5 1.5;1.5 1.5;0 0];
 % coordinate=[0 0; 1 0; 0 1 ;1 1;1/2 1/2];
 coordinate=[0 0; 0 -1; -2 -1; -2 0; -2 1; 0 1; 2 1; 2 0; 2 -1];
%  element=[4 2 1;2 4 3;1 5 4;5 1 6;8 6 1;6 8 7;1 9 8;9 1 2];
element=[1 4 2;3 2 4;4 1 5; 6 5 1;1 8 6;7 6 8;8 1 9;2 9 1];
%dirichlet=[1 2;2 4;4 3;3 1];
dirichlet=[2 3;3 4; 4 5; 5 6; 6 7; 7 8; 8 9; 9 2];
neumann=[];

% % % % % % %%%%%%% L shaped domain%%%%
% coordinate=[0 0;0 -2;-2 -2;-2 0;-2 2;0 2;2 2;2 0];
% %  element=[1 4 2 ;3 2 4 ;4 1 5 ;6 5 1 ;1 8 6 ;7 6 8 ];
%  element=[ 4 2 1 ; 2 4 3; 1 5 4; 5 1 6; 8 6 1; 6 8 7];
% dirichlet=[1 8;8 7;7 6;6 5;5 4;4 3;3 2;2 1];
% neumann=[];


%  if N==1
% % Unitsquare
%  element=[1 2 5;3 1 5;4 3 5;2 4 5];
%  coordinate=[0 0;1 0;0 1;1 1;1/2 1/2];
%  neumann=[1 2;2 4;4 3;3 1];
%  dirichlet=[];
% elseif N==2
% % Lshaped
% coordinate=[0 0;0 -1;-1 -1;-1 0;-1 1;0 1;1 1;1 0];
% 
% element=[4 2 1;2 4 3;1 5 4;5 1 6;8 6 1;6 8 7];
% 
% neumann=[1 8;8 7;7 6;6 5;5 4;4 3;3 2;2 1];
% 
% dirichlet=[];
% 
% elseif N==3 
%  % vedge
%  element=[1 2 5;3 1 5;4 3 5];
%  coordinate=[0 0;1 0;0 1;1 1;1/2 1/2];
%  neumann=[1 2;2 5;5 4;4 3;3 1];
%  dirichlet=[];    
% elseif N==4
%   % Hexagon
%  element=[1 2 5;3 1 5;4 3 5;2 4 5;4 2 6;1 3 7];
%  coordinate=[0 0;1 0;0 1;1 1;1/2 1/2;3/2 1/2;-1/2 1/2];
%  neumann=[1 2;2 6;6 4;4 3;3 7;7 1];
%  dirichlet=[];  
% elseif N==5 
% % Pentagon
%  element=[1 2 5;3 1 5;4 3 5;2 4 5;4 2 6];
%  coordinate=[0 0;1 0;0 1;1 1;1/2 1/2;3/2 1/2];
%  neumann=[1 2;2 6;6 4;4 3;3 1;];
%  dirichlet=[];
% else
%  % crack 
%  ep=0.0;
%  element=[1 2 5;3 1 5;4 3 5;4 5 7;5 2 6];
%  coordinate=[0 0;1 0;0 1;1 1;1/2 1/2;1 1/2-ep;1 1/2+ep];
%  neumann=[1 2;2 6;6 5;5 7;7 4;4 3;3 1];
%  dirichlet=[];       
% end
% 
% dirichlet=neumann;
% 
% neumann=[];
% 

% N=N-1;

% x=linspace(0,1,N+1);
% % no of mesh points are equal along x and y directions
% y=x;
% 
% % Global node numbering for each triangle
% for j=1:N,
%     for i=1:N,
%         k=2*N*(j-1)+(2*i-1);
%         element(k,:)=[(N+1)*(j-1)+i,(N+1)*(j-1)+i+1,(N+1)*j+i];
%         k=2*N*(j-1)+(2*i);
%         element(k,:)=[(N+1)*j+i+1,(N+1)*j+i,(N+1)*(j-1)+i+1];
%     end
% end
% % coordinates of the nodes of the triangulation are generated
% for j=1:N+1,
%     for i=1:N+1, 
%        k=(N+1)*(j-1)+i;
%         coordinate(k,:)=[x(i),y(j)];
%     end
% end
% 
% % supplying the data for (neumann) boundary nodes
% 
% for i=1:N,
%     neumann(i,:)=[i,i+1];
%     neumann((N+1)+i-1,:)=[(N+1)*i,(N+1)*(i+1)];    
%     neumann(3*N+1-i,:)=[(N+1)*N+i+1,(N+1)*N+i];
%     neumann(4*N+1-i,:)=[(N+1)*i+1,(N+1)*(i-1)+1]; 
% end

% dirichlet=neumann;
% 
% neumann=[]


% Elements with other counting
% for j=1:N,
%     for i=1:N,
%         k=2*N*(j-1)+(2*i-1);
%         element(k,:)=[(N+1)*(j-1)+i, (N+1)*(j-1)+i+1,(N+1)*j+i+1];
%         k=2*N*(j-1)+(2*i);
%         element(k,:)=[(N+1)*j+i+1, (N+1)*j+i,(N+1)*(j-1)+i];
%     end
% end
