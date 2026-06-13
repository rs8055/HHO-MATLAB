function [coordinate,element]=TriMesh(N) 
%    x=linspace(0,1,N+1);
     x=linspace(-1.5,1.5,N+1);
y=x;
for j=1:N,
    for i=1:N,
        k=2*N*(j-1)+(2*i-1);
        element(k,:)=[(N+1)*(j-1)+i,(N+1)*(j-1)+i+1,(N+1)*j+i];
        k=2*N*(j-1)+(2*i);
        element(k,:)=[(N+1)*j+i+1,(N+1)*j+i,(N+1)*(j-1)+i+1];
    end
end
for j=1:N+1,
    for i=1:N+1, 
       k=(N+1)*(j-1)+i;
        coordinate(k,:)=[x(i),y(j)];
    end
end
% for i=1:N,
%     dirichlet(i,:)=[i,i+1];
%     dirichlet((N+1)+i-1,:)=[(N+1)*i,(N+1)*(i+1)];    
%     dirichlet(3*N+1-i,:)=[(N+1)*N+i+1,(N+1)*N+i];
%     dirichlet(4*N+1-i,:)=[(N+1)*i+1,(N+1)*(i-1)+1]; 
% end



