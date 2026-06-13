function A=Lambda_M1(elements,nrEdge)
Nt=size(elements,1);
dof=3*Nt+3*nrEdge;
A=sparse(Nt,dof);
for j=1:Nt
    
  A(j,3*(j-1)+1)=1;  
    
end