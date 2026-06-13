function A=Lambda_M1(elements,nrEdge)
Nt=size(elements,1);
dof=Nt+2*nrEdge;
A=sparse(Nt,dof);
for j=1:Nt
    
  A(j,j)=1;  
    
end