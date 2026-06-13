function A=Lambda_M1(elements,ed2el)
Nt=size(elements,1);
ined=find(ed2el(:,4));
dof=Nt+2*size(ined,1);
A=sparse(Nt,dof);
for j=1:Nt
    
  A(j,j)=1;  
    
end