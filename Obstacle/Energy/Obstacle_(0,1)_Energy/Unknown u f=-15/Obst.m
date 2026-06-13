function uv=Obst(z)
x=z(1);y=z(2);
%  uv=(x-x^2)*(y-y^2);
r=sqrt(x^2+y^2);
uv=10-6*(x^2-1)^2-20*(r^2-x^2);
% uv=0;

end