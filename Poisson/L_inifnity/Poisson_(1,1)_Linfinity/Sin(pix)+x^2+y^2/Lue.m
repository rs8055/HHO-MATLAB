function Lu=Lue(z)
x=z(1); y=z(2);


r=sqrt(x^2+y^2);
if r>=1
	uxx=(1-1/(r^2))+2*(x^2)/(r^4);
	uyy=(1-1/(r^2))+2*(y^2)/(r^4);
else
	uxx=0;
	uyy=0;
end

Lu=uxx+uyy;