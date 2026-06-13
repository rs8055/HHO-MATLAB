function uv=ue(z)
x=z(1);y=z(2);

% uv=sin(pi*x)*sin(pi*y);

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% r=sqrt(x^2+y^2);
% r0=0.7;
% if and(r>-0.7, r<0.7)
%     uv=0;
% else
%     uv=(r^2-(r0)^2)^2;
% end
% end
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%   uv=(x-x^2)*(y-y^2);
%   
%    uv=sin(pi*x)*sin(pi*y)+x+y;
% 
%    r=sqrt(x^2+y^2);
% if r>=1
% % 	uv=((r^2)/2)-log(r)-(1/2);
% uv=r^2/2-log(r)-1/2;
% else
% 	uv=0;
% end


%   r=sqrt((x-1.25)^2+(y+0.25)^2);
%  uv=(x-x^2)*(y-y^2)*atan(60*(r-1));

% [t,r]=cart2pol(x,y); if t<0, t=t+2*pi; end
% %r=sqrt(x^2+y^2);
% 
% v=(r^2*cos(t)^2-1); w=(r^2*sin(t)^2-1); 
% z=2/3;  
% 
% %   g=(1-cos(t))*(1+sin(t));
%  g=sin(2*t/3);
% 
% uv=v*w*r^z*g;
%%%%%%%%%%%%%%%%%%%%%%%%%%

% % % %%%%%%% L shaped %%%%%
r=sqrt(x^2+y^2);
t=cart2pol(x,y); if t<0, t=t+2*pi; end
% 
% % r0=2*(r-0.25);
% % 
% % if(r0<=0)
% %     yr= 1;
% % elseif and(r0>0, r0<1)
% %     yr= -6*r0^5 + 15*r0^4 - 10*r0^3 +1;
% % elseif (r0>=1)
% %     yr= 0;
% % end
% 
% %  uv=r^(2/3)*sin(2*t/3)*yr;
uv=r^(2/3)*sin(2*t/3)-(r^2)/4;