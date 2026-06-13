function [uxv,uyv]=uxe(z)
x=z(1); y=z(2);


% uxv=pi*cos(pi*x)*sin(pi*y);
% uyv=pi*sin(pi*x)*cos(pi*y);
% uxv=(1-2*x)*(y-y^2);
% uyv=(1-2*y)*(x-x^2);
% 
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% r=sqrt(x^2+y^2);
% r0=0.7;
% if and(r>-r0,r<-r0)
%     uxv=0;
%     uyv=0;
% else
%     uxv=4*x*(r^2-(r0)^2);
%     uyv=4*y*(r^2-(r0)^2);
% end
% end
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% r=sqrt(x^2+y^2);
% if r>=1
% 	uxv=x*(1-(1/(r^2)));
% 	uyv=y*(1-(1/(r^2)));
% else
% 	uxv=0;
% 	uyv=0;
% end

% uxv=(1-2*x)*(y-y^2)*atan(15*(16*x^2-40*x+26+16*y^2+8*y)^(1/2)-60)+15/2*(x-x^2)*(y-y^2)/(16*x^2-40*x+26+16*y^2+8*y)^(1/2)*...
%     (32*x-40)/(1+(15*(16*x^2-40*x+26+16*y^2+8*y)^(1/2)-60)^2);
% uyv=(x-x^2)*(1-2*y)*atan(15*(16*x^2-40*x+26+16*y^2+8*y)^(1/2)-60)+15/2*(x-x^2)*(y-y^2)/(16*x^2-40*x+26+16*y^2+8*y)^(1/2)*...
%      (32*y+8)/(1+(15*(16*x^2-40*x+26+16*y^2+8*y)^(1/2)-60)^2);

% [t,r]=cart2pol(x,y); if t<0, t=t+2*pi; end
% %r=sqrt(x^2+y^2);
% 
% 
%   v=(r^2*cos(t)^2-1); v_r=2*r*cos(t)^2;  v_t=-r^2*sin(2*t);
%   w=(r^2*sin(t)^2-1); w_r=2*r*sin(t)^2;  w_t=r^2*sin(2*t); 
%   % v=1; v_r=0; v_t=0; w=1; w_r=0; w_t=0;
%    
%   z=2/3; 
%    
% %   g=(1-cos(t))*(1+sin(t));
% %   g_t=(1-cos(t))*cos(t)+sin(t)*(1+sin(t));
% 
%    g=sin(2*t/3);
%    g_t=cos(2*t/3)*2/3;
%    
%    u_r=v_r*w*r^z*g+v*w_r*r^z*g+v*w*z*r^(z-1)*g;
%    u_t=v_t*w*r^z*g+v*w_t*r^z*g+v*w*r^z*g_t;
%    
%    uxv=cos(t)*u_r-sin(t)/r*u_t;
%    uyv=sin(t)*u_r+cos(t)/r*u_t;
% 
% % % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
r=sqrt(x^2+y^2);
t=cart2pol(x,y); if t<0, t=t+2*pi; end

% r0=2*(r-0.25);
% 
% if(r0<0)
%     yr= 1;
% elseif and(r0>=0, r0<1)
%     yr= -6* r0^5 +15* r0^4 -10* r0^3 +1;
% elseif (r0>=1)
%     yr= 0;
% end
% 
% if and(r0>=0, r0<1)
%     yr1= 60*(-r0^4 +2* r0^3 -r0^2 );
% else
%     yr1= 0;
% end
% 
% % ur= r^(-1/3)*sin(2*t/3)*yr1 + yr*(2/3)*r^(-4/3)*sin(2*t/3) ;
% % uxv=x*(r^(-1/3)*sin(2*t/3)*yr1 + yr*(2/3)*r^(-4/3)*sin(2*t/3) );
% % uyv=y*(r^(-1/3)*sin(2*t/3)*yr1 + yr*(2/3)*r^(-4/3)*sin(2*t/3) );
% 
% u_t=(2/3)*r^(2/3)*cos(2*t/3)*yr;
% 
% if (r~=0)
% uxv=x*(r^(-1/3)*sin(2*t/3)*yr1 + yr*(2/3)*r^(-4/3)*sin(2*t/3) )-(sin(t)/r)*u_t;
% uyv=y*(r^(-1/3)*sin(2*t/3)*yr1 + yr*(2/3)*r^(-4/3)*sin(2*t/3) )+(cos(t)/r)*u_t;
% else
% uxv=0;
% uyv=0;
% end
%%%%%%%%%%%%%%Lshape%%%%%%%%%%%
u_t=(2/3)*r^(2/3)*cos(2*t/3);
if (r~=0)
uxv=x*((2/3)*r^(-4/3)*sin(2*t/3) )-(sin(t)/r)*u_t-x/2;
uyv=y*((2/3)*r^(-4/3)*sin(2*t/3) )+(cos(t)/r)*u_t-y/2;
else
    uxv=0;
    uyv=0;
end
%    
