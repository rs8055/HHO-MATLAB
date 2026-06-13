function [LUGV,Load]=Lstiff(curCoords,mk,curGrad)
%%% Basis Functions are d1(2d1-1), d2(2d2-1), d3(2d3-1), 4d2d3, 4d3d1, 4d1d2
P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
cg=1/3*(P1+P2+P3); % center of gravity           
 mp23=1/2*(P3+P2); mp13=1/2*(P1+P3); mp12=1/2*(P1+P2);

L1=curGrad(1,:); % evalution of coefficient of Lambda1 
L2=curGrad(2,:); % evalution of coefficient of Lambda2 
L3=curGrad(3,:); % evalution of coefficient of Lambda3

b1=(8/3)*(L2*L2'+L3*L3'+L2*L3');
b2= (4/3)*(L1*L3'+L2*L3'+L3*L3'+2*L1*L2');
b3= (4/3)*(L3*L2'+L1*L2'+L2*L2'+2*L1*L3');
b4=(8/3)*(L1*L1'+L3*L3'+L1*L3');
b5=(4/3)*(L1*L2'+L1*L1'+L1*L3'+2*L2*L3');
b6=(8/3)*(L1*L1'+L2*L2'+L1*L2');

  LUGV=mk*[ L1*L1'     -L1*L2'/3     -L1*L3'/3      0        4*L1*L3'/3    4*L1*L2'/3 
           -L1*L2'/3    L2*L2'       -L2*L3'/3   4*L2*L3'/3      0         4*L2*L1'/3
           -L1*L3'/3   -L2*L3'/3      L3*L3'     4*L3*L2'/3  4*L3*L1'/3      0
              0        4*L2*L3'/3   4*L3*L2'/3     b1            b2          b3
           4*L1*L3'/3     0         4*L3*L1'/3     b2            b4          b5
           4*L1*L2'/3  4*L2*L1'/3       0          b3            b5          b6   ];
    
    
 
 Load(1,1)=(mk/60)*(3*f(P1)-3*f(cg));
 Load(2,1)=(mk/60)*(3*f(P2)-3*f(cg));
 Load(3,1)=(mk/60)*(3*f(P3)-3*f(cg));
 Load(4,1)=(mk/60)*(8*f(mp23)+12*f(cg));
 Load(5,1)=(mk/60)*(8*f(mp13)+12*f(cg));
 Load(6,1)=(mk/60)*(8*f(mp12)+12*f(cg));
 
 
 
 