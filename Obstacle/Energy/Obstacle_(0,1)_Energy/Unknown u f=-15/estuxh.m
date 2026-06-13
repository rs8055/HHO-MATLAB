function [uxh,uyh]=estuxh(Z,elements,grad4e,coordinates,n2ed)

Nd=size(coordinates,1);

   for i=1:size(elements,1),
       curNodes = elements(i,:);
       curCoords = coordinates(curNodes,:);  
       P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);       
       curGrads=grad4e(:,:,i);
       L1=curGrads(1,:);  L2=curGrads(2,:);  L3=curGrads(3,:);
       cU=(i-1)*6;
       cx=Z((i-1)*6+[1:6],1); 
       
       uxh(1,cU+1)=3*cx(1)*L1(1)-cx(2)*L2(1)-cx(3)*L3(1)+4*cx(5)*L3(1)+4*cx(6)*L2(1);   
       uxh(1,cU+2)=-cx(1)*L1(1)+3*cx(2)*L2(1)-cx(3)*L3(1)+4*cx(4)*L3(1)+4*cx(6)*L1(1);          
       uxh(1,cU+3)=-cx(1)*L1(1)-cx(2)*L2(1)+3*cx(3)*L3(1)+4*cx(4)*L2(1)+4*cx(5)*L1(1);          
       uxh(1,cU+4)=-cx(1)*L1(1)+cx(2)*L2(1)+cx(3)*L3(1)+cx(4)*4*(L2(1)/2+L3(1)/2)+cx(5)*4*L1(1)/2+cx(6)*4*L1(1)/2; 
       uxh(1,cU+5)=cx(1)*L1(1)-cx(2)*L2(1)+cx(3)*L3(1)+cx(5)*4*(L1(1)/2+L3(1)/2)+cx(4)*4*L2(1)/2+cx(6)*4*L2(1)/2;
       uxh(1,cU+6)=cx(1)*L1(1)+cx(2)*L2(1)-cx(3)*L3(1)+cx(6)*4*(L2(1)/2+L1(1)/2)+cx(5)*4*L3(1)/2+cx(4)*4*L3(1)/2;
       
       uyh(1,cU+1)=3*cx(1)*L1(2)-cx(2)*L2(2)-cx(3)*L3(2)+4*cx(5)*L3(2)+4*cx(6)*L2(2);    
       uyh(1,cU+2)=-cx(1)*L1(2)+3*cx(2)*L2(2)-cx(3)*L3(2)+4*cx(4)*L3(2)+4*cx(6)*L1(2);    
       uyh(1,cU+3)=-cx(1)*L1(2)-cx(2)*L2(2)+3*cx(3)*L3(2)+4*cx(4)*L2(2)+4*cx(5)*L1(2);   
       uyh(1,cU+4)=-cx(1)*L1(2)+cx(2)*L2(2)+cx(3)*L3(2)+cx(4)*4*(L2(2)/2+L3(2)/2)+cx(5)*4*L1(2)/2+cx(6)*4*L1(2)/2;
       uyh(1,cU+5)=cx(1)*L1(2)-cx(2)*L2(2)+cx(3)*L3(2)+cx(5)*4*(L1(2)/2+L3(2)/2)+cx(4)*4*L2(2)/2+cx(6)*4*L2(2)/2;
       uyh(1,cU+6)=cx(1)*L1(2)+cx(2)*L2(2)-cx(3)*L3(2)+cx(6)*4*(L2(2)/2+L1(2)/2)+cx(5)*4*L3(2)/2+cx(4)*4*L3(2)/2;
   end

