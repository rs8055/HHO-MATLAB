function [eta1,etaEd1]=apostRes4(uh,Elem,Coord,n2ed,ed2el,C0,u,grad4e)
    
nrElem=size(Elem,1);  
    nrEdges=size(ed2el,1);

    etaEd1=zeros(nrEdges,1);%jump of uxh across edges
    RR1=zeros(nrElem,3);%jump of uxh across all the edges of an element
    eta1=zeros(nrElem,1);%max of jump of uxh across all the edges of an element
   
   for i=1:nrEdges,
       Elem1=ed2el(i,3);
       Elem2=ed2el(i,4);
          curNodes = Elem(Elem1,:);
          curCoords = Coord(curNodes,:);
          [N1,N2,N3]=Normal4ed(curCoords);
          N=[N1;N2;N3];
          curEdges = diag(n2ed(curNodes([2 3 1 ]),curNodes([3 1 2])));
          curGrads=grad4e(:,:,Elem1);
          L1=curGrads(1,:);  L2=curGrads(2,:);  L3=curGrads(3,:);
          z1=uh(curEdges(1));
          z2=uh(curEdges(2));
          z3=uh(curEdges(3));
          zP1=-z1+z2+z3;
          zP2=z1-z2+z3;
          zP3=z1+z2-z3;
          uxh_e1=-2*(z1*L1(1)+z2*L2(1)+z3*L3(1));
          uyh_e1=-2*(z1*L1(2)+z2*L2(2)+z3*L3(2));
          P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
          mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
           lg=norm(Coord(ed2el(i,1),:)-Coord(ed2el(i,2),:));
          for cj=1:3
              if curEdges(cj)==i,
                 Normal_ed=N(cj,:);
                 j1=cj;
              end
          end
          
          if j1==1
             uh_e1=uh(i); uh_e1a=zP2; uh_e1b=zP3;
             u_e1= u(i); u_e1a=ue(P2); u_e1b=ue(P3);
          elseif j1==2
             uh_e1=uh(i); uh_e1a=zP3; uh_e1b=zP1;
             u_e1= u(i); u_e1a=ue(P3); u_e1b=ue(P1);
          else
             uh_e1=uh(i); uh_e1a=zP1; uh_e1b=zP2;
             u_e1= u(i); u_e1a=ue(P1); u_e1b=ue(P2);
          end
          
          if Elem2~=0          
          adjNodes = Elem(Elem2,:);
          adjCoords = Coord(adjNodes,:);
          adjEdges = diag(n2ed(adjNodes([2 3 1 ]),adjNodes([3 1 2])));
          adjGrads=grad4e(:,:,Elem2);
          X1=adjGrads(1,:);  X2=adjGrads(2,:);  X3=adjGrads(3,:);
          Q1=adjCoords(1,:); Q2=adjCoords(2,:); Q3=adjCoords(3,:);
          np23=1/2*(Q2+Q3);  np13=1/2*(Q1+Q3);   np12=1/2*(Q1+Q2); % midpoints of edges
          v1=uh(adjEdges(1));
          v2=uh(adjEdges(2));
          v3=uh(adjEdges(3));
          uxh_e2=-2*(v1*X1(1)+v2*X2(1)+v3*X3(1));
          uyh_e2=-2*(v1*X1(2)+v2*X2(2)+v3*X3(2));
          vP1=-v1+v2+v3;
          vP2=v1-v2+v3;
          vP3=v1+v2-v3;
          for aj=1:3
              if adjEdges(aj)==i,
                 j2=aj;
              end
          end
          
           if j2==1
             uh_e2=uh(i); uh_e2a=vP3; uh_e2b=vP2;
%              uxh_e2=uxh(1,aU+4); uxh_e2a=uxh(1,aU+3); uxh_e2b=uxh(1,aU+2);
%              uyh_e2=uyh(1,aU+4); uyh_e2a=uyh(1,aU+3); uyh_e2b=uyh(1,aU+2);
          elseif j2==2
             uh_e2=uh(i); uh_e2a=vP1; uh_e2b=vP3;
%              uxh_e2=uxh(1,aU+5); uxh_e2a=uxh(1,aU+1); uxh_e2b=uxh(1,aU+3);
%              uyh_e2=uyh(1,aU+5); uyh_e2a=uyh(1,aU+1); uyh_e2b=uyh(1,aU+3);
          else
             uh_e2=uh(i); uh_e2a=vP2; uh_e2b=vP1;
%              uxh_e2=uxh(1,aU+6); uxh_e2a=uxh(1,aU+2); uxh_e2b=uxh(1,aU+1);
%              uyh_e2=uyh(1,aU+6); uyh_e2a=uyh(1,aU+2); uyh_e2b=uyh(1,aU+1);
           end
           
%            m=[abs(uh_e1a-uh_e2a),abs(uh_e1b-uh_e2b),abs(uh_e1-uh_e2)];
           m=[abs([uxh_e1-uxh_e2, uyh_e1-uyh_e2]*Normal_ed')];
          Jum=C0*lg*max((m));
%           Jum_grad=C0*lg*max((m1));

      RR1(Elem1,j1)=Jum;
      RR1(Elem2,j2)=Jum;
%        RR2(Elem1,j1)=Jum_grad;
%       RR2(Elem2,j2)=Jum_grad;
     etaEd1(i)=(Jum);
%      etaEd2(i)=(Jum_grad);          
%                P1=curCoords(1,:); P2=curCoords(2,:); P3=curCoords(3,:);
%                mp23=1/2*(P2+P3);  mp13=1/2*(P1+P3);   mp12=1/2*(P1+P2); % midpoints of edges
%           for cj=1:3
%               if curEdges(cj)==i,
%                   Normal_ed=N(cj,:);
%                   j1=cj;
%               end
%           end
%            if j1==1
%              uh_e1=uh(cU+4); uh_e1a=uh(cU+2); uh_e1b=uh(cU+3);
%             u_e1a= ue(P2); u_e1b=ue(P3); u_e1=ue(mp23);
%           elseif j1==2
%              uh_e1=uh(cU+5); uh_e1a=uh(cU+3); uh_e1b=uh(cU+1);
%              u_e1a= ue(P3);  u_e1b= ue(P1); u_e1=ue(mp13);
%           else
%              uh_e1=uh(cU+6); uh_e1a=uh(cU+1); uh_e1b=uh(cU+2);
%              u_e1a= ue(P1);  u_e1b= ue(P2);u_e1=ue(mp12);
%            end
%            
%            Jum= C0*max(([abs(uh_e1a-u_e1a),abs(uh_e1b-u_e1b),abs(uh_e1-u_e1)]))    ;
% 
%         etaEd1(i)=(Jum);
%        
%         RR1(Elem1,j1)=Jum;
        
       end
   end
   
   for j=1:nrElem,
       eta1(j,1)=max(RR1(j,:));
%        eta2(j,1)=max(RR2(j,:));
   end
 
   