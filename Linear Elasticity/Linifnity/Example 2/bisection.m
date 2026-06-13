% gridrefinement by bisection; implemented as by
% Kurt Keilhofer, V. 24.08.01

function [coordinates,elements,Dirichlet,Neumann,contact]=...
         bisection(coordinates,elements,Dirichlet,Neumann,contact,VE)

% compute neighboring structure
neighbor_struct = sparse(size(coordinates,1), size(coordinates,1));
for j = 1:size(elements,1)
  neighbor_struct(elements(j,1),elements(j,2)) = j;
  neighbor_struct(elements(j,2),elements(j,3)) = j ;
  neighbor_struct(elements(j,3),elements(j,1)) = j ;
end

bound_struct = zeros(size(coordinates,1), 3);
for j = 1:size(Dirichlet,1)
  bound_struct(Dirichlet(j,1),1) = j;
end
  for j = 1:size(Neumann,1)
    bound_struct(Neumann(j,1),2) = j;
  end
  for j = 1:size(contact,1)
    bound_struct(contact(j,1),3) = j;
  end
 
     
while and(size(VE,1)>0, length(VE)>0)  % more to refine ?
  actIndex = VE(length(VE));

  VEloc = actIndex;
  actElem = elements(actIndex,:);
  % compute local refinement list VEloc 
  finished = 0;
  while (~finished)
    % search neighbor
    neighbor =  neighbor_struct(actElem(2), actElem(1));
    if neighbor > 0
      VEloc = [VEloc; neighbor];
      if elements(neighbor,1) == actElem(2) & elements(neighbor,2) == actElem(1)
        % Ok: neighbor can be refined
        finished = 1;
      else
        % look for other neighbor
        actIndex = neighbor;
        actElem = elements(neighbor,:);
      end
    else
      % no neighbor = boundary edge: append marking 0 
      VEloc = [VEloc; 0];
      finished = 1;
    end
  end        

  % refine chain
  for i= 1:length(VEloc)-1
    El = elements(VEloc(i),:);
    newNode = (coordinates(El(1),:) + coordinates(El(2),:))/2;
    coordinates = [coordinates; newNode];
    new = size(coordinates,1);
    elements(VEloc(i),:) = [El(3), El(1), new];
    elements = [elements; El(2), El(3), new];
    neighbor_struct(El(2), El(3)) = size(elements,1);
    if i > 1
      % hanging nodes: two cases
      old = size(coordinates,1)-1;
      if actEdge(2) == El(2)
        El2 = [El(2), El(3), new];
        index = size(elements,1);
      else
        El2 = [El(3), El(1), new];
        index = VEloc(i);
      end
      elements(index,:) = [El2(3), El2(1), old];
      elements = [elements; El2(2), El2(3), old];
      neighbor_struct(El2(3), El2(1)) = index;
      neighbor_struct(El2(2), El2(3)) = size(elements,1);
    end
    actEdge = [El(1:2), size(coordinates,1)];
  end

  % end of chain
  if VEloc(length(VEloc)) ~= 0
    % refine last element
    last = VEloc(length(VEloc));
    new = size(coordinates,1);
    El = elements(last,:);
    elements(last,:) = [El(3), El(1), new];
    elements = [elements; El(2), El(3), new];
    neighbor_struct(El(2), El(3)) = size(elements,1);
  else
    % match boundary information
    ind = bound_struct(actEdge(1),:);
    if ind(1) > 0
      Dirichlet(ind(1),:) = [actEdge(1), actEdge(3)];
      Dirichlet = [Dirichlet; actEdge(3), actEdge(2)];
    end
    if ind(2) > 0
      Neumann(ind(2),:) = [actEdge(1), actEdge(3)];
      Neumann = [Neumann; actEdge(3), actEdge(2)];
    end
    if ind(3) > 0
      contact(ind(3),:) = [actEdge(1), actEdge(3)];
      contact = [contact; actEdge(3), actEdge(2)];
    end
  end

  VE = setdiff(VE, VEloc);
end    


