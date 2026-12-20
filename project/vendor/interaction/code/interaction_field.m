function f=interaction_field(h,e,l)
col=e+(l-1)*h.NumberOfElements;f=h;
for k={'ActionI0','ActionIc','ActionIs','ActionJ0','ActionJc','ActionJs','SpatialQuadratic'},f.(k{1})=h.(k{1})(:,col);end
for k={'Phi','AxialScale','BendingScale','NEuler'},f.(k{1})=h.(k{1})(col);end
f.NumberOfElements=1;f.NumberOfLoadCases=1;f.NumberOfGroups=1;f.GroupID=1;f.ElementIndex=1;f.LoadCaseIndex=1;f.TopDisplacementLimit=inf;f.Top0=[0;0];f.Topc=[0;0];f.Tops=[0;0];if isfield(f,'System'),f=rmfield(f,'System');end
end
