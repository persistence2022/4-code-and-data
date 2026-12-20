function [lower,where,groups,np]=elastic_box_sample(e,b)
lower=-inf;where=zeros(1,3);groups=zeros(e.NumberOfGroups,1);np=0;
for s=unique([b(3),(b(3)+b(4))/2,b(4)])
 [a,c,d]=elastic_coefficients(e,s);
 for t=unique([b(1),(b(1)+b(2))/2,b(2)])
  v=elastic_metric(e,a+c*cos(t)+d*sin(t));[mx,k]=max(v);
  if mx>lower,lower=mx;where=[t,s,k];end
  member=max(reshape(v,e.NumberOfElements,[]),[],2);
  groups=max(groups,accumarray(e.GroupID,member,[e.NumberOfGroups,1],@max,0));np=np+1;
 end
end
end
