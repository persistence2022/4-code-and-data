function [lower,where,nPoints]=member_box_sample(h,box)
pairs=unique([box(1),box(3);box(2),box(3);box(1),box(4);box(2),box(4); ...
    mean(box(1:2)),mean(box(3:4))],'rows','stable');
lower=[-inf -inf -inf];where=zeros(3,3);nPoints=size(pairs,1);
for i=1:nPoints
    [v,c]=member_point(h,pairs(i,1),pairs(i,2));take=v>lower;lower(take)=v(take);
    where(take,:)=[repmat(pairs(i,:),sum(take),1),c(take).'];
end
end
