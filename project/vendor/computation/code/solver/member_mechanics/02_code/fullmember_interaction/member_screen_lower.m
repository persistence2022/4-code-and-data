function out=member_screen_lower(h)
out.Values=zeros(1,3);out.MemberLower=zeros(h.NumberOfElements,2);
for angle=deg2rad(0:5:355)
    for station=[0 .5 1]
        [v,~,member]=member_point(h,angle,station);
        out.Values=max(out.Values,v);out.MemberLower=max(out.MemberLower,member);
    end
end
out.GroupLower=[accumarray(h.GroupID,out.MemberLower(:,1),[h.NumberOfGroups,1],@max,0), ...
    accumarray(h.GroupID,out.MemberLower(:,2),[h.NumberOfGroups,1],@max,0)];
end
