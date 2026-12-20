function r=interaction_end_cert(h,opts)
t=deg2rad(0:opts.InitialStepDeg:360);boxes=[t(1:end-1).',t(2:end).'];ub=zeros(size(boxes,1),1);lo=-inf;where=0;
for k=1:size(boxes,1),ub(k)=bound(boxes(k,:));sample(boxes(k,:));end
count=size(boxes,1);
while max(ub)-lo>opts.AbsoluteTolerance && count+2<=opts.MaxIntervals
 [~,k]=max(ub);b=boxes(k,:);mid=mean(b);child=[b(1) mid;mid b(2)];pu=ub(k);
 boxes(k,:)=child(1,:);ub(k)=min(pu,bound(child(1,:)));boxes(end+1,:)=child(2,:);ub(end+1)=min(pu,bound(child(2,:)));sample(child(1,:));sample(child(2,:));count=count+2;
end
r=struct('Lower',lo,'Upper',max(ub),'Angle_deg',rad2deg(where),'BoundCalls',count);
function v=bound(b)
 a=member_box_bound(h,b(1),b(2),0,0,opts);z=member_box_bound(h,b(1),b(2),1,1,opts);v=max(a(2),z(2));
end
function sample(b)
 for angle=[b(1),mean(b),b(2)],a=member_point(h,angle,0);z=member_point(h,angle,1);v=max(a(2),z(2));if v>lo,lo=v;where=angle;end;end
end
end
