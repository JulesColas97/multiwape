% Resolution du systeme Aphi = u avec A tridiagonale

function phi=res_trid(a,b,c,u,dms)

a(dms-1)=c(dms-1)/b(dms);
u(dms)=u(dms)/b(dms);

for k=dms-1:-1:2;
    b(k)=b(k)-c(k)*a(k);
    a(k-1)=a(k-1)/b(k);
    u(k)=(u(k)-c(k)*u(k+1))/b(k);
end

b(1)=b(1)-c(1)*a(1);
u(1)=(u(1)-c(1)*u(2))/b(1);

for k=2:dms;
    u(k)=u(k)-a(k-1)*u(k-1);
end

phi=u;
end
    