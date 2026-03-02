% Multiplication par une matrice tridiagonale

function phi=mul_trid(a,b,c,u,dms)

mul_trid(1:dms)=0;
mul_trid(1)=b(1)*u(1)+c(1)*u(2);
mul_trid(2:dms-1)=a(1:dms-2).*u(1:dms-2)+b(2:dms-1).*u(2:dms-1)+c(2:dms-1).*u(3:dms);
mul_trid(dms)=a(dms-1)*u(dms-1)+b(dms)*u(dms);
phi=mul_trid;
end